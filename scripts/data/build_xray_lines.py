"""
Строит data/xray_lines.csv — таблицу характеристических рентгеновских линий.
Источники: xraylib 4.3.0 (энергии линий, радиационные вероятности),
DDEP/LNHB (интенсивности L-групп Am-241, фотонов на 100 распадов).

Источники:
  xraylib — https://github.com/tschoonj/xraylib
  DDEP/LNHB Am-241 — http://www.lnhb.fr/nuclides/Am-241.lara.txt

Запуск:   python scripts/data/build_xray_lines.py
Проверка: python scripts/data/build_xray_lines.py --check
"""

import argparse
import csv
import io
import sys
import importlib.metadata
from pathlib import Path

import numpy
from scipy.optimize import nnls
import xraylib

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "xray_lines.csv"
XRAYLIB_VERSION = "4.3.0"
XRAYLIB_URL = "https://github.com/tschoonj/xraylib"
DDEP_URL = "http://www.lnhb.fr/nuclides/Am-241.lara.txt"
FIELDS = ["number", "element", "Z", "line", "energy_keV", "intensity", "error", "source", "url"]

K_LINES = {
    "Ka1": ["KL3"],
    "Ka2": ["KL2"],
    "Ka3": ["KL1"],
    "Kb1": ["KM3"],
    "Kb3": ["KM2"],
    "Kb5": ["KM4", "KM5"],
    "Kb2": ["KN2", "KN3"],
    "Kb4": ["KN4", "KN5"],
}

L_LINES = {
    "Ll": ("L3", ["L3M1"]),
    "La1": ("L3", ["L3M5"]),
    "La2": ("L3", ["L3M4"]),
    "Ln": ("L2", ["L2M1"]),
    "Lb1": ("L2", ["L2M4"]),
    "Lb2": ("L3", ["L3N5", "L3N4"]),
    "Lb3": ("L1", ["L1M3"]),
    "Lb4": ("L1", ["L1M2"]),
    "Lb5": ("L3", ["L3O4", "L3O5"]),
    "Lb6": ("L3", ["L3N1"]),
    "Lg1": ("L2", ["L2N4"]),
    "Lg2": ("L1", ["L1N2"]),
    "Lg3": ("L1", ["L1N3"]),
    "Lg6": ("L2", ["L2O4"]),
}

DDEP_GROUPS = {
    "XLl": (0.844, 0.009, ["Ll"]),
    "XLa": (13.02, 0.10, ["La1", "La2"]),
    "XLh": (0.384, 0.020, ["Ln"]),
    "XLb": (18.58, 0.13, ["Lb1", "Lb2", "Lb3", "Lb4", "Lb5", "Lb6"]),
    "XLg": (4.83, 0.03, ["Lg1", "Lg2", "Lg3", "Lg6"]),
}


def combined(Z, transitions):
    """Возвращает (energy_keV, rate) для набора переходов или None."""
    total_rate = 0.0
    weighted_energy = 0.0
    for name in transitions:
        const = getattr(xraylib, name + "_LINE")
        try:
            e = xraylib.LineEnergy(Z, const)
            r = xraylib.RadRate(Z, const)
        except ValueError:
            continue
        if e <= 0 or r <= 0:
            continue
        total_rate += r
        weighted_energy += e * r
    if total_rate <= 0:
        return None
    return (weighted_energy / total_rate, total_rate)


def k_rows():
    """Строки для K-линий, Z = 11..98."""
    rows = []
    for Z in range(11, 99):
        element = xraylib.AtomicNumberToSymbol(Z)
        for line_name, transitions in K_LINES.items():
            result = combined(Z, transitions)
            if result is None:
                continue
            energy_keV, rate = result
            rows.append({
                "element": element,
                "Z": Z,
                "line": line_name,
                "energy_keV": "%.3f" % energy_keV,
                "intensity": "%.4g" % (100 * rate),
                "error": "",
                "source": "xraylib %s LineEnergy, RadRate" % XRAYLIB_VERSION,
                "url": XRAYLIB_URL,
            })
    return rows


def l_rows(verbose=True):
    """Строки для L-линий Np (Z=93), интенсивности из DDEP/LNHB Am-241."""
    Z = 93
    element = "Np"
    subshell_index = {"L1": 0, "L2": 1, "L3": 2}

    # Вычисляем y для каждой L-линии
    line_data = {}
    for line_name, (subshell, transitions) in L_LINES.items():
        result = combined(Z, transitions)
        if result is None:
            continue
        energy_keV, rate = result
        y = xraylib.FluorYield(Z, getattr(xraylib, subshell + "_SHELL")) * rate
        line_data[line_name] = (energy_keV, rate, subshell, y)

    # Матрица A (n_groups x 3), векторы b, sig
    group_names = list(DDEP_GROUPS.keys())
    n_groups = len(group_names)
    A = numpy.zeros((n_groups, 3))
    b = numpy.zeros(n_groups)
    sig = numpy.zeros(n_groups)

    for gi, (gname, (I, sigma, line_list)) in enumerate(DDEP_GROUPS.items()):
        b[gi] = I
        sig[gi] = sigma
        for ln in line_list:
            if ln in line_data:
                s = subshell_index[line_data[ln][2]]
                A[gi, s] += line_data[ln][3]

    # Неотрицательный МНК A * V = b по ОТНОСИТЕЛЬНЫМ невязкам: расхождение атомных данных xraylib и DDEP
    # (проценты) намного больше статистической sigma DDEP. Доля L1 этими группами определяется плохо
    # (линии L1 накладываются на L2/L3 внутри групп Lbeta и Lgamma) -- интенсивности Lb3, Lb4, Lg2, Lg3 ориентировочные.
    V = nnls(A / b[:, None], b / b)[0]

    if verbose:
        print("Вакансии на 100 распадов (L1, L2, L3): %s"
              % ", ".join("%.4f" % v for v in V))
        for gi, (gname, (I, sigma, _)) in enumerate(DDEP_GROUPS.items()):
            fitted = A[gi] @ V
            diff_pct = (fitted - I) / I * 100
            print("  %s: DDEP=%.3f, fit=%.3f, diff=%.2f%%" % (gname, I, fitted, diff_pct))

    # Формируем строки
    rows = []
    for line_name, (subshell, transitions) in L_LINES.items():
        if line_name not in line_data:
            continue
        energy_keV, rate, sub, y = line_data[line_name]
        s_idx = subshell_index[sub]
        intensity = V[s_idx] * y
        if intensity <= 0:
            continue
        group_I = 0.0
        group_sig = 0.0
        for gname, (I, sigma, line_list) in DDEP_GROUPS.items():
            if line_name in line_list:
                group_I = I
                group_sig = sigma
                break
        error = "%.2g" % (intensity * group_sig / group_I)
        rows.append({
            "element": element,
            "Z": Z,
            "line": line_name,
            "energy_keV": "%.3f" % energy_keV,
            "intensity": "%.4g" % intensity,
            "error": error,
            "source": "xraylib %s + DDEP/LNHB Am-241 L group intensities" % XRAYLIB_VERSION,
            "url": DDEP_URL,
        })
    return rows


def build(verbose=True):
    """Возвращает текст CSV (шапка + строки)."""
    rows = k_rows() + l_rows(verbose)
    for i, row in enumerate(rows, 1):
        row["number"] = i
    buf = io.StringIO()
    writer = csv.DictWriter(buf, FIELDS, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue()


def main(argv=None):
    sys.stdout.reconfigure(encoding="utf-8")
    parser = argparse.ArgumentParser(description="Строит data/xray_lines.csv")
    parser.add_argument("--out", default=OUT, help="Путь к выходному CSV")
    parser.add_argument("--check", action="store_true", help="Сравнить с существующим файлом")
    args = parser.parse_args(argv)

    try:
        ver = importlib.metadata.version("xraylib")
    except importlib.metadata.PackageNotFoundError:
        ver = None
    if ver != XRAYLIB_VERSION:
        print("ВНИМАНИЕ: ожидается xraylib %s, обнаружена %s" % (XRAYLIB_VERSION, ver),
              file=sys.stderr)

    text = build()

    if args.check:
        path = Path(args.out)
        try:
            existing = path.read_text(encoding="utf-8").replace("\r\n", "\n")
        except (FileNotFoundError, OSError):
            existing = None
        if existing != text:
            print("РАСХОЖДЕНИЕ: %s" % path)
            return 1
        print("совпадает: %s" % path)
        return 0

    path = Path(args.out)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as f:
        f.write(text)
    n_rows = text.count("\n") - 1
    print("%d строк: %s" % (n_rows, path))
    return 0


if __name__ == "__main__":
    sys.exit(main())
