# Происхождение материалов

| Материал | Где | Источник |
|---|---|---|
| Гамма-линии нуклидов | `data/nuclides.json`, `references/iaea_cache/` | IAEA LiveChart of Nuclides, API `https://www-nds.iaea.org/relnsd/v1/data` |
| Периоды полураспада, дочерние нуклиды, родители, ряды распада, поле `ic_xrays` | `data/nuclides.json` | DDEP / LNE-LNHB; для нуклидов, которых в DDEP нет, — IAEA LiveChart. Цитирование: Table of Radionuclides, BIPM Monographie-5 |
| Рентгеновские линии элементов | `data/xrf_lines.json` | значения NIST / Bearden; перечень элементов и пояснения составлены в проекте |
| Рентгеновские линии шкалы ниже 100 кэВ: энергии и относительные вероятности переходов | `data/xray_lines.csv` (генератор `scripts/data/build_xray_lines.py`) | библиотека xraylib 4.3.0 (`LineEnergy`, `RadRate`, `FluorYield`), https://github.com/tschoonj/xraylib ; T. Schoonjans et al., Spectrochim. Acta B 66 (2011) 776 |
| Интенсивности L-групп Np (распад Am-241), фотонов на 100 распадов | константы в `scripts/data/build_xray_lines.py`, строки Np L в `data/xray_lines.csv` | DDEP / LNE-LNHB, http://www.lnhb.fr/nuclides/Am-241.lara.txt (прочитано 2026-12-12). Разделение групп на линии расчётное: вакансии L1/L2/L3 подобраны МНК, доля L1 определяется плохо |
| Сверка энергий (значения в таблицу не переносились) | линии K элементов Cs, Hf, Pb, Bi; линии Np | NIST X-Ray Transition Energies (SRD 128), https://physics.nist.gov/PhysRefData/XrayTrans/Html/search.html ; расхождение не более 0,03 кэВ |
| Массовые коэффициенты NaI | `scripts/gamma/dose/data/nai_mu_rho_nist.csv` | NIST |
| Таблица 12.2 (μen/ρ воздуха, f(10)) | `scripts/gamma/dose/lsrm_coeffs.py` | методика «Мощность дозы. Методика расчёта из спектра гамма-излучения» (ВНИИФТРИ/ЛСРМ/Аспект) |
| Чтение `.spc` («Аспект») | `scripts/gamma/io/aspect_spc.py` | структура заголовка по файлу `spheader.h` производителя; код чтения написан в проекте |
| Чтение `.spc` («Прогресс») | `scripts/gamma/io/progress_spc.py` | формат восстановлен по примерам файлов ради совместимости |
| Чтение форматов ЛСРМ | `scripts/gamma/io/` | формат восстановлен по примерам файлов ради совместимости |
| Методика анализа | `SKILL.md`, документы | Gilmore, *Practical Gamma-ray Spectrometry*; материалы ЛСРМ; ссылки в тексте |
