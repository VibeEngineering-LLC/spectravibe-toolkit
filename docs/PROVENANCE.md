# Происхождение материалов

| Материал | Где | Источник |
|---|---|---|
| Гамма-линии нуклидов | `data/nuclides.json`, `references/iaea_cache/` | IAEA LiveChart of Nuclides, API `https://www-nds.iaea.org/relnsd/v1/data` |
| Периоды полураспада, цепочки, часть рентгеновских линий | `data/nuclides.json` | сводная таблица проекта и библиотека ПО ЛСРМ |
| Рентгеновские линии | `data/xrf_lines.json` | значения NIST / Bearden, отбор по базе ПО ЛСРМ |
| Массовые коэффициенты NaI | `scripts/gamma/dose/data/nai_mu_rho_nist.csv` | NIST |
| Таблица 12.2 (μen/ρ воздуха, f(10)) | `scripts/gamma/dose/lsrm_coeffs.py` | методика «Мощность дозы. Методика расчёта из спектра гамма-излучения» (ВНИИФТРИ/ЛСРМ/Аспект) |
| Чтение `.spc` («Аспект») | `scripts/gamma/io/aspect_spc.py` | структура заголовка по файлу `spheader.h` производителя; код чтения написан в проекте |
| Чтение `.spc` («Прогресс») | `scripts/gamma/io/progress_spc.py` | формат восстановлен по примерам файлов ради совместимости |
| Чтение форматов ЛСРМ | `scripts/gamma/io/` | формат восстановлен по примерам файлов ради совместимости |
| Методика анализа | `SKILL.md`, документы | Gilmore, *Practical Gamma-ray Spectrometry*; материалы ЛСРМ; ссылки в тексте |
