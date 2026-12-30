# Benchmark Test 2 — Recovery and prioritisation of author-highlighted metabolic pathways

`reference.py` импортирует решения из итоговых реестров Gerosa и Ishii и сохраняет публикации, категории свидетельств, DOI и локаторы. Для Gerosa источник состава — `reference_sets.csv` со сверкой по `unique_pairs.csv`. Для Ishii используется `ishii_final_reference/inclusive_reference.csv` со сверкой по флагам включения в `evidence_registry.csv`.

Единственный литературный эталон [Inclusive](../../results_benchmarking/b2/inclusive/reference.csv) включает и пути, выделенные на рисунках по общему правилу. В [frequency_filtered](../../results_benchmarking/b2/frequency_filtered/reference.csv) сохраняются пары, оставшиеся после частотной фильтрации, с исходными ссылками на публикации. [Отдельная тепловая карта](../../results_benchmarking/b2/frequency_filtered/figures/frequency_filtered.pdf) показывает AP и MAP после фильтрации.

Оценки r-DPFA загружаются из основных расчётов DPFA, оценки остальных методов — из сохранённых таблиц. Результаты Uncentred r-DPFA и соответствующие графики доступны в [архиве](../../archive/2026-12-19/results_benchmarking/_archive/2026-12-05_pre_uncentred_retirement/benchmark_test_2/).

`analyze.py` рассчитывает AP и MAP по Inclusive. В панели A используется полное ранжирование. Для отдельного рисунка Selected-pathway AP используются согласованные критерии методов и Top-10 для Pathway size. Одинаковые баллы образуют блоки. Для Top-10 все равновероятные порядки внутри граничного блока усредняются аналитически. В supplementary Recall@5/10 и AP@10 действует правило целых блоков. AP делится на полное число положительных пар данного эталона. При пустом эталоне AP и Recall получают NA.

DPFA v1 + ORA использует сохранённые потоки r-DPFA и исходный классификатор из `methods/dpfa_v1/`. Фон включает реакции, активные хотя бы в одном условии при пороге активности `1e-6`. Ранжирование учитывает raw p-value по всем 75 путям, включая `p = 1` при отсутствии попаданий. Отбор использует `q < 0,05` после BH по всем 75 путям и требует хотя бы одного попадания. Порог классификатора 20% входит в графики. Пороги 25%, 50% и 75% записываются на отдельных листах книги и в `inclusive/drf_v1_sensitivity/`.

Панель A показывает Full-ranking AP и MAP по всем непустым эталонам. Дополнительный рисунок Selected-pathway AP строится отдельно. Шкала тепловых карт от 0 до 1. Порядок методов задаёт средний Full-ranking AP по доступным контрастам обеих выборок.

Панель B для Inclusive сравнивает Full-reference MAP (закрашенный маркер) и Frequency-filtered MAP (полый маркер). Для каждого пути считаем число других контрастов Gerosa и Ishii с тем же KEGG ID в исходном эталоне. При k ≥ 6 удаляем путь из эталона данного контраста и из ранжирования каждого метода для этого контраста. Оставшиеся позиции пересчитываются с сохранением ничьих. Путь, отсутствующий в эталоне контраста, остаётся в его ранжировании.

Оба MAP панели B усредняются по одинаковым контрастам. Для Gluconate и Δzwf после фильтрации эталон пуст, поэтому в расчёте остаются шесть контрастов Gerosa и четыре Ishii. [AP по контрастам](../../results_benchmarking/b2/frequency_filtered/per_contrast.csv) содержит также исключённые и оставшиеся KEGG ID. [Парные MAP](../../results_benchmarking/b2/frequency_filtered/dataset_summary.csv) приведены по методам. Те же данные есть в книге Inclusive на листах Frequency ap и Frequency map. Таблицы cross-reference сохранены для дополнительного анализа.

Цель `benchmark_test_2` в [Snakefile](../Snakefile) генерирует CSV, XLSX и графики. Независимый запуск с другим каталогом вывода

```bash
/opt/miniforge/bin/python scripts_benchmarking/benchmark_test_2/analyze.py --output /tmp/dpfa_benchmark_test_2
```

Для перерисовки по сохранённым CSV можно запустить только построение графиков.

```bash
/opt/miniforge/bin/python scripts_benchmarking/benchmark_test_2/plot.py results_benchmarking/b2
```

## Контрольные расчёты

`controls.py` пересчитывает GS-DFA со стандартным upper-tail ORA и r-DPFA без вклада Minor. Сравнение использует Inclusive с проверкой исходных AP и MAP против сохранённых результатов Benchmark Test 2. Итоги и таблицы находятся в [controls](../../results_benchmarking/b2/controls/).

```bash
OPENBLAS_NUM_THREADS=1 /opt/miniforge/bin/python scripts_benchmarking/benchmark_test_2/controls.py
```

В [Snakefile](../Snakefile) доступна отдельная цель `benchmark_test_2_controls`.

Figure 6 использует эталон Inclusive и показывает обе версии GS-DFA. Команда
берёт AP и MAP из сохранённых CSV и рассчитывает фильтрованный MAP для upper-tail ORA по сохранённым рангам.

```bash
/opt/miniforge/bin/python scripts_benchmarking/benchmark_test_2/plot.py results_benchmarking/b2 --literature-output /tmp/dpfa_manuscript_figures
```
