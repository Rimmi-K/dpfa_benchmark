# DPFA Hypothesis Tests и Benchmark Tests

| Уровень | Hypothesis Test | Benchmark Test |
|---|---|---|
| 1 · Реакции | [H1 · Согласие DRF с ¹³C-MFA](hypothesis_test_1/) | [Согласие с экспериментальными потоками](../results_benchmarking/b1/) |
| 2 · Метаболические пути | [Устойчивость отбора путей при равномерном масштабировании потоков](hypothesis_test_2/) | [Восстановление и ранжирование путей, выделенных авторами экспериментов](benchmark_test_2/) |
| 3 · Метаболиты | [Отбор метаболитов и согласие с измеренными концентрациями](hypothesis_test_3/) | [Сравнение методов приоритизации метаболитов](benchmark_test_3/) |

[Таблицы и графики](../results_benchmarking/).

## Воспроизведение тестов

Запускайте команды из корня проекта. В Snakefile доступны цели `hypothesis_test_1`, `hypothesis_test_2`, `hypothesis_test_3`, `benchmark_test_1`, `benchmark_test_2` и `benchmark_test_3`. Для воспроизведения отдельных графиков и проверок доступны прямые команды.

```bash
/opt/miniforge/bin/python scripts_benchmarking/hypothesis_test_1/analyze.py
/opt/miniforge/bin/python scripts_benchmarking/hypothesis_test_2/plot.py
/opt/miniforge/bin/python scripts_benchmarking/hypothesis_test_2/verify.py
/opt/miniforge/bin/python scripts_benchmarking/hypothesis_test_3/analyze.py
/opt/miniforge/bin/python scripts_benchmarking/hypothesis_test_3/verify.py
```

`hypothesis_test_2/analyze.py` повторяет синтетический pFBA и оценки путей.

[H3](hypothesis_test_3/) читает классы из основных расчётов DPFA. Цель `hypothesis_test_3_recalculate` проверяет их по исходным оценкам. Для повторного запуска используйте `snakemake -s scripts_benchmarking/Snakefile --cores 1 -F hypothesis_test_3_recalculate`.

[Входные таблицы](../inputs/) · [dFVA и scCellFie](comparative_methods/README.md).
