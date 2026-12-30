# DPFA benchmark

This repository evaluates [Differential Pathway Flux Analysis](https://github.com/Rimmi-K/dpfa_method) across 12 *E. coli* contrasts from Gerosa et al. (7) and Ishii et al. (5). The `DPFA` submodule pins the method version used for the analyses.

| Analysis | Workflows | Selected results |
| --- | --- | --- |
| Hypothesis tests and benchmarks | [Scripts](scripts_benchmarking/README.md) | [Tables and figures](results_benchmarking/) |
| Ablation, sensitivity and robustness | [Scripts](scripts_asr/README.md) | [Results](results_asr/) |

## Setup and tests

Use Python 3.10 or later.

```bash
git clone --recurse-submodules https://github.com/Rimmi-K/dpfa_benchmark.git
cd dpfa_benchmark
python -m pip install -e './DPFA[test]'
python -m pytest -q
```

Two tests skip automatically when the study graph is unavailable. Full analyses require separate study inputs, models, pathway graphs and external methods. See [data requirements](DATA.md).

## Run DPFA with the study inputs

```bash
dpfa DPFA/input_parameters_ecoli_main_tinit.yaml
dpfa DPFA/input_parameters_ishii_main_tinit.yaml
```

[MIT license](LICENSE)
