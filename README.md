# DPFA benchmark

Evaluation of Differential Pathway Flux Analysis across seven Gerosa and five Ishii contrasts in E. coli. The DPFA submodule pins the implementation used by the workflows.

## Setup

    git clone --recurse-submodules https://github.com/Rimmi-K/dpfa_benchmark.git
    cd dpfa_benchmark
    python -m pip install -e './DPFA[test]'
    python -m pytest -q DPFA scripts_benchmarking/benchmark_test_2/tests scripts_benchmarking/hypothesis_test_3/tests

For an existing checkout run git submodule update --init DPFA. Two method tests require the iJO1366_main annotation graph.

## Analyses

- [Hypotheses and benchmarks](scripts_benchmarking/README.md)
- [Ablation, sensitivity and robustness](scripts_asr/README.md)
- [Method](DPFA/README.md)

The code distribution includes selected summary tables and figures. Full runs require the study inputs, model files, pathway graphs, method-specific environments and external comparators. See [data requirements](DATA.md).

With study inputs available, run the two configurations from this directory.

    dpfa DPFA/input_parameters_ecoli_main_tinit.yaml
    dpfa DPFA/input_parameters_ishii_main_tinit.yaml

To update the method, commit changes in DPFA first and then commit the updated submodule pointer in this repository.
