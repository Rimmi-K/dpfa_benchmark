# DPFA hypothesis tests and benchmarks

| Level | Hypothesis test | Benchmark |
|---|---|---|
| Reactions | [H1 · DRF agreement with ¹³C-MFA](hypothesis_test_1/) | B1 · [State fluxes](benchmark_test_1_states/) and [reaction changes](benchmark_test_1_changes/) |
| Pathways | [H2 · Uniform flux rescaling](hypothesis_test_2/) | [B2 · Recovery of author-highlighted pathways](benchmark_test_2/) |
| Metabolites | [H3 · Selection and measured concentrations](hypothesis_test_3/) | [B3 · Metabolite prioritisation](benchmark_test_3/) |

With the [study inputs](../DATA.md) available, run a target from the repository root.

```bash
snakemake -s scripts_benchmarking/Snakefile --cores 1 hypothesis_test_1
```

Use `hypothesis_test_1` through `hypothesis_test_3` or `benchmark_test_1` through `benchmark_test_3`. Each directory documents the individual scripts. H3 reads the main DPFA classifications. To check them against the underlying scores, run `snakemake -s scripts_benchmarking/Snakefile --cores 1 -F hypothesis_test_3_recalculate`.

[H1 · Four-panel concordance figure](../results_benchmarking/h1/figures/experimental_concordance.pdf) · [Selected results](../results_benchmarking/) · [dFVA and scCellFie](comparative_methods/README.md)
