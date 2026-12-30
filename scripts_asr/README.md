# DPFA ablation, sensitivity and robustness (ASR)

Run all nine tests from the repository root with the [study inputs](../DATA.md).

```bash
snakemake --snakefile scripts_asr/Snakefile --cores 4
```

Append a target such as `MA` to run a single test. RR, PR and MR share the same alternative pFBA solutions. Set `--config analysis_python=/path/to/python` to select the interpreter. The default `optima_probes` is six linear objectives per state.

Each test writes summary and detailed tables under `results_asr/`. Alternative pFBA runs also save flux vectors and numerical checks. The `all` target checks contrast coverage, baseline values and solution pairs across levels, then writes versions and checksums to `verification.json`.

Baseline classifications come from `results/main_init/`. Linking requires at least two pathways that pass the thresholds and have distinct, nonempty sets of informative DRF reactions. MA uses H3 measurements from `results_benchmarking/h3/candidate/measured.csv`.

## Outputs

- [ASR figure](../results_asr/figures/matrix.pdf)
- Run `python scripts_asr/workflow/workbook.py` to export nine sheets to `results_asr/summary.xlsx`. RR, PR and MR summarise paired solutions by contrast. PA includes MAP from the B2 Minor ablation in `controls.py`.
- The `suboptimal_l1` target repeats PR and MR with total absolute flux up to 1% and 5% above the minimum at optimal biomass. Both tolerances use the same six random linear objectives. See the generated `results_asr/optima/l1_sensitivity.md` for constraint checks.
