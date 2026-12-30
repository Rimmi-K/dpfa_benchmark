# Benchmark 2 · Recovery of author-highlighted pathways

[Inclusive figure](../../results_benchmarking/b2/inclusive/figures/inclusive.pdf) · [Frequency-filtered figure](../../results_benchmarking/b2/frequency_filtered/figures/frequency_filtered.pdf)

## Reference and scoring

`reference.py` retains publications, evidence categories, DOIs and source locations. It checks Gerosa `reference_sets.csv` against `unique_pairs.csv` and Ishii `inclusive_reference.csv` against the inclusion flags in `evidence_registry.csv`. The Inclusive reference includes pathways highlighted in figures under the same inclusion rule.

`analyze.py` reads r-DPFA scores from the main analysis and other scores from saved tables. Panel A shows full-ranking average precision (AP) and mean AP (MAP) across nonempty references. Methods are ordered by mean AP across available contrasts. Heatmaps use a 0–1 scale.

AP uses all reference positives as the denominator. Empty references give undefined AP and recall. Equal scores form blocks. The separate selected-pathway figure uses method-specific criteria and the top ten for pathway size, averaging over equally likely orders at the cutoff. Supplementary Recall@5/10 and AP@10 use whole blocks.

## Frequency filter

Panel B compares full (filled) and filtered (open) MAP on the same contrasts. Remove a reference KEGG ID from both the reference and each method's ranking if it appears in at least six other Gerosa or Ishii contrasts. Recompute ranks while preserving ties. Pathways outside the current reference remain in the ranking.

Gluconate and Δzwf have empty filtered references. Both estimates therefore use six Gerosa and four Ishii contrasts. The workflow saves retained and excluded IDs in `frequency_filtered/per_contrast.csv` and [paired MAP](../../results_benchmarking/b2/frequency_filtered/dataset_summary.csv) in the same directory. The workbook includes both tables and supplementary cross-reference comparisons.

## Controls

DPFA v1 + ORA uses saved fluxes and the classifier in `methods/dpfa_v1/`. The background includes reactions active in either condition at `1e-6`. Rank all 75 pathways by raw p-value, assigning p = 1 to zero hits. Selection requires at least one hit and BH q < 0.05 across all 75 pathways. Figures use 20%. The workbook and `inclusive/drf_v1_sensitivity/` also report 25%, 50% and 75%.

`controls.py` checks saved Inclusive AP and MAP, then evaluates GS-DFA with upper-tail ORA and r-DPFA without Minor contributions. The manuscript figure includes both GS-DFA variants and uses saved ranks for the filtered ORA estimate.

## Run

Use the [Snakemake](../Snakefile) targets `benchmark_test_2` and `benchmark_test_2_controls` or run individual steps from the repository root. Plotting requires the complete output directory.

```bash
python scripts_benchmarking/benchmark_test_2/analyze.py --output results_benchmarking/b2
python scripts_benchmarking/benchmark_test_2/plot.py results_benchmarking/b2
OPENBLAS_NUM_THREADS=1 python scripts_benchmarking/benchmark_test_2/controls.py
python scripts_benchmarking/benchmark_test_2/plot.py results_benchmarking/b2 --literature-output /tmp/dpfa_manuscript_figures
```
