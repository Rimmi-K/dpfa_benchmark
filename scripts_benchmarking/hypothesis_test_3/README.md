# H3 · Metabolite selection and measured concentrations

Run the [DPFA analyses](../../README.md) first, then run these commands from the repository root.

```bash
python scripts_benchmarking/hypothesis_test_3/analyze.py
python scripts_benchmarking/hypothesis_test_3/verify.py
```

[Counts](../../results_benchmarking/h3/counts.csv) distinguish compartment-specific IDs in selected pathways. Concentration comparisons count a compound once per contrast when any mapped ID meets the criterion. Current DPFA results supply the classifications. The audit supplies mappings and measurements.

- [Candidate](../../results_benchmarking/h3/candidate/figures/candidate_gerosa_ishii.pdf) versus other measured compounds in selected pathways.
- [Linking](../../results_benchmarking/h3/linking/figures/linking_gerosa_ishii.pdf) versus the remaining Candidates.

A one-sided Mann–Whitney test compares absolute log₂ fold changes. Fisher's exact test compares proportions at 1.5-, 2- and 2.5-fold changes. Benjamini–Hochberg correction applies separately by comparison, dataset and threshold, with planned family sizes of seven and five. The interval for θ uses 20,000 bootstrap samples and assumes independent compounds.

Empty groups preclude testing. Singleton groups preclude interval estimation. Ishii rpe measurements come from different analytical series and are retained without testing.
