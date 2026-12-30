# H2 · Uniform flux rescaling

`analyze.py` reruns synthetic pFBA and pathway scoring. `plot.py` reads the saved scenarios. `verify.py` checks the resulting tables against the archived snapshot.

The [figure](../../results_benchmarking/h2/figures/uniform_rescaling.pdf) shows pathway counts for r-DPFA and DPFA v1 + ORA at 25%, 50% and 75% in scenarios A and D. Panel B also reports target ranks and the conditions under which ORA selects the pentose phosphate pathway.

`drf_v1_ora.py` applies the original `create_DRF` from `methods/dpfa_v1/` to `fluxes.csv` at 20%, 25%, 50% and 75%. ORA uses active reactions in each contrast and BH correction across pathways with active reactions. The script checks current DRF + ORA hits, p-values and q-values without rerunning optimisation. It writes hit fractions and selected counts to `drf_ora_scenarios.csv` and pathway details to `drf_v1_pathway_scores.csv`.

## Scenario D · Controlled G6P rerouting

```bash
python scripts_benchmarking/hypothesis_test_2/scenario_d.py
```

PGI is capped at 20% of scaled control flux. Fixing every exchange, growth and ATPM at scaled control values makes all five problems infeasible. Scenario A settings scale measured glucose and acetate exchange, growth and the ATPM lower bound. Unmeasured exchanges retain model bounds.

The script writes `scenario_d_feasibility.csv` (status, balance residual, PGI and G6PDH2r), `scenario_d_fluxes.csv` (unrounded fluxes), `scenario_d_pathway_scores.csv` and `scenario_d_targets.csv`. Rank defined pathways by descending Y_dev or ascending ORA p-value, using the minimum rank for ties. ORA selection requires BH q < 0.05.
