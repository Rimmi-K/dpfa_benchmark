# H1 · Reaction-level concordance

[![DRF experimental concordance across 12 contrasts](../../results_benchmarking/h1/figures/experimental_concordance.png)](../../results_benchmarking/h1/figures/experimental_concordance.pdf)

[Four-panel PDF](../../results_benchmarking/h1/figures/experimental_concordance.pdf) · [Plotting script](plot_concordance.py) · [Summary](../../results_benchmarking/h1/agreement_summary.csv)

After [setup](../../README.md), redraw the figure from the published tables without the study inputs.

```bash
python scripts_benchmarking/hypothesis_test_1/plot_concordance.py --from-tables
```

H1 compares tINIT+pFBA and ¹³C-MFA classifications across seven Gerosa and five Ishii contrasts. Paired fluxes, orientations, units and mappings come from `results_benchmarking/axis1_mfa_two_stage_validation/`. Each contrast includes direct mappings and chains with equal oriented model fluxes in both states. Composite indicators, divergent chains and missing measurements are excluded.

## Classification

Both sides use the production DRF activity threshold. MFA uses the fixed growth background `C_mu = (mu_condition - mu_control) / (mu_condition + mu_control)`. The model uses the saved network median and numerical bounds. In `background_audit.csv`, 11 of 12 backgrounds agree within 10⁻¹². Glucose → Gluconate retains separate values.

For changed continuous MFA fluxes, Expected requires C_mu within `C_r ± 2ε/(|v_control| + |v_condition|)`. This interval describes numerical tolerance only. None of the 159 continuous MFA observations qualify. All five model Expected calls occur in Glucose → Gluconate.

After Unchanged and Expected checks, positive and negative changes at zero background become Major Increased and Minor Decreased, respectively. Reversed, Counter, Major and Minor are informative classes.

| Metric | Agreement rule |
|---|---|
| `Class_agreement` | Same DRF class. |
| `Joint_agreement` | Same class and direction, including cases where both directions are undefined. |
| `Adjusted_direction_agreement` | Same sign of numeric C_adj on both sides. Absolute values up to 10⁻⁶ count as zero. |

Continuous direction describes the change in flux magnitude. Reversed uses reversal orientation. On and Off use the active flux sign. Unchanged has no direction. Direction alone requires defined values on both sides. The sign of C_adj measures change relative to background.

## Permutation test

[permutation_test.py](permutation_test.py) reads `reaction_level.csv`. Within each study it permutes whole model reaction profiles with identical contrast coverage. It rejects draws creating a double Inactive pair among scored rows. Adjusted signs use separate blocks with numeric scores on both sides. This assumes [exchangeability within blocks](https://pmc.ncbi.nlm.nih.gov/articles/PMC4644991/).

The test accepts 100,000 permutations with seed 20261209. The [one-sided p-value](https://pubmed.ncbi.nlm.nih.gov/21044043/) is `(1 + draws at or above observed) / (1 + accepted draws)`. Holm correction covers all metrics separately at each level (3 pooled, 6 study and 36 contrast tests). Study and contrast results are exploratory.

In `permutation_test.csv`, `Observed_pct` and `Null_mean_pct` give observed and mean permuted agreement. `Excess_pp` gives their difference in percentage points. Histograms show the fraction of accepted draws by match count. The orange tail includes ties with the observed count.

## Outputs

[Standalone confusion matrix](../../results_benchmarking/h1/figures/main.pdf)

The figure covers 204 mapped pairs across 12 contrasts. A shows model class coverage. B shows confirmed model calls with Holm correction across six classes. C shows row percentages and counts by MFA row and model column. Grey rows have no MFA observations. Double Inactive pairs are excluded. Single Inactive calls count as disagreements.

D groups disagreements by model class. It uses saved C_adj where defined. For this panel only, On = +1, Off = −1, Reversed = sign(condition flux) and Inactive = 0. The pathway contribution u_r is separate. The public [plot tables](../../results_benchmarking/h1/) contain coverage, concordance, confusion counts and the model class and discrepancy for each discordant pair.

To recompute H1 from the full study inputs, run both commands from the repository root. The second command recalculates the panel statistics and exports the tables, PNG and PDF.

```bash
snakemake -s scripts_benchmarking/Snakefile --cores 1 hypothesis_test_1
python scripts_benchmarking/hypothesis_test_1/plot_concordance.py
```
