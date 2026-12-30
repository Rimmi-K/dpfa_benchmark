# Benchmark 3 · Metabolite prioritisation

Run the Gerosa and Ishii analyses from the repository root with the [study inputs](../../DATA.md).

```bash
snakemake -s scripts_benchmarking/Snakefile --cores 1 benchmark_test_3
```

## Concentration changes

For each contrast, compare six method scores with measured absolute log₂ concentration changes using Spearman correlation. H3 supplies the measured Linking compounds. Linking requires two selected pathways that pass quantitative thresholds and have distinct nonempty sets of informative DRF reactions.

Measurements combine intracellular compartments. Sum cytosolic and periplasmic stoichiometric coefficients by reaction. Internal transport cancels and exchange with the extracellular pool remains.

| Method | Compound score |
|---|---|
| mc-DPFA | Compute SCC_adj once from merged turnover T = 2Φ, the full model background and a turnover floor of 0.001. Pathways determine Linking status. |
| ΔFBA | Sum signed production Δv across mapped rows, excluding reactions with opposite signs across rows under the [Figure 4 rule](https://journals.plos.org/ploscompbiol/article?id=10.1371%2Fjournal.pcbi.1009589#pbio.1009589.g004). |
| Raw flux-sum | Difference in turnover Φ, half the sum of production and consumption. |
| Centred flux-sum | Turnover difference adjusted for the model background. |
| Metano | Distance between normalised production and consumption profiles. Both sides must be active in both states. |
| Reporter Metabolites | RAVEN z-score from unique neighbouring genes against the original model gene background. |

The first four methods use absolute scores. A supplementary signed comparison uses signed scores and signed log₂FC. The available panel uses each method's defined scores. The common panel requires all six. Constant scores and panels with fewer than three observations yield NA.

Each two-sided test randomly reassigns concentration measurements 9,999 times within a contrast. This assumes exchangeable compounds and ignores network dependence. BH correction covers defined tests across methods and contrasts separately for each panel and comparison. Null summaries report mean ρ and the central 95% permutation interval. Contrast summaries use equal weights.

### Ishii

Target `benchmark_test_3_ishii` runs Ishii alone. Matched series include pgi (KO04/RF05), zwf (KO15/RF05), pgm (KO03/RF04) and WT 0.7 h⁻¹ (GR04/RF05). The rpe series differ. The RF model uses RF03/RF05/RF06.

ΔFBA uses saved `RT_PCR_Relaxed_DFBA` solutions relative to WT 0.2 h⁻¹. Reporter Metabolites uses valid `p_value_technical` values for iJO1366 genes without BH or Candidate filtering. Each contrast has one biological pair and two dye-swap slides. These results are exploratory. The SCC denominator check compares absolute SCC_adj and its absolute numerator on identical compounds with the same background and turnover handling.

## Average precision

Target `benchmark_test_3_ap` runs the earlier analysis of 292 Gerosa compound–contrast pairs with unambiguous mappings and positive finite measurements in both states. The available panel uses each method's coverage. The common panel uses their intersection.

mc-DPFA selects Linking compounds. Other methods select the same number k by rank score rounded to 12 decimal places. Ties at the cutoff share the remaining slots equally in expectation. Pairwise overlap assumes independent tie resolution.

Rank measured compounds by descending absolute log₂FC, treating selected compounds as positives. Average precision (AP) groups equal measurements and averages over possible selections at tied cutoffs. Random AP is the exact expectation for k compounds drawn uniformly without replacement. AP gain subtracts this baseline. Contrast means are descriptive because compounds recur and controls are shared.

[AP figure](../../results_benchmarking/b3/figures/main.pdf) · [Method summary](../../results_benchmarking/b3/summary_by_method.csv)

## Gerosa pilot

Run `python scripts_benchmarking/benchmark_test_3/pilot_gerosa.py` with raven-toolbox 0.4.0. The pilot uses 210 measured pairs from H3 and checks input coverage, mass balance and score definitions.

- mc-DPFA uses binary Linking calls. ΔFBA maps 2,583 reactions through `NFind` and `model.rxns`, checks 40 reference predictions per contrast and saves both production and consumption.
- Metano uses `MetabolicFlux.computeAllSplitRatios` and averages total variation distances for incoming and outgoing shares. The pilot retains the maximum defined intracellular score. Reporter Metabolites likewise retains the maximum intracellular z-score after removing duplicate and conflicting gene records.
- Pilot flux-sum scores sum intracellular turnovers before computing absolute differences. The centred version scales control turnover by `(1 + C_tilde)/(1 - C_tilde)`.

The pilot writes scores, coverage, correlations and method checks under `results_benchmarking/b3/pilot_gerosa/`. The common panel contains 16–31 compounds per contrast.
