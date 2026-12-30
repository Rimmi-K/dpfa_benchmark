# Gerosa / Ishii: scCellFie and paired dFVA

This directory contains new calculations, separate from the existing frozen
benchmark. Run from any working directory using the scripts' absolute paths.
Inputs and protected benchmark results are never overwritten.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /opt/miniforge/envs/sccellfie/bin/python \
  scripts_benchmarking/comparative_methods/run_sccellfie.py --dataset all
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /opt/miniforge/envs/cameo/bin/python \
  scripts_benchmarking/comparative_methods/run_dfva.py --dataset all
```

Run these example commands from the repository root.
Each runner accepts `--output` and `--dataset gerosa|ishii|all`.
Default outputs are in `results_benchmarking/inputs/comparative_methods/`.

## Shared design

- Gerosa: seven contrasts against Glucose; Ishii: five against RF (WT at 0.2 h⁻¹).
- The 75 KEGG sets match the materialized membership table of the existing
  Axis 2 analysis, verified against the relocation manifest. Today's graph has
  97 KEGG sets; it is deliberately not substituted for the benchmark family.
- Every calculation records input and author-source SHA256 hashes, parameters,
  software versions and coverage. Input hashes are checked again after the run.
- Missing values are written as `NA`. Failures are not interpreted as evidence
  of no change. Structural absence from a reconstructed model is reported
  separately from a computed zero.

## scCellFie 0.6.3: custom E. coli/bulk adaptation

The E. coli model `data/iJO1366.json` supplies GPR rules. Linear, already normalized
expression comes from the same RiptideInput files used by the existing benchmark.
Gerosa retains all three supplied expression replicates per condition (24 profiles).
Ishii has one supplied profile per condition (six profiles). No artificial
replicates, single-cell splitting, smoothing, count normalization, or flux fitting
are used. Sample independence is not established by this adapter.

Author functions used without numerical modification:

1. `get_sccellfie_dataset_threshold`: per-dataset thresholds, `target_sum=None`,
   E. coli GPR gene set, seed 0. Thresholds use all included conditions together;
   neither MFA nor benchmark outcomes enter their estimation.
2. `compute_gene_scores` and `compute_reaction_activity`: gene score
   `5*ln(1+expression/threshold)`, GPR AND/OR rules, determinant-gene specificity.
   Specificity is computed across all covered iJO1366 GPR reactions before
   aggregating their activities into KEGG sets.
3. `compute_mt_score`: means over scored reactions in each custom KEGG set.
   These sets are **pathway surrogates, not validated CellFie metabolic tasks**.
4. `pairwise_differential_analysis`: Gerosa-only rank-sum tests, BH separately
   for each contrast and feature family. These are exploratory tests on the
   supplied replicates, not evidence of population-level calibration.

Reactions with an incomplete measured GPR are excluded rather than assigning
zero expression to unknown genes. Coverage of each reaction and pathway is
exported. Pathway means use only covered reactions; uncovered sets remain NA.
An all-zero but covered set remains a valid zero even when the native routine
drops it from its returned AnnData.

`reaction_changes.csv` and `pathway_changes.csv` contain control/condition mean
activities, mean differences, median differences, finite log2FC where both means
are positive, sample counts and statistical results. Division-by-zero log2FC is
explicitly unavailable, rather than using the native routine's sentinel of 300.
Ishii p-values, adjusted p-values and calls remain NA: a single supplied profile
per group does not support a replicated differential test.

Activity is an expression-based score, **not a physical flux**. This branch does
not solve mass balance, enforce medium constraints, or impose gene knockouts
from context-model bounds. It uses iJO1366 GPR plus measured expression. Its
differences must not be relabelled as flux differences for Axis 1B.

Environment repair during this run: setuptools 84 was replaced by 80.10.2 to
restore `pkg_resources`, required by an indirect spatial dependency. Numba and
matplotlib caches are directed to `/tmp`. No package source was edited.

## dFVA: paired adapter using cameo 0.13.6

`run_dfva.py` performs cameo FVA on the 14 saved tINIT models with their existing
medium, growth and knockout constraints. The primary setting is
`fraction_of_optimum=1.0`, matching the maximal-growth face used by pFBA; no
growth normalization is applied. `remove_cycles=False` follows native
DifferentialFVA, so thermodynamically infeasible cycles can widen intervals.

For each reaction the adapter calls the actual
`DifferentialFVA._interval_gap` method on the two FVA ranges. The native gap is
magnitude-oriented and need not have the sign of a physical flux difference,
particularly for negative fluxes and reversals. `native_normalized_gap` equals
`native_gap` because no normalizer was requested.

Additional, explicitly derived fields are:

- `possible_delta_lower = lower_condition - upper_control`;
- `possible_delta_upper = upper_condition - lower_control`;
- `signed_separation`: the nearest endpoint to zero if this difference interval
  excludes zero, otherwise zero;
- `disjoint`: separation exceeds cameo's numerical guard, 1e-6;
- forced signed increase/decrease and structural-presence flags.

These difference intervals are feasible bounds for two independently chosen
states. A zero gap means the intervals overlap, **not proof that flux is
unchanged**. The gap is not a point prediction of delta-v or a p-value.

This is **not the production-envelope scan of `DifferentialFVA.run()`**. There
is no strain-design objective, production grid, or selection of improved designs.
Unlike the native strain-design filter, structural changes are retained; removing
the union of structurally blocked reactions would discard on/off differences.
All 2583 baseline reactions are exported. A reaction omitted by a context
reconstruction has an explicitly labelled structural [0,0] interval.

`pathway_changes_ORA.csv` adds a **benchmark-derived** hypergeometric/BH analysis
of disjoint-interval hits using the same 75 KEGG sets. The universe is all baseline
reactions except boundary and biomass reactions, including structural zeros.
It is not a native pathway test provided by DifferentialFVA.

Cameo's normal `strain_design` import fails in unrelated OptGene code because
COBRApy 0.30 removed `find_gene_knockout_reactions`. For that specific error the
runner loads the installed, unchanged author module by its file path. The exact
source hash and the fact of direct loading are recorded. No numerical function
is copied, replaced, or monkeypatched.

## Benchmark integration

Existing Axis 1A/1B/2 tables, references, figure policies and Snakefile are
unchanged. These calculations are inputs for a later explicit integration.
In particular, there is no scientific basis here for calling the scCellFie
activity difference or a dFVA interval gap a physical point flux prediction.

Primary implementation references:

- [scCellFie author repository](https://github.com/earmingol/scCellFie)
- [scCellFie API](https://sccellfie.readthedocs.io/en/latest/api/index.html)
- [cameo DifferentialFVA documentation](https://cameo.readthedocs.io/en/latest/06-predict-gene-modulation-targets.html)

The installed author sources, rather than historical online examples, determine
the exact formulas and defaults used in these runs.

## Verification and summary

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /opt/miniforge/envs/sccellfie/bin/python \
  scripts_benchmarking/comparative_methods/verify_and_summarize.py
```

The verifier independently recomputes **all extrema of all 14 context models**
with COBRApy 0.32.1 (a different implementation/environment from cameo). It also
checks structural-zero handling, interval geometry, pathway hit memberships,
ORA/BH, scCellFie mean effects and pathway aggregation, sample counts, unavailable
Ishii tests, and unchanged input manifests. This full FVA cross-check matters
because cameo's legacy low-level FVA contains fallback handling for failed LPs.
The independent implementation must agree; unavailable solver results cannot
silently become accepted zeros. Its source hashes, complete comparison tables,
per-state errors and cache signatures are retained in `results_benchmarking/inputs/comparative_methods/verification/`.

`--states-only` verifies only state files already present, without requiring the
final contrast tables. Verification caches are reused only when input, result,
verifier and implementation hashes match. The full primary run expects the
default optimum fraction of 1.0; alternative fractions require separate outputs
and a corresponding verification configuration.

The full command writes `COMPARATIVE_SUMMARY.csv` (24 method/contrast
rows) and `VERIFICATION.json`. It does not evaluate Axis 1 or Axis 2.
