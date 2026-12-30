"""Run metabolite-level Benchmark 3 on the assay-series-matched Ishii contrasts."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from cobra.io import load_json_model
from cobra.util.array import create_stoichiometric_matrix

from pilot_gerosa import (
    DELTA, RESULTS, ROOT, compound_observation_model,
    deltafba_scores, intracellular_ids, local_metano_model, metano_split, read_fluxes, reporter_scores,
    score_compounds,
)
from spearman import H3, KEY, OUT, SCORE_DECIMALS, assemble_scores, evaluate, write_results


COMPOUNDS = RESULTS / 'h3/candidate/measured.csv'
CONTEXTS = ROOT / 'data/Ecoli_ishii/CS_GSMs_tINIT'
DEG = ROOT / 'data/Ecoli_ishii/Transcriptomics/deg'
FLUXES = ROOT / 'inputs/main/tinit/ishii'
DELTAS = DELTA / 'Simulations/Ishii/RT_PCR_Relaxed_DFBA/MAT_Files'


def load_panel(assay):
    panel = assay.loc[assay.Linking & assay.Test3B_available].rename(columns={
        'Control_measurement': 'Concentration_control', 'Experimental_measurement': 'Concentration_condition'})
    panel['log2FC'] = np.log2(panel.Concentration_condition / panel.Concentration_control)
    if not np.isfinite(panel.log2FC).all():
        raise ValueError('Expected finite Ishii concentration changes')
    panel['abs_log2FC'] = panel.log2FC.abs()
    return panel


def compute_scores(panel):
    model = load_json_model(ROOT / 'data/iJO1366.json')
    mappings = panel[['Chemical_ID', 'Model_metabolite_IDs']].drop_duplicates().set_index(
        'Chemical_ID', verify_integrity=True).Model_metabolite_IDs
    compound_ids = mappings.map(intracellular_ids).to_dict()
    if not all(compound_ids.values()):
        raise ValueError('Every measured compound requires an intracellular model ID')
    observed, markers = compound_observation_model(model, compound_ids)
    matrix = create_stoichiometric_matrix(observed, array_type='lil').tocsr()
    ids = pd.Index([met.id for met in observed.metabolites])
    network = local_metano_model(observed)
    results, backgrounds = [], []
    for contrast, group in panel.groupby('Contrast'):
        condition = contrast.removesuffix('_vs_RF')
        directory = FLUXES / contrast
        stem = f'Ecoli_Ishii_{condition}.csv'
        snapshots = [directory / f'{state}.csv' for state in ('control', 'experiment')]
        control_context, experiment_context = (CONTEXTS / f'tinit_{state}.json' for state in ('RF', condition))
        control = read_fluxes(snapshots[0], control_context, model)
        experiment = read_fluxes(snapshots[1], experiment_context, model)
        before, phi_control = metano_split(network, control, matrix, ids)
        after, phi_experiment = metano_split(network, experiment, matrix, ids)
        phi = pd.DataFrame({'Control': phi_control, 'Condition': phi_experiment}, index=ids)
        background, = pd.read_csv(directory / 'drf.csv', usecols=['C_tilde'],
                                   float_precision='round_trip').C_tilde.unique()
        rho = (1 + background) / (1 - background)

        delta_condition = 'WT_0.7h-1' if condition == 'WT_0_7' else condition
        _, _, chemical_delta, _ = deltafba_scores(
            DELTAS / f'{delta_condition}.mat', delta_condition, compound_ids,
            control_condition='WT_0.2h-1', require_all_compartments=False)
        expression = DEG / f'{condition}_vs_WT_0_2.csv'
        reporter, reporter_checks = reporter_scores(
            expression, observed, p_column='p_value_technical', fold_change_column='log2FC')
        if not reporter_checks['reporter_model_genes']:
            raise ValueError(f'No valid technical p-values matched model genes in {expression}')
        results.append(score_compounds(group, compound_ids, markers, chemical_delta,
                                       reporter, before, after, phi, rho))
        backgrounds.append(ROOT / 'results/main_init/ishii/dpfa' / contrast / 'supplementary/turnover.csv')
    return pd.concat(results, ignore_index=True), backgrounds


def check_scc_denominator(scores):
    """Compare SCC with its numerator on the same compounds and background."""
    data = scores.loc[scores.Common & scores.Method.eq('mc-DPFA')]
    rows = []
    for contrast, group in data.groupby('Contrast'):
        measured = group.Concentration_abs_log2FC
        numerator = group.mcDPFA_numerator_phi.abs().round(SCORE_DECIMALS)
        rows.append(dict(Contrast=contrast, N_scored=len(group),
                         Spearman_abs_SCC=group.Rank_score.corr(measured, method='spearman') if len(group) >= 3 else np.nan,
                         Spearman_abs_numerator=numerator.corr(measured, method='spearman') if len(group) >= 3 else np.nan))
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUT / 'ishii')
    args = parser.parse_args()
    audit = pd.read_csv(COMPOUNDS, float_precision='round_trip')
    assay = audit.loc[audit.Dataset.eq('Ishii')]
    alternatives, mc_files = compute_scores(load_panel(assay))
    scores = assemble_scores(alternatives, assay, mc_files, dataset='Ishii')
    tests, summary, scores = evaluate(scores)
    for table in (tests, summary, scores):
        table.loc[table.Method.eq('Reporter Metabolites'), 'Reporter_gene_input'] = 'p_value_technical'
    write_results(tests, summary, scores, args.output)
    check_scc_denominator(scores).to_csv(args.output / 'scc_denominator_check.csv',
                                         index=False, na_rep='NA', float_format='%.17g')


if __name__ == '__main__':
    main()
