"""Probe the six metabolite scores on the seven saved Gerosa contrasts."""

import argparse
from collections import defaultdict
from hashlib import sha256
from importlib.machinery import ModuleSpec
from importlib.metadata import version
import json
from pathlib import Path
import sys
from types import ModuleType

import numpy as np
import pandas as pd
from cobra import Metabolite
from cobra.io import load_json_model
from cobra.util.array import create_stoichiometric_matrix
from raven_toolbox.analysis import reporter_metabolites
from scipy.io import loadmat
from scipy.stats import spearmanr


ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / 'results_benchmarking'
OUT = RESULTS / 'b3/pilot_gerosa'
PRODUCTION = ROOT / 'inputs/main/tinit/gerosa'
DATA = ROOT / 'data/Ecoli_Gerosa2015'
DELTA = ROOT / 'methods/DeltaFBA'
METANO = ROOT / 'methods/metano/src'
ASSAY = RESULTS / 'h3/candidate/measured.csv'
BENCHMARK_ASSAY = ROOT / 'inputs/h3/feasibility/metabolomics_metabolite_mapping.csv'


def deltafba_scores(path, condition, compound_ids=None, control_condition='Glucose',
                    *, require_all_compartments=True):
    """Apply the Figure 4 operator to the authors' net reaction flux differences."""
    saved = loadmat(path, simplify_cells=True, variable_names=[
        'model', 'sol_rep', 'NFind', 'conditions', 'wt', 'mut', 'Predicted', 'flux_list',
    ])
    if (saved['conditions'][saved['wt'] - 1], saved['conditions'][saved['mut'] - 1]) != (
        control_condition, condition,
    ):
        raise ValueError(f'Unexpected direction of the saved contrast in {path.name}')
    model = saved['model']
    matrix = model['S']
    rxns = pd.Index(model['rxns'])
    indices = np.asarray(saved['NFind'], dtype=int) - 1
    solution = saved['sol_rep']['x']
    if (matrix.shape != (len(model['mets']), len(rxns)) or not rxns.is_unique
            or len(np.unique(indices)) != len(rxns) or len(indices) != len(rxns)
            or np.any((indices < 0) | (indices >= len(solution)))):
        raise ValueError(f'Model and net Δv indices do not agree in {path.name}')
    delta = solution[indices]
    if not np.isfinite(delta).all():
        raise ValueError(f'Nonfinite Δv in {path.name}')
    matched = pd.Series(delta, index=rxns).loc[saved['flux_list']].to_numpy()
    np.testing.assert_allclose(matched, saved['Predicted'], rtol=0, atol=1e-12)

    scores, names = aggregate_delta(model, delta)
    chemical = None
    if compound_ids is not None:
        requested = [(cid, mid) for cid, ids in compound_ids.items() for mid in ids]
        grouped_ids = [(cid, mid) for cid, mid in requested if mid in names.index]
        if require_all_compartments and len(grouped_ids) != len(requested):
            raise ValueError(f'Missing intracellular metabolite in {path.name}')
        positions = names.index.get_indexer([mid for _, mid in grouped_ids])
        chemical, _ = aggregate_delta({
            'S': matrix[positions, :],
            'mets': [mid for _, mid in grouped_ids],
            'metNames': [cid for cid, _ in grouped_ids],
        }, delta)
        chemical = chemical.reindex(compound_ids)
    checks = dict(delta_reactions=len(delta), delta_reference_reactions=len(matched),
                  delta_prediction_max_error=float(np.max(np.abs(matched - saved['Predicted']))),
                  delta_mass_balance_max_abs=float(np.max(np.abs(matrix @ delta))),
                  delta_single_row_metabolites=int(scores.n_compartment_rows.eq(1).sum()))
    return scores, names, chemical, checks


def aggregate_delta(model, delta):
    """Sum unweighted signed Δv by compound and recorded reaction side."""
    matrix = model['S']
    names = pd.Series(model['metNames'], index=model['mets'], name='name')
    rows = []
    for name, positions in names.groupby(names, sort=False).indices.items():
        subset = matrix[positions, :]  # Retain two dimensions for one compartment row.
        positive = np.asarray((subset > 0).sum(axis=0)).ravel() > 0
        negative = np.asarray((subset < 0).sum(axis=0)).ravel() > 0
        production = positive & ~negative
        consumption = negative & ~positive
        rows.append(dict(name=name, metabolite_ids=';'.join(names.index[positions]),
                         n_compartment_rows=len(positions), n_production=production.sum(),
                         n_consumption=consumption.sum(), n_excluded_mixed=(positive & negative).sum(),
                         delta_production=delta[production].sum(), delta_consumption=delta[consumption].sum()))
    return pd.DataFrame(rows).set_index('name'), names


def local_metano_model(model):
    """Load the vendored API without the CLI's dependency on unused solvers."""
    package = ModuleType('metano')
    package.__path__ = [str(METANO)]
    package.__spec__ = ModuleSpec('metano', loader=None, is_package=True)
    sys.modules.setdefault('metano', package)
    from metano.metabolicmodel import MetabolicModel, Reaction

    result = MetabolicModel()
    result.addReactions([
        Reaction(reaction.id,
                 educts=[(-s, met.id) for met, s in reaction.metabolites.items() if s < 0],
                 products=[(s, met.id) for met, s in reaction.metabolites.items() if s > 0])
        for reaction in model.reactions
    ])
    return result


def compound_observation_model(model, compound_ids):
    """Add read-only observation rows that collapse intracellular stoichiometry."""
    observations = model.copy()
    markers = {cid: f'benchmark_compound_{cid}' for cid in compound_ids}
    for cid, ids in compound_ids.items():
        net = defaultdict(float)
        for mid in ids:
            metabolite = observations.metabolites.get_by_id(mid)
            for reaction in metabolite.reactions:
                net[reaction] += reaction.metabolites[metabolite]
        marker = Metabolite(markers[cid], name=cid, compartment='benchmark')
        observations.add_metabolites([marker])
        for reaction, coefficient in net.items():
            if abs(coefficient) > 1e-12:
                reaction.add_metabolites({marker: coefficient})
    return observations, markers


def read_fluxes(path, context_path, model):
    fluxes = pd.read_csv(path, float_precision='round_trip').set_index('reaction_id', verify_integrity=True).flux
    context = json.loads(context_path.read_text())['reactions']
    if set(fluxes.index) != {reaction['id'] for reaction in context} or not np.isfinite(fluxes).all():
        raise ValueError(f'Saved fluxes do not match {context_path.name}')
    for reaction in context:
        parent = model.reactions.get_by_id(reaction['id'])
        if {met.id: s for met, s in parent.metabolites.items()} != reaction['metabolites']:
            raise ValueError(f'Stoichiometry mismatch for {parent.id} in {context_path.name}')
    return fluxes.reindex([reaction.id for reaction in model.reactions], fill_value=0)


def metano_split(network, fluxes, matrix, metabolite_ids):
    from metano.metabolicflux import MetabolicFlux

    ratios = MetabolicFlux(fluxes.to_dict()).computeAllSplitRatios(network)
    contributions = matrix.multiply(fluxes.to_numpy())
    incoming = np.asarray(contributions.maximum(0).sum(axis=1)).ravel()
    outgoing = np.asarray((-contributions).maximum(0).sum(axis=1)).ravel()
    totals = np.array([
        [sum(value for _, value in side.values()) for side in ratios.get(mid, ({}, {}))]
        for mid in metabolite_ids
    ])
    np.testing.assert_allclose(totals, np.column_stack([outgoing, incoming]), rtol=1e-12, atol=1e-10)
    for pair in ratios.values():
        for side in pair:
            if side:
                np.testing.assert_allclose(sum(ratio for ratio, _ in side.values()), 1)
    return ratios, (incoming + outgoing) / 2


def split_distance(control, experiment):
    distances = []
    for before, after in zip(control, experiment):
        if not before or not after:
            return np.nan
        distances.append(.5 * sum(abs(before.get(rxn, (0, 0))[0] - after.get(rxn, (0, 0))[0])
                                  for rxn in before.keys() | after.keys()))
    return float(np.mean(distances))


def reporter_scores(path, model, *, p_column='pvalue', fold_change_column='log2FoldChange'):
    expression = pd.read_csv(path, usecols=['gene', p_column, fold_change_column]).rename(
        columns={p_column: 'pvalue', fold_change_column: 'log2FoldChange'}
    ).dropna(subset=['gene'])
    expression = expression.loc[expression.pvalue.between(0, 1)].drop_duplicates(
        ['gene', 'pvalue', 'log2FoldChange']
    )
    ambiguous = expression.duplicated('gene', keep=False)
    gene_ids = {gene.id for gene in model.genes}
    omitted = expression.loc[ambiguous & expression.gene.isin(gene_ids), 'gene'].nunique()
    pvalues = expression.loc[~ambiguous].set_index('gene').pvalue
    result, = reporter_metabolites(model, pvalues.to_dict())
    checks = dict(reporter_model_genes=int(pvalues.index.isin(gene_ids).sum()),
                  reporter_ambiguous_model_genes=int(omitted),
                  reporter_scored_metabolite_ids=len(result.table))
    return result.table.set_index('metabolite'), checks


def strongest(scores, ids):
    present = scores.reindex(ids).dropna()
    if present.empty:
        return np.nan, ''
    return float(present.max()), present.idxmax()


def intracellular_ids(model_ids):
    return tuple(mid for mid in model_ids.split(';') if mid.endswith(('_c', '_p')))


def evaluate_panel(panel, delta, delta_names, reporter, distances, phi, rho):
    rows = []
    for assay in panel.itertuples(index=False):
        ids = list(intracellular_ids(assay.Model_IDs))
        names = delta_names.reindex(ids).dropna().unique()
        if len(names) != 1 or any(mid not in phi.index for mid in ids):
            raise ValueError(f'Unresolved assay identifiers for {assay.Chemical_ID}')
        production = delta.loc[names[0], 'delta_production']
        z, raven_id = strongest(reporter.z_score, ids)
        split, split_id = strongest(distances, ids)
        control, experiment = phi.loc[ids].sum()
        joined = ';'.join(ids)
        scores = [
            ('mc-DPFA', float(assay.Linking), float(assay.Linking), assay.Matched_IDs),
            ('DeltaFBA', production, abs(production), delta.loc[names[0], 'metabolite_ids']),
            ('Metano split ratio', split, split, split_id),
            ('Reporter Metabolites', z, z, raven_id),
            ('Raw flux-sum', experiment - control, abs(experiment - control), joined),
            ('Centred flux-sum', experiment - rho * control, abs(experiment - rho * control), joined),
        ]
        for method, value, rank_score, used_ids in scores:
            rows.append(dict(Contrast=assay.Contrast, Chemical_ID=assay.Chemical_ID, Metabolite=assay.Metabolite,
                             Method=method, Model_IDs_used=used_ids, Value=value, Rank_score=rank_score,
                             Concentration_log2FC=assay.log2FC, Concentration_abs_log2FC=assay.abs_log2FC))
    return pd.DataFrame(rows)


def score_compounds(panel, compound_ids, markers, delta, reporter, before, after, phi, rho):
    rows = []
    for assay in panel.itertuples(index=False):
        cid = assay.Chemical_ID
        marker = markers[cid]
        split = split_distance(before.get(marker, ({}, {})), after.get(marker, ({}, {})))
        control, experiment = phi.loc[marker]
        production = delta.at[cid, 'delta_production']
        scores = [
            ('DeltaFBA', production, abs(production)),
            ('Metano split ratio', split, split),
            ('Raw flux-sum', experiment - control, abs(experiment - control)),
            ('Centred flux-sum', experiment - rho * control, abs(experiment - rho * control)),
        ]
        if reporter is not None:
            z = reporter.z_score.get(marker, np.nan)
            scores.insert(2, ('Reporter Metabolites', z, z))
        for method, value, rank in scores:
            used_ids = delta.at[cid, 'metabolite_ids'] if method == 'DeltaFBA' else ';'.join(compound_ids[cid])
            rows.append(dict(Contrast=assay.Contrast, Chemical_ID=cid, Method=method,
                             Model_IDs_used=used_ids, Value=value, Rank_score=rank,
                             Phi_control=control, Phi_condition=experiment,
                             Concentration_log2FC=assay.log2FC, Concentration_abs_log2FC=assay.abs_log2FC))
    return pd.DataFrame(rows)


def summarise(scores):
    by_metabolite = scores.pivot(index=['Contrast', 'Chemical_ID'], columns='Method', values='Rank_score')
    common = by_metabolite.notna().all(axis=1)
    scores['Common_panel'] = [bool(common.loc[key]) for key in zip(scores.Contrast, scores.Chemical_ID)]
    scores['Rank_among_measured'] = scores.groupby(['Contrast', 'Method']).Rank_score.rank(
        method='average', ascending=False
    )
    rows = []
    for (contrast, method), group in scores.groupby(['Contrast', 'Method'], sort=False):
        for label, subset in [('available', group.dropna(subset=['Rank_score'])),
                              ('common', group.loc[group.Common_panel])]:
            informative = min(subset.Rank_score.nunique(), subset.Concentration_abs_log2FC.nunique()) > 1
            rho = spearmanr(subset.Rank_score, subset.Concentration_abs_log2FC).statistic if informative else np.nan
            rows.append(dict(Contrast=contrast, Method=method, Panel=label, N=len(subset), Spearman_rho=rho))
    return pd.DataFrame(rows)


def load_benchmark_assay(path):
    """Use measured compounds with a unique mapping, including those outside selected pathways."""
    data = pd.read_csv(path, float_precision='round_trip')
    measured = (
        data.Dataset.eq('Gerosa') & data.Both_states_quantified.eq(True)
        & data.Mapping_status.eq('unique_chemical_mapping_in_model_catalogue')
        & data[['Control_measurement', 'Experimental_measurement']].gt(0).all(axis=1)
        & np.isfinite(data[['Control_measurement', 'Experimental_measurement']]).all(axis=1)
    )
    current = pd.read_csv(ASSAY)
    current = current.loc[current.Dataset.eq('Gerosa'), ['Contrast', 'Chemical_ID', 'Linking', 'Matched_IDs']]
    assay = data.loc[measured, ['Contrast', 'Chemical_ID', 'Experimental_metabolite', 'Model_metabolite_IDs',
                               'Experimental_measurement', 'Control_measurement']].rename(columns={
        'Experimental_metabolite': 'Metabolite', 'Model_metabolite_IDs': 'Model_IDs',
    }).merge(current, how='left', on=['Contrast', 'Chemical_ID'], validate='one_to_one')
    assay['In_selected_pathways'] = assay.Matched_IDs.notna()
    assay['Linking'] = assay.Linking.eq(True)
    if assay.In_selected_pathways.sum() != len(current):
        raise ValueError('Missing H3 measurement in the Gerosa panel')
    assay['log2FC'] = np.log2(assay.Experimental_measurement / assay.Control_measurement)
    assay['abs_log2FC'] = assay.log2FC.abs()
    return assay


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUT)
    parser.add_argument('--benchmark-panel', action='store_true',
                        help='Score all uniquely mapped measured Gerosa compounds')
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    model_path = ROOT / 'data/iJO1366.json'
    model = load_json_model(model_path)
    matrix = create_stoichiometric_matrix(model, array_type='lil').tocsr()
    ids = pd.Index([met.id for met in model.metabolites])
    network = local_metano_model(model)
    assay = load_benchmark_assay(BENCHMARK_ASSAY)
    if not args.benchmark_panel:
        assay = assay[assay.In_selected_pathways]
    if assay.duplicated(['Contrast', 'Chemical_ID']).any():
        raise ValueError('The assay panel must have one row per chemical and contrast')
    if args.benchmark_panel:
        mappings = assay[['Chemical_ID', 'Model_IDs']].drop_duplicates().set_index(
            'Chemical_ID', verify_integrity=True).Model_IDs
        compound_ids = mappings.map(intracellular_ids).to_dict()
        if not all(compound_ids.values()):
            raise ValueError('Every measured compound requires an intracellular model ID')
        observed_model, markers = compound_observation_model(model, compound_ids)
        observed_matrix = create_stoichiometric_matrix(observed_model, array_type='lil').tocsr()
        observed_ids = pd.Index([met.id for met in observed_model.metabolites])
        observed_network = local_metano_model(observed_model)
    sources = {model_path, ASSAY, BENCHMARK_ASSAY, DELTA / 'Plotting/Myocyte/Prod_Mets.R',
               METANO / 'splitratios.py', METANO / 'metabolicflux.py',
               METANO / 'metabolicmodel.py', METANO / 'defines.py', METANO / 'reactionparser.py'}
    results, chemical_results, delta_native, reporter_native, flux_native, checks = [], [], [], [], [], []
    for contrast, panel in assay.groupby('Contrast', sort=False):
        condition = contrast.removesuffix('_vs_Glucose')
        delta_path = DELTA / f'Simulations/Gerosa/MAT_Files/{condition}vsGlucose.mat'
        genes_path = DATA / f'Transcriptomics/DEGs/degs_{contrast}.csv'
        directory = PRODUCTION / contrast
        stem = f'Ecoli_Gerosa2015_{condition}.csv'
        control_path, experiment_path = [directory / f'{state}.csv' for state in ('control', 'experiment')]
        control_context, experiment_context = [
            DATA / f'CS_GSMs_tINIT/tinit_{state}.json' for state in ('Glucose', condition)
        ]
        drf_path = directory / 'drf.csv'
        sources.update([delta_path, genes_path, control_path, experiment_path,
                        control_context, experiment_context, drf_path])

        delta, names, chemical_delta, delta_checks = deltafba_scores(
            delta_path, condition, compound_ids if args.benchmark_panel else None)
        reporter, reporter_checks = reporter_scores(
            genes_path, observed_model if args.benchmark_panel else model)
        native_reporter = reporter.loc[reporter.index.isin(ids)]
        reporter_checks['reporter_scored_metabolite_ids'] = len(native_reporter)
        control = read_fluxes(control_path, control_context, model)
        experiment = read_fluxes(experiment_path, experiment_context, model)
        before, phi_control = metano_split(network, control, matrix, ids)
        after, phi_experiment = metano_split(network, experiment, matrix, ids)
        distances = pd.Series({mid: split_distance(before[mid], after[mid]) for mid in ids})
        if not distances.dropna().between(0, 1 + 1e-12).all():
            raise ValueError(f'Invalid Metano comparison range for {contrast}')
        phi = pd.DataFrame({'Control': phi_control, 'Condition': phi_experiment}, index=ids)
        background, = pd.read_csv(drf_path, usecols=['C_tilde'], float_precision='round_trip').C_tilde.unique()
        rho = (1 + background) / (1 - background)

        results.append(evaluate_panel(panel, delta, names, native_reporter, distances, phi, rho))
        if args.benchmark_panel:
            observed_control, compound_control = metano_split(
                observed_network, control, observed_matrix, observed_ids)
            observed_experiment, compound_experiment = metano_split(
                observed_network, experiment, observed_matrix, observed_ids)
            compound_phi = pd.DataFrame({'Control': compound_control, 'Condition': compound_experiment},
                                        index=observed_ids)
            chemical_results.append(score_compounds(panel, compound_ids, markers, chemical_delta,
                                                    reporter, observed_control, observed_experiment,
                                                    compound_phi, rho))
        delta_native.append(delta.reset_index().assign(Contrast=contrast))
        reporter_native.append(native_reporter.reset_index().assign(Contrast=contrast))
        flux_native.append(pd.DataFrame({
            'Contrast': contrast, 'Metabolite_ID': ids, 'Metano_distance': distances,
            'Phi_control': phi_control, 'Phi_condition': phi_experiment,
            'Delta_Phi': phi_experiment - phi_control,
            'Centred_delta_Phi': phi_experiment - rho * phi_control,
        }))
        checks.append(dict(Contrast=contrast, rho_model=rho, n_Metano_distances=int(distances.notna().sum()),
                           **delta_checks, **reporter_checks))
    scores = pd.concat(results, ignore_index=True)
    if args.benchmark_panel:
        scores = scores.merge(assay[['Contrast', 'Chemical_ID', 'In_selected_pathways']],
                              on=['Contrast', 'Chemical_ID'], validate='many_to_one')
        pd.concat(chemical_results, ignore_index=True).to_csv(
            args.output / 'chemical_scores.csv', index=False, na_rep='NA', float_format='%.17g')
    summary = summarise(scores)
    for name, table in {
        'metabolite_scores': scores, 'summary_by_contrast': summary, 'method_checks': pd.DataFrame(checks),
        'deltafba_native': pd.concat(delta_native, ignore_index=True),
        'reporter_native': pd.concat(reporter_native, ignore_index=True),
        'metano_fluxsum_native': pd.concat(flux_native, ignore_index=True),
    }.items():
        table.to_csv(args.output / f'{name}.csv', index=False, na_rep='NA', float_format='%.17g')
    manifest = dict(dataset='Gerosa', raven_toolbox=version('raven-toolbox'),
                    sources_sha256={str(path.relative_to(ROOT)): sha256(path.read_bytes()).hexdigest()
                                    for path in sorted(sources)})
    (args.output / 'source_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print(f'{len(assay)} measured metabolite–contrast pairs; {len(scores)} scores; {len(checks)} contrasts.')


if __name__ == '__main__':
    main()
