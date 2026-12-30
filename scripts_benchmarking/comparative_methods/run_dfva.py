"""Paired-condition dFVA adapter using cameo FVA and DifferentialFVA gap.

The production-envelope grid search in DifferentialFVA.run is intentionally not
used: the two experimental context models define the two feasible spaces.
"""
import argparse
import inspect
import importlib.util
from pathlib import Path
import sys
import time

import cameo
import cobra
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from cameo.config import non_zero_flux_threshold
from cameo.flux_analysis.analysis import flux_variability_analysis
from cameo.parallel import SequentialView
# cameo 0.13.6's strain_design package eagerly imports unrelated OptGene code
# that uses a removed COBRApy function. Load the unchanged author module directly
# when that specific optional import fails; never patch its numerical functions.
AUTHOR_MODULE_DIRECT_LOAD = False
try:
    from cameo.strain_design.deterministic import DifferentialFVA
except ImportError as error:
    if 'find_gene_knockout_reactions' not in str(error):
        raise
    source = Path(cameo.__file__).parent/'strain_design/deterministic/flux_variability_based.py'
    module_spec = importlib.util.spec_from_file_location('cameo_dfva_author_module', source)
    author_module = importlib.util.module_from_spec(module_spec)
    sys.modules[module_spec.name] = author_module
    module_spec.loader.exec_module(author_module)
    DifferentialFVA = author_module.DifferentialFVA
    AUTHOR_MODULE_DIRECT_LOAD = True

from common import (ROOT, HERE, RESULTS, DATASETS, write, manifest, assert_unchanged,
                    save_json, pathway_inputs, model_paths, bh)


def compare(a, b):
    """Keep the native magnitude-oriented gap distinct from signed separation."""
    native = DifferentialFVA._interval_gap(a, b)
    delta_low, delta_high = b[0]-a[1], b[1]-a[0]
    separation = delta_low if delta_low > 0 else (delta_high if delta_high < 0 else 0.)
    return native, delta_low, delta_high, separation


def run(dataset, output, fraction):
    out = output / dataset / 'dfva'
    out.mkdir(parents=True, exist_ok=True)
    spec = DATASETS[dataset]
    paths = model_paths(dataset)
    sets, names, annotation_paths = pathway_inputs()
    baseline = ROOT/'data/iJO1366.json'
    sources = list(paths.values()) + annotation_paths + [baseline, HERE/'common.py', __file__,
        inspect.getsourcefile(DifferentialFVA), inspect.getsourcefile(flux_variability_analysis)]
    before = manifest(sources)
    full = cobra.io.load_json_model(str(baseline))
    universe = sorted(r.id for r in full.reactions)
    boundary = {r.id for r in full.boundary}
    excluded = boundary | {r.id for r in full.reactions if 'biomass' in r.id.lower()}
    flux_ranges, model_info = {}, []
    for condition, path in paths.items():
        started = time.monotonic()
        model = cobra.io.load_json_model(str(path))
        model.solver = 'glpk'
        optimum = model.slim_optimize(error_value=np.nan)
        if not np.isfinite(optimum) or optimum <= 0:
            raise RuntimeError('Non-viable model: ' + str(path))
        ids = {r.id for r in model.reactions}
        assert ids <= set(universe), 'Context model has reactions outside iJO1366'
        result = flux_variability_analysis(model, reactions=sorted(ids),
                    fraction_of_optimum=fraction, remove_cycles=False, view=SequentialView()).data_frame
        result = result[['lower_bound', 'upper_bound']].copy()
        assert result.index.is_unique and set(result.index) == ids
        assert np.isfinite(result.values).all()
        assert (result.lower_bound <= result.upper_bound + 1e-6).all()
        # Match the native DifferentialFVA numerical zero convention.
        result[result.abs() < non_zero_flux_threshold] = 0.
        result = result.reindex(universe)
        result['model_present'] = result.index.isin(ids)
        absent = ~result.model_present
        # A reaction removed from a context reconstruction is structurally
        # absent, hence its flux is identically zero. This is not a failed LP.
        result.loc[absent, ['lower_bound', 'upper_bound']] = 0.
        result['range_status'] = np.where(absent, 'structurally_absent_fixed_zero', 'solved')
        result.index.name = 'reaction_id'
        write(result, out/'states'/(condition+'_fva.csv'), index=True)
        flux_ranges[condition] = result
        model_info.append(dict(condition=condition, n_reactions=len(ids), objective_optimum=optimum,
            fraction_of_optimum=fraction, solver_status=model.solver.status,
            seconds=time.monotonic()-started))
        print(dataset, condition, 'FVA complete', flush=True)
    reference = flux_ranges[spec['control']]
    reactions, pathways = [], []
    for condition in spec['conditions'][1:]:
        target = flux_ranges[condition]
        rows = []
        contrast = condition+'_vs_'+spec['control']
        for rid in universe:
            a = reference.loc[rid, ['lower_bound', 'upper_bound']].to_numpy(dtype=float)
            b = target.loc[rid, ['lower_bound', 'upper_bound']].to_numpy(dtype=float)
            gap, low, high, signed = compare(a, b)
            rows.append(dict(dataset=dataset, contrast=contrast, reaction_id=rid,
                lower_control=a[0], upper_control=a[1], lower_condition=b[0], upper_condition=b[1],
                native_gap=gap, native_normalized_gap=gap,
                signed_separation=signed, possible_delta_lower=low, possible_delta_upper=high,
                disjoint=abs(signed)>non_zero_flux_threshold,
                forced_signed_increase=low>non_zero_flux_threshold,
                forced_signed_decrease=high < -non_zero_flux_threshold,
                control_present=bool(reference.at[rid, 'model_present']),
                condition_present=bool(target.at[rid, 'model_present']),
                boundary_or_biomass=rid in excluded,
                included_for_pathway_ORA=rid not in excluded))
        table = pd.DataFrame(rows)
        assert np.allclose(table.native_gap.abs(), table.signed_separation.abs(), atol=1e-6)
        ora_universe = set(table.loc[table.included_for_pathway_ORA, 'reaction_id'])
        hits = set(table.loc[table.included_for_pathway_ORA & table.disjoint, 'reaction_id'])
        by_reaction = table.set_index('reaction_id')
        pathway_rows = []
        for pid, members in sets.items():
            eligible = sorted(members & ora_universe)
            n_hits = len(set(eligible) & hits)
            p = hypergeom.sf(n_hits-1, len(ora_universe), len(eligible), len(hits)) if eligible else np.nan
            pathway_rows.append(dict(dataset=dataset, contrast=contrast, pathway_id=pid,
                KEGG_ID='map'+pid[3:], pathway=names[pid], n_members=len(members),
                n_eligible=len(eligible), n_disjoint=n_hits, n_universe=len(ora_universe), n_hits=len(hits),
                mean_abs_gap=by_reaction.loc[eligible, 'native_gap'].abs().mean() if eligible else np.nan,
                p_value=p, score_origin='benchmark_derived_ORA_on_native_nonoverlap_hits'))
        pt = pd.DataFrame(pathway_rows)
        pt['adjusted_p_value'] = bh(pt.p_value)
        pt['called'] = (pt.adjusted_p_value < .05) & pt.n_disjoint.gt(0)
        write(table, out/'contrasts'/contrast/'reactions.csv')
        write(pt, out/'contrasts'/contrast/'pathways_ora.csv')
        reactions.append(table)
        pathways.append(pt)
    write(pd.concat(reactions, ignore_index=True), out/'reaction_changes.csv')
    write(pd.concat(pathways, ignore_index=True), out/'pathway_changes_ora.csv')
    write(pd.DataFrame(model_info), out/'models_info.csv')
    assert_unchanged(before)
    save_json(before, out/'input_manifest.json')
    save_json(dict(method='paired dFVA adapter (cameo)', cameo_version=cameo.__version__,
        cobra_version=cobra.__version__, solver='glpk', dataset=dataset,
        fraction_of_optimum=fraction, remove_cycles=False,
        zero_threshold=float(non_zero_flux_threshold), normalize_ranges_by=None,
        native_comparison='DifferentialFVA._interval_gap on cameo FVA intervals',
        full_DifferentialFVA_grid_search=False,
        author_module_direct_load=AUTHOR_MODULE_DIRECT_LOAD,
        signed_delta_intervals='benchmark derived from B_lower-A_upper, B_upper-A_lower',
        absent_reactions='explicit structural zeros; solver failures never imputed',
        reaction_universe='full iJO1366; all reactions retained in raw results',
        ORA='derived hypergeometric/BH; boundary and biomass excluded; 75 fixed KEGG sets',
        nullspace_blocked_union_filter=False,
        nullspace_filter_note='Structural changes retained; differs from strain-design DifferentialFVA exclusions',
        n_conditions=len(paths), n_contrasts=len(paths)-1, input_files_unchanged=True), out/'run_metadata.json')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dataset', choices=list(DATASETS)+['all'], default='all')
    parser.add_argument('--output', type=Path, default=RESULTS)
    parser.add_argument('--fraction-of-optimum', type=float, default=1.)
    args = parser.parse_args()
    if not 0 <= args.fraction_of_optimum <= 1:
        parser.error('fraction-of-optimum must be in [0,1]')
    for ds in DATASETS if args.dataset == 'all' else [args.dataset]:
        run(ds, args.output.resolve(), args.fraction_of_optimum)
