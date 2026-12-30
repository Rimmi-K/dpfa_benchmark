"""tINIT contextualization of iJO1366 (Gerosa 2015, Ishii 2007) with the measured medium.

The tINIT steps are those of the GS-DFA Python port (methods/GS-DFA/Model_reconstruction/reconstruct_models.py,
getINITModel2 of RAVEN: tINIT MILP built by troppo, solved with HiGHS, gap-filling for the metabolic tasks,
low-scoring isozymes removed from the gene rules); they are imported from there, not copied. What differs from
GS-DFA is everything organism specific, agreed with the user on 2026-10-22:

  * gene score = 5*ln(expression / threshold), threshold = PERCENTILE-th percentile (default 25) of the mean
    expression over the replicates of the condition, taken over the iJO1366 genes that have data
    (GS-DFA: 1 TPM, which has no meaning for microarray intensities);
  * metabolic tasks per condition (both experiments are aerobic), from the measured rates of
    constraints_applied.csv of the RIPTiDe pipeline:
        growth      growth on the measured medium: every measured exchange and mu inside the window the final
                    model gets (constraints_applied.csv: tolerance, freed exchanges; Ishii includes the trace
                    secretions of ethanol, formate, ...), other uptakes of the minimal medium free, any other
                    extracellular metabolite may be secreted. Separate tasks do not guarantee that the model can
                    do everything at once (Gerosa Glucose: 0.58 growth at the measured acetate secretion)
        CO2         secretion of CO2 > 0
        H2O         secretion of H2O > 0
        acetate     secretion >= measured rate, only where the measured secretion >= 0.1 mmol/gDW/h
        lactate     Gerosa Pyruvate,  >= measured rate
        fumarate    Gerosa Succinate, >= measured rate
    Inputs of every task: the uptakes open in iJO1366 (minimal medium) with every carbon source closed, plus
    the substrate up to its measured uptake (and O2 up to the measured uptake where O2 is measured); every
    task may secrete any extracellular metabolite and the DM_ metabolites (growth needs trace secretions,
    e.g. methanol); a task infeasible on iJO1366 itself stops the run, except a by-product task on an exchange
    the RIPTiDe pipeline freed for the same reason (Gerosa Succinate: fumarate), which is dropped and reported;
  * blocked reactions are searched with the exchanges open (the reference file's own exchange bounds are the
    glucose medium, which would drop the pathways of the other substrates);
  * Ishii knockouts disable unsupported reactions and remove deleted genes from the GPRs before scoring;
  * tINIT runs on iJO1366 with the condition medium as composition only: carbon sources closed, the substrate
    open without a rate limit (as GS-DFA, whose tINIT step has the exchanges open and the medium rates are
    applied afterwards). tINIT forces >= 1 flux unit through every kept reaction and >= 0.1 through the task
    essentials, which the measured uptake (e.g. 9.65 glucose) cannot supply to the long biosynthesis chains
    (lipid A, ubiquinone): the MILP is infeasible with the measured rate;
  * after the reconstruction the measured exchanges and mu are fixed exactly as in the RIPTiDe models
    (constraints_applied.csv, same tolerances and freed exchanges), after closing every carbon source.

Run from the repository root in the troppo environment (cobra + troppo + highspy):
    /opt/miniforge/envs/troppo/bin/python scripts/preprocessing/tinit_integration/build_tinit_ecoli.py \
        --dataset gerosa
    ... --dataset ishii --conditions RF,pgi,zwf,rpe,pgm,WT_0_7      (gapC and WT_0_5 are not benchmarked)
    pilot of 2026-10-22 (Gerosa Glucose, Acetate): results_benchmarking/tinit_pilot/
Output (outdir, default data/<dataset dir>/CS_GSMs_tINIT/):
    tinit_<condition>.json     final model (medium applied)
    summary.csv                per condition: threshold, sizes, task status, feasibility, growth
    tasks.csv                  every task with its status before and after gap-filling
    log.txt
"""
import argparse
import os
import sys
import time
import warnings
from types import SimpleNamespace

import numpy as np
import pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..'))
sys.path.insert(0, os.path.join(REPO, 'methods', 'GS-DFA', 'Model_reconstruction'))

import cobra  # noqa: E402
import reconstruct_models as RM  # noqa: E402

BIOMASS = 'BIOMASS_Ec_iJO1366_core_53p95M'
CARBON = ['EX_ac_e', 'EX_fru_e', 'EX_gal_e', 'EX_glcn_e', 'EX_glc__D_e', 'EX_glyc_e', 'EX_pyr_e', 'EX_succ_e']
EPS = 1e-3            # lower bound of the "secretion > 0" tasks
ACETATE_MIN = 0.1     # acetate task only where the measured secretion is at least this
EXACT_REL_WINDOW = 1e-7
DATASETS = {
    'gerosa': {
        'constraints': 'data/Ecoli_Gerosa2015/constraints.csv',
        'outdir': 'data/Ecoli_Gerosa2015/CS_GSMs_tINIT',
        'substrate': {'Acetate': 'EX_ac_e', 'Fructose': 'EX_fru_e', 'Galactose': 'EX_gal_e',
                      'Gluconate': 'EX_glcn_e', 'Glucose': 'EX_glc__D_e', 'Glycerol': 'EX_glyc_e',
                      'Pyruvate': 'EX_pyr_e', 'Succinate': 'EX_succ_e'},
        'extra_tasks': {'Pyruvate': ['EX_lac__D_e'], 'Succinate': ['EX_fum_e']},
    },
    'ishii': {
        'constraints': 'data/Ecoli_ishii/constraints.csv',
        'outdir': 'data/Ecoli_ishii/CS_GSMs_tINIT',
        'substrate': {c: 'EX_glc__D_e' for c in ['RF', 'pgm', 'pgi', 'gapC', 'zwf', 'rpe', 'WT_0_5', 'WT_0_7']},
        'extra_tasks': {},
        'knockouts': {'pgm': ['b0688'], 'pgi': ['b4025'], 'gapC': ['b1416', 'b1417'], 'zwf': ['b1852'],
                      'rpe': ['b3386']},
    },
}


def measured_bounds(value, tolerance):
    tolerance = max(tolerance, EXACT_REL_WINDOW)
    return sorted((value * (1 - tolerance), value * (1 + tolerance)))


def constraints_from_pipeline(wide):
    """Convert the RIPTiDe constraints table to the bounds used by tINIT and the final models."""
    growth_col = 'mu_measured' if 'mu_measured' in wide else 'mu_dilution_rate'
    rows = []
    for row in wide.to_dict('records'):
        condition = row['condition']
        if str(row.get('mode', '')).startswith('INFEASIBLE'):
            raise ValueError(f'{condition}: the pipeline found no feasible constraints')
        tolerance = float(row['tolerance']) if pd.notna(row.get('tolerance')) else 0.0
        freed = row.get('freed_exchanges')
        freed = set(str(freed).split(';')) if pd.notna(freed) else set()
        for column, value in row.items():
            if column.startswith('EX_') and column.endswith('_measured') and pd.notna(value):
                reaction_id = column[:-len('_measured')]
                if reaction_id not in freed:
                    rows.append((condition, reaction_id, *measured_bounds(float(value), tolerance)))
        rows.append((condition, BIOMASS, *measured_bounds(float(row[growth_col]), tolerance)))
    return pd.DataFrame(rows, columns=['condition', 'reaction_id', 'lb', 'ub'])


def apply_knockouts(model, gene_ids):
    """Keep reaction indices stable while applying deletions to bounds and GPRs."""
    genes = [model.genes.get_by_id(gene_id) for gene_id in gene_ids if gene_id in model.genes]
    if not genes:
        return []
    previously_blocked = {reaction.id for reaction in model.reactions if reaction.bounds == (0, 0)}
    for gene in genes:
        gene.knock_out()
    # Gene.knock_out leaves the GPR intact. Remove deleted genes so they cannot affect scores.
    cobra.manipulation.remove_genes(model, genes, remove_reactions=False)
    return sorted(reaction.id for reaction in model.reactions
                  if reaction.bounds == (0, 0) and reaction.id not in previously_blocked)


def expression(dataset, condition):
    """Mean expression over the replicates, indexed by b-number."""
    if dataset == 'gerosa':
        df = pd.read_csv(os.path.join(REPO, 'data/Ecoli_Gerosa2015/Transcriptomics/expression',
                                      condition + '_normalized_linear.csv'))
        return df.set_index('SystematicName').drop(columns='GeneName').mean(axis=1)
    # the RIPTiDe input: duplicate probes averaged (scripts/preprocessing/build_ishii_inputs.py)
    df = pd.read_csv(os.path.join(REPO, 'data/Ecoli_ishii/Transcriptomics/expression', condition + '.tsv'),
                     sep='\t', index_col='gene')
    return df[condition]


def met_name(model, met_id):
    """Task name 'NAME[comp]' of a metabolite; the name must identify it within its compartment."""
    m = model.metabolites.get_by_id(met_id)
    same = [x for x in model.metabolites if x.name.upper() == m.name.upper() and x.compartment == m.compartment]
    if len(same) != 1:
        raise ValueError('{}: name {!r} is not unique in compartment {}'.format(met_id, m.name, m.compartment))
    return '{}[{}]'.format(m.name, m.compartment)


def measured(wide, condition, rid):
    col = rid + '_measured'
    v = wide.loc[condition, col] if col in wide.columns else np.nan
    return None if pd.isna(v) else float(v)


def condition_tasks(ref, wide, cons, dataset, condition):
    spec = DATASETS[dataset]
    sub = spec['substrate'][condition]
    ex_met = lambda rid: met_name(ref, next(iter(ref.reactions.get_by_id(rid).metabolites)).id)

    inputs = {}
    for r in ref.exchanges:
        if r.lower_bound < 0 and r.id not in CARBON:
            inputs[r.id] = -r.lower_bound
    inputs[sub] = -measured(wide, condition, sub)
    o2 = measured(wide, condition, 'EX_o2_e')
    if o2 is not None:
        inputs['EX_o2_e'] = -o2

    acetate = measured(wide, condition, 'EX_ac_e')
    secreted = {}
    if acetate is not None and acetate >= ACETATE_MIN:
        secreted['EX_ac_e'] = acetate
    for rid in spec['extra_tasks'].get(condition, []):
        secreted[rid] = measured(wide, condition, rid)

    # free outputs of every task: any extracellular metabolite (biomass synthesis leaves traces such as methanol,
    # and the final model can secrete through every exchange) and the metabolites of the DM_ reactions
    demand = [met_name(ref, next(iter(r.metabolites)).id) for r in ref.reactions if r.id.startswith('DM_')]

    def task(tid, description, required=(), changed=()):
        outs = [('ALLMETSIN[e]', 0.0, 1000.0)] + [(m, 0.0, 1000.0) for m in demand]
        outs += [(ex_met(rid), lb, 1000.0) for rid, lb in required]
        return {'id': tid, 'description': description, 'should_fail': False,
                'inputs': [(ex_met(r), 0.0, ub) for r, ub in inputs.items()],
                'outputs': outs, 'equations': [], 'changed': list(changed)}

    tasks = [growth_task(ref, cons, condition, inputs, demand),
             task('CO2', 'CO2 secretion >= {}'.format(EPS), required=[('EX_co2_e', EPS)]),
             task('H2O', 'H2O secretion >= {}'.format(EPS), required=[('EX_h2o_e', EPS)])]
    for rid, rate in secreted.items():
        tasks.append(task(rid[3:-2], '{} secretion >= {:.4g}'.format(rid, rate), required=[(rid, rate)]))
    return tasks


def growth_task(ref, cons, condition, inputs, demand):
    """Growth on the measured medium: the measured exchanges and mu in the windows of the final model."""
    ex_met = lambda rid: met_name(ref, next(iter(ref.reactions.get_by_id(rid).metabolites)).id)
    rows = cons[cons.condition == condition]
    fixed = {r.reaction_id: (float(r.lb), float(r.ub)) for r in rows.itertuples() if r.reaction_id != BIOMASS}
    mu = rows[rows.reaction_id == BIOMASS].iloc[0]
    ins, outs = [], [(m, 0.0, 1000.0) for m in demand]
    for r in ref.exchanges:
        if r.id in fixed:
            lb, ub = fixed[r.id]
            if ub <= 0 and lb < 0:
                ins.append((ex_met(r.id), -ub, -lb))
            else:
                outs.append((ex_met(r.id), max(lb, 0.0), ub))
            continue
        if r.id in inputs:
            ins.append((ex_met(r.id), 0.0, inputs[r.id]))
        outs.append((ex_met(r.id), 0.0, 1000.0))
    return {'id': 'growth', 'description': 'measured medium: mu in [{:.4g}, {:.4g}], {} exchanges fixed'.format(
                mu.lb, mu.ub, len(fixed)), 'should_fail': False,
            'inputs': ins, 'outputs': outs, 'equations': [],
            'changed': [(BIOMASS, float(mu.lb), float(mu.ub))]}


def condition_medium(model, cons, condition):
    """Measured medium on a model: carbon sources closed, then the measured exchanges and mu (RIPTiDe rules)."""
    for rid in CARBON:
        if rid in model.reactions:
            model.reactions.get_by_id(rid).lower_bound = 0.0
    lost = []
    for row in cons[cons.condition == condition].itertuples():
        if row.reaction_id not in model.reactions:
            if not (row.lb == 0.0 and row.ub == 0.0):
                lost.append(row.reaction_id)
            continue
        model.reactions.get_by_id(row.reaction_id).bounds = (float(row.lb), float(row.ub))
    return lost


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--dataset', choices=list(DATASETS), required=True)
    parser.add_argument('--conditions', help='comma separated (default: all)')
    parser.add_argument('--percentile', type=float, default=25.0)
    parser.add_argument('--time-limit', type=float, default=3600)
    parser.add_argument('--mip-gap', type=float, default=1e-3)
    parser.add_argument('--threads', type=int, default=4)
    parser.add_argument('--outdir', help='default: CS_GSMs_tINIT next to the RIPTiDe models of the dataset')
    args = parser.parse_args()
    warnings.filterwarnings('ignore')
    out = os.path.join(REPO, args.outdir or DATASETS[args.dataset]['outdir'])
    os.makedirs(out, exist_ok=True)

    spec = DATASETS[args.dataset]
    wide = pd.read_csv(os.path.join(REPO, spec['constraints'])).set_index('condition')
    cons = constraints_from_pipeline(wide.reset_index())
    conditions = args.conditions.split(',') if args.conditions else list(spec['substrate'])

    ref = cobra.io.load_json_model(os.path.join(REPO, 'data/iJO1366.json'))
    blocked = set(RM.cached(os.path.join(out, 'cache', 'blocked_open_exchanges.json'),
                            lambda: cobra.flux_analysis.find_blocked_reactions(ref, open_exchanges=True,
                                                                               processes=args.threads)))
    cmodel_rxns = [r.id for r in ref.reactions if r.id not in blocked]
    in_cmodel = np.array([r.id not in blocked for r in ref.reactions])
    RM.log('iJO1366: {} reactions, {} blocked with open exchanges'.format(len(ref.reactions), len(blocked)))

    summary, task_rows = [], []
    for cond in conditions:
        t0 = time.time()
        RM.log('*** ' + cond)
        kref = ref.copy()
        disabled = apply_knockouts(kref, spec.get('knockouts', {}).get(cond, []))
        med = kref.copy()
        for rid in CARBON:
            med.reactions.get_by_id(rid).lower_bound = 0.0
        sub = spec['substrate'][cond]
        med.reactions.get_by_id(sub).lower_bound = -1000.0
        network = RM.Network(med)

        tasks = condition_tasks(ref, wide, cons, args.dataset, cond)
        task_info = RM.essential_for_tasks(network, tasks, in_cmodel)
        # a by-product task on an exchange the RIPTiDe pipeline freed (iJO1366 cannot carry the measured
        # secretion, e.g. fumarate on succinate) is dropped and reported; any other failure stops the run
        freed = str(wide.loc[cond].get('freed_exchanges') or '').replace('nan', '').split(';')
        failed = [t['id'] for i, t in enumerate(tasks) if i not in task_info['ok']]
        dropped = [f for f in failed if 'EX_{}_e'.format(f) in freed]
        if set(failed) - set(dropped):
            sys.exit('{}: tasks infeasible on iJO1366 itself: {}'.format(cond, ', '.join(failed)))
        # growth is a bound on the biomass reaction ('changed'), not an output metabolite: switching the reaction
        # off in the essentiality test also drops the requirement, so the reaction itself is added here
        for i, t in enumerate(tasks):
            for rid, _, _ in t['changed']:
                if rid not in task_info['essential'][str(i)]:
                    task_info['essential'][str(i)].append(rid)

        expr = expression(args.dataset, cond)
        genes = [g.id for g in ref.genes]
        in_model = expr[expr.index.isin(genes)]
        threshold = float(np.percentile(in_model, args.percentile))
        scores = RM.gene_scores(med, in_model, threshold)
        functional = RM.functional_reactions(med, network, cmodel_rxns, tasks, task_info, scores,
                                             SimpleNamespace(time_limit=args.time_limit, mip_gap=args.mip_gap))
        active = np.isin(network.rxn_ids, functional)
        for i, t in enumerate(tasks):
            task_rows.append({'condition': cond, 'task': t['id'], 'description': t['description'],
                              'reference_ok': i in task_info['ok'],
                              'note': 'dropped: infeasible on iJO1366, exchange freed by the RIPTiDe pipeline'
                                      if t['id'] in dropped else '',
                              'model_ok': network.check_task(t, active)
                              and all(active[network.rxn_index[r]] for r, _, _ in t['changed'])})

        # exchange reactions for every metabolite left in the model (as in GS-DFA)
        present = np.asarray(np.abs(network.S[:, active]).sum(axis=1)).ravel() > 0
        for j in np.where(network.boundary)[0]:
            active[j] = present[network.S[:, j].indices[0]]
        model = kref.copy()
        model.id = 'tinit_' + cond
        model.remove_reactions([model.reactions[int(i)] for i in np.where(~active)[0]], remove_orphans=True)
        RM.remove_low_score_genes(model, scores)
        lost = condition_medium(model, cons, cond)
        growth = model.slim_optimize(error_value=np.nan)
        path = os.path.join(out, 'tinit_{}.json'.format(cond))
        cobra.io.save_json_model(model, path)
        RM.log('{}: {} reactions, growth {:.4f}, saved {}'.format(cond, len(model.reactions), growth, path))
        summary.append({'condition': cond, 'knockout_disabled': ';'.join(disabled), 'threshold': threshold, 'percentile': args.percentile,
                        'genes_with_data': len(in_model),
                        'genes_above_threshold': int((in_model > threshold).sum()),
                        'n_reactions': len(model.reactions), 'n_metabolites': len(model.metabolites),
                        'n_genes': len(model.genes),
                        'tasks_failed': ';'.join(r['task'] for r in task_rows
                                                 if r['condition'] == cond and not r['model_ok']),
                        'measured_on_absent_reactions': ';'.join(lost),
                        'feasible': bool(np.isfinite(growth)), 'growth': growth,
                        'seconds': round(time.time() - t0)})
    pd.DataFrame(summary).to_csv(os.path.join(out, 'summary.csv'), index=False)
    pd.DataFrame(task_rows).to_csv(os.path.join(out, 'tasks.csv'), index=False)
    print(pd.DataFrame(summary).to_string(index=False))


if __name__ == '__main__':
    main()
