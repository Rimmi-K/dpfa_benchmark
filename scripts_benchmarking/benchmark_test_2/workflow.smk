BENCHMARK_2_DIR = f'{RB}/b2'
PRODUCTION = 'results/main_init'
CONTRASTS = {
    'gerosa': [(condition, 'Glucose', 'Ecoli_Gerosa2015') for condition in
               ['Acetate', 'Fructose', 'Galactose', 'Gluconate', 'Glycerol', 'Pyruvate', 'Succinate']],
    'ishii': [(condition, 'RF', 'Ecoli_Ishii') for condition in ['pgm', 'pgi', 'zwf', 'rpe', 'WT_0_7']],
}
COMPARATORS = PRODUCTION

rule evaluate_benchmark_test_2:
    input:
        script=f'{SB}/benchmark_test_2/analyze.py',
        code=sorted(str(path) for path in Path(f'{SB}/benchmark_test_2').glob('*.py')
                    if path.name != 'controls.py'),
        drf_v1=[f'{SB}/drf_v1.py', 'methods/dpfa_v1/utils/flux_utils.py'],
        workbook=f'{SB}/final_comparison/supplementary.py',
        frozen=['inputs/b2/comparators.csv', *expand('results/main_init/{ds}/deltafba/b2_pathways.csv', ds=CONTRASTS)],
        annotation='inputs/b2/memberships.csv',
        literature=[f'Gerosa_literature/gerosa_final/{name}.csv' for name in
                    ['author_evidence', 'reference_sets', 'unique_pairs']] +
                   ['Ishii_literature/ishii_final_reference/evidence_registry.csv'] +
                   ['Ishii_literature/ishii_final_reference/inclusive_reference.csv'],
        reaction_tables=[f'{PRODUCTION}/{ds}/dpfa/{cond}_vs_{ctrl}/supplementary/drf.csv'
                         for ds, contrasts in CONTRASTS.items() for cond, ctrl, tissue in contrasts],
        scores=[f'{PRODUCTION}/{ds}/dpfa/{cond}_vs_{ctrl}/supplementary/pathways.csv'
                for ds, contrasts in CONTRASTS.items() for cond, ctrl, _ in contrasts],
        native_calls=[f'{COMPARATORS}/{ds}/{method}/{name}.csv' for ds in CONTRASTS
                      for method, name in [('dfva', 'pathway_changes_ora'), ('sccellfie', 'pathway_changes')]],
    output:
        BENCHMARK_2,
        f'{BENCHMARK_2_DIR}/methods.csv',
        expand(f'{BENCHMARK_2_DIR}/frequency_filtered/{{name}}.csv',
               name=['reference', 'per_contrast', 'dataset_summary']),
        expand(f'{BENCHMARK_2_DIR}/frequency_filtered/figures/frequency_filtered.{{ext}}',
               ext=['pdf', 'svg', 'png']),
        f'{BENCHMARK_2_DIR}/frequency_filtered/figures/caption.txt',
        expand(f'{BENCHMARK_2_DIR}/inclusive/inclusive_supplement.{{ext}}', ext=['xlsx', 'verification.json']),
        expand(f'{BENCHMARK_2_DIR}/inclusive/figures/inclusive{{suffix}}.{{ext}}',
               suffix=['', '_additional'], ext=['pdf', 'svg', 'png']),
        expand(f'{BENCHMARK_2_DIR}/inclusive/{{name}}.csv',
               name=['reference', 'rankings', 'expected_pathway_ranks', 'per_contrast', 'dataset_summary',
                     'cross_reference', 'cross_reference_summary', 'recall_sensitivity',
                     'recall_pairwise_gain', 'recall_contrast_retrieval', 'recall_reassignment']),
        expand(f'{BENCHMARK_2_DIR}/inclusive/figures/caption{{suffix}}.txt',
               suffix=['', '_additional']),
        expand(f'{BENCHMARK_2_DIR}/inclusive/drf_v1_sensitivity/{{name}}.csv',
               name=['rankings', 'per_contrast', 'dataset_summary', 'cross_reference', 'cross_reference_summary']),
    shell: 'OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 {PY} {input.script:q}'

BENCHMARK_2_CONTROLS = expand(f'{BENCHMARK_2_DIR}/controls/{{name}}',
    name=['map_comparison.csv', 'per_contrast.csv', 'rankings.csv', 'verification.json'])

rule benchmark_test_2_controls:
    input: BENCHMARK_2_CONTROLS

rule evaluate_benchmark_test_2_controls:
    input:
        script=f'{SB}/benchmark_test_2/controls.py',
        frozen=rules.evaluate_benchmark_test_2.input.frozen,
        annotation=rules.evaluate_benchmark_test_2.input.annotation,
        literature=rules.evaluate_benchmark_test_2.input.literature,
        scores=[f'{PRODUCTION}/{ds}/dpfa/{cond}_vs_{ctrl}/supplementary/pathways.csv'
                for ds, contrasts in CONTRASTS.items() for cond, ctrl, _ in contrasts],
        native_calls=rules.evaluate_benchmark_test_2.input.native_calls,
        code=rules.evaluate_benchmark_test_2.input.code,
        drf_v1=rules.evaluate_benchmark_test_2.input.drf_v1,
        production_code=['DPFA/utils/flux_utils.py', 'DPFA/working_values.py'],
        drf=rules.evaluate_benchmark_test_2.input.reaction_tables,
        pathway_scores=[f'{PRODUCTION}/{ds}/dpfa/{cond}_vs_{ctrl}/supplementary/pathways.csv'
                        for ds, contrasts in CONTRASTS.items() for cond, ctrl, tissue in contrasts],
        gsdfa=[f'{PRODUCTION}/{ds}/gsdfa/{cond}_vs_{ctrl}/{table}.csv'
               for ds, contrasts in CONTRASTS.items() for cond, ctrl, _ in contrasts
               for table in ('reactions', 'pathways')],
        baselines=expand(f'{BENCHMARK_2_DIR}/inclusive/{{name}}.csv',
                         name=['per_contrast', 'dataset_summary']),
    output: BENCHMARK_2_CONTROLS
    shell: 'OPENBLAS_NUM_THREADS=1 {PY} {input.script:q}'
