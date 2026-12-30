BENCHMARK_3_NATIVE = f'{BENCHMARK_3_DIR}/native'
GEROSA3 = 'data/Ecoli_Gerosa2015'
GEROSA3_STATES = ['Acetate', 'Fructose', 'Galactose', 'Gluconate', 'Glycerol', 'Pyruvate', 'Succinate']
GEROSA3_FLUXES = 'inputs/main/tinit/gerosa'

rule build_benchmark_test_3_scores:
    input:
        script=f'{SB}/benchmark_test_3/pilot_gerosa.py',
        assay='inputs/h3/feasibility/metabolomics_metabolite_mapping.csv',
        measured=f'{RB}/h3/candidate/measured.csv',
        model='data/iJO1366.json',
        contexts=expand(f'{GEROSA3}/CS_GSMs_tINIT/tinit_{{state}}.json', state=['Glucose', *GEROSA3_STATES]),
        expression=expand(f'{GEROSA3}/Transcriptomics/DEGs/degs_{{state}}_vs_Glucose.csv', state=GEROSA3_STATES),
        fluxes=expand(f'{GEROSA3_FLUXES}/{{state}}_vs_Glucose/{{prefix}}.csv',
                      state=GEROSA3_STATES, prefix=['control', 'experiment', 'drf']),
        delta=expand('methods/DeltaFBA/Simulations/Gerosa/MAT_Files/{state}vsGlucose.mat', state=GEROSA3_STATES),
        delta_operator='methods/DeltaFBA/Plotting/Myocyte/Prod_Mets.R',
        metano=expand('methods/metano/src/{module}.py',
                      module=['splitratios', 'metabolicflux', 'metabolicmodel', 'defines', 'reactionparser']),
    output:
        scores=f'{BENCHMARK_3_NATIVE}/metabolite_scores.csv',
        chemical=f'{BENCHMARK_3_NATIVE}/chemical_scores.csv',
        native=expand(f'{BENCHMARK_3_NATIVE}/{{name}}',
            name=['deltafba_native.csv', 'reporter_native.csv', 'metano_fluxsum_native.csv',
                  'method_checks.csv', 'summary_by_contrast.csv', 'source_manifest.json']),
    params: directory=BENCHMARK_3_NATIVE
    shell: '{PY} {input.script:q} --benchmark-panel --output {params.directory:q}'

rule evaluate_benchmark_test_3:
    input:
        script=f'{SB}/benchmark_test_3/analyze.py',
        scores=rules.build_benchmark_test_3_scores.output.scores,
        native=rules.build_benchmark_test_3_scores.output.native,
    output: BENCHMARK_3_AP_OUTPUTS
    params: directory=BENCHMARK_3_DIR
    shell: '{PY} {input.script:q} --scores {input.scores:q} --output {params.directory:q}'

rule evaluate_benchmark_test_3_spearman:
    input:
        script=f'{SB}/benchmark_test_3/spearman.py',
        plotting=f'{SB}/benchmark_test_3/analyze.py',
        scores=rules.build_benchmark_test_3_scores.output.chemical,
        assay=f'{RB}/h3/candidate/measured.csv',
        mc_pairs=expand(f'results/main_init/gerosa/dpfa/{{state}}_vs_Glucose/'
                        'supplementary/turnover.csv',
                        state=GEROSA3_STATES),
    output: BENCHMARK_3_GEROSA_OUTPUTS
    params: directory=BENCHMARK_3_DIR
    shell:
        '{PY} {input.script:q} --scores {input.scores:q} --assay {input.assay:q} '
        '--mc-pairs {input.mc_pairs:q} --output {params.directory:q}'

ISHII3_STATES = ['pgi', 'zwf', 'pgm', 'WT_0_7']
ISHII3_FLUXES = 'inputs/main/tinit/ishii'

rule evaluate_benchmark_test_3_ishii:
    input:
        script=f'{SB}/benchmark_test_3/ishii.py',
        helpers=expand(f'{SB}/benchmark_test_3/{{name}}.py', name=['pilot_gerosa', 'spearman', 'analyze']),
        compounds=f'{RB}/h3/candidate/measured.csv',
        model='data/iJO1366.json',
        contexts=expand('data/Ecoli_ishii/CS_GSMs_tINIT/tinit_{state}.json', state=['RF', *ISHII3_STATES]),
        expression=expand('data/Ecoli_ishii/Transcriptomics/deg/{state}_vs_WT_0_2.csv',
                          state=ISHII3_STATES),
        fluxes=expand(f'{ISHII3_FLUXES}/{{state}}_vs_RF/{{prefix}}.csv',
                      state=ISHII3_STATES, prefix=['control', 'experiment', 'drf']),
        delta=expand('methods/DeltaFBA/Simulations/Ishii/RT_PCR_Relaxed_DFBA/MAT_Files/{state}.mat',
                     state=['pgi', 'zwf', 'pgm', 'WT_0.7h-1']),
        metano=expand('methods/metano/src/{module}.py',
                      module=['splitratios', 'metabolicflux', 'metabolicmodel', 'defines', 'reactionparser']),
        mc_pairs=expand(f'results/main_init/ishii/dpfa/{{state}}_vs_RF/'
                        'supplementary/turnover.csv',
                        state=ISHII3_STATES),
    output: BENCHMARK_3_ISHII_OUTPUTS
    params: directory=f'{BENCHMARK_3_DIR}/ishii'
    shell: '{PY} {input.script:q} --output {params.directory:q}'

rule plot_benchmark_test_3_studies:
    input:
        script=f'{SB}/benchmark_test_3/plot_studies.py',
        helpers=expand(f'{SB}/benchmark_test_3/{{name}}.py', name=['spearman', 'analyze']),
        gerosa=f'{BENCHMARK_3_DIR}/spearman_by_contrast.csv',
        ishii=f'{BENCHMARK_3_DIR}/ishii/spearman_by_contrast.csv',
    output: BENCHMARK_3_COMBINED_FIGURES
    params: directory=f'{BENCHMARK_3_DIR}/figures'
    shell:
        '{PY} {input.script:q} --gerosa {input.gerosa:q} --ishii {input.ishii:q} '
        '--output {params.directory:q}'
