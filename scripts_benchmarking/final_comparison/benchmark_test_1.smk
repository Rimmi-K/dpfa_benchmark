# Approved saved-result evaluators; no model optimization dependencies.
REACTION_PY='/opt/miniforge/envs/sccellfie/bin/python'

rule benchmark_test_1_states_analyze:
    input:
        code=['scripts_benchmarking/benchmark_test_1_states/analyze.py', 'scripts_benchmarking/benchmark_test_1_states/plot.py', 'scripts_benchmarking/benchmark_test_1_states/verify.py', 'scripts_benchmarking/final_comparison/supplementary.py'],
        sources=['inputs/b1/state_estimates.csv', 'inputs/b1/state_reaction_level.csv', 'inputs/b1/state_metrics.csv', 'data/iJO1366.json']
    output: ['results_benchmarking/b1/states/report.md', 'results_benchmarking/b1/states/state_flux_metrics.csv', 'results_benchmarking/b1/states/state_flux_reaction_level.csv', 'results_benchmarking/b1/states/descriptive_summary.csv', 'results_benchmarking/b1/states/figures/main.pdf', 'results_benchmarking/b1/states/figures/main.png', 'results_benchmarking/b1/states/figures/nae_heatmap.pdf', 'results_benchmarking/b1/states/figures/nae_heatmap.svg', 'results_benchmarking/b1/states/figures/nae_heatmap.png', 'results_benchmarking/b1/states/figures/error_distributions.pdf', 'results_benchmarking/b1/states/figures/error_distributions.svg', 'results_benchmarking/b1/states/figures/error_distributions.png', 'results_benchmarking/b1/states/figures/main.svg', 'results_benchmarking/b1/states/method_coverage.csv', 'results_benchmarking/b1/states/source_manifest.json', 'results_benchmarking/b1/states/supplementary.xlsx', 'results_benchmarking/b1/states/supplementary.verification.json']
    threads: 1
    shell: 'OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 {REACTION_PY} scripts_benchmarking/benchmark_test_1_states/analyze.py'

rule benchmark_test_1_states_verify:
    input:
        outputs=['results_benchmarking/b1/states/report.md', 'results_benchmarking/b1/states/state_flux_metrics.csv', 'results_benchmarking/b1/states/state_flux_reaction_level.csv', 'results_benchmarking/b1/states/descriptive_summary.csv', 'results_benchmarking/b1/states/figures/main.pdf', 'results_benchmarking/b1/states/figures/main.png', 'results_benchmarking/b1/states/figures/nae_heatmap.pdf', 'results_benchmarking/b1/states/figures/nae_heatmap.svg', 'results_benchmarking/b1/states/figures/nae_heatmap.png', 'results_benchmarking/b1/states/figures/error_distributions.pdf', 'results_benchmarking/b1/states/figures/error_distributions.svg', 'results_benchmarking/b1/states/figures/error_distributions.png', 'results_benchmarking/b1/states/figures/main.svg', 'results_benchmarking/b1/states/method_coverage.csv', 'results_benchmarking/b1/states/source_manifest.json', 'results_benchmarking/b1/states/supplementary.xlsx', 'results_benchmarking/b1/states/supplementary.verification.json'],
        golden=['inputs/b1/state_estimates.csv', 'inputs/b1/state_reaction_level.csv', 'inputs/b1/state_metrics.csv'],
        script='scripts_benchmarking/benchmark_test_1_states/verify.py',
        common='scripts_benchmarking/final_comparison/check.py'
    output:
        marker='results_benchmarking/b1/states/verification.json',
        comparisons='results_benchmarking/b1/states/reproducibility_comparison.csv'
    shell: '{REACTION_PY} {input.script:q}'

rule benchmark_test_1_changes_analyze:
    input:
        code=['scripts_benchmarking/benchmark_test_1_changes/analyze.py', 'scripts_benchmarking/benchmark_test_1_changes/audit.py', 'scripts_benchmarking/benchmark_test_1_changes/plot.py', 'scripts_benchmarking/benchmark_test_1_changes/verify.py', 'scripts_benchmarking/final_comparison/supplementary.py'],
        sources=['data/Ecoli_Gerosa2015/Fluxomics/13cmfa.csv','data/Ecoli_ishii/Fluxomics/ishii_fluxome.csv',
                 'inputs/h1/mfa_states.csv','inputs/h1/mfa_changes.csv','inputs/b1/state_estimates.csv',
                 'inputs/b1/change_reaction_level.csv','inputs/b1/change_metrics.csv','inputs/b1/reference/native_metrics.csv',
                 *sorted(str(path) for path in Path('results/main_init').glob('*/gsdfa/**/*.csv')),
                 *sorted(str(path) for path in Path('inputs/main/tinit').glob('*/*/drf.csv'))]
    output: ['results_benchmarking/b1/changes/auxiliary_input_delta_reaction_level.csv', 'results_benchmarking/b1/changes/dpfa_reactions.csv', 'results_benchmarking/b1/changes/gsdfa_native_fc.csv', 'results_benchmarking/b1/changes/metrics_by_contrast.csv', 'results_benchmarking/b1/changes/inputs.json', 'results_benchmarking/b1/changes/method_native_definitions.csv', 'results_benchmarking/b1/changes/native_and_derived_dataset_summary.csv', 'results_benchmarking/b1/changes/protected_files_sha256.json', 'results_benchmarking/b1/changes/README.md', 'results_benchmarking/b1/changes/report.md', 'results_benchmarking/b1/changes/figures/dpfa_native_cr_cadj_accuracy.pdf', 'results_benchmarking/b1/changes/figures/dpfa_native_cr_cadj_accuracy.png', 'results_benchmarking/b1/changes/figures/dpfa_native_cr_cadj_accuracy.svg', 'results_benchmarking/b1/changes/figures/main.pdf', 'results_benchmarking/b1/changes/figures/native_errors.png', 'results_benchmarking/b1/changes/figures/native_errors.pdf', 'results_benchmarking/b1/changes/figures/nae_heatmap.pdf', 'results_benchmarking/b1/changes/figures/nae_heatmap.svg', 'results_benchmarking/b1/changes/figures/nae_heatmap.png', 'results_benchmarking/b1/changes/figures/native_errors.svg', 'results_benchmarking/b1/changes/figures/main.png', 'results_benchmarking/b1/changes/figures/main.svg', 'results_benchmarking/b1/changes/figures/native_metric_concordance.pdf', 'results_benchmarking/b1/changes/figures/native_metric_concordance.png', 'results_benchmarking/b1/changes/figures/native_metric_concordance.svg', 'results_benchmarking/b1/changes/figures/native_metric_concordance_grouped_data.csv', 'results_benchmarking/b1/changes/verification_sources/background_verification.csv', 'results_benchmarking/b1/changes/verification_sources/centering_rank_diagnostics.csv', 'results_benchmarking/b1/changes/verification_sources/centering_tie_examples.csv', 'results_benchmarking/b1/changes/verification_sources/deltafba_native_delta_metrics.csv', 'results_benchmarking/b1/changes/verification_sources/deltafba_native_reaction_level.csv', 'results_benchmarking/b1/changes/verification_sources/dpfa_exclusions.csv', 'results_benchmarking/b1/changes/verification_sources/dpfa_native_metrics_by_contrast.csv', 'results_benchmarking/b1/changes/verification_sources/dpfa_native_reaction_level.csv', 'results_benchmarking/b1/changes/verification_sources/gsdfa_native_fc_metrics.csv', 'results_benchmarking/b1/changes/verification_sources/gsdfa_native_fc_reaction_level.csv', 'results_benchmarking/b1/changes/verification_sources/production_value_verification.csv', 'results_benchmarking/b1/changes/supplementary.xlsx', 'results_benchmarking/b1/changes/supplementary.verification.json']
    threads: 1
    shell: 'OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 {REACTION_PY} scripts_benchmarking/benchmark_test_1_changes/analyze.py'

rule benchmark_test_1_changes_supplements:
    input: script='scripts_benchmarking/final_comparison/supplements.py', sources=['scripts_benchmarking/final_comparison/saved_supplements/benchmark_test_1_changes/README.md', 'scripts_benchmarking/final_comparison/saved_supplements/benchmark_test_1_changes/dfva_interval_coverage.csv', 'scripts_benchmarking/final_comparison/saved_supplements/benchmark_test_1_changes/dfva_interval_reaction_records.csv']
    output: ['results_benchmarking/b1/changes/supplement/README.md', 'results_benchmarking/b1/changes/supplement/dfva_interval_coverage.csv', 'results_benchmarking/b1/changes/supplement/dfva_interval_reaction_records.csv']
    shell: '{REACTION_PY} {input.script:q} benchmark_test_1_changes'

rule benchmark_test_1_changes_verify:
    input:
        outputs=['results_benchmarking/b1/changes/auxiliary_input_delta_reaction_level.csv', 'results_benchmarking/b1/changes/dpfa_reactions.csv', 'results_benchmarking/b1/changes/gsdfa_native_fc.csv', 'results_benchmarking/b1/changes/metrics_by_contrast.csv', 'results_benchmarking/b1/changes/inputs.json', 'results_benchmarking/b1/changes/method_native_definitions.csv', 'results_benchmarking/b1/changes/native_and_derived_dataset_summary.csv', 'results_benchmarking/b1/changes/protected_files_sha256.json', 'results_benchmarking/b1/changes/README.md', 'results_benchmarking/b1/changes/report.md', 'results_benchmarking/b1/changes/figures/dpfa_native_cr_cadj_accuracy.pdf', 'results_benchmarking/b1/changes/figures/dpfa_native_cr_cadj_accuracy.png', 'results_benchmarking/b1/changes/figures/dpfa_native_cr_cadj_accuracy.svg', 'results_benchmarking/b1/changes/figures/main.pdf', 'results_benchmarking/b1/changes/figures/native_errors.png', 'results_benchmarking/b1/changes/figures/native_errors.pdf', 'results_benchmarking/b1/changes/figures/nae_heatmap.pdf', 'results_benchmarking/b1/changes/figures/nae_heatmap.svg', 'results_benchmarking/b1/changes/figures/nae_heatmap.png', 'results_benchmarking/b1/changes/figures/native_errors.svg', 'results_benchmarking/b1/changes/figures/main.png', 'results_benchmarking/b1/changes/figures/main.svg', 'results_benchmarking/b1/changes/figures/native_metric_concordance.pdf', 'results_benchmarking/b1/changes/figures/native_metric_concordance.png', 'results_benchmarking/b1/changes/figures/native_metric_concordance.svg', 'results_benchmarking/b1/changes/figures/native_metric_concordance_grouped_data.csv', 'results_benchmarking/b1/changes/verification_sources/background_verification.csv', 'results_benchmarking/b1/changes/verification_sources/centering_rank_diagnostics.csv', 'results_benchmarking/b1/changes/verification_sources/centering_tie_examples.csv', 'results_benchmarking/b1/changes/verification_sources/deltafba_native_delta_metrics.csv', 'results_benchmarking/b1/changes/verification_sources/deltafba_native_reaction_level.csv', 'results_benchmarking/b1/changes/verification_sources/dpfa_exclusions.csv', 'results_benchmarking/b1/changes/verification_sources/dpfa_native_metrics_by_contrast.csv', 'results_benchmarking/b1/changes/verification_sources/dpfa_native_reaction_level.csv', 'results_benchmarking/b1/changes/verification_sources/gsdfa_native_fc_metrics.csv', 'results_benchmarking/b1/changes/verification_sources/gsdfa_native_fc_reaction_level.csv', 'results_benchmarking/b1/changes/verification_sources/production_value_verification.csv', 'results_benchmarking/b1/changes/supplement/README.md', 'results_benchmarking/b1/changes/supplement/dfva_interval_coverage.csv', 'results_benchmarking/b1/changes/supplement/dfva_interval_reaction_records.csv', 'results_benchmarking/b1/changes/supplementary.xlsx', 'results_benchmarking/b1/changes/supplementary.verification.json'],
        golden=['inputs/b1/reference/metrics_by_contrast.csv', 'inputs/b1/reference/dpfa_reactions.csv', 'inputs/b1/reference/gsdfa_native_fc.csv'],
        script='scripts_benchmarking/benchmark_test_1_changes/verify.py',
        common='scripts_benchmarking/final_comparison/check.py'
    output:
        marker='results_benchmarking/b1/changes/verification.json',
        comparisons='results_benchmarking/b1/changes/reproducibility_comparison.csv'
    shell: '{REACTION_PY} {input.script:q}'

rule trace_paired_state_errors:
    input:
        script='scripts_benchmarking/benchmark_test_1_changes/paired_errors.py',
        states='results_benchmarking/b1/states/state_flux_reaction_level.csv',
        scores='results_benchmarking/b1/changes/dpfa_reactions.csv'
    output: ['results_benchmarking/b1/changes/paired_state_change_errors.csv', 'results_benchmarking/b1/changes/baseline_comparison.csv'] + expand('results_benchmarking/b1/changes/figures/baseline_comparison.{ext}', ext=['pdf','png','svg'])
    shell: '{REACTION_PY} {input.script:q}'

rule assemble_benchmark_test_1:
    input:
        code=['scripts_benchmarking/benchmark_test_1_changes/combine.py', 'scripts_benchmarking/benchmark_test_1_changes/relative_error_shift.py',
              'scripts_benchmarking/final_comparison/supplementary.py'],
        verified=['results_benchmarking/b1/states/verification.json', 'results_benchmarking/b1/changes/verification.json'],
        tables=['results_benchmarking/b1/states/state_flux_metrics.csv', 'results_benchmarking/b1/states/state_flux_reaction_level.csv',
                'results_benchmarking/b1/changes/metrics_by_contrast.csv',
                'results_benchmarking/b1/changes/dpfa_reactions.csv',
                'results_benchmarking/b1/changes/gsdfa_native_fc.csv',
                'results_benchmarking/b1/changes/baseline_comparison.csv',
                'results_benchmarking/b1/states/descriptive_summary.csv',
                'results_benchmarking/b1/changes/native_and_derived_dataset_summary.csv',
                'inputs/b1/state_estimates.csv']
    output:
        ['results_benchmarking/b1/summary.csv', 'results_benchmarking/b1/supplementary.xlsx',
         'results_benchmarking/b1/supplementary.verification.json',
         'results_benchmarking/b1/changes/relative_error_shift.csv',
         'results_benchmarking/b1/figures/deltafba_comparative_nae_caption.txt'] +
        expand('results_benchmarking/b1/{part}/summary.{ext}',
               part=['states', 'changes'], ext=['csv','tex']) +
        expand('results_benchmarking/b1/figures/{figure}.{ext}',
                figure=['main','deltafba_comparative_nae'], ext=['pdf','png','svg'])
    shell:
        '{PY} scripts_benchmarking/benchmark_test_1_changes/relative_error_shift.py && '
        '{PY} scripts_benchmarking/benchmark_test_1_changes/combine.py && '
        '{PY} scripts_benchmarking/benchmark_test_1_changes/combine.py --deltafba-supplement'
