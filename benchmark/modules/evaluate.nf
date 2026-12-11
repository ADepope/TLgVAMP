process EVALUATE_BENCHMARK {
    label 'process_low'
    publishDir "${params.outdir}/evaluation", mode: 'copy'

    input:
    val prs_entries
    path staged_prs_files

    output:
    path "summary.csv", emit: summary_csv
    path "boot_ci.csv", emit: boot_ci
    path "boot_paired.csv", emit: boot_paired
    path "benchmark_r2.png", optional: true, emit: plot_r2
    path "paired_vs_superstack.png", optional: true, emit: plot_paired

    script:
    def spec = prs_entries.join(',')
    """
    evaluate_benchmark.py \
        --prs-files "${spec}" \
        --outdir . \
        --B ${params.bootstrap_B} \
        --seed ${params.bootstrap_seed}
    """

    stub:
    """
    printf "method,n_targets,mean_R2,median_R2\\nSuperStack,1,0.1,0.1\\n" > summary.csv
    printf "pop,method,n_test,R2,ci_lo,ci_hi\\nPOP,SuperStack,100,0.1,0.08,0.12\\n" > boot_ci.csv
    printf "pop,method,competitor,R2_superstack,R2_competitor,delta_R2,ci_lo,ci_hi,p_boot,sig\\n" > boot_paired.csv
    touch benchmark_r2.png paired_vs_superstack.png
    """
}
