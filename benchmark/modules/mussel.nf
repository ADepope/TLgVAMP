process MUSS_RUN_CHR {
    label 'process_high'
    tag "chr${chr}"

    input:
    tuple val(chr), val(pops_csv), path(sst_files), path(optim_files), val(bfile_tunes_csv), path(ldref_muss)

    output:
    path "muss_out/tmp/MUSS_beta_in_all_settings_bychrom/*", emit: chr_betas

    script:
    def pkg = params.mussel_pkg ?: ''
    def ssts = sst_files.collect { it.toString() }.join(',')
    def lps  = optim_files.collect { it.toString() }.join(',')
    """
    if [ -z "${pkg}" ]; then echo "ERROR: --mussel_pkg required for muss/mussel"; exit 1; fi
    mkdir -p muss_out
    run_muss_chr.R \
        --PATH_package "${pkg}" \
        --PATH_LDref "${ldref_muss}" \
        --PATH_out muss_out \
        --FILE_sst "${ssts}" \
        --pop "${pops_csv}" \
        --LDpred2_params "${lps}" \
        --chrom "${chr}" \
        --bfile_tuning "${bfile_tunes_csv}" \
        --NCORES ${task.cpus}
    """

    stub:
    """
    mkdir -p muss_out/tmp/MUSS_beta_in_all_settings_bychrom
    touch muss_out/tmp/MUSS_beta_in_all_settings_bychrom/settings_${chr}.txt
    """
}

process MUSSEL_ENSEMBLE_AND_SCORE {
    label 'process_high'
    tag "${target_metas.collect { it.pop }.join('_')}"
    publishDir "${params.outdir}/mussel", mode: 'copy', pattern: '*_{muss_only,weighted_muss,mussel}_test_prs.tsv'

    input:
    val pops_csv
    val target_metas
    path tune_phenos
    path test_phenos
    val bfile_tunes_csv
    val pheno_tunes_csv
    val bfile_tests_csv
    val pheno_tests_csv
    path all_chr_betas

    output:
    path "*_muss_only_test_prs.tsv", emit: muss_prs
    path "*_weighted_muss_test_prs.tsv", emit: wmuss_prs
    path "*_mussel_test_prs.tsv", emit: mussel_prs

    script:
    def pkg = params.mussel_pkg ?: ''
    def tgts_csv = target_metas.collect { it.pop }.join(',')
    def staged_ph_tu = target_metas.collect { "${it.pop}_tune.pheno" }.join(',')
    def staged_ph_te = target_metas.collect { "${it.pop}_test_pheno_out" }.join(',')
    def score_cmds = target_metas.collect { m ->
        """
        score_muss_weighted.R \
            --target "${m.pop}" \
            --pops "${pops_csv}" \
            --muss-out muss_work \
            --pheno-tune "${m.pop}_tune.pheno" \
            --pheno-test "${m.pop}_test_pheno_out" \
            --outdir .
        """
    }.join('\n')
    """
    if [ -z "${pkg}" ]; then echo "ERROR: --mussel_pkg required for mussel"; exit 1; fi
    mkdir -p muss_work/tmp/MUSS_beta_in_all_settings_bychrom muss_work/MUSS muss_work/MUSSEL muss_work/tmp/PRS
    for f in ${all_chr_betas}; do
        cp -L "\$f" "muss_work/tmp/MUSS_beta_in_all_settings_bychrom/\$(basename \$f)"
    done
    run_mussel_ensemble.R \
        --PATH_package "${pkg}" \
        --PATH_out muss_work \
        --PATH_plink '${params.plink2}' \
        --pop "${pops_csv}" \
        --target_pop "${tgts_csv}" \
        --chrom "${params.chroms.toString().replace('..', '-')}" \
        --bfile_tuning "${bfile_tunes_csv}" \
        --pheno_tuning "${staged_ph_tu}" \
        --trait_type continuous \
        --testing TRUE \
        --bfile_testing "${bfile_tests_csv}" \
        --pheno_testing "${staged_ph_te}" \
        --NCORES ${task.cpus}
    ${score_cmds}
    # Clean large per-chromosome intermediate beta files immediately
    rm -rf muss_work/tmp/MUSS_beta_in_all_settings_bychrom
    """

    stub:
    def cmds = target_metas.collect { m ->
        """
        printf "FID\\tIID\\tPhenotype\\tPRS\\n1\\t1\\t0.1\\t0.04\\n" > "${m.pop}_muss_only_test_prs.tsv"
        printf "FID\\tIID\\tPhenotype\\tPRS\\n1\\t1\\t0.1\\t0.05\\n" > "${m.pop}_weighted_muss_test_prs.tsv"
        printf "FID\\tIID\\tPhenotype\\tPRS\\n1\\t1\\t0.1\\t0.06\\n" > "${m.pop}_mussel_test_prs.tsv"
        """
    }.join('\n')
    """
    ${cmds}
    """
}
