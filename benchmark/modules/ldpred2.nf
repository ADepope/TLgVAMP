process LDPRED2_POOL {
    label 'process_ldpred2'
    tag "${meta.pop}"
    publishDir "${params.outdir}/ldpred2/${meta.pop}", mode: 'copy', pattern: '*_{optim_params.txt,LDpred2_beta.txt,ldpred2_test_prs.tsv}'

    input:
    tuple val(meta), path(pheno_tune), path(pheno_test), path(sumstats_mussel), path(ld_banded), path(ld_blk)

    output:
    tuple val(meta), path("${meta.pop}_LDpred2_beta.txt"), path("${meta.pop}_optim_params.txt"), emit: winner
    tuple val(meta.pop), path("${meta.pop}_ldpred2_test_prs.tsv"), optional: true, emit: test_prs

    script:
    def bte = (meta.role == 'target') ? meta.bfile_test : '.'
    """
    if [ -z "${params.mussel_pkg ?: ''}" ]; then
        echo "WARNING: --mussel_pkg not set; running standalone bigsnpr 6-version LDpred2 pool"
    fi
    run_ldpred2_pool.R \
        --mode single \
        --pop "${meta.pop}" \
        --sumstats "${sumstats_mussel}" \
        --ld-banded "${ld_banded}" \
        --ld-blk "${ld_blk}" \
        --bfile-tune "${meta.bfile_tune}" \
        --pheno-tune "${pheno_tune}" \
        --bfile-test "${bte}" \
        --pheno-test "${pheno_test}" \
        --plink2 '${params.plink2}' \
        --chroms '${params.chroms}' \
        --ncores ${task.cpus} \
        --outdir .
    """

    stub:
    """
    printf "chr\\trsid\\ta1\\ta0\\tbeta\\n1\\trs1\\tA\\tG\\t0.01\\n" > "${meta.pop}_LDpred2_beta.txt"
    printf "p\\tH2\\tsparse\\tversion\\ttuning_R2\\n0.01\\t0.2\\t0\\tblk_s100\\t0.05\\n" > "${meta.pop}_optim_params.txt"
    if [ "${meta.role}" = "target" ]; then
        printf "FID\\tIID\\tPhenotype\\tPRS\\n1\\t1\\t0.1\\t0.01\\n" > "${meta.pop}_ldpred2_test_prs.tsv"
    fi
    """
}

process WEIGHTED_LDPRED2 {
    label 'process_medium'
    tag "${meta.pop}"
    publishDir "${params.outdir}/ldpred2/${meta.pop}", mode: 'copy'

    input:
    tuple val(meta), path(pheno_tune), path(pheno_test), path(all_beta_files)

    output:
    tuple val(meta.pop), path("${meta.pop}_weighted_ldpred2_test_prs.tsv"), emit: test_prs

    script:
    def blist = all_beta_files.collect { it.toString() }.sort().join(',')
    """
    run_ldpred2_pool.R \
        --mode weighted \
        --pop "${meta.pop}" \
        --beta-files "${blist}" \
        --bfile-tune "${meta.bfile_tune}" \
        --pheno-tune "${pheno_tune}" \
        --bfile-test "${meta.bfile_test}" \
        --pheno-test "${pheno_test}" \
        --plink2 '${params.plink2}' \
        --chroms '${params.chroms}' \
        --ncores ${task.cpus} \
        --outdir .
    """

    stub:
    """
    printf "FID\\tIID\\tPhenotype\\tPRS\\n1\\t1\\t0.1\\t0.02\\n" > "${meta.pop}_weighted_ldpred2_test_prs.tsv"
    """
}
