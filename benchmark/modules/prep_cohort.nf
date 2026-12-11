process PARSE_SAMPLESHEET {
    label 'process_tiny'

    input:
    path samplesheet

    output:
    path 'cohorts.tsv', emit: cohorts_tsv

    script:
    """
    parse_samplesheet.py \
        --input ${samplesheet} \
        --outdir . \
        --methods '${params.methods}' \
        --ld-mode '${params.ld_mode}'
    """

    stub:
    """
    parse_samplesheet.py \
        --input ${samplesheet} \
        --outdir . \
        --methods '${params.methods}' \
        --ld-mode '${params.ld_mode}' \
        --stub
    """
}

process PREP_COHORT {
    label 'process_low'
    tag "${meta.pop}"

    input:
    val meta

    output:
    tuple val(meta),
          path("${meta.pop}_train.pheno"),
          path("${meta.pop}_tune.pheno"),
          path("${meta.pop}_test_pheno_out"),
          path("${meta.pop}_train.frq"),
          path("${meta.pop}_sumstats.mussel"),
          path("${meta.pop}_sumstats.prscsx"),
          path("${meta.pop}_neff.txt"),
          emit: prepped

    script:
    def do_sst = params.methods.toLowerCase().split(',').any { it.trim() in ['ldpred2', 'prscsx', 'mussel'] }
    def has_test = (meta.role == 'target' && meta.bfile_test != '.' && meta.pheno_test != '.')
    def te_cmd = has_test ? """
        residualize_pheno.py \
            --fam "${meta.bfile_test}.fam" \
            --pheno "${meta.pheno_test}" \
            --covar "${meta.covar_test}" \
            --out-pheno "${meta.pop}_test.pheno"
    """ : """
        cp "${meta.pop}_tune.pheno" "${meta.pop}_test.pheno"
    """
    def sst_cmd = do_sst ? """
        prep_sumstats.py \
            --plink2 '${params.plink2}' \
            --bfile-train "${meta.bfile_train}" \
            --pheno-train "${meta.pop}_train.pheno" \
            --sumstats "${meta.sumstats}" \
            --out-frq "${meta.pop}_train.frq" \
            --out-mussel "${meta.pop}_sumstats.mussel" \
            --out-prscsx "${meta.pop}_sumstats.prscsx" \
            --out-neff "${meta.pop}_neff.txt" \
            --threads ${task.cpus}
    """ : """
        if [ -s "${meta.bfile_train}.frq" ]; then
            cp "${meta.bfile_train}.frq" "${meta.pop}_train.frq"
        else
            ${params.plink2} --threads ${task.cpus} --bfile "${meta.bfile_train}" --freq --out tmp_af >/dev/null
            awk 'BEGIN{print "CHR SNP A1 A2 MAF NCHROBS"} !/^#/{print \$1, \$2, \$4, \$3, \$5, \$6}' tmp_af.afreq > "${meta.pop}_train.frq"
        fi
        printf "rsid\\tchr\\ta1\\ta0\\tbeta\\tbeta_se\\tn_eff\\n" > "${meta.pop}_sumstats.mussel"
        printf "SNP\\tA1\\tA2\\tBETA\\tP\\n" > "${meta.pop}_sumstats.prscsx"
        wc -l < "${meta.bfile_train}.fam" > "${meta.pop}_neff.txt"
    """
    """
    residualize_pheno.py \
        --fam "${meta.bfile_train}.fam" \
        --pheno "${meta.pheno_train}" \
        --covar "${meta.covar_train}" \
        --out-pheno "${meta.pop}_train.pheno"

    residualize_pheno.py \
        --fam "${meta.bfile_tune}.fam" \
        --pheno "${meta.pheno_tune}" \
        --covar "${meta.covar_tune}" \
        --out-pheno "${meta.pop}_tune.pheno"

    ${te_cmd}
    ln -sf "${meta.pop}_test.pheno" "${meta.pop}_test_pheno_out"
    ${sst_cmd}
    """

    stub:
    """
    printf "1 1 0.1\\n" > "${meta.pop}_train.pheno"
    printf "1 1 0.1\\n" > "${meta.pop}_tune.pheno"
    printf "1 1 0.1\\n" > "${meta.pop}_test_pheno_out"
    printf "CHR SNP A1 A2 MAF NCHROBS\\n1 rs1 A G 0.2 100\\n" > "${meta.pop}_train.frq"
    printf "rsid\\tchr\\ta1\\ta0\\tbeta\\tbeta_se\\tn_eff\\nrs1\\t1\\tA\\tG\\t0.01\\t0.02\\t1000\\n" > "${meta.pop}_sumstats.mussel"
    printf "SNP\\tA1\\tA2\\tBETA\\tSE\\nrs1\\tA\\tG\\t0.01\\t0.02\\n" > "${meta.pop}_sumstats.prscsx"
    printf "1000\\n" > "${meta.pop}_neff.txt"
    """
}

process PREP_EXTERNAL_SUMSTATS {
    label 'process_tiny'
    tag "${meta.pop}"

    input:
    val meta

    output:
    tuple val(meta),
          path("${meta.pop}_train.pheno"),
          path("${meta.pop}_tune.pheno"),
          path("${meta.pop}_test_pheno_out"),
          path("${meta.pop}_train.frq"),
          path("${meta.pop}_sumstats.mussel"),
          path("${meta.pop}_sumstats.prscsx"),
          path("${meta.pop}_neff.txt"),
          emit: prepped

    script:
    """
    : > "${meta.pop}_train.pheno"
    : > "${meta.pop}_tune.pheno"
    : > "${meta.pop}_test_pheno_out"
    prep_sumstats.py \
        --sumstats "${meta.sumstats}" \
        --bfile-train "." \
        --pheno-train "." \
        --out-frq "${meta.pop}_train.frq" \
        --out-mussel "${meta.pop}_sumstats.mussel" \
        --out-prscsx "${meta.pop}_sumstats.prscsx" \
        --out-neff "${meta.pop}_neff.txt"
    """

    stub:
    """
    : > "${meta.pop}_train.pheno"
    : > "${meta.pop}_tune.pheno"
    : > "${meta.pop}_test_pheno_out"
    printf "CHR SNP A1 A2 MAF NCHROBS\\n" > "${meta.pop}_train.frq"
    printf "rsid\\tchr\\ta1\\ta0\\tbeta\\tbeta_se\\tn_eff\\nrs1\\t1\\tA\\tG\\t0.01\\t0.02\\t50000\\n" > "${meta.pop}_sumstats.mussel"
    printf "SNP\\tA1\\tA2\\tBETA\\tSE\\nrs1\\tA\\tG\\t0.01\\t0.02\\n" > "${meta.pop}_sumstats.prscsx"
    printf "50000\\n" > "${meta.pop}_neff.txt"
    """
}
