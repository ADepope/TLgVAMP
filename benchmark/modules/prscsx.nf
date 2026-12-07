process PRSCSX_RUN_CHR {
    label 'process_medium'
    tag "${phi}_chr${chr}"

    input:
    tuple val(phi), val(chr), val(pops_csv), path(sst_files), val(neff_csv), val(bim_prefix)

    output:
    path "eff/*.txt", emit: eff_files

    script:
    def prscsx_dir = params.prscsx_dir ?: ''
    def ldref = params.ldref_prscsx ?: ''
    def phi_arg = (phi == 'auto') ? '' : "--phi=${phi}"
    def ssts = sst_files.collect { it.toString() }.join(',')
    """
    if [ -z "${prscsx_dir}" ] || [ -z "${ldref}" ]; then
        echo "ERROR: --prscsx_dir and --ldref_prscsx are required for prscsx"
        exit 1
    fi
    mkdir -p eff
    python3 -u "${prscsx_dir}/PRScsx.py" \
        --ref_dir="${ldref}" \
        --bim_prefix="${bim_prefix}" \
        --sst_file="${ssts}" \
        --n_gwas="${neff_csv}" \
        --pop="${pops_csv}" \
        ${phi_arg} \
        --out_dir=eff \
        --out_name=joint \
        --chrom=${chr} \
        --seed=1
    """

    stub:
    def pops = pops_csv.split(',')
    def ptag = (phi == 'auto') ? 'phiauto' : (phi == '1' ? 'phi1e+00' : "phi${phi}")
    def mk = pops.collect { p -> "touch eff/joint_${p}_pst_eff_a1_b0.5_${ptag}_chr${chr}.txt" }.join('\n')
    """
    mkdir -p eff
    ${mk}
    """
}

process PRSCSX_TUNE_SCORE {
    label 'process_medium'
    tag "${meta.pop}"
    publishDir "${params.outdir}/prscsx/${meta.pop}", mode: 'copy'

    input:
    tuple val(meta), path(pheno_tune), path(pheno_test), val(pops_csv), path(all_eff_files)

    output:
    tuple val(meta.pop), path("${meta.pop}_prscsx_test_prs.tsv"), emit: test_prs
    path "${meta.pop}_phi_comparison.tsv", emit: phi_table

    script:
    """
    mkdir -p eff_dir
    for f in ${all_eff_files}; do cp -L "\$f" "eff_dir/\$(basename \$f)"; done
    tune_prscsx_phi.R \
        --target "${meta.pop}" \
        --pops "${pops_csv}" \
        --phis "${params.prscsx_phis}" \
        --eff-dir eff_dir \
        --bfile-tune "${meta.bfile_tune}" \
        --pheno-tune "${pheno_tune}" \
        --bfile-test "${meta.bfile_test}" \
        --pheno-test "${pheno_test}" \
        --plink2 '${params.plink2}' \
        --threads ${task.cpus} \
        --outdir .
    """

    stub:
    """
    printf "target\\tphi\\ttuning_R2\\ttesting_R2\\n${meta.pop}\\tauto\\t0.05\\t0.05\\n" > "${meta.pop}_phi_comparison.tsv"
    printf "FID\\tIID\\tPhenotype\\tPRS\\n1\\t1\\t0.1\\t0.03\\n" > "${meta.pop}_prscsx_test_prs.tsv"
    """
}
