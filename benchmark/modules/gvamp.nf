process COMPILE_GVAMP {
    label 'process_low'

    output:
    path 'main_real.exe', emit: exe

    script:
    def prebin = params.gvamp_bin ?: ''
    """
    if [ -n "${prebin}" ]; then
        cp -L "${prebin}" main_real.exe
        chmod 700 main_real.exe
    else
        mpic++ "${params.gvamp_src}/main_real.cpp" \
               "${params.gvamp_src}/vamp.cpp" \
               "${params.gvamp_src}/utilities.cpp" \
               "${params.gvamp_src}/data.cpp" \
               "${params.gvamp_src}/options.cpp" \
               -std=c++17 -O3 -fopenmp \
               -o main_real.exe -lstdc++fs
        chmod 700 main_real.exe
    fi
    """

    stub:
    """
    touch main_real.exe && chmod 700 main_real.exe
    """
}

process GVAMP_BASE_CONFIG {
    label 'process_mpi'
    tag "${meta.pop}_conf${conf.ID}"

    input:
    tuple val(meta), path(pheno_train), path(pheno_tune), val(conf)
    path gvamp_exe

    output:
    tuple val(meta.pop), path("conf_${conf.ID}_infere.log"), path("conf_${conf.ID}_val.log"),
          path("conf_${conf.ID}_it_*.bin"), path("conf_${conf.ID}_r1_it_*.bin"), emit: base_out

    script:
    def n_tr_cmd = "\$(wc -l < \"${meta.bfile_train}.fam\")"
    def m_tr_cmd = "\$(wc -l < \"${meta.bfile_train}.bim\")"
    def n_tu_cmd = "\$(wc -l < \"${meta.bfile_tune}.fam\")"
    def m_tu_cmd = "\$(wc -l < \"${meta.bfile_tune}.bim\")"
    """
    N_TR=${n_tr_cmd}; M_TR=${m_tr_cmd}
    N_TU=${n_tu_cmd}; M_TU=${m_tu_cmd}

    ${params.gvamp_mpi_cmd} ${params.gvamp_mpi_ranks} ./${gvamp_exe} \
        --model linear \
        --run-mode infere \
        --bim-file "${meta.bfile_train}.bim" \
        --bed-file "${meta.bfile_train}.bed" \
        --phen-files "${pheno_train}" \
        --N "\${N_TR}" \
        --Mt "\${M_TR}" \
        --out-dir ./ \
        --out-name "conf_${conf.ID}" \
        --iterations ${params.gvamp_iterations} \
        --num-mix-comp ${conf.L} \
        --probs "${conf.probs}" \
        --vars "${conf.vars}" \
        --use-lmmse-damp 0 \
        --store-pvals 0 \
        --learn-vars 1 \
        --rho ${conf.rho} \
        --gamw-init ${conf.gamw} \
        --cs "${conf.cs}" \
        --pip-thr ${conf.pip_thr} \
        --seed ${conf.seed} \
        --gamma-damp 0.3 \
        --sublinear-var ${conf.sublinear} \
        --use-tl-lmmse 0 \
        &> "conf_${conf.ID}_infere.log"

    ./${gvamp_exe} \
        --model linear \
        --run-mode test \
        --bed-file-test "${meta.bfile_tune}.bed" \
        --phen-files-test "${pheno_tune}" \
        --N-test "\${N_TU}" \
        --Mt-test "\${M_TU}" \
        --out-dir ./ \
        --out-name "conf_${conf.ID}_val" \
        --estimate-file "conf_${conf.ID}_it_1.bin" \
        --test-iter-range "1,${params.gvamp_iterations}" \
        &> "conf_${conf.ID}_val.log"

    rm -f conf_${conf.ID}_it_*_x2_hat.bin conf_${conf.ID}_r2_it_*.bin
    """

    stub:
    """
    touch "conf_${conf.ID}_infere.log" "conf_${conf.ID}_val.log" \
          "conf_${conf.ID}_it_1.bin" "conf_${conf.ID}_r1_it_1.bin"
    """
}

process SELECT_GVAMP_BASE {
    label 'process_tiny'
    tag "${meta.pop}"
    publishDir "${params.outdir}/tl_bundles/${meta.pop}", mode: 'copy',
               pattern: "${meta.pop}_{r1.tsv.gz,gam1.txt,best_r1.bin,best_beta.bin,train.frq,best_summary.json}"

    input:
    tuple val(meta), path(train_frq), path(inf_logs), path(val_logs), path(beta_bins), path(r1_bins)

    output:
    tuple val(meta), path("${meta.pop}_best_r1.bin"), path("${meta.pop}_best_beta.bin"),
          path("${meta.pop}_gam1.txt"), path("${meta.pop}_train.frq"), path("${meta.pop}_best_summary.json"),
          emit: bundle
    path "${meta.pop}_r1.tsv.gz", emit: shared_tsv

    script:
    """
    N_TR=\$(wc -l < "${meta.bfile_train}.fam")
    if [ "${train_frq}" != "${meta.pop}_train.frq" ]; then cp -L "${train_frq}" "${meta.pop}_train.frq"; fi
    select_best_gvamp.py best-base \
        --pop "${meta.pop}" \
        --indir . \
        --train-bim "${meta.bfile_train}.bim" \
        --n-train "\${N_TR}" \
        --outdir .
    """

    stub:
    """
    if [ "${train_frq}" != "${meta.pop}_train.frq" ]; then cp -L "${train_frq}" "${meta.pop}_train.frq"; fi
    touch "${meta.pop}_best_r1.bin" "${meta.pop}_best_beta.bin"
    printf "1.0e5\\n" > "${meta.pop}_gam1.txt"
    printf "{}\\n" > "${meta.pop}_best_summary.json"
    printf "SNP\\tA1\\tA2\\tr1\\tbeta\\n" | gzip -c > "${meta.pop}_r1.tsv.gz"
    """
}

process SCORE_BASE_FOR_TARGET {
    label 'process_low'
    tag "${target_meta.pop}"

    input:
    tuple val(target_meta), path(pheno_tune), path(pheno_test), val(src_specs)
    path staged_bins

    output:
    tuple val(target_meta.pop), path("base_val_preds.tsv"), path("base_test_preds.tsv"), emit: base_preds

    script:
    def specs = src_specs.join(',')
    """
    score_plink_iters.py \
        --specs "${specs}" \
        --bfile-tune "${target_meta.bfile_tune}" \
        --pheno-tune "${pheno_tune}" \
        --bfile-test "${target_meta.bfile_test}" \
        --pheno-test "${pheno_test}" \
        --plink2 '${params.plink2}' \
        --threads ${task.cpus} \
        --out-val base_val_preds.tsv \
        --out-test base_test_preds.tsv
    """

    stub:
    """
    printf "FID\\tIID\\tPhenotype\\tPredictor_base_ref\\n1\\t1\\t0.1\\t0.01\\n" > base_val_preds.tsv
    printf "FID\\tIID\\tPhenotype\\tPredictor_base_ref\\n1\\t1\\t0.1\\t0.01\\n" > base_test_preds.tsv
    """
}

process ALIGN_TL_SOURCE {
    label 'process_tiny'
    tag "${source_pop}_to_${target_meta.pop}"

    input:
    tuple val(target_meta), val(source_pop), val(r1_path), val(gam1_val), val(src_bim), val(maf_path), val(beta_path)

    output:
    tuple val(target_meta.pop), val(source_pop),
          path("aligned_r1.bin"), path("aligned_maf.frq"), path("aligned_gam1.txt"), path("aligned_beta.bin"),
          emit: aligned

    script:
    """
    align_tl_source.py \
        --target-bim "${target_meta.bfile_train}.bim" \
        --r1-file "${r1_path}" \
        --gam1 "${gam1_val}" \
        --src-bim "${src_bim}" \
        --maf-file "${maf_path}" \
        --beta-file "${beta_path}" \
        --outdir .
    # Sentinel zero-byte file when source provided only (r1, gam1) without beta
    [ -e aligned_beta.bin ] || : > aligned_beta.bin
    """

    stub:
    """
    touch aligned_r1.bin aligned_beta.bin
    printf "CHR SNP A1 A2 MAF NCHROBS\\n1 rs1 A G 0.5 2\\n" > aligned_maf.frq
    printf "1.0e5\\n" > aligned_gam1.txt
    """
}

process GVAMP_TL_GRID5 {
    label 'process_mpi'
    tag "${target_meta.pop}_tlinit${tl_conf.ID}"

    input:
    tuple val(target_meta), path(pheno_train), path(pheno_tune), path(pheno_test), val(tl_conf),
          val(src_pops), path(r1_files, stageAs: 'r1_*'), path(maf_files, stageAs: 'maf_*'), path(gam_files, stageAs: 'gam_*')
    path gvamp_exe

    output:
    tuple val(target_meta.pop), val(tl_conf.ID),
          path("tl_${tl_conf.ID}_val.log"),
          path("g5_it${tl_conf.ID}_val_preds.tsv"),
          path("g5_it${tl_conf.ID}_test_preds.tsv"),
          emit: tl_grid5_out

    script:
    def r1_csv  = r1_files.collect { it.toString() }.join(',')
    def gam_vals = "\$(for g in ${gam_files}; do cat \"\$g\"; done | paste -sd,)"
    """
    N_TR=\$(wc -l < "${target_meta.bfile_train}.fam")
    M_TR=\$(wc -l < "${target_meta.bfile_train}.bim")
    N_TU=\$(wc -l < "${target_meta.bfile_tune}.fam")
    M_TU=\$(wc -l < "${target_meta.bfile_tune}.bim")
    GAMS=${gam_vals}

    ${params.gvamp_mpi_cmd} ${params.gvamp_mpi_ranks} ./${gvamp_exe} \
        --model linear \
        --run-mode infere \
        --bim-file "${target_meta.bfile_train}.bim" \
        --bed-file "${target_meta.bfile_train}.bed" \
        --phen-files "${pheno_train}" \
        --N "\${N_TR}" \
        --Mt "\${M_TR}" \
        --out-dir ./ \
        --out-name "tl_${tl_conf.ID}" \
        --iterations ${params.gvamp_iterations} \
        --num-mix-comp ${tl_conf.L} \
        --probs "${tl_conf.probs}" \
        --vars "${tl_conf.vars}" \
        --use-lmmse-damp 0 \
        --store-pvals 0 \
        --learn-vars 1 \
        --rho ${tl_conf.rho} \
        --gamw-init ${tl_conf.gamw} \
        --cs "${tl_conf.cs}" \
        --pip-thr ${tl_conf.pip_thr} \
        --seed ${tl_conf.seed} \
        --gamma-damp ${params.dial_gamma_damp} \
        --sublinear-var ${tl_conf.sublinear} \
        --use-tl-lmmse 1 \
        --tl-mask-missing 1 \
        --use-maf-tl 0 \
        --gamma-hyper 200 \
        --r-tl-file "${r1_csv}" \
        --gamma-tl "\${GAMS}" \
        &> "tl_${tl_conf.ID}_infere.log"

    ./${gvamp_exe} \
        --model linear \
        --run-mode test \
        --bed-file-test "${target_meta.bfile_tune}.bed" \
        --phen-files-test "${pheno_tune}" \
        --N-test "\${N_TU}" \
        --Mt-test "\${M_TU}" \
        --out-dir ./ \
        --out-name "tl_${tl_conf.ID}_val" \
        --estimate-file "tl_${tl_conf.ID}_it_1.bin" \
        --test-iter-range "1,${params.gvamp_iterations}" \
        &> "tl_${tl_conf.ID}_val.log"

    BEST_IT=\$(python3 -c '
import sys
flag=False
for line in open(sys.argv[1]):
    if flag:
        r=[float(x) for x in line.strip().split(",") if x.strip()]
        print(max(range(len(r)), key=r.__getitem__) + 1)
        break
    if "iter range" in line: flag=True
' "tl_${tl_conf.ID}_val.log")

    score_plink_iters.py \
        --specs "TL_grid5_${tl_conf.ID}=${target_meta.bfile_train}.bim=tl_${tl_conf.ID}_it_\${BEST_IT}.bin" \
        --bfile-tune "${target_meta.bfile_tune}" \
        --pheno-tune "${pheno_tune}" \
        --bfile-test "${target_meta.bfile_test}" \
        --pheno-test "${pheno_test}" \
        --plink2 '${params.plink2}' \
        --threads ${task.cpus} \
        --out-val "g5_it${tl_conf.ID}_val_preds.tsv" \
        --out-test "g5_it${tl_conf.ID}_test_preds.tsv"

    rm -f tl_${tl_conf.ID}_*.bin
    """

    stub:
    """
    printf "iter range = [1, 20]\\n0.05, 0.06,\\n" > "tl_${tl_conf.ID}_val.log"
    printf "FID\\tIID\\tPhenotype\\tTL_grid5_${tl_conf.ID}\\n1\\t1\\t0.1\\t0.02\\n" > "g5_it${tl_conf.ID}_val_preds.tsv"
    printf "FID\\tIID\\tPhenotype\\tTL_grid5_${tl_conf.ID}\\n1\\t1\\t0.1\\t0.02\\n" > "g5_it${tl_conf.ID}_test_preds.tsv"
    """
}

process SELECT_BEST_TL_INIT {
    label 'process_tiny'
    tag "${pop}"

    input:
    tuple val(pop), path(val_logs)

    output:
    tuple val(pop), path('best_tl_init.txt'), path('best_tl_init.json'), emit: best_init

    script:
    """
    select_best_gvamp.py best-tl-init \
        --pop "${pop}" \
        --indir . \
        --cids 7,8,9,10,11,12,13 \
        --outdir .
    """

    stub:
    """
    printf "10\\n" > best_tl_init.txt
    printf '{"selected":{"tl_conf_id":"10"}}\\n' > best_tl_init.json
    """
}

process GVAMP_TL_DIAL {
    label 'process_mpi'
    tag "${target_meta.pop}_${variant}"

    input:
    tuple val(target_meta), path(pheno_train), path(pheno_tune), path(pheno_test),
          val(variant), val(tl_conf_id), val(tl_conf),
          val(src_pops), path(r1_files, stageAs: 'r1_*'), path(maf_files, stageAs: 'maf_*'),
          path(gam_files, stageAs: 'gam_*'), path(beta_files, stageAs: 'beta_*')
    path gvamp_exe

    output:
    tuple val(target_meta.pop), val(variant),
          path("dial_${variant}_val_preds.tsv"),
          path("dial_${variant}_test_preds.tsv"),
          emit: dial_preds

    script:
    def spops = src_pops.join(',')
    def r1_csv = r1_files.collect { it.toString() }.join(',')
    def frq_csv = maf_files.collect { it.toString() }.join(',')
    def beta_csv = beta_files.collect { it.toString() }.join(',')
    """
    make_dial_pseudo_frq.py \
        --variant "${variant}" \
        --target-bim "${target_meta.bfile_train}.bim" \
        --source-pops "${spops}" \
        --source-frqs "${frq_csv}" \
        --source-r1s "${r1_csv}" \
        --source-betas "${beta_csv}" \
        --outdir pseudo_frq

    GMULT=\$(python3 -c "import json; print(json.load(open('pseudo_frq/meta_${variant}.json'))['gamma_mult'])")
    PSEUDO_SRCS=\$(python3 -c "import json; print(','.join(json.load(open('pseudo_frq/meta_${variant}.json'))['source_frqs']))")
    GAMS=\$(for g in ${gam_files}; do awk -v m="\${GMULT}" '{printf "%.6f\\n", \$1 * m}' "\$g"; done | paste -sd,)

    N_TR=\$(wc -l < "${target_meta.bfile_train}.fam")
    M_TR=\$(wc -l < "${target_meta.bfile_train}.bim")

    ${params.gvamp_mpi_cmd} ${params.gvamp_mpi_ranks} ./${gvamp_exe} \
        --model linear \
        --run-mode infere \
        --bim-file "${target_meta.bfile_train}.bim" \
        --bed-file "${target_meta.bfile_train}.bed" \
        --phen-files "${pheno_train}" \
        --N "\${N_TR}" \
        --Mt "\${M_TR}" \
        --out-dir ./ \
        --out-name "dial_${variant}" \
        --iterations ${params.gvamp_iterations} \
        --num-mix-comp ${tl_conf.L} \
        --probs "${tl_conf.probs}" \
        --vars "${tl_conf.vars}" \
        --use-lmmse-damp 0 \
        --store-pvals 0 \
        --learn-vars 1 \
        --rho ${tl_conf.rho} \
        --gamw-init ${tl_conf.gamw} \
        --cs "${tl_conf.cs}" \
        --pip-thr ${tl_conf.pip_thr} \
        --seed ${tl_conf.seed} \
        --gamma-damp ${params.dial_gamma_damp} \
        --sublinear-var ${tl_conf.sublinear} \
        --use-tl-lmmse 1 \
        --tl-mask-missing 1 \
        --use-maf-tl 1 \
        --gamma-hyper 1 \
        --r-tl-file "${r1_csv}" \
        --gamma-tl "\${GAMS}" \
        --maf-pop1-file pseudo_frq/target_pseudo.frq \
        --maf-pop2-file "\${PSEUDO_SRCS}" \
        &> "dial_${variant}_infere.log"

    SPECS=""
    for IT in \$(echo "${params.dial_scored_iters}" | tr ',' ' '); do
        BF="dial_${variant}_it_\${IT}.bin"
        [ -s "\${BF}" ] || continue
        SPEC_ENTRY="DIAL_${variant}_it\${IT}=${target_meta.bfile_train}.bim=\${BF}"
        SPECS="\${SPECS:+\${SPECS},}\${SPEC_ENTRY}"
    done

    score_plink_iters.py \
        --specs "\${SPECS}" \
        --bfile-tune "${target_meta.bfile_tune}" \
        --pheno-tune "${pheno_tune}" \
        --bfile-test "${target_meta.bfile_test}" \
        --pheno-test "${pheno_test}" \
        --plink2 '${params.plink2}' \
        --threads ${task.cpus} \
        --out-val "dial_${variant}_val_preds.tsv" \
        --out-test "dial_${variant}_test_preds.tsv"

    rm -f dial_${variant}_*.bin
    """

    stub:
    def cols = params.dial_scored_iters.split(',').collect { "DIAL_${variant}_it${it.trim()}" }.join('\t')
    def vals = params.dial_scored_iters.split(',').collect { "0.02" }.join('\t')
    """
    printf "FID\\tIID\\tPhenotype\\t${cols}\\n1\\t1\\t0.1\\t${vals}\\n" > "dial_${variant}_val_preds.tsv"
    printf "FID\\tIID\\tPhenotype\\t${cols}\\n1\\t1\\t0.1\\t${vals}\\n" > "dial_${variant}_test_preds.tsv"
    """
}

process SUPERSTACK_RIDGE {
    label 'process_low'
    tag "${pop}"
    publishDir "${params.outdir}/superstack/${pop}", mode: 'copy'

    input:
    tuple val(pop), path(val_tables, stageAs: 'val_*'), path(test_tables, stageAs: 'test_*')

    output:
    tuple val(pop), path("${pop}_superstack_test_prs.tsv"), emit: test_prs
    path "${pop}_superstack_weights.tsv", emit: weights
    path "${pop}_superstack_metrics.json", emit: metrics

    script:
    def vcsv = val_tables.collect { it.toString() }.join(',')
    def tcsv = test_tables.collect { it.toString() }.join(',')
    """
    fit_superstack_ridge.py \
        --pop "${pop}" \
        --pred-tables-val "${vcsv}" \
        --pred-tables-test "${tcsv}" \
        --out-prs "${pop}_superstack_test_prs.tsv" \
        --out-weights "${pop}_superstack_weights.tsv" \
        --out-metrics "${pop}_superstack_metrics.json"
    """

    stub:
    """
    printf "FID\\tIID\\tPhenotype\\tPRS\\n1\\t1\\t0.1\\t0.07\\n" > "${pop}_superstack_test_prs.tsv"
    printf "feature\\tstd_weight\\tmean\\tsd\\nDIAL_sigw_it8\\t0.5\\t0.0\\t1.0\\n" > "${pop}_superstack_weights.tsv"
    printf '{"pop":"%s","method":"SuperStack","test_r2":0.1}\\n' "${pop}" > "${pop}_superstack_metrics.json"
    """
}
