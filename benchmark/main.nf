nextflow.enable.dsl = 2

include { PARSE_SAMPLESHEET; PREP_COHORT; PREP_EXTERNAL_SUMSTATS } from './modules/prep_cohort'
include { BUILD_LD_LDPRED2_CHR; ASSEMBLE_LD_LDPRED2;
          BUILD_LD_MUSS_1K_CHR; ASSEMBLE_LD_MUSS_1K }                from './modules/build_ld'
include { COMPILE_GVAMP; GVAMP_BASE_CONFIG; SELECT_GVAMP_BASE;
          SCORE_BASE_FOR_TARGET; ALIGN_TL_SOURCE; GVAMP_TL_GRID5;
          SELECT_BEST_TL_INIT; GVAMP_TL_DIAL; SUPERSTACK_RIDGE }     from './modules/gvamp'
include { LDPRED2_POOL; WEIGHTED_LDPRED2 }                           from './modules/ldpred2'
include { PRSCSX_RUN_CHR; PRSCSX_TUNE_SCORE }                        from './modules/prscsx'
include { MUSS_RUN_CHR; MUSSEL_ENSEMBLE_AND_SCORE }                  from './modules/mussel'
include { EVALUATE_BENCHMARK }                                       from './modules/evaluate'

def parseChroms(def spec) {
    if (spec instanceof Collection) {
        return spec.collect { it as int }
    }
    def out = []
    spec.toString().split(',').each { part ->
        part = part.trim()
        if (part.contains('..')) {
            def bounds = part.split('\\.\\.')
            def lo = bounds[0].trim().toInteger()
            def hi = bounds[1].trim().toInteger()
            (lo..hi).each { out << it }
        } else if (part.contains('-')) {
            def bounds = part.split('-')
            def lo = bounds[0].trim().toInteger()
            def hi = bounds[1].trim().toInteger()
            (lo..hi).each { out << it }
        } else if (part) {
            out << part.toInteger()
        }
    }
    return out
}

workflow {
    if (!params.input) {
        error "ERROR: --input <samplesheet.csv> is required. See examples/ for templates."
    }

    def enabled_methods = params.methods.toLowerCase().split(',').collect { it.trim() }.findAll { it } as Set
    def ch_chroms = Channel.fromList(parseChroms(params.chroms))

    // 1. Validate & normalize cohorts
    ch_samplesheet = Channel.fromPath(params.input, checkIfExists: true)
    PARSE_SAMPLESHEET(ch_samplesheet)

    ch_rows = PARSE_SAMPLESHEET.out.cohorts_tsv
        .splitCsv(header: true, sep: '\t')

    ch_local_meta   = ch_rows.filter { it.role in ['target', 'source'] }
    ch_ext_meta     = ch_rows.filter { it.role == 'external_source' }
    ch_ext_sst_meta = ch_rows.filter { it.role == 'external_sumstats' }

    PREP_COHORT(ch_local_meta)
    PREP_EXTERNAL_SUMSTATS(ch_ext_sst_meta)
    // prepped: (meta, pheno_train, pheno_tune, pheno_test, train_frq, sst_mussel, sst_prscsx, neff_txt)
    ch_prepped      = PREP_COHORT.out.prepped
    ch_prepped_comp = ch_prepped.mix(PREP_EXTERNAL_SUMSTATS.out.prepped)
    ch_targets      = ch_prepped.filter { meta, _ptr, _ptu, _pte, _frq, _sm, _sp, _ne -> meta.role == 'target' }

    // Accumulate (pop, method, test_prs_file) tuples for final benchmark evaluation
    ch_eval_prs = Channel.empty()

    // =========================================================================
    // 2. Super-stack (G5+u3+u03+sigw_6it) -- 100% ancestry-agnostic, LD-free
    // =========================================================================
    if ('superstack' in enabled_methods) {
        COMPILE_GVAMP()
        ch_gvamp_exe = COMPILE_GVAMP.out.exe

        ch_base_confs = Channel.fromPath(params.gvamp_base_conf, checkIfExists: true)
            .splitCsv(header: true, sep: '\t')
        ch_tl_confs = Channel.fromPath(params.gvamp_tl_conf, checkIfExists: true)
            .splitCsv(header: true, sep: '\t')

        // Run 7 grid5 base configs for all local cohorts (targets + sources)
        ch_base_jobs = ch_prepped
            .map { meta, ptr, ptu, _pte, _frq, _sm, _sp, _ne -> tuple(meta, ptr, ptu) }
            .combine(ch_base_confs)
        GVAMP_BASE_CONFIG(ch_base_jobs, ch_gvamp_exe)

        // Group base outputs per cohort & export best bundle (+ federated tl_bundles/)
        ch_grouped_base = GVAMP_BASE_CONFIG.out.base_out
            .groupTuple(by: 0)
            .join(ch_prepped.map { meta, _ptr, _ptu, _pte, frq, _sm, _sp, _ne -> tuple(meta.pop, meta, frq) })
            .map { pop, infs, vals, betas, r1s, meta, frq ->
                tuple(meta, frq, infs, vals, betas.flatten(), r1s.flatten())
            }
        SELECT_GVAMP_BASE(ch_grouped_base)
        // bundle: (meta, best_r1, best_beta, gam1_txt, train_frq, summary_json)
        ch_local_bundles = SELECT_GVAMP_BASE.out.bundle

        // Score all local base predictors on each target
        ch_all_local_base = ch_local_bundles
            .map { meta, _r1, beta, _gam, _frq, _js ->
                tuple("${meta.pop}", "${meta.bfile_train}.bim", beta.toString(), beta)
            }
            .collect(flat: false)
            .map { items ->
                def specs = items.collect { pop, bim, bpath, _bf -> "Base_${pop}=${bim}=${bpath}" }
                def bins  = items.collect { _p, _bi, _bp, bf -> bf }
                tuple(specs, bins)
            }

        ch_score_base_in = ch_targets
            .combine(ch_all_local_base)
            .map { meta, _ptr, ptu, pte, _frq, _sm, _sp, _ne, specs, bins ->
                tuple(tuple(meta, ptu, pte, specs), bins)
            }
        SCORE_BASE_FOR_TARGET(
            ch_score_base_in.map { it[0] },
            ch_score_base_in.map { it[1] }
        )

        // Unified TL sources = local bundles + external_source rows
        ch_tl_sources_local = ch_local_bundles.map { meta, r1, beta, gam, frq, _js ->
            tuple(meta.pop, r1.toString(), gam.toString(), "${meta.bfile_train}.bim", frq.toString(), beta.toString())
        }
        ch_tl_sources_ext = ch_ext_meta.map { em ->
            tuple(em.pop, em.r1_file, em.gam1, em.bim_file, em.maf_file, em.beta_file)
        }
        ch_all_tl_sources = ch_tl_sources_local.mix(ch_tl_sources_ext)

        // Pair every target with all sources != target.pop and allele-align cleanly
        ch_target_source_pairs = ch_targets
            .map { meta, _ptr, _ptu, _pte, _frq, _sm, _sp, _ne -> meta }
            .combine(ch_all_tl_sources)
            .filter { tmeta, spop, _r1, _gam, _sbim, _maf, _beta -> tmeta.pop != spop }

        ALIGN_TL_SOURCE(ch_target_source_pairs)

        // Aggregate aligned sources per target population (sorted deterministically by source_pop)
        ch_aligned_by_target = ALIGN_TL_SOURCE.out.aligned
            .groupTuple(by: 0)
            .map { tpop, spops, r1s, mafs, gams, betas ->
                def order = (0..<spops.size()).toList().sort { a, b -> spops[a] <=> spops[b] }
                tuple(tpop,
                      order.collect { spops[it] },
                      order.collect { r1s[it] },
                      order.collect { mafs[it] },
                      order.collect { gams[it] },
                      order.collect { betas[it] })
            }

        // Standard grid5 TL across 7 initializations (tlinit 7..13)
        ch_tl_g5_in = ch_targets
            .map { meta, ptr, ptu, pte, _frq, _sm, _sp, _ne -> tuple(meta.pop, meta, ptr, ptu, pte) }
            .join(ch_aligned_by_target)
            .combine(ch_tl_confs)
            .map { _tpop, tmeta, ptr, ptu, pte, spops, r1s, mafs, gams, _betas, tl_conf ->
                tuple(tmeta, ptr, ptu, pte, tl_conf, spops, r1s, mafs, gams)
            }
        GVAMP_TL_GRID5(ch_tl_g5_in, ch_gvamp_exe)

        // Pick best_init among grid5 TL configs 7..13 per target
        SELECT_BEST_TL_INIT(
            GVAMP_TL_GRID5.out.tl_grid5_out
                .map { tpop, _tid, vlog, _vp, _tp -> tuple(tpop, vlog) }
                .groupTuple(by: 0)
        )

        // Launch 3 ancestry-agnostic dialled TL runs (u003, u0003, sigw) at best_init
        ch_best_conf_map = SELECT_BEST_TL_INIT.out.best_init
            .map { pop, txt, _js -> tuple(pop, txt.text.trim()) }
            .combine(ch_tl_confs)
            .filter { _pop, bid, conf -> conf.ID.toString() == bid.toString() }
            .map { pop, bid, conf -> tuple(pop, bid, conf) }

        ch_dial_in = ch_targets
            .map { meta, ptr, ptu, pte, _frq, _sm, _sp, _ne -> tuple(meta.pop, meta, ptr, ptu, pte) }
            .join(ch_best_conf_map)
            .join(ch_aligned_by_target)
            .combine(Channel.of('u003', 'u0003', 'sigw'))
            .map { _tpop, tmeta, ptr, ptu, pte, bid, bconf, spops, r1s, mafs, gams, betas, variant ->
                tuple(tmeta, ptr, ptu, pte, variant, bid, bconf, spops, r1s, mafs, gams, betas)
            }
        GVAMP_TL_DIAL(ch_dial_in, ch_gvamp_exe)

        // Merge all validation & test prediction tables per target (base + 7 grid5 TL + 3 dialled TL)
        ch_ss_val_g5 = GVAMP_TL_GRID5.out.tl_grid5_out.map { tpop, _tid, _vl, vp, _tp -> tuple(tpop, vp) }
        ch_ss_tst_g5 = GVAMP_TL_GRID5.out.tl_grid5_out.map { tpop, _tid, _vl, _vp, tp -> tuple(tpop, tp) }
        ch_ss_val_dl = GVAMP_TL_DIAL.out.dial_preds.map { tpop, _var, vp, _tp -> tuple(tpop, vp) }
        ch_ss_tst_dl = GVAMP_TL_DIAL.out.dial_preds.map { tpop, _var, _vp, tp -> tuple(tpop, tp) }
        ch_ss_val_bs = SCORE_BASE_FOR_TARGET.out.base_preds.map { tpop, vp, _tp -> tuple(tpop, vp) }
        ch_ss_tst_bs = SCORE_BASE_FOR_TARGET.out.base_preds.map { tpop, _vp, tp -> tuple(tpop, tp) }

        ch_ss_all_val = ch_ss_val_bs.mix(ch_ss_val_g5, ch_ss_val_dl).groupTuple(by: 0)
        ch_ss_all_tst = ch_ss_tst_bs.mix(ch_ss_tst_g5, ch_ss_tst_dl).groupTuple(by: 0)

        SUPERSTACK_RIDGE(ch_ss_all_val.join(ch_ss_all_tst))
        ch_eval_prs = ch_eval_prs.mix(
            SUPERSTACK_RIDGE.out.test_prs.map { pop, p -> tuple(pop, 'SuperStack', p) }
        )
    }

    // =========================================================================
    // 3. Optional External Competitors (LDpred2 v2, PRS-CSx v2, MUSS / MUSSEL)
    // =========================================================================
    if (('ldpred2' in enabled_methods) || ('mussel' in enabled_methods)) {
        if (params.ld_mode == 'discovery_1k') {
            BUILD_LD_LDPRED2_CHR(
                ch_prepped.map { meta, _ptr, _ptu, _pte, _frq, _sm, _sp, _ne -> meta }.combine(ch_chroms)
            )
            ASSEMBLE_LD_LDPRED2(
                BUILD_LD_LDPRED2_CHR.out.ld_chr
                    .groupTuple(by: 0)
                    .map { pop, _chrs, brds, bmaps, krds, kmaps -> tuple(pop, brds, bmaps, krds, kmaps) }
            )
            ch_ld_ldpred2 = ASSEMBLE_LD_LDPRED2.out.ld_panels
        } else {
            ch_ld_ldpred2 = ch_prepped_comp.map { meta, _ptr, _ptu, _pte, _frq, _sm, _sp, _ne ->
                def b_dir = (meta.ld_ref_ldpred2 != '.') ? meta.ld_ref_ldpred2 : (params.ldref_ldpred2_banded ?: '')
                def k_dir = (meta.ld_ref_ldpred2_blk != '.') ? meta.ld_ref_ldpred2_blk : (params.ldref_ldpred2_blk ?: b_dir)
                if (!b_dir) error "ERROR [${meta.pop}]: ld_mode=external with ldpred2/mussel requires ld_ref_ldpred2 or --ldref_ldpred2_banded"
                tuple(meta.pop, file(b_dir), file(k_dir))
            }
        }

        ch_l2_in = ch_prepped_comp
            .map { meta, _ptr, ptu, pte, _frq, sm, _sp, _ne -> tuple(meta.pop, meta, ptu, pte, sm) }
            .join(ch_ld_ldpred2)
            .map { _pop, meta, ptu, pte, sm, ld_b, ld_k -> tuple(meta, ptu, pte, sm, ld_b, ld_k) }
        LDPRED2_POOL(ch_l2_in)

        if ('ldpred2' in enabled_methods) {
            ch_all_l2_betas = LDPRED2_POOL.out.winner
                .map { _meta, beta, _opt -> beta }
                .collect()
            WEIGHTED_LDPRED2(
                ch_targets.map { meta, _ptr, ptu, pte, _frq, _sm, _sp, _ne -> tuple(meta, ptu, pte) }
                    .combine(ch_all_l2_betas.map { [it] })
            )
            ch_eval_prs = ch_eval_prs
                .mix(LDPRED2_POOL.out.test_prs.map { pop, p -> tuple(pop, 'LDpred2', p) })
                .mix(WEIGHTED_LDPRED2.out.test_prs.map { pop, p -> tuple(pop, 'Weighted_LDpred2', p) })
        }
    }

    if ('mussel' in enabled_methods) {
        if (params.ld_mode == 'discovery_1k') {
            BUILD_LD_MUSS_1K_CHR(
                ch_prepped.map { meta, _ptr, _ptu, _pte, _frq, _sm, _sp, _ne -> meta }.combine(ch_chroms)
            )
            ASSEMBLE_LD_MUSS_1K(
                BUILD_LD_MUSS_1K_CHR.out.muss_chr_dir.map { _p, _c, d -> d }.collect()
            )
            ch_ld_muss = ASSEMBLE_LD_MUSS_1K.out.ldref_muss
        } else {
            ch_ld_muss = params.ldref_muss ? Channel.fromPath(params.ldref_muss, checkIfExists: true)
                                           : error("ERROR: --ldref_muss is required for mussel when --ld_mode external")
        }

        ch_joint_muss = ch_prepped_comp
            .map { meta, _ptr, _ptu, _pte, _frq, sm, _sp, _ne -> tuple(meta.pop, meta, sm) }
            .join(LDPRED2_POOL.out.winner.map { meta, _b, opt -> tuple(meta.pop, opt) })
            .toSortedList { a, b -> a[0] <=> b[0] }
            .filter { it }
            .map { rows ->
                def fallback_bf = rows.find { it[1].bfile_tune != '.' }?.getAt(1)?.bfile_tune ?: '.'
                def bfile_tunes = rows.collect { r ->
                    if (r[1].bfile_tune != '.') return r[1].bfile_tune
                    if (r[1].bim_file != '.') return r[1].bim_file.replaceFirst(/\.bim$/, '')
                    return fallback_bf
                }
                tuple(rows.collect { it[0] }.join(','),
                      rows.collect { it[2] },
                      rows.collect { it[3] },
                      bfile_tunes.join(','))
            }

        MUSS_RUN_CHR(
            ch_chroms
                .combine(ch_joint_muss)
                .combine(ch_ld_muss)
        )

        ch_mussel_meta_all = ch_prepped_comp
            .toSortedList { a, b -> a[0].pop <=> b[0].pop }
            .filter { it }
        ch_mussel_tgts = ch_targets
            .toSortedList { a, b -> a[0].pop <=> b[0].pop }
            .filter { it }

        MUSSEL_ENSEMBLE_AND_SCORE(
            ch_mussel_meta_all.map { rows -> rows.collect { it[0].pop }.join(',') },
            ch_mussel_tgts.map { rows -> rows.collect { it[0] } },
            ch_mussel_tgts.map { rows -> rows.collect { it[2] } },
            ch_mussel_tgts.map { rows -> rows.collect { it[3] } },
            ch_mussel_tgts.map { rows -> rows.collect { it[0].bfile_tune }.join(',') },
            ch_mussel_tgts.map { rows -> rows.collect { it[2].toString() }.join(',') },
            ch_mussel_tgts.map { rows -> rows.collect { it[0].bfile_test }.join(',') },
            ch_mussel_tgts.map { rows -> rows.collect { it[3].toString() }.join(',') },
            MUSS_RUN_CHR.out.chr_betas.collect()
        )

        ch_eval_prs = ch_eval_prs
            .mix(MUSSEL_ENSEMBLE_AND_SCORE.out.muss_prs.flatten().map { f -> tuple(f.name.replace('_muss_only_test_prs.tsv', ''), 'MUSS', f) })
            .mix(MUSSEL_ENSEMBLE_AND_SCORE.out.wmuss_prs.flatten().map { f -> tuple(f.name.replace('_weighted_muss_test_prs.tsv', ''), 'Weighted_MUSS', f) })
            .mix(MUSSEL_ENSEMBLE_AND_SCORE.out.mussel_prs.flatten().map { f -> tuple(f.name.replace('_mussel_test_prs.tsv', ''), 'MUSSEL', f) })
    }

    if ('prscsx' in enabled_methods) {
        ch_phis = Channel.fromList(params.prscsx_phis.split(',').collect { it.trim() }.findAll { it })
        ch_csx_joint = ch_prepped_comp
            .toSortedList { a, b -> a[0].pop <=> b[0].pop }
            .filter { it }
            .map { rows ->
                def bim_pref = rows.find { it[0].bfile_tune != '.' }?.getAt(0)?.bfile_tune
                    ?: rows.find { it[0].bim_file != '.' }?.getAt(0)?.bim_file?.replaceFirst(/\.bim$/, '')
                tuple(rows.collect { it[0].pop }.join(','),
                      rows.collect { it[6] },
                      rows.collect { it[7].text.trim() }.join(','),
                      bim_pref)
            }
        PRSCSX_RUN_CHR(
            ch_phis.combine(ch_chroms).combine(ch_csx_joint)
        )
        PRSCSX_TUNE_SCORE(
            ch_targets.map { meta, _ptr, ptu, pte, _frq, _sm, _sp, _ne -> tuple(meta, ptu, pte) }
                .combine(ch_csx_joint.map { it[0] })
                .combine(PRSCSX_RUN_CHR.out.eff_files.collect().map { [it] })
        )
        ch_eval_prs = ch_eval_prs.mix(
            PRSCSX_TUNE_SCORE.out.test_prs.map { pop, p -> tuple(pop, 'PRS_CSx', p) }
        )
    }

    // =========================================================================
    // 4. Unified Evaluation & Plots
    // =========================================================================
    ch_eval_bundled = ch_eval_prs
        .toSortedList { a, b -> (a[0] + ':' + a[1]) <=> (b[0] + ':' + b[1]) }
        .filter { it }
        .map { items ->
            tuple(items.collect { "${it[0]}:${it[1]}:${it[2].name}" }, items.collect { it[2] })
        }
    EVALUATE_BENCHMARK(
        ch_eval_bundled.map { it[0] },
        ch_eval_bundled.map { it[1] }
    )
}
