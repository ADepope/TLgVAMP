process BUILD_LD_LDPRED2_CHR {
    label 'process_high'
    tag "${meta.pop}_chr${chr}"

    input:
    tuple val(meta), val(chr)

    output:
    tuple val(meta.pop), val(chr),
          path("banded/MUSSEL_1KG_LD/${meta.pop}/precalLD/LD_ref_chr${chr}.rds"),
          path("banded/MUSSEL/${meta.pop}/map/pieces/chr${chr}.rds"),
          path("blk/MUSSEL_1KG_LD/${meta.pop}/precalLD/LD_ref_chr${chr}.rds"),
          path("blk/MUSSEL/${meta.pop}/map/pieces/chr${chr}.rds"),
          emit: ld_chr

    script:
    """
    build_ld_ldpred2_blk.R \
        --bfile "${meta.bfile_tune}" \
        --pop "${meta.pop}" \
        --chr ${chr} \
        --ncores ${task.cpus} \
        --out-banded banded \
        --out-blk blk
    """

    stub:
    """
    mkdir -p banded/MUSSEL_1KG_LD/${meta.pop}/precalLD banded/MUSSEL/${meta.pop}/map/pieces \
             blk/MUSSEL_1KG_LD/${meta.pop}/precalLD blk/MUSSEL/${meta.pop}/map/pieces
    touch banded/MUSSEL_1KG_LD/${meta.pop}/precalLD/LD_ref_chr${chr}.rds \
          banded/MUSSEL/${meta.pop}/map/pieces/chr${chr}.rds \
          blk/MUSSEL_1KG_LD/${meta.pop}/precalLD/LD_ref_chr${chr}.rds \
          blk/MUSSEL/${meta.pop}/map/pieces/chr${chr}.rds
    """
}

process ASSEMBLE_LD_LDPRED2 {
    label 'process_low'
    tag "${pop}"

    input:
    tuple val(pop),
          path(banded_rds, stageAs: 'banded_rds/*'),
          path(banded_maps, stageAs: 'banded_maps/*'),
          path(blk_rds, stageAs: 'blk_rds/*'),
          path(blk_maps, stageAs: 'blk_maps/*')

    output:
    tuple val(pop), path("ld_banded"), path("ld_blk"), emit: ld_panels

    script:
    """
    mkdir -p ld_banded/MUSSEL_1KG_LD/${pop}/precalLD ld_banded/MUSSEL/${pop}/map \
             ld_blk/MUSSEL_1KG_LD/${pop}/precalLD ld_blk/MUSSEL/${pop}/map
    cp -L banded_rds/* ld_banded/MUSSEL_1KG_LD/${pop}/precalLD/
    cp -L blk_rds/*    ld_blk/MUSSEL_1KG_LD/${pop}/precalLD/
    Rscript - <<'RS'
    bfiles <- sort(list.files("banded_maps", full.names = TRUE))
    kfiles <- sort(list.files("blk_maps", full.names = TRUE))
    mb <- do.call(rbind, lapply(bfiles, readRDS))
    mk <- do.call(rbind, lapply(kfiles, readRDS))
    mb <- mb[order(mb\$chr, mb\$pos), ]
    mk <- mk[order(mk\$chr, mk\$pos), ]
    saveRDS(mb, "ld_banded/MUSSEL/${pop}/map/map_LDpred2.rds")
    saveRDS(mk, "ld_blk/MUSSEL/${pop}/map/map_LDpred2.rds")
    RS
    """

    stub:
    """
    mkdir -p ld_banded/MUSSEL_1KG_LD/${pop}/precalLD ld_banded/MUSSEL/${pop}/map \
             ld_blk/MUSSEL_1KG_LD/${pop}/precalLD ld_blk/MUSSEL/${pop}/map
    touch ld_banded/MUSSEL/${pop}/map/map_LDpred2.rds ld_blk/MUSSEL/${pop}/map/map_LDpred2.rds
    """
}

process BUILD_LD_MUSS_1K_CHR {
    label 'process_high'
    tag "${meta.pop}_chr${chr}"

    input:
    tuple val(meta), val(chr)

    output:
    tuple val(meta.pop), val(chr), path("muss_1k/MUSSEL_1KG_LD"), emit: muss_chr_dir

    script:
    def bpop = (meta.berisa_pop && meta.berisa_pop != '.') ? meta.berisa_pop : 'EUR'
    def pkg  = params.mussel_pkg ?: ''
    """
    if [ -z "${pkg}" ]; then echo "ERROR: --mussel_pkg is required to build Berisa MUSS 1k LD"; exit 1; fi
    build_ld_muss_1k.R \
        --bfile "${meta.bfile_train}" \
        --berisa-bed "${pkg}/data/Berisa.${bpop}.hg19.bed" \
        --pop "${meta.pop}" \
        --chr ${chr} \
        --n-sub ${params.muss_ld_n} \
        --seed ${params.muss_ld_seed} \
        --ncores ${task.cpus} \
        --outdir muss_1k
    """

    stub:
    """
    mkdir -p muss_1k/MUSSEL_1KG_LD/${meta.pop}/LD/standard_data muss_1k/MUSSEL_1KG_LD/${meta.pop}/map muss_1k/MUSSEL_1KG_LD/${meta.pop}/raw
    touch muss_1k/MUSSEL_1KG_LD/${meta.pop}/LD/standard_data/chr${chr}_LD.RData
    """
}

process ASSEMBLE_LD_MUSS_1K {
    label 'process_low'

    input:
    path chr_dirs, stageAs: 'part_*'

    output:
    path 'MUSSEL_1KG_LD', emit: ldref_muss

    script:
    """
    mkdir -p MUSSEL_1KG_LD
    for d in part_*; do
        cp -aL "\$d"/* MUSSEL_1KG_LD/
    done
    """

    stub:
    """
    mkdir -p MUSSEL_1KG_LD
    """
}
