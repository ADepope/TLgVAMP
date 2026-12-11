#!/usr/bin/env Rscript
# Run 6-version LDpred2 pool (banded_auto, banded_s095, banded_s090, banded_s100, blk_auto, blk_s100)
# for a single cohort, OR Weighted LDpred2 across multiple cohorts (--weighted TRUE).
Sys.umask("0077")
suppressMessages({
  library(optparse)
  library(bigsnpr)
  library(bigreadr)
  library(data.table)
  library(Matrix)
})

option_list <- list(
  make_option("--mode", type = "character", default = "single"),
  make_option("--pop", type = "character", default = NA),
  make_option("--mussel-pkg", type = "character", default = NA),
  make_option("--sumstats", type = "character", default = NA),
  make_option("--ld-banded", type = "character", default = NA),
  make_option("--ld-blk", type = "character", default = NA),
  make_option("--bfile-tune", type = "character", default = NA),
  make_option("--pheno-tune", type = "character", default = NA),
  make_option("--bfile-test", type = "character", default = NA),
  make_option("--pheno-test", type = "character", default = NA),
  make_option("--plink2", type = "character", default = "plink2"),
  make_option("--beta-files", type = "character", default = NA),
  make_option("--chroms", type = "character", default = "1..22"),
  make_option("--ncores", type = "integer", default = 4L),
  make_option("--outdir", type = "character")
)
opt <- parse_args(OptionParser(option_list = option_list))
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

parse_chroms <- function(spec) {
  out <- integer(0)
  for (part in trimws(strsplit(as.character(spec), ",")[[1]])) {
    if (!nzchar(part)) next
    if (grepl("\\.\\.", part)) {
      b <- as.integer(strsplit(part, "\\.\\.")[[1]])
      out <- c(out, seq.int(b[1], b[2]))
    } else if (grepl("-", part)) {
      b <- as.integer(strsplit(part, "-")[[1]])
      out <- c(out, seq.int(b[1], b[2]))
    } else {
      out <- c(out, as.integer(part))
    }
  }
  unique(out)
}

read_phen <- function(path) {
  d <- fread(path, header = FALSE, data.table = FALSE)
  if (toupper(d[1, 1]) %in% c("FID", "#FID")) d <- d[-1, , drop = FALSE]
  setNames(as.numeric(d[[3]]), paste(d[[1]], d[[2]]))
}

score_plink <- function(plink2, bfile, score_file, out_pre, threads) {
  cmd <- sprintf("%s --threads %d --bfile %s --score %s 1 2 3 header-read cols=+scoresums,-scoreavgs,-phenos --out %s >/dev/null 2>&1",
                 shQuote(plink2), threads, shQuote(bfile), shQuote(score_file), shQuote(out_pre))
  rc <- system(cmd)
  stopifnot(rc == 0L)
  s <- fread(paste0(out_pre, ".sscore"), data.table = FALSE)
  sc_cols <- setdiff(grep("_SUM$", names(s), value = TRUE), "NAMED_ALLELE_DOSAGE_SUM")
  stopifnot(length(sc_cols) >= 1L)
  sc_col <- sc_cols[length(sc_cols)]
  setNames(as.numeric(s[[sc_col]]), paste(s[[1]], s[[2]]))
}

score_plink_matrix <- function(plink2, bfile, score_file, n_cols, out_pre, threads) {
  if (n_cols == 1L) {
    cmd <- sprintf("%s --threads %d --bfile %s --score %s 1 2 3 header-read cols=+scoresums,-scoreavgs,-phenos --out %s >/dev/null 2>&1",
                   shQuote(plink2), threads, shQuote(bfile), shQuote(score_file), shQuote(out_pre))
  } else {
    cmd <- sprintf("%s --threads %d --bfile %s --score %s 1 2 header-read cols=+scoresums,-scoreavgs,-phenos --score-col-nums 3-%d --out %s >/dev/null 2>&1",
                   shQuote(plink2), threads, shQuote(bfile), shQuote(score_file), n_cols + 2L, shQuote(out_pre))
  }
  rc <- system(cmd)
  stopifnot(rc == 0L)
  s <- fread(paste0(out_pre, ".sscore"), data.table = FALSE)
  mat <- as.matrix(s[, -(1:4), drop = FALSE])
  stopifnot(ncol(mat) == n_cols)
  rownames(mat) <- paste(s[[1]], s[[2]])
  mat
}

if (opt$mode == "weighted") {
  betas <- strsplit(opt$`beta-files`, ",")[[1]]
  ph_tu <- read_phen(opt$`pheno-tune`)
  ph_te <- read_phen(opt$`pheno-test`)
  tmp <- tempfile("wld2_"); dir.create(tmp, recursive = TRUE); on.exit(unlink(tmp, recursive = TRUE), add = TRUE)

  d_tu <- data.frame(id = names(ph_tu), y = as.numeric(ph_tu), stringsAsFactors = FALSE)
  d_te <- data.frame(id = names(ph_te), y = as.numeric(ph_te), stringsAsFactors = FALSE)
  keep <- character(0)
  for (i in seq_along(betas)) {
    bf <- fread(betas[i], data.table = FALSE)
    sf <- file.path(tmp, sprintf("b%d.txt", i))
    write.table(data.frame(SNP = bf$rsid, A1 = bf$a1, BETA = bf$beta), sf, sep = "\t", row.names = FALSE, quote = FALSE)
    v_tu <- score_plink(opt$plink2, opt$`bfile-tune`, sf, file.path(tmp, sprintf("tu_%d", i)), opt$ncores)
    v_te <- score_plink(opt$plink2, opt$`bfile-test`, sf, file.path(tmp, sprintf("te_%d", i)), opt$ncores)
    cn <- paste0("p", i)
    d_tu[[cn]] <- v_tu[d_tu$id]
    d_te[[cn]] <- v_te[d_te$id]
    if (sd(d_tu[[cn]], na.rm = TRUE) > 0 && sd(d_te[[cn]], na.rm = TRUE) > 0) keep <- c(keep, cn)
  }
  d_tu <- d_tu[complete.cases(d_tu[, c("y", keep)]), , drop = FALSE]
  d_te <- d_te[complete.cases(d_te[, c("y", keep)]), , drop = FALSE]
  fit <- lm(as.formula(paste("y ~", paste(keep, collapse = " + "))), data = d_tu)
  pred_te <- predict(fit, newdata = d_te)
  te_ids <- do.call(rbind, strsplit(d_te$id, " "))
  out_prs <- data.frame(FID = te_ids[, 1], IID = te_ids[, 2], Phenotype = d_te$y, PRS = pred_te)
  fwrite(out_prs, file.path(opt$outdir, sprintf("%s_weighted_ldpred2_test_prs.tsv", opt$pop)), sep = "\t")
  cat(sprintf("[%s] Weighted LDpred2 test R2=%.6f\n", opt$pop, cor(d_te$y, pred_te)^2))
  quit(save = "no")
}

# Single-ancestry 6-version pool (or LDpred2-auto when bfile-tune is '.')
pop <- opt$pop
target_chrs <- parse_chroms(opt$chroms)
has_tune <- (!is.null(opt$`bfile-tune`) && !is.na(opt$`bfile-tune`) && opt$`bfile-tune` != ".")
map_ldref <- readRDS(file.path(opt$`ld-banded`, "MUSSEL", pop, "map/map_LDpred2.rds"))
map_ldref$rsid <- sub(":.*", "", map_ldref$rsid)
sum.raw <- fread2(opt$sumstats)
sum.raw <- sum.raw[sum.raw$chr %in% target_chrs, ]
if (has_tune) {
  tun.bim <- fread2(paste0(opt$`bfile-tune`, ".bim"))
  sum.raw <- sum.raw[sum.raw$rsid %in% tun.bim$V2, ]
}
sumstats <- sum.raw[, c("chr", "rsid", "a1", "a0", "beta", "beta_se", "n_eff")]
names(sumstats) <- c("chr", "rsid", "a1", "a0", "beta", "beta_se", "n_eff")
df_beta <- tidyr::drop_na(tibble::as_tibble(snp_match(sumstats, map_ldref, strand_flip = TRUE, join_by_pos = FALSE)))
df_beta <- df_beta[order(df_beta$chr, df_beta$pos), ]

build_sfbm <- function(precal_dir, td_dir, shrink_val = 1.0, compute_ld = FALSE) {
  dir.create(td_dir, recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(tmpdir = td_dir)
  ld <- if (compute_ld) numeric(0) else NULL
  corr <- NULL
  for (chr in sort(unique(df_beta$chr))) {
    ind.chr <- which(df_beta$chr == chr)
    ind.chr2 <- df_beta$`_NUM_ID_`[ind.chr]
    ind.chr3 <- match(ind.chr2, which(map_ldref$chr == chr))
    corr0 <- readRDS(file.path(precal_dir, paste0("LD_ref_chr", chr, ".rds")))[ind.chr3, ind.chr3]
    if (!is.null(corr0@uplo) && corr0@uplo != "U") corr0 <- Matrix::forceSymmetric(corr0, uplo = "U")
    if (compute_ld) ld <- c(ld, Matrix::colSums(corr0^2))
    if (shrink_val < 1.0) {
      dg <- Matrix::diag(corr0); corr0 <- corr0 * shrink_val; Matrix::diag(corr0) <- dg
    }
    corr <- if (is.null(corr)) as_SFBM(corr0, tmp, compact = TRUE) else { corr$add_columns(corr0, nrow(corr)); corr }
  }
  list(corr = corr, ld = ld)
}

run_one_ver <- function(ld_root, shrink_val, is_auto) {
  precal <- file.path(ld_root, "MUSSEL_1KG_LD", pop, "precalLD")
  td <- tempfile("sfbm_"); on.exit(unlink(td, recursive = TRUE), add = TRUE)
  res <- build_sfbm(precal, td, shrink_val = shrink_val, compute_ld = TRUE)
  ldsc <- tryCatch(
    with(df_beta, snp_ldsc(res$ld, length(res$ld), chi2 = (beta / beta_se)^2, sample_size = n_eff, blocks = NULL)),
    error = function(e) tryCatch(
      with(df_beta, snp_ldsc(res$ld, length(res$ld), chi2 = (beta / beta_se)^2, sample_size = n_eff, blocks = NULL, ncores = 1, intercept = 1)),
      error = function(e2) c(h2 = 0.2)
    )
  )
  h2 <- min(1.0, max(1e-3, ifelse(is.na(ldsc[["h2"]]), 0.2, ldsc[["h2"]])))
  if (is_auto) {
    set.seed(2023)
    multi <- snp_ldpred2_auto(res$corr, df_beta, h2_init = h2, vec_p_init = seq_log(1e-4, 0.2, 30),
                              allow_jump_sign = FALSE, shrink_corr = 0.95, use_MLE = FALSE, ncores = opt$ncores)
    ok <- sapply(multi, function(x) !is.null(x$beta_est) && !any(is.na(x$beta_est)) && max(abs(x$beta_est)) <= 5)
    beta <- if (any(ok)) rowMeans(do.call(cbind, lapply(multi[ok], `[[`, "beta_est"))) else rep(0, nrow(df_beta))
    p_auto <- if (any(ok)) mean(sapply(multi[ok], `[[`, "p_est"), na.rm = TRUE) else 0.01
    if (!is.finite(p_auto) || p_auto <= 0) p_auto <- 0.01
    h2_auto <- if (any(ok)) mean(sapply(multi[ok], `[[`, "h2_est"), na.rm = TRUE) else h2
    if (!is.finite(h2_auto) || h2_auto <= 0) h2_auto <- h2
    return(list(beta = matrix(beta, ncol = 1), params = data.frame(p = p_auto, h2_mult = 1.0, h2 = h2_auto), h2 = h2_auto, p = p_auto))
  } else {
    p_seq <- signif(10^seq(-5, 0, length.out = 21), 2)
    mult_seq <- c(0.3, 0.7, 1.0, 1.4)
    prm <- expand.grid(p = p_seq, h2_mult = mult_seq, sparse = 0)
    prm$h2 <- pmax(1e-4, round(h2 * prm$h2_mult, 4))
    set.seed(2023)
    bm <- snp_ldpred2_grid(res$corr, df_beta, prm[, c("p", "h2", "sparse")], ncores = opt$ncores)
    bm[is.na(bm) | abs(bm) > 5] <- 0
    return(list(beta = bm, params = prm, h2 = h2))
  }
}

tmp_sc <- tempfile("sc_"); dir.create(tmp_sc, recursive = TRUE); on.exit(unlink(tmp_sc, recursive = TRUE), add = TRUE)

if (!has_tune) {
  best_r2 <- NA_real_; best_beta <- NULL; best_ver <- NULL; best_p <- 0.01; best_h2_mult <- 1.0; best_h2 <- 0.1
  for (v in list(list(name = "blk_auto", root = opt$`ld-blk`), list(name = "banded_auto", root = opt$`ld-banded`))) {
    out <- run_one_ver(v$root, 1.0, TRUE)
    bvec <- out$beta[, 1]
    if (any(bvec != 0)) {
      best_beta <- bvec; best_ver <- v$name; best_p <- out$p; best_h2 <- out$h2; best_h2_mult <- 1.0
      break
    }
  }
  if (is.null(best_beta)) {
    best_beta <- rep(0, nrow(df_beta)); best_ver <- "auto_zero"
  }
} else {
  ph_tu <- read_phen(opt$`pheno-tune`)
  ph_te <- read_phen(opt$`pheno-test`)
  versions <- list(
    list(name = "banded_auto", root = opt$`ld-banded`, s = 1.0,  auto = TRUE),
    list(name = "banded_s100", root = opt$`ld-banded`, s = 1.0,  auto = FALSE),
    list(name = "banded_s095", root = opt$`ld-banded`, s = 0.95, auto = FALSE),
    list(name = "banded_s090", root = opt$`ld-banded`, s = 0.90, auto = FALSE),
    list(name = "blk_auto",    root = opt$`ld-blk`,    s = 1.0,  auto = TRUE),
    list(name = "blk_s100",    root = opt$`ld-blk`,    s = 1.0,  auto = FALSE)
  )

  best_r2 <- -1; best_beta <- NULL; best_ver <- NULL; best_p <- 0.01; best_h2_mult <- 1.0; best_h2 <- 0.1
  for (v in versions) {
    out <- run_one_ver(v$root, v$s, v$auto)
    keep_cols <- which(apply(out$beta, 2, function(col) any(col != 0)))
    if (!length(keep_cols)) next
    bm_keep <- out$beta[, keep_cols, drop = FALSE]
    sc_df <- data.frame(SNP = df_beta$rsid, A1 = df_beta$a1, bm_keep, check.names = FALSE)
    colnames(sc_df)[-(1:2)] <- paste0("b", seq_along(keep_cols))
    sf <- file.path(tmp_sc, sprintf("%s_mat.txt", v$name))
    fwrite(sc_df, sf, sep = "\t")
    mat_tu <- score_plink_matrix(opt$plink2, opt$`bfile-tune`, sf, length(keep_cols), file.path(tmp_sc, sprintf("%s_tu", v$name)), opt$ncores)
    common <- intersect(names(ph_tu), rownames(mat_tu))
    y_c <- ph_tu[common]
    ok_y <- is.finite(y_c)
    y_c <- y_c[ok_y]; common <- common[ok_y]
    for (jj in seq_along(keep_cols)) {
      j <- keep_cols[jj]
      pvec <- mat_tu[common, jj]
      if (sd(pvec, na.rm = TRUE) == 0) next
      r2 <- cor(y_c, pvec)^2
      if (is.finite(r2) && r2 > best_r2) {
        best_r2 <- r2; best_beta <- out$beta[, j]; best_ver <- v$name
        if (!v$auto) {
          best_p <- out$params$p[j]; best_h2_mult <- out$params$h2_mult[j]; best_h2 <- out$params$h2[j]
        } else {
          best_p <- out$p; best_h2_mult <- 1.0; best_h2 <- out$h2
        }
      }
    }
  }
}

beta_df <- data.frame(chr = df_beta$chr, rsid = df_beta$rsid, a1 = df_beta$a1, a0 = df_beta$a0, beta = best_beta)
fwrite(beta_df, file.path(opt$outdir, sprintf("%s_LDpred2_beta.txt", pop)), sep = "\t")
fwrite(data.frame(p0 = best_p, h20 = best_h2_mult, sparse0 = 0, p = best_p, H2 = best_h2, sparse = 0, version = best_ver, tuning_R2 = best_r2),
       file.path(opt$outdir, sprintf("%s_optim_params.txt", pop)), sep = "\t")

if (!is.null(opt$`bfile-test`) && !is.na(opt$`bfile-test`) && opt$`bfile-test` != ".") {
  sf <- file.path(tmp_sc, "best_te.txt")
  write.table(data.frame(SNP = df_beta$rsid, A1 = df_beta$a1, BETA = best_beta), sf, sep = "\t", row.names = FALSE, quote = FALSE)
  s_te <- score_plink(opt$plink2, opt$`bfile-test`, sf, file.path(tmp_sc, "te_win"), opt$ncores)
  common <- intersect(names(ph_te), names(s_te))
  te_ids <- do.call(rbind, strsplit(common, " "))
  fwrite(data.frame(FID = te_ids[, 1], IID = te_ids[, 2], Phenotype = ph_te[common], PRS = s_te[common]),
         file.path(opt$outdir, sprintf("%s_ldpred2_test_prs.tsv", pop)), sep = "\t")
}
cat(sprintf("[%s] LDpred2 winner=%s p0=%g h20=%g tuning_R2=%s\n", pop, best_ver, best_p, best_h2_mult, as.character(best_r2)))
