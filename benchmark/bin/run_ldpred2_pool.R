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
  make_option("--ncores", type = "integer", default = 4L),
  make_option("--outdir", type = "character")
)
opt <- parse_args(OptionParser(option_list = option_list))
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

read_phen <- function(path) {
  d <- fread(path, header = FALSE, data.table = FALSE)
  if (toupper(d[1, 1]) %in% c("FID", "#FID")) d <- d[-1, , drop = FALSE]
  setNames(as.numeric(d[[3]]), paste(d[[1]], d[[2]]))
}

score_plink <- function(plink2, bfile, score_file, out_pre, threads) {
  cmd <- sprintf("%s --threads %d --bfile %s --score %s 1 2 3 header-read cols=+scoresums,-scoreavgs --out %s >/dev/null 2>&1",
                 shQuote(plink2), threads, shQuote(bfile), shQuote(score_file), shQuote(out_pre))
  rc <- system(cmd)
  stopifnot(rc == 0L)
  s <- fread(paste0(out_pre, ".sscore"), data.table = FALSE)
  sc_col <- grep("_SUM$", names(s), value = TRUE)[1]
  setNames(as.numeric(s[[sc_col]]), paste(s[[1]], s[[2]]))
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

# Single-ancestry 6-version pool
pop <- opt$pop
map_ldref <- readRDS(file.path(opt$`ld-banded`, "MUSSEL", pop, "map/map_LDpred2.rds"))
map_ldref$rsid <- sub(":.*", "", map_ldref$rsid)
sum.raw <- fread2(opt$sumstats)
tun.bim <- fread2(paste0(opt$`bfile-tune`, ".bim"))
sum.raw <- sum.raw[sum.raw$rsid %in% tun.bim$V2, ]
sumstats <- sum.raw[, c("chr", "rsid", "a1", "a0", "beta", "beta_se", "n_eff")]
names(sumstats) <- c("chr", "rsid", "a0", "a1", "beta", "beta_se", "n_eff")
df_beta <- tidyr::drop_na(tibble::as_tibble(snp_match(sumstats, map_ldref, strand_flip = TRUE, join_by_pos = FALSE)))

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
  ldsc <- with(df_beta, snp_ldsc(res$ld, length(res$ld), chi2 = (beta / beta_se)^2, sample_size = n_eff, blocks = NULL))
  h2 <- max(1e-4, ifelse(is.na(ldsc[["h2"]]), 1e-4, ldsc[["h2"]]))
  if (is_auto) {
    set.seed(2023)
    multi <- snp_ldpred2_auto(res$corr, df_beta, h2_init = h2, vec_p_init = seq_log(1e-4, 0.2, 30),
                              allow_jump_sign = FALSE, shrink_corr = 0.95, use_MLE = FALSE, ncores = opt$ncores)
    ok <- sapply(multi, function(x) !is.null(x$beta_est) && !any(is.na(x$beta_est)) && max(abs(x$beta_est)) <= 5)
    beta <- if (any(ok)) rowMeans(do.call(cbind, lapply(multi[ok], `[[`, "beta_est"))) else rep(0, nrow(df_beta))
    return(list(beta = matrix(beta, ncol = 1), h2 = h2, p = mean(sapply(multi[ok], `[[`, "p_est"), na.rm = TRUE)))
  } else {
    p_seq <- signif(10^seq(-5, 0, length.out = 21), 2)
    h2_seq <- pmax(1e-4, round(h2 * c(0.3, 0.7, 1.0, 1.4), 4))
    prm <- expand.grid(p = p_seq, h2 = h2_seq, sparse = 0)
    set.seed(2023)
    bm <- snp_ldpred2_grid(res$corr, df_beta, prm, ncores = opt$ncores)
    bm[is.na(bm) | abs(bm) > 5] <- 0
    return(list(beta = bm, params = prm, h2 = h2))
  }
}

ph_tu <- read_phen(opt$`pheno-tune`)
ph_te <- read_phen(opt$`pheno-test`)
tmp_sc <- tempfile("sc_"); dir.create(tmp_sc, recursive = TRUE); on.exit(unlink(tmp_sc, recursive = TRUE), add = TRUE)

versions <- list(
  list(name = "banded_auto", root = opt$`ld-banded`, s = 1.0,  auto = TRUE),
  list(name = "banded_s100", root = opt$`ld-banded`, s = 1.0,  auto = FALSE),
  list(name = "banded_s095", root = opt$`ld-banded`, s = 0.95, auto = FALSE),
  list(name = "banded_s090", root = opt$`ld-banded`, s = 0.90, auto = FALSE),
  list(name = "blk_auto",    root = opt$`ld-blk`,    s = 1.0,  auto = TRUE),
  list(name = "blk_s100",    root = opt$`ld-blk`,    s = 1.0,  auto = FALSE)
)

best_r2 <- -1; best_beta <- NULL; best_ver <- NULL; best_p <- 0.01; best_h2 <- 0.1
for (v in versions) {
  out <- run_one_ver(v$root, v$s, v$auto)
  for (j in seq_len(ncol(out$beta))) {
    bvec <- out$beta[, j]
    if (all(bvec == 0)) next
    sf <- file.path(tmp_sc, sprintf("%s_%d.txt", v$name, j))
    write.table(data.frame(SNP = df_beta$rsid, A1 = df_beta$a1, BETA = bvec), sf, sep = "\t", row.names = FALSE, quote = FALSE)
    s_tu <- score_plink(opt$plink2, opt$`bfile-tune`, sf, file.path(tmp_sc, sprintf("%s_%d_tu", v$name, j)), opt$ncores)
    common <- intersect(names(ph_tu), names(s_tu))
    r2 <- cor(ph_tu[common], s_tu[common])^2
    if (is.finite(r2) && r2 > best_r2) {
      best_r2 <- r2; best_beta <- bvec; best_ver <- v$name
      if (!v$auto) { best_p <- out$params$p[j]; best_h2 <- out$params$h2[j] } else { best_p <- out$p; best_h2 <- out$h2 }
    }
  }
}

beta_df <- data.frame(chr = df_beta$chr, rsid = df_beta$rsid, a1 = df_beta$a1, a0 = df_beta$a0, beta = best_beta)
fwrite(beta_df, file.path(opt$outdir, sprintf("%s_LDpred2_beta.txt", pop)), sep = "\t")
fwrite(data.frame(p = best_p, H2 = best_h2, sparse = 0, version = best_ver, tuning_R2 = best_r2),
       file.path(opt$outdir, sprintf("%s_optim_params.txt", pop)), sep = "\t")

if (!is.null(opt$`bfile-test`) && opt$`bfile-test` != ".") {
  sf <- file.path(tmp_sc, "best_te.txt")
  write.table(data.frame(SNP = df_beta$rsid, A1 = df_beta$a1, BETA = best_beta), sf, sep = "\t", row.names = FALSE, quote = FALSE)
  s_te <- score_plink(opt$plink2, opt$`bfile-test`, sf, file.path(tmp_sc, "te_win"), opt$ncores)
  common <- intersect(names(ph_te), names(s_te))
  te_ids <- do.call(rbind, strsplit(common, " "))
  fwrite(data.frame(FID = te_ids[, 1], IID = te_ids[, 2], Phenotype = ph_te[common], PRS = s_te[common]),
         file.path(opt$outdir, sprintf("%s_ldpred2_test_prs.tsv", pop)), sep = "\t")
}
cat(sprintf("[%s] LDpred2 winner=%s tuning_R2=%.6f\n", pop, best_ver, best_r2))
