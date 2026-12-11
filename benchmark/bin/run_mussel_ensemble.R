#!/usr/bin/env Rscript
# Combine MUSS per-chromosome outputs and fit target SuperLearner ensemble (MUSSEL).
# Fixes upstream MUSSEL_custom.R -phenos scoring leakage and target-vs-pop indexing.
Sys.umask("0077")
rm(list = ls())
suppressMessages(library(RISCA))
suppressMessages(library(optparse))
suppressMessages(library(bigreadr))
suppressMessages(library(bigsnpr))
suppressMessages(library(bigparallelr))
suppressMessages(library(bigmemory))
suppressMessages(library(stringr))
suppressMessages(library(caret))
suppressMessages(library(Rcpp))
suppressMessages(library(RcppArmadillo))
suppressMessages(library(RcppTN))
suppressMessages(library(inline))
suppressMessages(library(data.table))
suppressMessages(library(readr))
suppressMessages(library(MASS))
suppressMessages(library(reshape))
suppressMessages(library(genio))
suppressMessages(library(dplyr))
suppressMessages(library(Matrix))
suppressMessages(library(SuperLearner))

option_list <- list(
  make_option("--PATH_package", action = "store", default = NA, type = "character"),
  make_option("--PATH_out", action = "store", default = NA, type = "character"),
  make_option("--PATH_plink", action = "store", default = NA, type = "character"),
  make_option("--pop", action = "store", default = NA, type = "character"),
  make_option("--chrom", action = "store", default = "1-22", type = "character"),
  make_option("--SL_library", action = "store", default = "SL.glmnet,SL.ridge,SL.lm", type = "character"),
  make_option("--linear_score", action = "store", default = FALSE, type = "logical"),
  make_option("--target_pop", action = "store", default = NA, type = "character"),
  make_option("--trait_type", action = "store", default = "continuous", type = "character"),
  make_option("--bfile_tuning", action = "store", default = NA, type = "character"),
  make_option("--pheno_tuning", action = "store", default = NA, type = "character"),
  make_option("--covar_tuning", action = "store", default = NA, type = "character"),
  make_option("--testing", action = "store", default = TRUE, type = "logical"),
  make_option("--bfile_testing", action = "store", default = NA, type = "character"),
  make_option("--pheno_testing", action = "store", default = NA, type = "character"),
  make_option("--covar_testing", action = "store", default = NA, type = "character"),
  make_option("--verbose", action = "store", default = 1, type = "integer"),
  make_option("--NCORES", action = "store", default = 1, type = "integer")
)
opt <- parse_args(OptionParser(option_list = option_list))
SYS_PRINT <- (opt$verbose != 2)

NCORES <- opt$NCORES
races <- str_split(opt$pop, ",")[[1]]; K <- length(races)
target <- str_split(opt$target_pop, ",")[[1]]; K.target <- length(target)

opt$chrom <- gsub("-", ":", opt$chrom)
eval(parse(text = paste0("chrs = c(", opt$chrom, ")")))

trait_type <- opt$trait_type
bfile_tuning_vec <- str_split(opt$bfile_tuning, ",")[[1]]
pheno_tuning_vec <- if (is.na(opt$pheno_tuning)) rep(NA_character_, K.target) else str_split(opt$pheno_tuning, ",")[[1]]
covar_tuning_vec <- if (is.na(opt$covar_tuning)) rep(NA_character_, K.target) else str_split(opt$covar_tuning, ",")[[1]]
bfile_testing_vec <- if (is.na(opt$bfile_testing)) rep(NA_character_, K.target) else str_split(opt$bfile_testing, ",")[[1]]
pheno_testing_vec <- if (is.na(opt$pheno_testing)) rep(NA_character_, K.target) else str_split(opt$pheno_testing, ",")[[1]]
covar_testing_vec <- if (is.na(opt$covar_testing)) rep(NA_character_, K.target) else str_split(opt$covar_testing, ",")[[1]]

stopifnot(length(bfile_tuning_vec) == K.target)
files <- unlist(lapply(seq_len(K.target), function(m) paste0(bfile_tuning_vec[m], c(".bed", ".bim", ".fam"))))
if (!all(is.na(pheno_tuning_vec))) files <- c(files, pheno_tuning_vec[!is.na(pheno_tuning_vec)])
if (!all(is.na(covar_tuning_vec))) files <- c(files, covar_tuning_vec[!is.na(covar_tuning_vec)])
if (opt$testing) {
  stopifnot(length(bfile_testing_vec) == K.target)
  files <- c(files, unlist(lapply(seq_len(K.target), function(m) paste0(bfile_testing_vec[m], c(".bed", ".bim", ".fam")))))
  if (!all(is.na(pheno_testing_vec))) files <- c(files, pheno_testing_vec[!is.na(pheno_testing_vec)])
  if (!all(is.na(covar_testing_vec))) files <- c(files, covar_testing_vec[!is.na(covar_testing_vec)])
}
for (f in files) {
  if (!file.exists(f)) stop("ERROR: input file does not exist: ", f)
}

source(paste0(opt$PATH_package, "/R/source-functions.R"))

outputstatus <- sapply(seq_len(K), function(x) {
  sapply(chrs, function(y) {
    file.exists(paste0(opt$PATH_out, "/tmp/MUSS_beta_in_all_settings_bychrom/", races[x], "-chr", y, ".txt"))
  })
})
if (sum(outputstatus) < K * length(chrs)) {
  stop("Missing per-chromosome MUSS outputs for ", K * length(chrs) - sum(outputstatus), " (race, chr) pairs.")
}

settings <- bigreadr::fread2(paste0(opt$PATH_out, "/tmp/MUSS_beta_in_all_settings_bychrom/settings_", chrs[length(chrs)], ".txt"))
dir.create(file.path(opt$PATH_out, "MUSS"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(opt$PATH_out, "MUSSEL"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(opt$PATH_out, "tmp/PRS"), recursive = TRUE, showWarnings = FALSE)

data.table::setDTthreads(max(1L, as.integer(NCORES)))
allsnps <- character(0)
betafiles <- vector("list", K)
for (k in seq_len(K)) {
  race <- races[k]
  chr_list <- lapply(chrs, function(chr) {
    data.table::fread(
      paste0(opt$PATH_out, "/tmp/MUSS_beta_in_all_settings_bychrom/", race, "-chr", chr, ".txt"),
      showProgress = FALSE
    )
  })
  dt <- data.table::rbindlist(chr_list, use.names = TRUE)
  mat_k <- as.matrix(dt[, -c(1, 2), with = FALSE])
  nonzero <- rowSums(mat_k != 0, na.rm = TRUE) > 0L
  dt <- dt[nonzero]
  colnames(dt) <- c("rsid", "a1", paste0("score", seq_len(ncol(dt) - 2L)))
  allsnps <- union(allsnps, dt$rsid)
  betafiles[[k]] <- dt
  data.table::fwrite(dt, paste0(opt$PATH_out, "/MUSS/beta_file_", race, ".txt"), col.names = TRUE, sep = "\t")
  if (k == 1L) {
    data.table::fwrite(settings, paste0(opt$PATH_out, "/MUSS/beta_settings.txt"), col.names = TRUE, sep = "\t")
  }
  cat(sprintf("[MUSSEL] Merged %s: %d nonzero SNPs\n", race, nrow(dt)))
  flush.console()
}

nset <- nrow(settings)
scols <- paste0("score", seq_len(nset))
mat_all <- matrix(0.0, nrow = length(allsnps), ncol = K * nset)
a1_ref <- rep(NA_character_, length(allsnps))
seen <- rep(FALSE, length(allsnps))
tcols_all <- character(K * nset)
for (k in seq_len(K)) {
  bf <- betafiles[[k]]
  idx <- match(bf$rsid, allsnps)
  a1_k <- as.character(bf$a1)
  mat_k <- as.matrix(bf[, scols, with = FALSE])
  storage.mode(mat_k) <- "double"
  mat_k[is.na(mat_k)] <- 0.0
  new_mask <- !seen[idx]
  if (any(new_mask)) {
    a1_ref[idx[new_mask]] <- a1_k[new_mask]
    seen[idx[new_mask]] <- TRUE
  }
  flip_mask <- (!new_mask) & (a1_k != a1_ref[idx])
  if (any(flip_mask)) {
    mat_k[flip_mask, ] <- -mat_k[flip_mask, , drop = FALSE]
  }
  col_idx <- ((k - 1L) * nset + 1L):(k * nset)
  tcols_all[col_idx] <- paste0(scols, "_", races[k])
  mat_all[idx, col_idx] <- mat_k
  betafiles[k] <- list(NULL)
}
dt_all <- data.table::data.table(rsid = allsnps, a1 = a1_ref)
for (j in seq_along(tcols_all)) {
  data.table::set(dt_all, j = tcols_all[j], value = mat_all[, j])
}
rm(mat_all)
gc(FALSE)
data.table::fwrite(dt_all, paste0(opt$PATH_out, "/MUSS/beta_file_all.txt"), col.names = TRUE, sep = "\t")
rm(dt_all)
gc(FALSE)
cat(sprintf("[MUSSEL] Wrote beta_file_all.txt: %d SNPs x %d scores\n", length(allsnps), K * nset))
flush.console()

SL_library <- str_split(opt$SL_library, ",")[[1]]
settings <- fread2(paste0(opt$PATH_out, "/MUSS/beta_settings.txt"), sep = "\t")
nprs <- nrow(settings) * K

read_and_align_pheno <- function(bfile, pheno_path) {
  fam <- read.table(paste0(bfile, ".fam"), as.is = TRUE)
  if (!is.na(pheno_path) && pheno_path != "." && pheno_path != "NA") {
    pheno <- read.table(pheno_path, as.is = TRUE)
    m <- match(paste(fam[, 1], fam[, 2]), paste(pheno[, 1], pheno[, 2]))
    keep <- !is.na(m)
    pheno <- pheno[m[keep], , drop = FALSE]
  } else {
    pheno <- fam[, c(1, 2, 6), drop = FALSE]
  }
  pheno <- pheno[!is.na(pheno[, 3]), , drop = FALSE]
  pheno
}

score_all_cols <- function(plink2, bfile, beta_all, nprs, out_pre) {
  arg <- paste0(
    shQuote(plink2), " --threads ", max(1L, as.integer(NCORES)), " --bfile ", shQuote(bfile),
    " --score ", shQuote(beta_all), " header-read cols=+scoresums,-scoreavgs,-phenos --score-col-nums 3-", nprs + 2L,
    " --out ", shQuote(out_pre)
  )
  rc <- system(arg, ignore.stdout = SYS_PRINT, ignore.stderr = SYS_PRINT)
  stopifnot(rc == 0L)
  sc <- fread2(paste0(out_pre, ".sscore"))
  if ("PHENO1" %in% names(sc)) stop("FATAL: PHENO1 column present in plink2 sscore output")
  sc
}

for (mmm in seq_len(K.target)) {
  race <- target[mmm]
  bfile_tuning <- bfile_tuning_vec[mmm]
  pheno_tuning <- pheno_tuning_vec[mmm]
  bfile_testing <- bfile_testing_vec[mmm]
  pheno_testing <- pheno_testing_vec[mmm]

  pheno_tu <- read_and_align_pheno(bfile_tuning, pheno_tuning)
  sc_tu <- score_all_cols(opt$PATH_plink, bfile_tuning, file.path(opt$PATH_out, "MUSS/beta_file_all.txt"),
                          nprs, file.path(opt$PATH_out, "tmp/PRS", paste0("MUSS_tuning_", race)))
  m <- match(paste(pheno_tu[, 1], pheno_tu[, 2]), paste(sc_tu[, 1], sc_tu[, 2]))
  keep <- !is.na(m)
  pheno_tu <- pheno_tu[keep, , drop = FALSE]
  SCORE <- sc_tu[m[keep], -1:-4, drop = FALSE]
  stopifnot(ncol(SCORE) == nprs)
  colnames(SCORE) <- paste0("score", seq_len(ncol(SCORE)))

  score_sd <- apply(SCORE, 2, sd)
  score_drop <- which(is.na(score_sd) | score_sd == 0)
  if (length(score_drop) > 0L) SCORE <- SCORE[, -score_drop, drop = FALSE]

  set.seed(2020)
  cat(sprintf("[MUSSEL] Fitting SuperLearner for %s (n=%d, p=%d)\n", race, nrow(pheno_tu), ncol(SCORE)))
  flush.console()
  suppressWarnings(sl <- SuperLearner(Y = as.numeric(pheno_tu[, 3]), X = SCORE, family = gaussian(), SL.library = SL_library))
  save(sl, score_drop, file = paste0(opt$PATH_out, "/MUSSEL/superlearner_function_", race, ".RData"))

  ens_tu <- cbind(pheno_tu[, 1:2, drop = FALSE], ensemble_score = as.numeric(predict(sl, SCORE, onlySL = TRUE)[[1]]))
  fwrite2(ens_tu, paste0(opt$PATH_out, "/tmp/PRS/after_ensemble_tuning_", race, ".txt"), col.names = TRUE, sep = "\t", nThread = NCORES)
  R2_tu <- summary(lm(as.numeric(pheno_tu[, 3]) ~ ens_tu$ensemble_score))$r.square
  R2_res <- data.frame(tuning_R2 = R2_tu)
  fwrite2(R2_res, paste0(opt$PATH_out, "/MUSSEL/R2_", race, ".txt"), col.names = TRUE, sep = "\t", nThread = NCORES)

  if (opt$testing) {
    pheno_te <- read_and_align_pheno(bfile_testing, pheno_testing)
    sc_te <- score_all_cols(opt$PATH_plink, bfile_testing, file.path(opt$PATH_out, "MUSS/beta_file_all.txt"),
                            nprs, file.path(opt$PATH_out, "tmp/PRS", paste0("MUSS_testing_", race)))
    m2 <- match(paste(pheno_te[, 1], pheno_te[, 2]), paste(sc_te[, 1], sc_te[, 2]))
    keep2 <- !is.na(m2)
    pheno_te <- pheno_te[keep2, , drop = FALSE]
    SCORE_te <- sc_te[m2[keep2], -1:-4, drop = FALSE]
    stopifnot(ncol(SCORE_te) == nprs)
    colnames(SCORE_te) <- paste0("score", seq_len(ncol(SCORE_te)))
    if (length(score_drop) > 0L) SCORE_te <- SCORE_te[, -score_drop, drop = FALSE]

    ens_te <- cbind(pheno_te[, 1:2, drop = FALSE], ensemble_score = as.numeric(predict(sl, newdata = SCORE_te, onlySL = TRUE)[[1]]))
    fwrite2(ens_te, paste0(opt$PATH_out, "/tmp/PRS/after_ensemble_testing_", race, ".txt"), col.names = TRUE, sep = "\t", nThread = NCORES)
    R2_te <- summary(lm(as.numeric(pheno_te[, 3]) ~ ens_te$ensemble_score))$r.square
    R2_res <- cbind(R2_res, data.frame(testing_R2 = R2_te))
    fwrite2(R2_res, paste0(opt$PATH_out, "/MUSSEL/R2_", race, ".txt"), col.names = TRUE, sep = "\t", nThread = NCORES)
    cat(sprintf("[%s] MUSSEL ensemble tuning_R2=%.5f testing_R2=%.5f\n", race, R2_tu, R2_te))
    flush.console()
  }
}
