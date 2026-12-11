#!/usr/bin/env Rscript
# Patched wrapper around MUSSEL MUSS.R for per-chromosome multi-ancestry MCMC.
# Fixes upstream K=5, 100%-overlap subscript, allele-sign, and tempdir cache bugs
# without modifying any read-only external MUSSEL package directory.
Sys.umask("0077")
rm(list = ls())

suppressMessages({
  library(optparse)
  library(bigreadr)
  library(bigsnpr)
  library(bigsparser)
  library(stringr)
  library(Rcpp)
  library(RcppArmadillo)
  library(RcppTN)
  library(doMC)
  library(foreach)
  library(data.table)
  library(dplyr)
  library(Matrix)
  library(methods)
})

option_list <- list(
  make_option("--PATH_package", action = "store", default = NA, type = "character"),
  make_option("--PATH_LDref", action = "store", default = NA, type = "character"),
  make_option("--PATH_out", action = "store", default = NA, type = "character"),
  make_option("--FILE_sst", action = "store", default = NA, type = "character"),
  make_option("--pop", action = "store", default = NA, type = "character"),
  make_option("--LDpred2_params", action = "store", default = NA, type = "character"),
  make_option("--chrom", action = "store", default = NA, type = "integer"),
  make_option("--cors_additional", action = "store", default = NA, type = "character"),
  make_option("--ps_additional", action = "store", default = NA, type = "character"),
  make_option("--bfile_tuning", action = "store", default = NA, type = "character"),
  make_option("--verbose", action = "store", default = 1, type = "integer"),
  make_option("--cleanup", action = "store", default = TRUE, type = "logical"),
  make_option("--NCORES", action = "store", default = 5, type = "integer")
)
opt <- parse_args(OptionParser(option_list = option_list))
SYS_PRINT <- (opt$verbose != 2L)

NCORES <- opt$NCORES
races <- str_split(opt$pop, ",")[[1]]
K <- length(races)
sumdata_paths <- str_split(opt$FILE_sst, ",")[[1]]
ref_paths <- paste0(opt$PATH_LDref, "/", races, "/raw")
LD_paths <- paste0(opt$PATH_LDref, "/", races, "/LD")
map_paths <- paste0(opt$PATH_LDref, "/", races, "/map")
out_paths <- paste0(opt$PATH_out, "/", races)
chr <- opt$chrom
ldpred2_params_path <- str_split(opt$LDpred2_params, ",")[[1]]
bfile_tuning_vec <- str_split(opt$bfile_tuning, ",")[[1]]

stopifnot(length(sumdata_paths) == K, length(ldpred2_params_path) == K, length(bfile_tuning_vec) == K)
for (f in sumdata_paths) {
  if (!file.exists(f)) {
    stop("ERROR: input GWAS summary data file does not exist: ", f)
  }
}

cors_additional <- opt$cors_additional
if (!is.na(cors_additional)) {
  tem <- strsplit(cors_additional, split = ";")[[1]]
  cors_additional <- lapply(seq_along(tem), function(x) as.numeric(strsplit(tem[[x]], split = ",")[[1]]))
  validinput <- sum(sapply(seq_along(cors_additional), function(x) length(cors_additional[[x]]) == (K * (K - 1)) / 2))
  if (validinput != length(cors_additional)) stop("Error: wrong input format for --cors_additional")
}

ps_additional <- opt$ps_additional
if (!is.na(ps_additional)) {
  tem <- strsplit(ps_additional, split = ";")[[1]]
  ps_additional <- lapply(seq_along(tem), function(x) as.numeric(strsplit(tem[[x]], split = ",")[[1]]))
  validinput <- sum(sapply(seq_along(ps_additional), function(x) length(ps_additional[[x]]) == K))
  if (validinput != length(ps_additional)) stop("Error: wrong input format for --ps_additional")
}

dir.create(opt$PATH_out, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(opt$PATH_out, "tmp"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(opt$PATH_out, "tmp/MUSS_beta_in_all_settings_bychrom"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(opt$PATH_out, "MUSS"), recursive = TRUE, showWarnings = FALSE)

# Apply exact in-tempdir patches to read-only upstream MUSS.cpp & source-functions.R
replace_fixed_assert <- function(txt, target, replacement, min_hits = 1L) {
  hits <- lengths(regmatches(txt, gregexpr(target, txt, fixed = TRUE)))
  total_hits <- sum(hits)
  if (total_hits < min_hits) {
    stop(sprintf("Expected at least %d match(es) for patch target '%s', found %d", min_hits, target, total_hits))
  }
  gsub(target, replacement, txt, fixed = TRUE)
}

work_tmp <- tempfile("muss_patch_")
dir.create(work_tmp, recursive = TRUE, showWarnings = FALSE)

cpp_txt <- readLines(file.path(opt$PATH_package, "src/MUSS.cpp"), warn = FALSE)
cpp_txt <- replace_fixed_assert(cpp_txt, "+ f1011 + f1110 + f1100", "+ f1011 + f0111 + f1100", 1L)
cpp_txt <- replace_fixed_assert(cpp_txt, "R::dnorm(bh2,mu2,sqrt(sigmasq3),0)", "R::dnorm(bh2,mu2,sqrt(sigmasq2),0)", 3L)
hdrs <- list.files(file.path(opt$PATH_package, "src"), pattern = "\\.(h|hpp|ipp)$", full.names = TRUE)
stopifnot(length(hdrs) >= 1L, all(file.copy(hdrs, work_tmp, overwrite = TRUE)))
tmp_cpp <- file.path(work_tmp, "MUSS_patched.cpp")
writeLines(cpp_txt, tmp_cpp)
rcpp_cache <- file.path(work_tmp, "rcpp_cache")
dir.create(rcpp_cache, recursive = TRUE, showWarnings = FALSE)
sourceCpp(tmp_cpp, cacheDir = rcpp_cache)

src_txt <- readLines(file.path(opt$PATH_package, "R/source-functions.R"), warn = FALSE)
src_txt <- replace_fixed_assert(src_txt, "p235_010 = p_25_01 - p235_011;", "p235_010 = p_23_01 - p235_011;", 1L)
src_txt <- replace_fixed_assert(src_txt, "p245_010 = p_25_01 - p245_011;", "p245_010 = p_24_01 - p245_011;", 1L)
src_txt <- replace_fixed_assert(src_txt, "p345_010 = p_35_01 - p345_011;", "p345_010 = p_34_01 - p345_011;", 1L)
src_txt <- replace_fixed_assert(src_txt, "p1234_0000, sparse)", "p1234_0000, sparse[c(1,2,3,4)])", 1L)
src_txt <- replace_fixed_assert(src_txt, "p1235_0000, sparse)", "p1235_0000, sparse[c(1,2,3,5)])", 1L)
src_txt <- replace_fixed_assert(src_txt, "p1245_0000, sparse)", "p1245_0000, sparse[c(1,2,4,5)])", 1L)
src_txt <- replace_fixed_assert(src_txt, "p2345_0000, sparse)", "p2345_0000, sparse[c(2,3,4,5)])", 1L)
tmp_src <- file.path(work_tmp, "source-functions_patched.R")
writeLines(src_txt, tmp_src)
source(tmp_src)

# Override tuning.params.setup so AFR index is detected dynamically instead of hardcoding index 2
tuning.params.setup <- function(races, cors_additional) {
  cor_with_afr <- 0.75
  cor_wo_afr <- 0.9
  K_loc <- length(races)
  r12 <- c(0.7, 0.8, 0.9, 0.95)
  rs <- lapply(seq_along(r12), function(x) rep(r12[x], K_loc * (K_loc - 1) / 2))
  if (K_loc >= 2) {
    rs.unequal <- rep(cor_wo_afr, K_loc * (K_loc - 1) / 2)
    pair.indx <- matrix(unlist(sapply(1:(K_loc - 1), function(x) as.numeric(sapply((x + 1):K_loc, function(y) c(x, y))))), byrow = TRUE, ncol = 2)
    afr_pos <- which(toupper(races) == "AFR")
    if (length(afr_pos) == 0L) afr_pos <- 2L
    afr.indx <- sapply(seq_len(nrow(pair.indx)), function(x) any(afr_pos %in% pair.indx[x, ]))
    rs.unequal[afr.indx] <- cor_with_afr
    rs[[length(rs) + 1L]] <- rs.unequal
  }
  if (sum(is.na(cors_additional)) == 0L) {
    rs[(length(rs) + 1L):(length(rs) + length(cors_additional))] <- cors_additional
  }
  list(rs = rs)
}

if (opt$verbose >= 1L) cat("\n** Step 1: data preparation. **\n")

# Step 1.1: Load GWAS summary data, keep SNPs on chromosome `chr` and present in tuning .bim
sum.raw <- vector("list", K)
tun <- vector("list", K)
for (k in seq_len(K)) {
  sr <- bigreadr::fread2(sumdata_paths[k])
  sr <- sr[, c("rsid", "chr", "a1", "a0", "beta", "beta_se", "n_eff")]
  colnames(sr) <- c("SNP_ID", "CHR", "REF", "ALT", "BETA", "SE", "N") # REF=a1 (effect), ALT=a0 (other)
  sr <- sr %>% filter(CHR == chr)
  tb <- bigreadr::fread2(paste0(bfile_tuning_vec[k], ".bim"))
  tb <- tb %>% filter((!duplicated(V2)) & (V1 == chr))
  colnames(tb) <- c("chrom", "sid", "na", "pos", "nt1", "nt2")
  snps_k <- intersect(tb$sid, sr$SNP_ID)
  sum.raw[[k]] <- sr %>% filter(SNP_ID %in% snps_k)
  tun[[k]] <- tb %>% filter(sid %in% snps_k)
}

# Step 1.2: Delete SNPs with incompatible / ambiguous alleles across populations
snp.remove <- list()
l <- 1L
for (k1 in 1:(K - 1)) {
  for (k2 in (k1 + 1):K) {
    bim1 <- tun[[k1]]
    bim2 <- tun[[k2]]
    sharedsnp <- intersect(sum.raw[[k1]]$SNP_ID, sum.raw[[k2]]$SNP_ID)
    if (!length(sharedsnp)) {
      l <- l + 1L
      next
    }
    bim1 <- bim1 %>% filter(sid %in% sharedsnp)
    bim1$sid <- as.character(bim1$sid)
    bim1 <- bim1[, c("sid", "nt1", "nt2")]
    colnames(bim1)[1] <- "SNP_ID"

    bim2 <- bim2 %>% filter(sid %in% sharedsnp)
    bim2$sid <- as.character(bim2$sid)
    bim2 <- bim2[, c("sid", "nt1", "nt2")]
    colnames(bim2)[1] <- "SNP_ID"

    bim <- merge(bim1, bim2, by = "SNP_ID")
    rownames(bim) <- bim$SNP_ID
    bim <- bim[sharedsnp, , drop = FALSE]

    alleles <- apply(cbind(bim$nt1.x, bim$nt2.x, bim$nt1.y, bim$nt2.y), 1, paste, collapse = "")
    inds.ambiguous <- which(alleles %in% c("ACGT", "AGCT", "TCGA", "TGCA", "CATG", "CTAG", "GATC", "GTAC"))
    inds.ambiguous.keep <- which(alleles %in% c("ACTG", "AGTC", "TCAG", "TGAC", "CAGT", "CTGA", "GACT", "GTCA"))
    matched <- which((bim$nt1.x == bim$nt1.y) & (bim$nt2.x == bim$nt2.y))
    flipped <- which((bim$nt1.x == bim$nt2.y) & (bim$nt2.x == bim$nt1.y))
    keep_idx <- unique(c(inds.ambiguous, inds.ambiguous.keep, matched, flipped))
    snp.remove[[l]] <- if (length(keep_idx) > 0L) sharedsnp[-keep_idx] else sharedsnp
    l <- l + 1L
  }
}
snp.remove <- unique(unlist(snp.remove))
if (length(snp.remove) > 0L) {
  for (k in seq_len(K)) sum.raw[[k]] <- sum.raw[[k]] %>% filter(!(SNP_ID %in% snp.remove))
}

# Step 1.3: Match alleles between GWAS summary data and reference panel, summarize LD
summ <- snps.qc <- C.sfbm <- beta_inf <- NSNPS <- SNPS <- LD <- GENO <- INDX <- vector("list", K)
hsq <- numeric(K)

for (k in seq_len(K)) {
  LD_path <- LD_paths[k]
  map_path <- map_paths[k]

  map <- readRDS(paste0(map_path, "/map_MUSS_chr", chr, ".rds"))
  load(paste0(LD_path, "/standard_data/chr", chr, "_snps.RData"))
  load(paste0(LD_path, "/standard_data/chr", chr, "_LD.RData"))
  remove.indx <- which(sapply(seq_along(snps_list), function(x) length(snps_list[[x]])) == 0L)
  if (length(remove.indx) > 0L) {
    snps_list <- snps_list[-remove.indx]
    Nsnps <- Nsnps[-remove.indx]
  }
  snpslist <- unlist(snps_list)

  set.seed(2020)
  sumstats <- sum.raw[[k]][sum.raw[[k]]$CHR == chr, c("CHR", "SNP_ID", "REF", "ALT", "BETA", "SE", "N")]
  names(sumstats) <- c("chr", "rsid", "a0", "a1", "beta", "beta_se", "n_eff")
  rsid_int <- intersect(map$rsid, snpslist)
  sumstats <- sumstats[sumstats$rsid %in% rsid_int, , drop = FALSE]
  info_snp <- snp_match(sumstats, map, strand_flip = TRUE, join_by_pos = FALSE)
  rownames(info_snp) <- info_snp$rsid

  ind.chr <- which(info_snp$chr == chr)
  df_beta <- info_snp[ind.chr, c("beta", "beta_se", "n_eff")]

  remove.indx <- which(sapply(seq_along(LD_list), function(x) length(LD_list[[x]])) == 0L)
  if (length(remove.indx) > 0L) LD_list <- LD_list[-remove.indx]
  allele_folder <- paste0(LD_path, "/tmp/byblock/chr", chr, "/")
  allele_files <- list.files(allele_folder)
  allele_files <- allele_files[which(str_detect(allele_files, "\\.bim$"))]
  allele_list <- vector("list", length(allele_files))
  for (l in seq_along(allele_files)) {
    allele_list[[l]] <- bigreadr::fread2(paste0(allele_folder, allele_files[l]))
    rownames(allele_list[[l]]) <- allele_list[[l]][, 2]
  }

  snps_list0 <- snps_list
  snps_list <- vector("list", length(snps_list0))
  geno_list <- vector("list", length(snps_list0))
  for (l in seq_along(snps_list0)) {
    geno_list[[l]] <- character()
    if (!is.null(snps_list0[[l]])) {
      indx <- which(snps_list0[[l]] %in% rownames(df_beta))
      Nsnps[l] <- length(indx)
      snps_list[[l]] <- snps_list0[[l]][indx]
      LD_list[[l]] <- LD_list[[l]][indx, indx, drop = FALSE]
      temrsid <- snps_list[[l]]
      if (length(temrsid) > 0L) {
        for (l2 in seq_along(allele_files)) {
          te <- intersect(temrsid, allele_list[[l2]][, 2])
          if (length(te) > 0L) {
            geno_list[[l]] <- allele_list[[l2]][temrsid, , drop = FALSE]
            break
          }
        }
      }
      if (is.null(geno_list[[l]])) stop("Error: no SNP remaining after filtering in block ", l)
    }
  }

  df_beta0 <- df_beta
  df_beta0$indx <- seq_len(nrow(df_beta))
  indx <- list()
  xindx <- yindx <- entries <- numeric()
  for (l in seq_along(LD_list)) {
    if (length(snps_list[[l]]) > 0L) {
      indx[[l]] <- df_beta0[snps_list[[l]], "indx"]
      te <- expand.grid(x = indx[[l]], y = indx[[l]])
      xindx <- c(xindx, te$x)
      yindx <- c(yindx, te$y)
      entries <- c(entries, as.numeric(LD_list[[l]]))
      flipped <- which((info_snp[indx[[l]], "a0"] == geno_list[[l]][, 6]) &
                         (info_snp[indx[[l]], "a1"] == geno_list[[l]][, 5]))
      if (length(flipped) > 0L) {
        info_snp[indx[[l]][flipped], "a0"] <- geno_list[[l]][flipped, 5]
        info_snp[indx[[l]][flipped], "a1"] <- geno_list[[l]][flipped, 6]
        info_snp[indx[[l]][flipped], "beta"] <- -info_snp[indx[[l]][flipped], "beta"]
        df_beta[indx[[l]][flipped], "beta"] <- -df_beta[indx[[l]][flipped], "beta"]
      }
    }
  }
  corr0 <- sparseMatrix(i = xindx, j = yindx, x = entries, dims = c(nrow(df_beta), nrow(df_beta)))
  C.sfbm[[k]] <- bigsparser::as_SFBM(as(corr0, "dgCMatrix"))

  ldsc <- snp_ldsc2(corr0, df_beta)
  hsq[k] <- abs(ldsc[["h2"]])
  if (!is.finite(hsq[k]) || hsq[k] < 1e-4) hsq[k] <- 1e-4

  Ns_k <- info_snp$n_eff
  diag.add <- ncol(C.sfbm[[k]]) / (hsq[k] * Ns_k)
  beta_inf[[k]] <- bigsparser::sp_solve_sym(C.sfbm[[k]], info_snp$beta, add_to_diag = diag.add)

  summ[[k]] <- info_snp
  rownames(summ[[k]]) <- summ[[k]]$rsid
  snps.qc[[k]] <- summ[[k]]$rsid

  colnames(summ[[k]])[1:7] <- c("CHR", "SNP_ID", "REF", "ALT", "BETA", "SE", "N")
  summ[[k]] <- summ[[k]][, c("CHR", "SNP_ID", "REF", "ALT", "BETA", "SE", "N")]
  rm(corr0)
  NSNPS[[k]] <- Nsnps
  SNPS[[k]] <- snps_list
  LD[[k]] <- LD_list
  GENO[[k]] <- geno_list
  INDX[[k]] <- indx
  if (opt$verbose >= 1L) cat(paste0("\n** ", races[k], " LD information preparation completed. **\n"))
}
names(hsq) <- races
names(C.sfbm) <- paste0("C", seq_len(K), ".sfbm")
rm(sum.raw, sumstats)

# Standardize BETA and SE
for (k in seq_len(K)) {
  summ[[k]]$c <- summ[[k]]$SE * sqrt(summ[[k]]$N)
  summ[[k]]$Bh1 <- summ[[k]]$BETA / summ[[k]]$c
  summ[[k]]$SE <- summ[[k]]$SE / summ[[k]]$c
  rownames(summ[[k]]) <- summ[[k]]$SNP_ID
  colnames(summ[[k]])[which(colnames(summ[[k]]) == "Bh1")] <- paste0("Bh", k)
}

# Redefine SNP indices safely even when a cohort has 100% of union SNPs
snps <- unique(unlist(snps.qc))
snpinfo <- data.frame(rsid = as.character(snps), ind0 = seq_along(snps), stringsAsFactors = FALSE)
rownames(snpinfo) <- as.character(snpinfo$ind0)
temmat <- as.data.frame(matrix(0L, nrow = nrow(snpinfo), ncol = K))
colnames(temmat) <- paste0("ind", seq_len(K))
snpinfo <- cbind(snpinfo, temmat)

for (k in seq_len(K)) {
  snpinfo[[paste0("ind", k)]] <- as.integer(match(snpinfo$rsid, snps.qc[[k]], nomatch = 0L))
}

Ns <- sigmasq <- Mt <- tem <- Bh <- beta_init <- vector("list", K)
for (k in seq_len(K)) {
  Ns[[k]] <- summ[[k]]$N
  sigmasq[[k]] <- 1 / Ns[[k]]
  Mt[[k]] <- nrow(summ[[k]])
  tem[[k]] <- match(seq_len(Mt[[k]]), snpinfo[[paste0("ind", k)]])
  stopifnot(!anyNA(tem[[k]]))
  beta_init[[k]] <- beta_inf[[k]][snpinfo[tem[[k]], paste0("ind", k)]] / summ[[k]][snpinfo$rsid[tem[[k]]], "c"]
  Bh[[k]] <- summ[[k]][snpinfo$rsid[tem[[k]]], paste0("Bh", k)]
  names(Bh[[k]]) <- snpinfo$rsid[tem[[k]]]
}

indxinfo <- snp.index.def(tem)
M <- indxinfo$M
Mt <- indxinfo$Mt
snp.index <- indxinfo$snp.index
rm(indxinfo)

rsigns <- genetic.cor.signs(tem, snpinfo, ref_paths)
r.sign <- rsigns$r.sign
rm(rsigns)

# Step 1.4: Tuning parameter settings
optim_ldpred2_params <- lapply(seq_len(K), function(x) fread2(ldpred2_params_path[x]))
p_est <- sapply(seq_len(K), function(x) as.numeric(optim_ldpred2_params[[x]][1, "p0"]))
H2 <- sapply(seq_len(K), function(x) abs(hsq[races[x]]) * as.numeric(optim_ldpred2_params[[x]][1, "h20"]))
sparse <- sapply(seq_len(K), function(x) as.integer(optim_ldpred2_params[[x]][1, "sparse0"]))

rs <- tuning.params.setup(races, cors_additional)$rs
rs.dup <- duplicated(rs)
if (any(rs.dup)) rs <- rs[!rs.dup]

settings0 <- expand.grid(r.indx = seq_along(rs))
settings.p <- as.data.frame(rbind(p_est, t(sapply(seq_len(K), function(x) rep(p_est[x], K)))))
if (sum(is.na(ps_additional)) == 0L) {
  temp.p <- matrix(unlist(ps_additional), byrow = TRUE, ncol = K)
  colnames(temp.p) <- colnames(settings.p)
  settings.p <- rbind(settings.p, temp.p)
}
colnames(settings.p) <- paste0("p.causal", seq_len(K))
rownames(settings.p) <- NULL
settings <- do.call(rbind, lapply(seq_len(nrow(settings.p)), function(x) cbind(settings0, settings.p[rep(x, nrow(settings0)), , drop = FALSE])))
settings <- settings[!duplicated(settings), , drop = FALSE]

indmat <- as.matrix(snpinfo[, 3:(K + 2)])
snpinfo_rsid <- snpinfo$rsid
n.burnin <- 4e1 * K
niter <- 1e2 * K

if (opt$verbose >= 1L) cat(paste0("\n** Step 2. Running MUSS on chromosome ", chr, ". **\n"))
ncores <- min(NCORES, nrow(settings))
registerDoMC(ncores)

if (opt$verbose >= 1L) cat("\n** MCMC started under all parameter settings. **\n")
ff <- foreach(ss = seq_len(nrow(settings)), .combine = "c", .multicombine = TRUE) %dopar% {
  r <- rs[[settings[ss, "r.indx"]]]
  MUSSout <- MUSS(
    ss, chain = 1, n.burnin, niter, settings, r, r.sign,
    M, Mt, indmat, tem, beta_init, sigmasq, Bh, C.sfbm,
    H2, snp.index, sparse, snpinfo
  )
  list(MUSSout)
}

# Step 2.4: Save per-chromosome SNP effect sizes (use REF=a0/V5 effect allele as ALT col for downstream scoring)
for (k in seq_len(K)) {
  prs.file <- data.frame(SNP = summ[[k]]$SNP_ID, ALT = summ[[k]]$REF, stringsAsFactors = FALSE)
  for (ss in seq_len(nrow(settings))) {
    tempbeta <- ff[[ss]][[k]][rownames(summ[[k]])] * summ[[k]]$c
    tempbeta[is.na(tempbeta)] <- 0
    tempbeta[tempbeta > 5] <- 0
    tempbeta[tempbeta < -5] <- 0
    prs.file[, paste0("BETA", ss)] <- tempbeta
  }
  write.table(
    prs.file,
    file = file.path(opt$PATH_out, "tmp/MUSS_beta_in_all_settings_bychrom", paste0(races[k], "-chr", chr, ".txt")),
    col.names = TRUE, row.names = FALSE, quote = FALSE
  )
}
fwrite2(settings, file.path(opt$PATH_out, "tmp/MUSS_beta_in_all_settings_bychrom", paste0("settings_", chr, ".txt")),
        col.names = TRUE, sep = "\t", nThread = 1)
unlink(work_tmp, recursive = TRUE)

if (opt$verbose >= 1L) cat(paste0("\n** Completed! Estimated SNP effect sizes and tuning parameter settings saved for chromosome ", chr, " **\n"))
