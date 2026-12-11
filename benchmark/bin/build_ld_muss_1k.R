#!/usr/bin/env Rscript
# Build paper-exact MUSS discovery LD reference: N=1000 random subsample + Berisa blocks + findCorrelation(0.999999).
Sys.umask("0077")
suppressMessages({
  library(optparse)
  library(bigsnpr)
  library(bigstatsr)
  library(data.table)
  library(caret)
})

option_list <- list(
  make_option("--bfile", type = "character"),
  make_option("--berisa-bed", type = "character"),
  make_option("--pop", type = "character"),
  make_option("--chr", type = "integer"),
  make_option("--n-sub", type = "integer", default = 1000L),
  make_option("--seed", type = "integer", default = 42L),
  make_option("--ncores", type = "integer", default = 4L),
  make_option("--outdir", type = "character")
)
opt <- parse_args(OptionParser(option_list = option_list))
stopifnot(!is.null(opt$bfile), !is.null(opt$`berisa-bed`), !is.null(opt$pop),
          !is.null(opt$chr), !is.null(opt$outdir))

pop <- opt$pop
chr <- opt$chr
out_root <- file.path(opt$outdir, "MUSSEL_1KG_LD", pop)
byblock_dir <- file.path(out_root, "LD/tmp/byblock", paste0("chr", chr))
for (d in c(file.path(out_root, "LD/standard_data"), byblock_dir,
            file.path(out_root, "map"), file.path(out_root, "raw"))) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

bim_all <- fread(paste0(opt$bfile, ".bim"), header = FALSE, data.table = FALSE)
fam_all <- fread(paste0(opt$bfile, ".fam"), header = FALSE, data.table = FALSE)
n_sub <- min(as.integer(opt$`n-sub`), nrow(fam_all))
set.seed(opt$seed)
ind_row <- sort(sample.int(nrow(fam_all), n_sub))

rs_clean <- sub(":.*", "", bim_all$V2)
chr_mask <- (bim_all$V1 == chr) & (bim_all$V5 != "X") & (bim_all$V6 != "X") & !duplicated(rs_clean)
idx_chr  <- which(chr_mask)
stopifnot(length(idx_chr) > 0L)

tmp_prefix <- tempfile(pattern = sprintf("%s1k_chr%d_", pop, chr))
rds_path <- snp_readBed2(paste0(opt$bfile, ".bed"), backingfile = tmp_prefix,
                         ind.row = ind_row, ind.col = idx_chr, ncores = opt$ncores)
on.exit(unlink(c(rds_path, sub("\\.rds$", ".bk", rds_path))), add = TRUE)

G <- snp_attach(rds_path)$genotypes
cs <- big_colstats(G, ncores = opt$ncores)
keep_local <- which(is.finite(cs$var) & cs$var > 0)
bim <- bim_all[idx_chr[keep_local], , drop = FALSE]
bim$V2 <- rs_clean[idx_chr[keep_local]]
rownames(bim) <- NULL

ldblock <- fread(opt$`berisa-bed`, header = TRUE, data.table = FALSE)
ldblock <- ldblock[ldblock$chr == paste0("chr", chr), , drop = FALSE]
ldblock <- ldblock[order(ldblock$start), , drop = FALSE]
stopifnot(nrow(ldblock) >= 1L)

L <- nrow(ldblock) + 2L
breaks   <- c(ldblock$start, ldblock$stop[nrow(ldblock)])
block_id <- findInterval(bim$V4, breaks) + 1L

snps_list <- vector("list", L)
LD_list   <- vector("list", L)
Nsnps     <- integer(L)
kept_bim_idx <- integer(0)

for (l in seq_len(L)) {
  in_blk <- which(block_id == l)
  if (length(in_blk) == 0L) next
  g_cols <- keep_local[in_blk]
  if (length(g_cols) == 1L) {
    R <- matrix(1.0, nrow = 1L, ncol = 1L)
  } else {
    R <- matrix(as.numeric(big_cor(G, ind.col = g_cols)[]), nrow = length(g_cols), ncol = length(g_cols))
  }
  R[!is.finite(R)] <- 1.0
  diag(R) <- 1.0
  if (nrow(R) > 1L) {
    drop <- caret::findCorrelation(R, cutoff = 0.999999)
    if (length(drop) > 0L) {
      in_blk <- in_blk[-drop]
      R      <- R[-drop, -drop, drop = FALSE]
    }
  }
  Nsnps[l] <- length(in_blk)
  if (Nsnps[l] == 0L) next
  snps_list[[l]] <- as.character(bim$V2[in_blk])
  LD_list[[l]]   <- R
  kept_bim_idx   <- c(kept_bim_idx, in_blk)
  fwrite(bim[in_blk, , drop = FALSE], file.path(byblock_dir, sprintf("chr%d_block%03d.bim", chr, l)),
         sep = "\t", col.names = FALSE, quote = FALSE)
}

bim_kept <- bim[kept_bim_idx, , drop = FALSE]
map_df <- data.frame(chr = as.integer(bim_kept$V1), rsid = as.character(bim_kept$V2),
                     pos = as.integer(bim_kept$V4), a0 = as.character(bim_kept$V5),
                     a1 = as.character(bim_kept$V6), stringsAsFactors = FALSE)
saveRDS(map_df, file.path(out_root, "map", sprintf("map_MUSS_chr%d.rds", chr)))
fwrite(bim_kept, file.path(out_root, "raw", sprintf("chr%d.bim", chr)), sep = "\t", col.names = FALSE, quote = FALSE)
save(snps_list, Nsnps, file = file.path(out_root, "LD/standard_data", sprintf("chr%d_snps.RData", chr)))
save(LD_list, file = file.path(out_root, "LD/standard_data", sprintf("chr%d_LD.RData", chr)))
cat(sprintf("[%s chr%d] 1k-LD DONE: kept=%d SNPs in %d blocks\n", pop, chr, nrow(bim_kept), sum(Nsnps > 0L)))
