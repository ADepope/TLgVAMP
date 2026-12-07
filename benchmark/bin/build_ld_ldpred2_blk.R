#!/usr/bin/env Rscript
# Build both banded (3 cM/Mb) AND guaranteed-PSD block-split LDpred2 references for one pop x chr.
Sys.umask("0077")
suppressMessages({
  library(optparse)
  library(bigsnpr)
  library(bigreadr)
  library(Matrix)
})

option_list <- list(
  make_option("--bfile", type = "character"),
  make_option("--pop", type = "character"),
  make_option("--chr", type = "integer"),
  make_option("--ncores", type = "integer", default = 4L),
  make_option("--out-banded", type = "character"),
  make_option("--out-blk", type = "character")
)
opt <- parse_args(OptionParser(option_list = option_list))
stopifnot(!is.null(opt$bfile), !is.null(opt$pop), !is.null(opt$chr),
          !is.null(opt$`out-banded`), !is.null(opt$`out-blk`))

pop <- opt$pop
chr <- opt$chr
NC  <- opt$ncores

for (d in c(
  file.path(opt$`out-banded`, "MUSSEL_1KG_LD", pop, "precalLD"),
  file.path(opt$`out-banded`, "MUSSEL", pop, "map/pieces"),
  file.path(opt$`out-blk`, "MUSSEL_1KG_LD", pop, "precalLD"),
  file.path(opt$`out-blk`, "MUSSEL", pop, "map/pieces")
)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

bim <- fread2(paste0(opt$bfile, ".bim"), header = FALSE)
dup <- duplicated(bim$V2) | duplicated(bim$V2, fromLast = TRUE)
ind <- which(bim$V1 == chr & !dup)
b   <- bim[ind, ]
stopifnot(length(ind) > 1L)

bk <- tempfile(pattern = sprintf("%s_chr%d_", pop, chr))
on.exit(unlink(paste0(bk, c(".bk", ".rds"))), add = TRUE)
G <- snp_attach(snp_readBed2(paste0(opt$bfile, ".bed"), backingfile = bk, ind.col = ind, ncores = NC))$genotypes

# Filter monomorphic columns cleanly if any exist
cs <- big_colstats(G, ncores = NC)
ok_mono <- which(is.finite(cs$var) & cs$var > 0)
if (length(ok_mono) < length(ind)) {
  b <- b[ok_mono, ]
}

# 1. Banded 3 Mb window LD
corr0 <- snp_cor(G, ind.col = ok_mono, size = 3000, infos.pos = b$V4, ncores = NC)
corr0 <- Matrix::forceSymmetric(as(corr0, "dsCMatrix"), uplo = "U")
map_df <- data.frame(chr = b$V1, rsid = b$V2, pos = b$V4, a1 = b$V5, a0 = b$V6, stringsAsFactors = FALSE)

saveRDS(corr0, file.path(opt$`out-banded`, "MUSSEL_1KG_LD", pop, "precalLD", paste0("LD_ref_chr", chr, ".rds")))
saveRDS(map_df, file.path(opt$`out-banded`, "MUSSEL", pop, "map/pieces", paste0("chr", chr, ".rds")))
saveRDS(map_df, file.path(opt$`out-blk`, "MUSSEL", pop, "map/pieces", paste0("chr", chr, ".rds")))

# 2. Block-PSD LD with strict <= 3.0 Mb span bisection guard
m <- ncol(corr0)
res <- tryCatch(
  snp_ldsplit(corr0, thr_r2 = 0.02,
              min_size = min(300L, max(1L, floor(m / 4L))),
              max_size = c(min(2000L, m), min(3000L, m)),
              max_K = max(2L, as.integer(ceiling(m / 300L))),
              max_r2 = 0.5, max_cost = m / 20),
  error = function(e) NULL
)
if (is.null(res) || nrow(res) == 0) {
  res <- tryCatch(
    snp_ldsplit(corr0, thr_r2 = 0.02,
                min_size = min(150L, max(1L, floor(m / 4L))),
                max_size = min(5000L, m),
                max_K = max(2L, as.integer(ceiling(m / 150L))),
                max_r2 = 100.0, max_cost = 10 * m),
    error = function(e) NULL
  )
}

split_span_3mb <- function(a, bidx, pos) {
  if ((pos[bidx] - pos[a]) <= 3000000L || a >= bidx) return(list(c(a, bidx)))
  gaps <- diff(pos[a:bidx])
  k <- a + which.max(gaps) - 1L
  if (gaps[k - a + 1L] <= 0L) k <- as.integer((a + bidx) %/% 2L)
  c(split_span_3mb(a, k, pos), split_span_3mb(k + 1L, bidx, pos))
}

if (!is.null(res) && nrow(res) > 0) {
  lasts <- as.integer(res$all_last[[which.min(res$cost)]])
  starts <- c(1L, head(lasts, -1L) + 1L)
} else {
  starts <- 1L; lasts <- m
}

blk_list <- list()
for (idx in seq_along(starts)) blk_list <- c(blk_list, split_span_3mb(starts[idx], lasts[idx], map_df$pos))
blk_starts <- sapply(blk_list, `[`, 1L)
blk_ends   <- sapply(blk_list, `[`, 2L)
sizes      <- blk_ends - blk_starts + 1L
blk_id     <- rep.int(seq_along(sizes), sizes)

corr_l <- Matrix::tril(corr0)
Tmat <- as(corr_l, "TsparseMatrix")
keep_entry <- (blk_id[Tmat@i + 1L] == blk_id[Tmat@j + 1L])
corr_blk <- Matrix::sparseMatrix(
  i = Tmat@i[keep_entry] + 1L, j = Tmat@j[keep_entry] + 1L,
  x = Tmat@x[keep_entry], dims = c(m, m), symmetric = TRUE
)
Matrix::diag(corr_blk) <- 1.0
corr_blk <- Matrix::forceSymmetric(as(corr_blk, "dsCMatrix"), uplo = "U")
saveRDS(corr_blk, file.path(opt$`out-blk`, "MUSSEL_1KG_LD", pop, "precalLD", paste0("LD_ref_chr", chr, ".rds")))
cat(sprintf("[%s chr%d] Banded + Block-PSD LD saved (m=%d, blocks=%d)\n", pop, chr, m, length(sizes)))
