#!/usr/bin/env Rscript
# Derive MUSS, Weighted_MUSS, and standardized MUSSEL test PRS files from MUSS_CUSTOM outputs.
Sys.umask("0077")
suppressMessages({
  library(optparse)
  library(data.table)
})

option_list <- list(
  make_option("--target", type = "character"),
  make_option("--pops", type = "character"),
  make_option("--muss-out", type = "character"),
  make_option("--pheno-tune", type = "character"),
  make_option("--pheno-test", type = "character"),
  make_option("--outdir", type = "character")
)
opt <- parse_args(OptionParser(option_list = option_list))
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

read_phen <- function(path) {
  d <- fread(path, header = FALSE, data.table = FALSE)
  if (toupper(d[1, 1]) %in% c("FID", "#FID")) d <- d[-1, , drop = FALSE]
  setNames(as.numeric(d[[3]]), paste(d[[1]], d[[2]]))
}

pops <- strsplit(opt$pops, ",")[[1]]
tgt <- opt$target
prs_dir <- file.path(opt$`muss-out`, "tmp/PRS")
ph_tu <- read_phen(opt$`pheno-tune`)
ph_te <- read_phen(opt$`pheno-test`)

tr <- fread(file.path(prs_dir, sprintf("MUSS_tuning_%s.sscore", tgt)), data.table = FALSE)
te <- fread(file.path(prs_dir, sprintf("MUSS_testing_%s.sscore", tgt)), data.table = FALSE)
tr_id <- paste(tr[[1]], tr[[2]]); ytr <- ph_tu[tr_id]
te_id <- paste(te[[1]], te[[2]]); yte <- ph_te[te_id]

idx <- sort(unique(as.integer(sub("^score([0-9]+)_.*", "\\1", grep("^score[0-9]+_", names(tr), value = TRUE)))))
r2 <- function(y, p) { ok <- complete.cases(y, p); if (sum(ok) < 10 || sd(p[ok]) == 0) return(NA_real_); cor(y[ok], p[ok])^2 }

# 1. MUSS
col_t <- paste0("score", idx, "_", tgt, "_SUM")
tun <- sapply(col_t, function(c) if (c %in% names(tr)) r2(ytr, tr[[c]]) else NA_real_)
best <- which.max(tun)
muss_df <- data.frame(FID = te[[1]], IID = te[[2]], Phenotype = yte, PRS = as.numeric(te[[col_t[best]]]))
muss_df <- muss_df[complete.cases(muss_df), ]
fwrite(muss_df, file.path(opt$outdir, sprintf("%s_muss_only_test_prs.tsv", tgt)), sep = "\t")

# 2. Weighted MUSS
wt_tun <- rep(NA_real_, length(idx)); fits <- vector("list", length(idx))
for (k in seq_along(idx)) {
  cs <- paste0("score", idx[k], "_", pops, "_SUM"); cs <- cs[cs %in% names(tr)]
  if (!length(cs)) next
  dtr <- tr[, cs, drop = FALSE]; dtr$y <- ytr
  keep <- cs[sapply(cs, function(c) sd(dtr[[c]], na.rm = TRUE) > 0)]
  if (!length(keep)) next
  dtr <- dtr[complete.cases(dtr[, c(keep, "y")]), , drop = FALSE]
  f <- try(lm(as.formula(paste("y ~", paste(keep, collapse = " + "))), data = dtr), silent = TRUE)
  if (!inherits(f, "try-error")) { wt_tun[k] <- summary(f)$r.squared; fits[[k]] <- list(fit = f, keep = keep) }
}
bw <- which.max(wt_tun)
pred_wm <- predict(fits[[bw]]$fit, newdata = te[, fits[[bw]]$keep, drop = FALSE])
wm_df <- data.frame(FID = te[[1]], IID = te[[2]], Phenotype = yte, PRS = as.numeric(pred_wm))
wm_df <- wm_df[complete.cases(wm_df), ]
fwrite(wm_df, file.path(opt$outdir, sprintf("%s_weighted_muss_test_prs.tsv", tgt)), sep = "\t")

# 3. MUSSEL SuperLearner
ens <- fread(file.path(prs_dir, sprintf("after_ensemble_testing_%s.txt", tgt)), data.table = FALSE)
e_id <- paste(ens[[1]], ens[[2]])
sl_df <- data.frame(FID = ens[[1]], IID = ens[[2]], Phenotype = ph_te[e_id], PRS = as.numeric(ens$ensemble_score))
sl_df <- sl_df[complete.cases(sl_df), ]
fwrite(sl_df, file.path(opt$outdir, sprintf("%s_mussel_test_prs.tsv", tgt)), sep = "\t")
cat(sprintf("[%s] MUSS R2=%.5f, Weighted_MUSS R2=%.5f, MUSSEL R2=%.5f\n",
            tgt, cor(muss_df$Phenotype, muss_df$PRS)^2, cor(wm_df$Phenotype, wm_df$PRS)^2, cor(sl_df$Phenotype, sl_df$PRS)^2))
