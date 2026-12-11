#!/usr/bin/env Rscript
# Evaluate PRS-CSx across phi grid {auto, 1, 1e-2, 1e-4, 1e-6} via plink2 --score + tuning OLS.
Sys.umask("0077")
suppressMessages({
  library(optparse)
  library(data.table)
})

option_list <- list(
  make_option("--target", type = "character"),
  make_option("--pops", type = "character"),
  make_option("--phis", type = "character", default = "auto,1,1e-2,1e-4,1e-6"),
  make_option("--eff-dir", type = "character"),
  make_option("--bfile-tune", type = "character"),
  make_option("--pheno-tune", type = "character"),
  make_option("--bfile-test", type = "character"),
  make_option("--pheno-test", type = "character"),
  make_option("--plink2", type = "character", default = "plink2"),
  make_option("--threads", type = "integer", default = 2L),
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
phis <- strsplit(opt$phis, ",")[[1]]
ph_tu <- read_phen(opt$`pheno-tune`)
ph_te <- read_phen(opt$`pheno-test`)

tmp <- tempfile("csx_"); dir.create(tmp, recursive = TRUE); on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
rows <- list(); best_fit <- NULL; best_r2 <- -1; best_te_df <- NULL

for (phi in phis) {
  tag <- if (phi == "auto") "phiauto" else sprintf("phi%.0e", as.numeric(phi))
  tag <- sub("e([+-])([0-9])$", "e\\10\\2", tag)
  tag_re <- gsub("\\+", "\\\\+", tag)
  d_tu <- data.frame(id = names(ph_tu), y = as.numeric(ph_tu), stringsAsFactors = FALSE)
  d_te <- data.frame(id = names(ph_te), y = as.numeric(ph_te), stringsAsFactors = FALSE)
  keep <- character(0)

  for (p in pops) {
    fs <- list.files(opt$`eff-dir`, pattern = sprintf("_%s_pst_eff_.*_%s_chr[0-9]+\\.txt$", p, tag_re), full.names = TRUE)
    if (!length(fs)) next
    cat_f <- file.path(tmp, sprintf("%s_%s_all.txt", p, tag))
    writeLines(unlist(lapply(fs, readLines)), cat_f)
    for (set in c("tu", "te")) {
      bf <- if (set == "tu") opt$`bfile-tune` else opt$`bfile-test`
      op <- file.path(tmp, sprintf("%s_%s_%s", p, tag, set))
      rc <- system(sprintf("%s --threads %d --bfile %s --score %s 2 4 6 cols=+scoresums,-scoreavgs,-phenos --out %s >/dev/null 2>&1",
                           shQuote(opt$plink2), opt$threads, shQuote(bf), shQuote(cat_f), shQuote(op)))
      stopifnot(rc == 0L)
      s <- fread(paste0(op, ".sscore"), data.table = FALSE)
      v <- setNames(as.numeric(s[[ncol(s)]]), paste(s[[1]], s[[2]]))
      if (set == "tu") d_tu[[p]] <- v[d_tu$id] else d_te[[p]] <- v[d_te$id]
    }
    if (sd(d_tu[[p]], na.rm = TRUE) > 0 && sd(d_te[[p]], na.rm = TRUE) > 0) keep <- c(keep, p)
  }
  stopifnot(length(keep) > 0L)
  d_tu <- d_tu[complete.cases(d_tu[, c("y", keep)]), , drop = FALSE]
  d_te <- d_te[complete.cases(d_te[, c("y", keep)]), , drop = FALSE]
  fit <- lm(as.formula(paste("y ~", paste(keep, collapse = " + "))), data = d_tu)
  tu_r2 <- summary(fit)$r.squared
  pred_te <- predict(fit, newdata = d_te)
  te_r2 <- cor(d_te$y, pred_te)^2
  rows[[phi]] <- data.frame(target = opt$target, phi = phi, tuning_R2 = tu_r2, testing_R2 = te_r2)
  if (tu_r2 > best_r2) {
    best_r2 <- tu_r2
    ids <- do.call(rbind, strsplit(d_te$id, " "))
    best_te_df <- data.frame(FID = ids[, 1], IID = ids[, 2], Phenotype = d_te$y, PRS = pred_te)
  }
}

comp <- rbindlist(rows)
fwrite(comp, file.path(opt$outdir, sprintf("%s_phi_comparison.tsv", opt$target)), sep = "\t")
fwrite(best_te_df, file.path(opt$outdir, sprintf("%s_prscsx_test_prs.tsv", opt$target)), sep = "\t")
cat(sprintf("[%s] PRS-CSx winner phi=%s test R2=%.6f\n", opt$target, comp$phi[which.max(comp$tuning_R2)], cor(best_te_df$Phenotype, best_te_df$PRS)^2))
