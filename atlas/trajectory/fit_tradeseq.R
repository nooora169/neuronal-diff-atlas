USAGE <- "Fit tradeSeq on a lineage_dpt.py export: one GAM per gene along pseudotime,
then associationTest and startVsEndTest (BH FDR). Cells are subsampled by
--label-col (proportional, at least 50 cells per label) before fitting.
startVsEndTest logFC is end minus start (positive = higher late).

  Rscript fit_tradeseq.R --counts tradeseq_counts.csv --cellmeta tradeseq_cellmeta.csv \\
    [--label-col cell_type] [--n-sub 3000] [--nknots 6] [--min-cells-expressed 20] \\
    [--seed 0] [--out-dir .]

Outputs: tradeseq_association.csv, tradeseq_startVsEnd.csv,
tradeseq_early_late.csv (top 50 each way at FDR < 0.05), tradeseq_sessioninfo.txt.
"

args <- commandArgs(trailingOnly = TRUE)
if (any(args %in% c("-h", "--help"))) {
  cat(USAGE)
  quit(status = 0)
}

suppressPackageStartupMessages({library(tradeSeq); library(SingleCellExperiment)})

opt <- list(label_col = "cell_type", n_sub = 3000, nknots = 6,
            min_cells_expressed = 20, seed = 0, out_dir = ".")
i <- 1
while (i <= length(args)) {
  key <- gsub("-", "_", sub("^--", "", args[i]))
  opt[[key]] <- args[i + 1]
  i <- i + 2
}
stopifnot(!is.null(opt$counts), !is.null(opt$cellmeta))
opt$n_sub <- as.integer(opt$n_sub); opt$nknots <- as.integer(opt$nknots)
opt$min_cells_expressed <- as.integer(opt$min_cells_expressed); opt$seed <- as.integer(opt$seed)
set.seed(opt$seed)
dir.create(opt$out_dir, showWarnings = FALSE, recursive = TRUE)

cnt <- as.matrix(read.csv(opt$counts, row.names = 1, check.names = FALSE))
meta <- read.csv(opt$cellmeta, row.names = 1, check.names = FALSE)
stopifnot(all(rownames(meta) == colnames(cnt)))
cat(sprintf("input: %d genes x %d cells\n", nrow(cnt), ncol(cnt)))

lab <- meta[[opt$label_col]]
idx <- sort(unlist(lapply(split(seq_along(lab), lab), function(ix) {
  k <- max(50, round(opt$n_sub * length(ix) / length(lab)))
  if (k >= length(ix)) ix else sample(ix, k)
})))
cnt <- cnt[, idx]; meta <- meta[idx, , drop = FALSE]
cat(sprintf("stratified subsample: %d cells\n", ncol(cnt)))
print(table(meta[[opt$label_col]]))

keep <- rowSums(cnt > 0) >= opt$min_cells_expressed
cnt <- cnt[keep, ]
cat(sprintf("genes retained (expressed in >=%d cells): %d\n", opt$min_cells_expressed, nrow(cnt)))

pt <- matrix(meta$pseudotime, ncol = 1, dimnames = list(colnames(cnt), "Lineage1"))
cw <- matrix(1, nrow = ncol(cnt), ncol = 1, dimnames = list(colnames(cnt), "Lineage1"))

cat("fitting GAM ...\n"); t0 <- Sys.time()
sce <- fitGAM(counts = cnt, pseudotime = pt, cellWeights = cw, nknots = opt$nknots, verbose = TRUE)
cat(sprintf("fitGAM done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

assoc <- associationTest(sce); assoc$gene <- rownames(assoc)
assoc$FDR <- p.adjust(assoc$pvalue, method = "BH")
assoc <- assoc[order(assoc$pvalue), ]
write.csv(assoc, file.path(opt$out_dir, "tradeseq_association.csv"), row.names = FALSE)

sve <- startVsEndTest(sce); sve$gene <- rownames(sve)
sve$FDR <- p.adjust(sve$pvalue, method = "BH")
sve <- sve[order(sve$pvalue), ]
write.csv(sve, file.path(opt$out_dir, "tradeseq_startVsEnd.csv"), row.names = FALSE)

sig <- sve[!is.na(sve$FDR) & sve$FDR < 0.05, ]
lfc_col <- grep("logFC", colnames(sig), value = TRUE)[1]
late <- head(sig[order(-sig[[lfc_col]]), c("gene", lfc_col, "pvalue", "FDR")], 50)
early <- head(sig[order(sig[[lfc_col]]), c("gene", lfc_col, "pvalue", "FDR")], 50)
early$class <- "early"; late$class <- "late"
out <- rbind(early, late); colnames(out)[2] <- "logFC_start_vs_end"
write.csv(out, file.path(opt$out_dir, "tradeseq_early_late.csv"), row.names = FALSE)

cat(sprintf("\nassociationTest FDR<0.05: %d of %d genes\n", sum(assoc$FDR < 0.05, na.rm = TRUE), nrow(assoc)))
writeLines(capture.output(sessionInfo()), file.path(opt$out_dir, "tradeseq_sessioninfo.txt"))
