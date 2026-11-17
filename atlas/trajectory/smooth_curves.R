USAGE <- "Re-fit the GAM as in fit_tradeseq.R and export smoothed expression curves
(predictSmooth) for three gene sets:
  smooth_unbiased.csv  top --n-unbiased genes by associationTest Wald statistic
                       (FDR < 0.05); the Wald statistic rises with expression
                       level, so this set leans toward highly expressed genes
  smooth_markers.csv   genes listed in --markers-file (one per line)
  smooth_logfc.csv     top --n-effect-size early and late genes by startVsEndTest
                       logFC (FDR < 0.05)

  Rscript smooth_curves.R --counts tradeseq_counts.csv --cellmeta tradeseq_cellmeta.csv \\
    [--label-col cell_type] [--markers-file markers.txt] [--n-sub 3000] [--nknots 6] \\
    [--min-cells-expressed 20] [--n-unbiased 30] [--n-effect-size 6] [--n-points 100] \\
    [--seed 0] [--out-dir .]
"

args <- commandArgs(trailingOnly = TRUE)
if (any(args %in% c("-h", "--help"))) {
  cat(USAGE)
  quit(status = 0)
}

suppressPackageStartupMessages({library(tradeSeq); library(SingleCellExperiment)})

opt <- list(label_col = "cell_type", n_sub = 3000, nknots = 6, min_cells_expressed = 20,
            n_unbiased = 30, n_points = 100, n_effect_size = 6, markers_file = NULL,
            seed = 0, out_dir = ".")
i <- 1
while (i <= length(args)) {
  key <- gsub("-", "_", sub("^--", "", args[i]))
  opt[[key]] <- args[i + 1]
  i <- i + 2
}
stopifnot(!is.null(opt$counts), !is.null(opt$cellmeta))
for (k in c("n_sub", "nknots", "min_cells_expressed", "n_unbiased", "n_points", "n_effect_size", "seed"))
  opt[[k]] <- as.integer(opt[[k]])
set.seed(opt$seed)
dir.create(opt$out_dir, showWarnings = FALSE, recursive = TRUE)

cnt <- as.matrix(read.csv(opt$counts, row.names = 1, check.names = FALSE))
meta <- read.csv(opt$cellmeta, row.names = 1, check.names = FALSE)
stopifnot(all(rownames(meta) == colnames(cnt)))

lab <- meta[[opt$label_col]]
idx <- sort(unlist(lapply(split(seq_along(lab), lab), function(ix) {
  k <- max(50, round(opt$n_sub * length(ix) / length(lab)))
  if (k >= length(ix)) ix else sample(ix, k)
})))
cnt <- cnt[, idx]; meta <- meta[idx, , drop = FALSE]
keep <- rowSums(cnt > 0) >= opt$min_cells_expressed
cnt <- cnt[keep, ]
cat(sprintf("subsample %d cells, %d genes\n", ncol(cnt), nrow(cnt)))

pt <- matrix(meta$pseudotime, ncol = 1, dimnames = list(colnames(cnt), "Lineage1"))
cw <- matrix(1, nrow = ncol(cnt), ncol = 1, dimnames = list(colnames(cnt), "Lineage1"))
cat("fitting GAM ...\n")
sce <- fitGAM(counts = cnt, pseudotime = pt, cellWeights = cw, nknots = opt$nknots, verbose = FALSE)

assoc <- associationTest(sce); assoc$gene <- rownames(assoc)
assoc$FDR <- p.adjust(assoc$pvalue, method = "BH")
assoc <- assoc[order(-assoc$waldStat), ]

unbiased <- head(assoc$gene[!is.na(assoc$FDR) & assoc$FDR < 0.05], opt$n_unbiased)
cat("\nunbiased top genes (by associationTest Wald stat):\n"); print(unbiased)

markers <- character(0)
if (!is.null(opt$markers_file)) {
  wanted <- readLines(opt$markers_file)
  markers <- wanted[wanted %in% rownames(cnt)]
  cat(sprintf("\nmarkers present: %d of %d\n", length(markers), length(wanted)))
  if (length(setdiff(wanted, markers))) cat("missing:", setdiff(wanted, markers), "\n")
}

export_smooth <- function(genes, fname) {
  if (length(genes) == 0) return(invisible(NULL))
  ps <- predictSmooth(sce, gene = genes, nPoints = opt$n_points, tidy = TRUE)
  write.csv(ps, file.path(opt$out_dir, fname), row.names = FALSE)
  cat(sprintf("wrote %s (%d rows)\n", fname, nrow(ps)))
}
export_smooth(unbiased, "smooth_unbiased.csv")
export_smooth(markers, "smooth_markers.csv")

sve <- startVsEndTest(sce); sve$gene <- rownames(sve)
sve$FDR <- p.adjust(sve$pvalue, method = "BH")
sig <- sve[!is.na(sve$FDR) & sve$FDR < 0.05, ]
lfc <- grep("logFC", colnames(sig), value = TRUE)[1]
early_k <- head(sig$gene[order(sig[[lfc]])], opt$n_effect_size)
late_k <- head(sig$gene[order(-sig[[lfc]])], opt$n_effect_size)
cat("\neffect-size early:\n"); print(early_k)
cat("effect-size late:\n"); print(late_k)
export_smooth(unique(c(early_k, late_k)), "smooth_logfc.csv")

info <- rbind(
  if (length(unbiased)) data.frame(gene = unbiased, set = "unbiased_tradeseq_top",
             waldStat = assoc$waldStat[match(unbiased, assoc$gene)],
             FDR = assoc$FDR[match(unbiased, assoc$gene)]) else NULL,
  if (length(markers)) data.frame(gene = markers, set = "supplied_marker",
             waldStat = assoc$waldStat[match(markers, assoc$gene)],
             FDR = assoc$FDR[match(markers, assoc$gene)]) else NULL)
write.csv(info, file.path(opt$out_dir, "smooth_genes_used.csv"), row.names = FALSE)
cat("\ndone\n")
