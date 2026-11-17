USAGE <- "Two-condition pseudobulk DE. Genes are filtered with filterByExpr and
TMM-normalised. Designs:
  D1 ~ condition, edgeR quasi-likelihood (glmQLFit/glmQLFTest)
  D2 ~ scaled log10(depth) + condition, edgeR QL (with --depth-col)
  D3 ~ condition, voom + limma with --cluster-col as a duplicateCorrelation block
     (with --cluster-col)
A cluster nested within condition cannot be a fixed term (~ condition + cluster
is rank-deficient); design_notes.csv records whether that is the case. With
--cluster-col, D1 is also refitted leaving out each cluster of the
non-reference condition in turn (leave_one_cluster_out.csv).

  Rscript de_nested_block.R --counts counts.tsv --meta meta.tsv --reference-level 3D \\
    [--sample-col sample_id] [--condition-col condition] [--cluster-col source] \\
    [--depth-col median_umi] [--out-dir .]

counts.tsv: genes x samples, tab-separated, first column the gene id.
meta.tsv: one row per sample; --sample-col matches the count column names.
"

args <- commandArgs(trailingOnly = TRUE)
if (any(args %in% c("-h", "--help"))) {
  cat(USAGE)
  quit(status = 0)
}

suppressPackageStartupMessages({library(edgeR); library(limma)})
set.seed(0)

opt <- list(sample_col = "sample_id", condition_col = "condition", cluster_col = NULL,
            depth_col = NULL, reference_level = NULL, out_dir = ".")
i <- 1
while (i <= length(args)) {
  key <- gsub("-", "_", sub("^--", "", args[i]))
  opt[[key]] <- args[i + 1]
  i <- i + 2
}
stopifnot(!is.null(opt$counts), !is.null(opt$meta), !is.null(opt$reference_level))
dir.create(opt$out_dir, showWarnings = FALSE, recursive = TRUE)

cnt <- as.matrix(read.delim(opt$counts, row.names = 1, check.names = FALSE))
meta <- read.delim(opt$meta, stringsAsFactors = FALSE, check.names = FALSE)
rownames(meta) <- meta[[opt$sample_col]]
stopifnot(all(colnames(cnt) %in% rownames(meta)))
meta <- meta[colnames(cnt), ]

levels_present <- unique(meta[[opt$condition_col]])
other_level <- setdiff(levels_present, opt$reference_level)
stopifnot(length(other_level) == 1)
meta$condition <- factor(meta[[opt$condition_col]], levels = c(opt$reference_level, other_level))
cat(sprintf("%d genes x %d samples (%d %s / %d %s)\n", nrow(cnt), ncol(cnt),
            sum(meta$condition == other_level), other_level,
            sum(meta$condition == opt$reference_level), opt$reference_level))
if (!is.null(opt$cluster_col)) cat(sprintf("clusters: %d\n", length(unique(meta[[opt$cluster_col]]))))

y <- DGEList(cnt, samples = meta)
keep <- filterByExpr(y, group = meta$condition)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
cat(sprintf("genes after filterByExpr: %d\n", nrow(y)))

fit_edger <- function(design, coef, label) {
  yy <- estimateDisp(y, design)
  f <- glmQLFit(yy, design)
  tt <- topTags(glmQLFTest(f, coef = coef), n = Inf)$table
  tt$gene <- rownames(tt); tt$design <- label
  tt[order(tt$PValue), ]
}

d1 <- model.matrix(~ condition, meta)
coef1 <- grep("condition", colnames(d1), value = TRUE)
r1 <- fit_edger(d1, coef1, "D1_baseline")
write.csv(r1, file.path(opt$out_dir, "de_D1_baseline.csv"), row.names = FALSE)

if (!is.null(opt$depth_col)) {
  meta$depth <- scale(log10(meta[[opt$depth_col]]))[, 1]
  d2 <- model.matrix(~ depth + condition, meta)
  coef2 <- grep("condition", colnames(d2), value = TRUE)
  r2 <- fit_edger(d2, coef2, "D2_depth_adjusted")
  write.csv(r2, file.path(opt$out_dir, "de_D2_depth.csv"), row.names = FALSE)
}

notes <- NULL
if (!is.null(opt$cluster_col)) {
  block <- factor(meta[[opt$cluster_col]])
  v <- voom(y, d1)
  dc <- duplicateCorrelation(v, d1, block = block)
  cat(sprintf("duplicateCorrelation intra-cluster: %.4f\n", dc$consensus.correlation))
  v2 <- voom(y, d1, block = block, correlation = dc$consensus.correlation)
  fit <- eBayes(lmFit(v2, d1, block = block, correlation = dc$consensus.correlation))
  r3 <- topTable(fit, coef = coef1, number = Inf, sort.by = "P")
  r3$gene <- rownames(r3); r3$design <- "D3_cluster_random_block"
  names(r3)[names(r3) == "adj.P.Val"] <- "FDR"; names(r3)[names(r3) == "P.Value"] <- "PValue"
  write.csv(r3, file.path(opt$out_dir, "de_D3_clusterblock.csv"), row.names = FALSE)

  nest <- table(meta[[opt$cluster_col]], meta$condition)
  shared <- sum(rowSums(nest > 0) > 1)
  d4 <- model.matrix(~ meta[[opt$cluster_col]] + condition, meta)
  rank_def <- qr(d4)$rank < ncol(d4)
  notes <- data.frame(n_clusters = nrow(nest), clusters_in_both_conditions = shared,
                       fixed_effect_design_rank_deficient = rank_def,
                       intra_cluster_correlation = round(dc$consensus.correlation, 4))
  cat(sprintf("clusters present in both conditions: %d; ~condition+cluster rank deficient: %s\n",
              shared, rank_def))
  write.csv(notes, file.path(opt$out_dir, "design_notes.csv"), row.names = FALSE)

  clusters_other <- unique(meta[[opt$cluster_col]][meta$condition == other_level])
  loso <- NULL
  for (cl in clusters_other) {
    k <- meta[[opt$cluster_col]] != cl
    if (sum(meta$condition[k] == other_level) < 3) next
    yk <- DGEList(cnt[, k], samples = meta[k, ])
    kp <- filterByExpr(yk, group = meta$condition[k])
    yk <- yk[kp, , keep.lib.sizes = FALSE]; yk <- calcNormFactors(yk)
    dk <- model.matrix(~ condition, meta[k, ])
    coefk <- grep("condition", colnames(dk), value = TRUE)
    yk <- estimateDisp(yk, dk)
    tt <- topTags(glmQLFTest(glmQLFit(yk, dk), coef = coefk), n = Inf)$table
    tt$gene <- rownames(tt); tt$dropped_cluster <- cl
    loso <- rbind(loso, tt[, c("gene", "logFC", "FDR", "dropped_cluster")])
  }
  if (!is.null(loso)) {
    write.csv(loso, file.path(opt$out_dir, "leave_one_cluster_out.csv"), row.names = FALSE)
    cat(sprintf("leave-one-cluster-out: %d clusters tested\n", length(unique(loso$dropped_cluster))))
  }
}

writeLines(capture.output(sessionInfo()), file.path(opt$out_dir, "sessioninfo.txt"))
cat("\ndone\n")
