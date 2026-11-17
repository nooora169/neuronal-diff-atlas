USAGE <- "speckle::propeller test of cell-type proportions between two conditions:
arcsin-sqrt transform and limma moderated t (robust eBayes), BH FDR across
cell types. Two models: unadjusted (~ condition), and the same design with
--cluster-col as a block in limma::duplicateCorrelation. A cluster nested within
condition cannot enter as a fixed effect (the design is rank-deficient).

Input: CSV with one row per sample x cell type, with the sample, cell type and
condition columns, an n_cells column of counts, and optionally the cluster column.

  Rscript propeller_test.R --input counts.csv --reference-level 3D \\
    [--sample-col sample_id] [--cell-type-col cell_type] [--condition-col condition] \\
    [--cluster-col source] [--out propeller_results.csv]
"

args <- commandArgs(trailingOnly = TRUE)
if (any(args %in% c("-h", "--help"))) {
  cat(USAGE)
  quit(status = 0)
}

suppressPackageStartupMessages({library(speckle); library(limma)})
set.seed(0)

opt <- list(sample_col = "sample_id", cell_type_col = "cell_type",
            condition_col = "condition", reference_level = NULL,
            cluster_col = NULL, out = "propeller_results.csv")
i <- 1
while (i <= length(args)) {
  key <- sub("^--", "", args[i])
  key <- gsub("-", "_", key)
  opt[[key]] <- args[i + 1]
  i <- i + 2
}
stopifnot(!is.null(opt$input), !is.null(opt$reference_level))

cnt <- read.csv(opt$input, stringsAsFactors = FALSE)
cat(sprintf("rows: %d | samples: %d | cell types: %d\n", nrow(cnt),
            length(unique(cnt[[opt$sample_col]])), length(unique(cnt[[opt$cell_type_col]]))))

# getTransformedProps takes one entry per cell
idx <- rep(seq_len(nrow(cnt)), cnt$n_cells)
clusters <- cnt[[opt$cell_type_col]][idx]
samples <- cnt[[opt$sample_col]][idx]
cat(sprintf("expanded to %d cells\n", length(idx)))

props <- getTransformedProps(clusters = clusters, sample = samples, transform = "asin")

meta_cols <- c(opt$sample_col, opt$condition_col)
if (!is.null(opt$cluster_col)) meta_cols <- c(meta_cols, opt$cluster_col)
smeta <- unique(cnt[, meta_cols])
rownames(smeta) <- smeta[[opt$sample_col]]
smeta <- smeta[colnames(props$TransformedProps), ]
stopifnot(!any(is.na(smeta[[opt$condition_col]])))

levels_present <- unique(smeta[[opt$condition_col]])
other_level <- setdiff(levels_present, opt$reference_level)
stopifnot(length(other_level) == 1)
cat(sprintf("design samples: %d (%s=%d, %s=%d)\n", nrow(smeta),
            other_level, sum(smeta[[opt$condition_col]] == other_level),
            opt$reference_level, sum(smeta[[opt$condition_col]] == opt$reference_level)))

cond <- factor(smeta[[opt$condition_col]], levels = c(opt$reference_level, other_level))
d1 <- model.matrix(~ cond)
colnames(d1) <- make.names(colnames(d1))
coef_name <- grep(make.names(paste0("cond", other_level)), colnames(d1), value = TRUE)

run_model <- function(fit_obj, label) {
  tt <- topTable(fit_obj, coef = coef_name, number = Inf, sort.by = "none")
  data.frame(model = label, cell_type = rownames(tt), logFC_asin = round(tt$logFC, 5),
             t = round(tt$t, 4), P.Value = signif(tt$P.Value, 5), FDR = signif(tt$adj.P.Val, 5),
             row.names = NULL, stringsAsFactors = FALSE)
}

fit1 <- eBayes(lmFit(props$TransformedProps, d1), robust = TRUE)
r1 <- run_model(fit1, "unadjusted")

results <- r1
if (!is.null(opt$cluster_col)) {
  clu <- factor(smeta[[opt$cluster_col]])
  nest <- table(smeta[[opt$cluster_col]], smeta[[opt$condition_col]])
  cat(sprintf("clusters present in both conditions: %d/%d\n",
              sum(rowSums(nest > 0) > 1), nrow(nest)))
  r2 <- tryCatch({
    y <- props$TransformedProps
    dc <- duplicateCorrelation(y, d1, block = clu)
    cat(sprintf("duplicateCorrelation consensus (intra-cluster): %.4f\n", dc$consensus.correlation))
    fit2 <- eBayes(lmFit(y, d1, block = clu, correlation = dc$consensus.correlation), robust = TRUE)
    run_model(fit2, "cluster-blocked")
  }, error = function(e) {
    data.frame(model = "cluster-blocked", cell_type = rownames(props$TransformedProps),
               logFC_asin = NA, t = NA, P.Value = NA, FDR = NA, stringsAsFactors = FALSE)
  })
  results <- rbind(r1, r2)
}

pr <- props$Proportions
mp <- do.call(rbind, lapply(rownames(pr), function(ct) data.frame(
  cell_type = ct,
  mean_prop_ref = round(mean(pr[ct, smeta[[opt$condition_col]] == opt$reference_level]), 4),
  mean_prop_other = round(mean(pr[ct, smeta[[opt$condition_col]] == other_level]), 4))))
names(mp)[2:3] <- c(paste0("mean_prop_", opt$reference_level), paste0("mean_prop_", other_level))

results <- merge(results, mp, by = "cell_type")
results <- results[order(results$model, results$FDR), ]
write.csv(results, opt$out, row.names = FALSE)
print(results)
cat(sprintf("\nwrote %s\n", opt$out))
