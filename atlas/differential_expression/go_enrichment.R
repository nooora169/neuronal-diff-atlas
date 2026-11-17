USAGE <- "Over-representation of DE genes in GO biological processes (clusterProfiler
enrichGO) and, optionally, MSigDB Hallmark gene sets (clusterProfiler enricher).
Genes with positive and negative logFC are tested separately. The background is
every gene in the DE table, i.e. every gene tested for DE.

  Rscript go_enrichment.R --de de_results/de_D1_baseline.csv \\
    [--fdr 0.01] [--lfc 1] [--up-name up] [--down-name down] \\
    [--hallmark-gmt h.all.v2024.1.Hs.symbols.gmt | --hallmark-msigdbr] \\
    [--gene-col gene] [--logfc-col logFC] [--fdr-col FDR] [--out-dir .]

--de       DE table (.csv, or .tsv/.txt tab-separated), e.g. de_D1_baseline.csv,
           de_D2_depth.csv or de_D3_clusterblock.csv from de_nested_block.R.
           Gene symbols in --gene-col.
--fdr      DE call: FDR < this (default 0.01)
--lfc      DE call: |logFC| >= this (default 1)
--up-name, --down-name
           labels for logFC > 0 (higher in the non-reference level of
           de_nested_block.R) and logFC < 0 (higher in the reference level).
--hallmark-gmt      also test the gene sets in this .gmt (gene symbols)
--hallmark-msigdbr  also test Hallmark sets taken from the msigdbr package

GO: enrichGO, ont BP, keyType ENTREZID (symbols mapped with bitr and
org.Hs.eg.db), pAdjustMethod BH, minGSSize 10, maxGSSize 500. Hallmark:
enricher, BH, minGSSize 10, maxGSSize 500. Every tested term is written
(pvalueCutoff = qvalueCutoff = 1); 'significant' marks p.adjust < 0.05 and
qvalue < 0.05, the enrichGO default cut-offs.

Outputs in --out-dir: go_bp_<label>.tsv, hallmark_<label>.tsv (if requested),
enrichment_run_info.txt.
"

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0 || any(args %in% c("-h", "--help"))) {
  cat(USAGE)
  quit(status = 0)
}

opt <- list(fdr = "0.01", lfc = "1", up_name = "up", down_name = "down",
            gene_col = "gene", logfc_col = "logFC", fdr_col = "FDR",
            hallmark_gmt = NULL, hallmark_msigdbr = FALSE, out_dir = ".")
i <- 1
while (i <= length(args)) {
  key <- gsub("-", "_", sub("^--", "", args[i]))
  if (key == "hallmark_msigdbr") {
    opt$hallmark_msigdbr <- TRUE
    i <- i + 1
    next
  }
  opt[[key]] <- args[i + 1]
  i <- i + 2
}
if (is.null(opt$de)) stop("--de is required (see --help)")
fdr_thr <- as.numeric(opt$fdr)
lfc_thr <- as.numeric(opt$lfc)
dir.create(opt$out_dir, showWarnings = FALSE, recursive = TRUE)

suppressPackageStartupMessages({library(clusterProfiler); library(org.Hs.eg.db)})
set.seed(0)  # enrichGO and enricher are deterministic; set for completeness

de <- if (grepl("\\.csv$", opt$de)) {
  read.csv(opt$de, check.names = FALSE)
} else {
  read.delim(opt$de, check.names = FALSE)
}
for (col in c(opt$gene_col, opt$logfc_col, opt$fdr_col)) {
  if (!col %in% names(de)) stop(sprintf("column '%s' not in %s", col, opt$de))
}
genes <- as.character(de[[opt$gene_col]])
lfc <- de[[opt$logfc_col]]
fdr <- de[[opt$fdr_col]]
universe <- unique(genes)
sig <- !is.na(fdr) & fdr < fdr_thr & abs(lfc) >= lfc_thr
sets <- list()
sets[[opt$up_name]] <- unique(genes[sig & lfc > 0])
sets[[opt$down_name]] <- unique(genes[sig & lfc < 0])

sym2ent <- suppressMessages(suppressWarnings(
  bitr(universe, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)))
to_entrez <- function(s) unique(sym2ent$ENTREZID[sym2ent$SYMBOL %in% s])
universe_entrez <- to_entrez(universe)

as_table <- function(res) {
  df <- if (is.null(res)) data.frame() else as.data.frame(res)
  if (nrow(df)) df$significant <- df$p.adjust < 0.05 & df$qvalue < 0.05
  df
}
write_tsv <- function(df, name) {
  write.table(df, file.path(opt$out_dir, name), sep = "\t", quote = FALSE, row.names = FALSE)
}

hallmark <- NULL
if (!is.null(opt$hallmark_gmt)) {
  hallmark <- read.gmt(opt$hallmark_gmt)
} else if (opt$hallmark_msigdbr) {
  h <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
  hallmark <- data.frame(term = h$gs_name, gene = h$gene_symbol)
}

info <- c(sprintf("DE table: %s", opt$de),
          sprintf("genes tested (background): %d; mapped to Entrez: %d",
                  length(universe), length(universe_entrez)),
          sprintf("DE call: %s < %g and |%s| >= %g", opt$fdr_col, fdr_thr, opt$logfc_col, lfc_thr))
for (lab in names(sets)) {
  g <- sets[[lab]]
  go <- as_table(enrichGO(gene = to_entrez(g), universe = universe_entrez, OrgDb = org.Hs.eg.db,
                          keyType = "ENTREZID", ont = "BP", pAdjustMethod = "BH",
                          pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 10, maxGSSize = 500,
                          readable = TRUE))
  write_tsv(go, sprintf("go_bp_%s.tsv", lab))
  line <- sprintf("%s: %d genes; GO BP terms tested %d, significant %d", lab, length(g),
                  nrow(go), if (nrow(go)) sum(go$significant) else 0)
  if (!is.null(hallmark)) {
    hm <- as_table(enricher(g, universe = universe, TERM2GENE = hallmark, pAdjustMethod = "BH",
                            pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 10, maxGSSize = 500))
    write_tsv(hm, sprintf("hallmark_%s.tsv", lab))
    line <- sprintf("%s; Hallmark sets tested %d, significant %d", line, nrow(hm),
                    if (nrow(hm)) sum(hm$significant) else 0)
  }
  info <- c(info, line)
  if (nrow(go)) {
    cat(sprintf("\nTop GO BP terms, %s:\n", lab))
    print(head(go[, c("ID", "Description", "GeneRatio", "p.adjust")], 10), row.names = FALSE)
  }
}

pkgs <- c("clusterProfiler", "org.Hs.eg.db", "GO.db", if (opt$hallmark_msigdbr) "msigdbr")
info <- c(info, R.version.string,
          sprintf("%s %s", pkgs, sapply(pkgs, function(p) as.character(packageVersion(p)))))
writeLines(info, file.path(opt$out_dir, "enrichment_run_info.txt"))
cat("\n"); cat(info, sep = "\n")
