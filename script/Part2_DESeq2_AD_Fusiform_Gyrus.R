suppressPackageStartupMessages({
  library(DESeq2)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(tidyverse)
  library(pheatmap)
  library(ComplexHeatmap)
  library(EnhancedVolcano)
  library(RColorBrewer)
  library(viridis)
  library(vegan)
  library(clusterProfiler)
  library(enrichplot)
})
# 2. GLOBAL USER SETTINGS
COUNTS_FILE   <- "input/counts_matrix.csv"
METADATA_FILE <- "input/sample_metadata.csv"
QC_FILE       <- "input/qc_summary.csv"

OUTDIR <- "RNAseq_results"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

MIN_COUNT   <- 10
MIN_SAMPLES <- 5
PADJ_THRESHOLD <- 0.05
LFC_THRESHOLD  <- 1.0

VOLCANO_PADJ   <- 0.05
VOLCANO_LFC    <- 1.0

TOP_HEATMAP_N  <- 30
TOP_RANKED_N   <- 500

TREATMENT_COLUMN <- "condition"
BLOCK_COLUMN     <- "pair"
REFERENCE_LEVEL  <- "Control"
TREATED_LEVEL    <- "AD"
# 3. HELPER FUNCTIONS
section <- function(title) {
  cat("\n", paste(rep("=", 90), collapse = ""), "\n", title, "\n",
      paste(rep("=", 90), collapse = ""), "\n", sep = "")
}

save_ggplot <- function(plot_object, filename, width = 8, height = 6, dpi = 300) {
  ggsave(
    filename = file.path(OUTDIR, filename),
    plot     = plot_object,
    width    = width,
    height   = height,
    dpi      = dpi
  )
}
section("TEST")
check_integer_counts <- function(x) {
  if (any(is.na(x))) {
    stop("Count matrix contains NA values. Raw count matrices must not contain NA.")
  }
  if (any(x < 0)) {
    stop("Count matrix contains negative numbers. Counts must be >= 0.")
  }
  if (any(abs(x - round(x)) > .Machine$double.eps^0.5)) {
    warning("Some count values are not integers. DESeq2 expects raw integer-like read counts.")
  }
}

match_samples <- function(counts_data, metadata) {
  if (!setequal(colnames(counts_data), rownames(metadata))) {
    print(setdiff(colnames(counts_data), rownames(metadata)))
    print(setdiff(rownames(metadata), colnames(counts_data)))
    stop("Sample IDs in count matrix and metadata do not contain the same sample set.")
  }
  metadata <- metadata[colnames(counts_data), , drop = FALSE]
  stopifnot(identical(colnames(counts_data), rownames(metadata)))
  message("--> Sample matching passed and metadata order is synchronized.")
  return(metadata)
}

annotate_deseq_results <- function(res_object, organism_db, keytype = "ENSEMBL") {
  clean_ids <- gsub("\\..*", "", rownames(res_object))
  res_object$symbol <- mapIds(organism_db, keys = clean_ids, column = "SYMBOL",
                              keytype = keytype, multiVals = "first")
  res_object$entrez <- mapIds(organism_db, keys = clean_ids, column = "ENTREZID",
                              keytype = keytype, multiVals = "first")
  out <- as.data.frame(res_object) %>%
    rownames_to_column("gene_id")
  return(out)
}

has_results <- function(x) {
  !is.null(x) && nrow(as.data.frame(x)) > 0
}
# 4. IMPORT COUNT MATRIX AND METADATA FROM PART 1
section("IMPORTING COUNT MATRIX AND SAMPLE METADATA")

counts_data  <- read.csv(COUNTS_FILE, row.names = 1, check.names = FALSE)
metadata_raw <- read.csv(METADATA_FILE, check.names = FALSE)

colData_human <- data.frame(
  condition = metadata_raw$Condition,
  sex       = metadata_raw$Sex,
  age       = metadata_raw$Age,
  pair      = metadata_raw$Pair,
  row.names = metadata_raw$Sample_id
)

message("--> Count matrix dimensions: ", nrow(counts_data), " genes x ", ncol(counts_data), " samples")

print(colData_human)
print(head(counts_data))
# 5. TABLE 1: DEMOGRAPHICS AND BALANCE TESTS
section("TABLE 1: DEMOGRAPHICS")
age_test <- t.test(age ~ condition, data = colData_human)

sex_test <- fisher.test(table(colData_human$condition, colData_human$sex))

table1 <- colData_human %>%
  group_by(condition) %>%
  summarise(
    n         = n(),
    female    = sum(sex == "female"),
    male      = sum(sex == "male"),
    age_mean  = round(mean(age), 1),
    age_sd    = round(sd(age), 1),
    age_range = paste0(min(age), "-", max(age))
  ) %>%
  mutate(age_t_test_p  = signif(age_test$p.value, 3),
         sex_fisher_p = signif(sex_test$p.value, 3))

qc <- read.csv(QC_FILE)
qc_means <- qc %>%
  group_by(Condition) %>%
  summarise(raw_reads_million = round(mean(raw_reads) / 1e6, 1),
            alignment_pct     = round(mean(overall_alignment_rate), 1),
            assigned_pct      = round(mean(pct_assigned), 1))
table1 <- left_join(table1, qc_means, by = c("condition" = "Condition"))
as.data.frame(table1)
print(table1)
write.csv(table1, file.path(OUTDIR, "Table1_demographics.csv"), row.names = FALSE)

# 6. VALIDATE COUNTS AND METADATA
section("VALIDATING INPUT DATA")
non_numeric <- !vapply(counts_data, is.numeric, logical(1))
if (any(non_numeric)) {
  stop("Non-numeric columns found in count matrix: ",
       paste(names(counts_data)[non_numeric], collapse = ", "))
}

check_integer_counts(as.matrix(counts_data))

required_columns <- c(BLOCK_COLUMN, TREATMENT_COLUMN)
if (!all(required_columns %in% colnames(colData_human))) {
  stop("Metadata must contain columns: ", paste(required_columns, collapse = ", "))
}

colData_human <- match_samples(counts_data, colData_human)

colData_human[[TREATMENT_COLUMN]] <- factor(colData_human[[TREATMENT_COLUMN]])
colData_human[[BLOCK_COLUMN]]     <- factor(colData_human[[BLOCK_COLUMN]])
colData_human$sex                 <- factor(colData_human$sex)

str(colData_human)
print(levels(colData_human[[TREATMENT_COLUMN]]))
print(levels(colData_human[[BLOCK_COLUMN]]))
# 7. CONSTRUCT DESeqDataSet
section("CONSTRUCTING DESeq2 DATASET")
dds <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(counts_data)),
  colData   = colData_human,
  design    = ~ pair + condition
)
print(dds)

# 8. PREFILTER LOW-COUNT GENES
section("PREFILTERING LOW-COUNT GENES")
genes_before <- nrow(dds)
keep <- rowSums(counts(dds) >= MIN_COUNT) >= MIN_SAMPLES
dds <- dds[keep, ]
genes_after <- nrow(dds)
c(before = genes_before, after = genes_after)
# 9. SET FACTOR REFERENCE LEVELS
section("SETTING REFERENCE LEVELS")
dds$condition <- relevel(factor(dds$condition), ref = REFERENCE_LEVEL)
print(levels(dds$condition))

# 10. RAW-COUNT QUALITY CONTROL
section("RAW-COUNT QUALITY CONTROL")
raw_counts   <- counts(dds)
library_sizes <- colSums(raw_counts)

library_size_df <- data.frame(
  sample       = names(library_sizes),
  library_size = as.numeric(library_sizes),
  condition    = dds$condition,
  pair         = dds$pair
)

p_library <- ggplot(library_size_df,
                    aes(x = reorder(sample, library_size), y = library_size, fill = condition)) +
  geom_col() +
  coord_flip() +
  labs(title = "Raw Library Size per Sample", x = "Sample", y = "Total mapped gene counts") +
  theme_bw(base_size = 12)

print(p_library)
save_ggplot(p_library, "01_raw_library_sizes.png", 8, 5)
# 11. VST TRANSFORMATION AND EXPLORATORY QC
section("VARIANCE STABILIZING TRANSFORMATION")
vsdata <- vst(dds, blind = FALSE)
vst_matrix <- assay(vsdata)
write.csv(vst_matrix, file = file.path(OUTDIR, "vst_expression_matrix.csv"), row.names = TRUE)

# 12. PCA AND GLOBAL HYPOTHESIS TEST (FIGURE 4)
section("PCA")
pcaData <- plotPCA(vsdata, intgroup = c("condition", "pair"), returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"), 1)

p_pca <- ggplot(pcaData, aes(x = PC1, y = PC2, color = condition, shape = pair)) +
  geom_point(size = 4) +
  geom_text(aes(label = name), vjust = -1.2, size = 3, show.legend = FALSE) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA: AD vs Control fusiform gyrus samples") +
  theme_bw(base_size = 12)

print(p_pca)
save_ggplot(p_pca, "02_PCA.png", 8, 6)
permanova <- adonis2(dist(t(vst_matrix)) ~ condition,
                     data = as.data.frame(colData(dds)), permutations = 999)
print(permanova)

pc1_test <- wilcox.test(PC1 ~ condition, data = pcaData)
print(pc1_test)

pca_tests <- data.frame(
  test      = c("PERMANOVA: AD vs Control", "Wilcoxon: PC1 AD vs Control"),
  R2        = c(permanova$R2[1], NA),
  statistic = c(permanova$F[1], pc1_test$statistic),
  p_value   = c(permanova$`Pr(>F)`[1], pc1_test$p.value)
)
print(pca_tests)
write.csv(pca_tests, file.path(OUTDIR, "PCA_hypothesis_tests.csv"), row.names = FALSE)

# 13. SAMPLE-TO-SAMPLE DISTANCE HEATMAP
section("SAMPLE DISTANCE HEATMAP")
sampleDists <- dist(t(vst_matrix))
sampleDistMatrix <- as.matrix(sampleDists)

sample_labels <- paste(colnames(vst_matrix), dds$condition, dds$pair, sep = " | ")
rownames(sampleDistMatrix) <- sample_labels
colnames(sampleDistMatrix) <- sample_labels

png(file.path(OUTDIR, "03_sample_distance_heatmap.png"), width = 2200, height = 2000, res = 250)
pheatmap(sampleDistMatrix,
         clustering_distance_rows = sampleDists,
         clustering_distance_cols = sampleDists,
         col = colorRampPalette(rev(brewer.pal(9, "Blues")))(255),
         main = "Sample-to-Sample Euclidean Distance")
dev.off()

pheatmap(sampleDistMatrix,
         clustering_distance_rows = sampleDists,
         clustering_distance_cols = sampleDists,
         col = colorRampPalette(rev(brewer.pal(9, "Blues")))(255),
         main = "Sample-to-Sample Euclidean Distance")

# 14. SAMPLE-CORRELATION HEATMAP
section("SAMPLE CORRELATION HEATMAP")
sample_cor <- cor(vst_matrix, method = "pearson")

annotation_col <- data.frame(Condition = dds$condition, Pair = dds$pair)
rownames(annotation_col) <- colnames(vst_matrix)

png(file.path(OUTDIR, "04_sample_correlation_heatmap.png"), width = 2200, height = 2000, res = 250)
pheatmap(sample_cor, annotation_col = annotation_col, annotation_row = annotation_col,
         main = "Pearson Correlation of VST Expression Profiles")
dev.off()
# 15. RUN DESeq2
section("RUNNING DESeq2")
dds <- DESeq(dds)
print(resultsNames(dds))

# 16. DISPERSION PLOT
section("DISPERSION DIAGNOSTIC")
png(file.path(OUTDIR, "05_dispersion_estimates.png"), width = 1800, height = 1500, res = 250)
plotDispEsts(dds)
dev.off()
plotDispEsts(dds)

# 17. EXTRACT DESeq2 STATISTICAL RESULTS
section("EXTRACTING DESeq2 RESULTS")
res_raw <- results(dds, contrast = c(TREATMENT_COLUMN, TREATED_LEVEL, REFERENCE_LEVEL),
                   alpha = PADJ_THRESHOLD)
summary(res_raw)

n_tested      <- sum(!is.na(res_raw$padj))
n_significant <- sum(res_raw$padj < PADJ_THRESHOLD, na.rm = TRUE)

global_decision <- ifelse(n_significant > 0,
                          "REJECT H0: gene expression differs between AD and Control",
                          "FAIL TO REJECT H0: no gene is significant at FDR < 0.05")

hypothesis_summary <- data.frame(
  quantity = c("Genes tested (non-NA padj)", "Genes with padj < 0.05 (any fold change)",
               "PERMANOVA R2 (AD vs Control)", "PERMANOVA p-value", "Global H0 decision"),
  value    = c(n_tested, n_significant, round(permanova$R2[1], 3),
               permanova$`Pr(>F)`[1], global_decision)
)
print(hypothesis_summary)
write.csv(hypothesis_summary, file.path(OUTDIR, "hypothesis_testing_summary.csv"), row.names = FALSE)

# 18. LOG2 FOLD-CHANGE SHRINKAGE
section("LFC SHRINKAGE")
coef_name <- "condition_AD_vs_Control"
if (!(coef_name %in% resultsNames(dds))) {
  stop("Expected DESeq2 coefficient not found: ", coef_name)
}

resLFC <- lfcShrink(dds, coef = coef_name, type = "apeglm")
print(hypothesis_summary)
# 19. HUMAN GENE ANNOTATION
section("ANNOTATING HUMAN GENES")
res_df <- annotate_deseq_results(res_object = resLFC, organism_db = org.Hs.eg.db, keytype = "ENSEMBL")

res_df$gene_name <- mapIds(org.Hs.eg.db, keys = gsub("\\..*", "", res_df$gene_id),
                           column = "GENENAME", keytype = "ENSEMBL", multiVals = "first")

res_df$label <- ifelse(is.na(res_df$symbol), res_df$gene_id, res_df$symbol)

res_df <- res_df %>% arrange(padj)
write.csv(res_df, file.path(OUTDIR, "human_deseq2_annotated_all_results.csv"), row.names = FALSE)

# 20. MA PLOT (FIGURE 5)
section("MA PLOT")
png(file.path(OUTDIR, "06_MA_plot_shrunken_LFC.png"), width = 1800, height = 1500, res = 250)
plotMA(resLFC, ylim = c(-4, 4), alpha = PADJ_THRESHOLD, main = "MA Plot: AD vs Control")
dev.off()
plotMA(resLFC, ylim = c(-4, 4), alpha = PADJ_THRESHOLD, main = "MA Plot: AD vs Control")
# 21. VOLCANO PLOT (FIGURE 6)
section("VOLCANO PLOT")
volcano_df <- res_df %>% filter(!is.na(padj), !is.na(log2FoldChange))

p_volcano <- EnhancedVolcano(volcano_df,
                             lab = volcano_df$label,
                             x = "log2FoldChange",
                             y = "padj",
                             pCutoff = VOLCANO_PADJ,
                             FCcutoff = VOLCANO_LFC,
                             pointSize = 2.0,
                             labSize = 3.5,
                             col = c("grey30", "forestgreen", "royalblue", "red2"),
                             title = "Alzheimer's disease vs Control",
                             subtitle = paste0("|log2FC| > ", VOLCANO_LFC, ", adjusted p < ", VOLCANO_PADJ),
                             legendPosition = "right")

png(file.path(OUTDIR, "07_enhanced_volcano.png"), width = 2200, height = 1800, res = 250)
print(p_volcano)
dev.off()
print(p_volcano)
sum(res_df$padj < PADJ_THRESHOLD & abs(res_df$log2FoldChange) > LFC_THRESHOLD, na.rm = TRUE)
table(sign(res_df$log2FoldChange[res_df$padj < PADJ_THRESHOLD & abs(res_df$log2FoldChange) > LFC_THRESHOLD]), useNA = "no")
# 22. TOP DIFFERENTIALLY EXPRESSED GENE HEATMAP (FIGURE 7)
section("TOP-GENE HEATMAP")
valid_order <- which(!is.na(resLFC$padj))
valid_order <- valid_order[order(resLFC$padj[valid_order])]

top_n <- min(TOP_HEATMAP_N, length(valid_order))
top_gene_indices <- valid_order[seq_len(top_n)]
top_mat <- vst_matrix[top_gene_indices, , drop = FALSE]

top_ids_clean <- gsub("\\..*", "", rownames(top_mat))
top_symbols <- mapIds(org.Hs.eg.db, keys = top_ids_clean, column = "SYMBOL",
                      keytype = "ENSEMBL", multiVals = "first")
top_symbols <- ifelse(is.na(top_symbols), top_ids_clean, top_symbols)

scaled_top <- t(scale(t(top_mat)))
rownames(scaled_top) <- make.unique(top_symbols)

ha_col <- HeatmapAnnotation(Condition = dds$condition, Pair = dds$pair)

png(file.path(OUTDIR, "08_top_DE_gene_heatmap.png"), width = 2200, height = 2200, res = 250)
draw(Heatmap(scaled_top,
             name = "Z-score",
             top_annotation = ha_col,
             show_column_names = TRUE,
             cluster_rows = TRUE,
             cluster_columns = TRUE,
             column_title = paste0("Top ", top_n, " Differentially Expressed Genes"),
             row_names_gp = grid::gpar(fontsize = 8)))
dev.off()
draw(Heatmap(scaled_top, name = "Z-score", top_annotation = ha_col,
             column_title = paste0("Top ", top_n, " Differentially Expressed Genes"),
             row_names_gp = grid::gpar(fontsize = 8)))
# 23. EXTRACT SIGNIFICANT DIFFERENTIALLY EXPRESSED GENES (RQ1)
section("SIGNIFICANT DIFFERENTIALLY EXPRESSED GENES")
sigs <- res_df %>%
  filter(!is.na(padj), padj < PADJ_THRESHOLD, abs(log2FoldChange) > LFC_THRESHOLD) %>%
  arrange(padj)

upregulated   <- sigs %>% filter(log2FoldChange > LFC_THRESHOLD)
downregulated <- sigs %>% filter(log2FoldChange < -LFC_THRESHOLD)

top_ranked <- res_df %>% filter(!is.na(padj)) %>% slice_head(n = TOP_RANKED_N)

message("--> Total significant genes: ", nrow(sigs))
message("--> Upregulated genes: ", nrow(upregulated))
message("--> Downregulated genes: ", nrow(downregulated))

write.csv(sigs, file.path(OUTDIR, "human_significant_DE_genes.csv"), row.names = FALSE)
write.csv(upregulated, file.path(OUTDIR, "human_upregulated_genes.csv"), row.names = FALSE)
write.csv(downregulated, file.path(OUTDIR, "human_downregulated_genes.csv"), row.names = FALSE)
write.csv(top_ranked, file.path(OUTDIR, "top500_genes_ranked_by_padj.csv"), row.names = FALSE)

table2 <- rbind(head(upregulated, 10), head(downregulated, 10)) %>%
  select(label, gene_name, baseMean, log2FoldChange, padj)
print(table2)
write.csv(table2, file.path(OUTDIR, "Table2_top_DEGs.csv"), row.names = FALSE)

# 24. EXPORT NORMALIZED COUNTS
section("EXPORTING NORMALIZED COUNTS")
normalized_counts <- counts(dds, normalized = TRUE)
write.csv(normalized_counts, file.path(OUTDIR, "human_DESeq2_normalized_counts.csv"), row.names = TRUE)

size_factor_table <- data.frame(sample = colnames(dds), size_factor = sizeFactors(dds),
                                condition = dds$condition, pair = dds$pair)
write.csv(size_factor_table, file.path(OUTDIR, "human_size_factors.csv"), row.names = FALSE)

# 25. EXPRESSION PLOT FOR AN INDIVIDUAL GENE
section("EXAMPLE INDIVIDUAL-GENE EXPRESSION PLOT")
best_gene_index  <- which.min(res_raw$padj)
best_gene_id     <- rownames(res_raw)[best_gene_index]
best_gene_symbol <- res_df$label[res_df$gene_id == best_gene_id]
message("--> Best gene: ", best_gene_id, " (", best_gene_symbol, ")")

gene_plot_data <- plotCounts(dds, gene = best_gene_id, intgroup = c("condition", "pair"),
                             returnData = TRUE)

p_gene <- ggplot(gene_plot_data, aes(x = condition, y = count, color = pair)) +
  geom_point(size = 4, position = position_jitter(width = 0.08)) +
  scale_y_log10() +
  labs(title = paste("Normalized Expression:", best_gene_symbol),
       x = "Condition", y = "Normalized count (log10 scale)") +
  theme_bw(base_size = 12)
print(p_gene)
save_ggplot(p_gene, "09_example_gene_expression.png", 7, 5)

# 26. P-VALUE DISTRIBUTION (diagnostic)
section("P-VALUE DISTRIBUTION")
pval_df <- data.frame(pvalue = res_raw$pvalue) %>% filter(!is.na(pvalue))
p_pvalues <- ggplot(pval_df, aes(x = pvalue)) +
  geom_histogram(bins = 40, boundary = 0) +
  labs(title = "Distribution of Raw DESeq2 p-values", x = "p-value", y = "Number of genes") +
  theme_bw(base_size = 12)
print(p_pvalues)
save_ggplot(p_pvalues, "10_pvalue_distribution.png", 7, 5)
table2
# 27. GO ENRICHMENT ANALYSIS (FIGURE 8), RESEARCH QUESTION 2
section("GO ENRICHMENT")
universe_entrez <- unique(na.omit(res_df$entrez[!is.na(res_df$padj)]))

up_entrez   <- unique(na.omit(upregulated$entrez))
down_entrez <- unique(na.omit(downregulated$entrez))

if (length(up_entrez) + length(down_entrez) < 20) {
  message("--> Fewer than 20 DEGs: using the top-500 ranked genes for enrichment (exploratory).")
  up_entrez   <- unique(na.omit(top_ranked$entrez[top_ranked$log2FoldChange > 0]))
  down_entrez <- unique(na.omit(top_ranked$entrez[top_ranked$log2FoldChange < 0]))
}

go_bp_up <- enrichGO(gene = up_entrez, universe = universe_entrez, OrgDb = org.Hs.eg.db,
                     keyType = "ENTREZID", ont = "BP", pAdjustMethod = "BH",
                     pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE)
go_bp_down <- enrichGO(gene = down_entrez, universe = universe_entrez, OrgDb = org.Hs.eg.db,
                       keyType = "ENTREZID", ont = "BP", pAdjustMethod = "BH",
                       pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE)

go_mf_up <- enrichGO(gene = up_entrez, universe = universe_entrez, OrgDb = org.Hs.eg.db,
                     keyType = "ENTREZID", ont = "MF", pAdjustMethod = "BH",
                     pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE)
go_mf_down <- enrichGO(gene = down_entrez, universe = universe_entrez, OrgDb = org.Hs.eg.db,
                       keyType = "ENTREZID", ont = "MF", pAdjustMethod = "BH",
                       pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE)

go_cc_up <- enrichGO(gene = up_entrez, universe = universe_entrez, OrgDb = org.Hs.eg.db,
                     keyType = "ENTREZID", ont = "CC", pAdjustMethod = "BH",
                     pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE)
go_cc_down <- enrichGO(gene = down_entrez, universe = universe_entrez, OrgDb = org.Hs.eg.db,
                       keyType = "ENTREZID", ont = "CC", pAdjustMethod = "BH",
                       pvalueCutoff = 0.05, qvalueCutoff = 0.2, readable = TRUE)

write.csv(as.data.frame(go_bp_up),   file.path(OUTDIR, "GO_BP_upregulated.csv"),   row.names = FALSE)
write.csv(as.data.frame(go_bp_down), file.path(OUTDIR, "GO_BP_downregulated.csv"), row.names = FALSE)
write.csv(as.data.frame(go_mf_up),   file.path(OUTDIR, "GO_MF_upregulated.csv"),   row.names = FALSE)
write.csv(as.data.frame(go_mf_down), file.path(OUTDIR, "GO_MF_downregulated.csv"), row.names = FALSE)
write.csv(as.data.frame(go_cc_up),   file.path(OUTDIR, "GO_CC_upregulated.csv"),   row.names = FALSE)
write.csv(as.data.frame(go_cc_down), file.path(OUTDIR, "GO_CC_downregulated.csv"), row.names = FALSE)
sapply(list(BP_up = go_bp_up, BP_down = go_bp_down, MF_up = go_mf_up,
            MF_down = go_mf_down, CC_up = go_cc_up, CC_down = go_cc_down),
       function(x) nrow(as.data.frame(x)))
head(as.data.frame(go_bp_down)[, c("Description", "GeneRatio", "p.adjust", "Count")], 10)
go_compare <- compareCluster(geneClusters = list(Up_in_AD = up_entrez, Down_in_AD = down_entrez),
                             fun = "enrichGO", universe = universe_entrez, OrgDb = org.Hs.eg.db,
                             keyType = "ENTREZID", ont = "BP", pAdjustMethod = "BH",
                             pvalueCutoff = 0.05, readable = TRUE)

if (has_results(go_compare)) {
  p_go <- dotplot(go_compare, showCategory = 10, font.size = 9) +
    ggtitle("GO Biological Process: up- vs down-regulated genes in AD")
  print(p_go)
  save_ggplot(p_go, "11_GO_BP_dotplot.png", 10, 9)
}

if (has_results(go_bp_up)) {
  save_ggplot(barplot(go_bp_up, showCategory = 15) + ggtitle("GO BP - up in AD"),
              "S1_GO_BP_up_barplot.png", 9, 7)
}
if (has_results(go_bp_down)) {
  save_ggplot(barplot(go_bp_down, showCategory = 15) + ggtitle("GO BP - down in AD"),
              "S2_GO_BP_down_barplot.png", 9, 7)
}

# 28. KEGG PATHWAY ANALYSIS (FIGURE 9), RESEARCH QUESTION 2
section("KEGG PATHWAY ENRICHMENT")
kegg_up <- tryCatch(enrichKEGG(gene = up_entrez, organism = "hsa", universe = universe_entrez,
                               pAdjustMethod = "BH", pvalueCutoff = 0.05),
                    error = function(e) NULL)
kegg_down <- tryCatch(enrichKEGG(gene = down_entrez, organism = "hsa", universe = universe_entrez,
                                 pAdjustMethod = "BH", pvalueCutoff = 0.05),
                      error = function(e) NULL)

if (has_results(kegg_up)) {
  kegg_up <- setReadable(kegg_up, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
}
if (has_results(kegg_down)) {
  kegg_down <- setReadable(kegg_down, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
}

write.csv(as.data.frame(kegg_up),   file.path(OUTDIR, "KEGG_upregulated.csv"),   row.names = FALSE)
write.csv(as.data.frame(kegg_down), file.path(OUTDIR, "KEGG_downregulated.csv"), row.names = FALSE)

kegg_compare <- tryCatch(compareCluster(geneClusters = list(Up_in_AD = up_entrez, Down_in_AD = down_entrez),
                                        fun = "enrichKEGG", organism = "hsa", universe = universe_entrez,
                                        pvalueCutoff = 0.05),
                         error = function(e) NULL)
if (has_results(kegg_compare)) {
  p_kegg <- dotplot(kegg_compare, showCategory = 10, font.size = 9) +
    ggtitle("KEGG pathways: up- vs down-regulated genes in AD")
  print(p_kegg)
  save_ggplot(p_kegg, "12_KEGG_dotplot.png", 10, 8)
}

print(as.data.frame(kegg_down)[as.data.frame(kegg_down)$ID == "hsa05010", ])
print(as.data.frame(kegg_up)[as.data.frame(kegg_up)$ID == "hsa05010", ])
c(KEGG_up = nrow(as.data.frame(kegg_up)), KEGG_down = nrow(as.data.frame(kegg_down)))
as.data.frame(kegg_down)[, c("Description", "GeneRatio", "p.adjust", "Count")]
# 29. RESEARCH QUESTION 3: ARE DEGs LINKED TO AD-RELATED PROCESSES?
section("RQ3: AD-RELATED PROCESS TESTS")
get_go_genes <- function(go_id) {
  genes <- AnnotationDbi::select(org.Hs.eg.db, keys = go_id, keytype = "GOALL", columns = "ENTREZID")
  intersect(unique(genes$ENTREZID), universe_entrez)
}

test_category <- function(category_name, go_id, deg_entrez, direction) {
  category_genes <- get_go_genes(go_id)
  degs          <- intersect(deg_entrez, universe_entrez)
  in_both       <- length(intersect(degs, category_genes))
  deg_only      <- length(degs) - in_both
  category_only <- length(category_genes) - in_both
  neither       <- length(universe_entrez) - in_both - deg_only - category_only
  test <- fisher.test(matrix(c(in_both, deg_only, category_only, neither), nrow = 2),
                      alternative = "greater")
  data.frame(category = category_name, go_id = go_id, direction = direction,
             genes_in_category  = length(category_genes),
             DEGs_in_category   = in_both,
             expected_by_chance = round(length(degs) * length(category_genes) /
                                          length(universe_entrez), 1),
             odds_ratio = round(unname(test$estimate), 2),
             p_value    = test$p.value)
}

rq3 <- rbind(
  test_category("Synaptic signaling", "GO:0099536", up_entrez, "Up in AD"),
  test_category("Synaptic signaling", "GO:0099536", down_entrez, "Down in AD"),
  test_category("Nervous system process (neuronal function)", "GO:0050877", up_entrez, "Up in AD"),
  test_category("Nervous system process (neuronal function)", "GO:0050877", down_entrez, "Down in AD"),
  test_category("Inflammatory response", "GO:0006954", up_entrez, "Up in AD"),
  test_category("Inflammatory response", "GO:0006954", down_entrez, "Down in AD"),
  test_category("Microglial cell activation", "GO:0001774", up_entrez, "Up in AD"),
  test_category("Microglial cell activation", "GO:0001774", down_entrez, "Down in AD"),
  test_category("Mitochondrion", "GO:0005739", up_entrez, "Up in AD"),
  test_category("Mitochondrion", "GO:0005739", down_entrez, "Down in AD"),
  test_category("Oxidative phosphorylation", "GO:0006119", up_entrez, "Up in AD"),
  test_category("Oxidative phosphorylation", "GO:0006119", down_entrez, "Down in AD"),
  test_category("Response to amyloid-beta", "GO:1904645", up_entrez, "Up in AD"),
  test_category("Response to amyloid-beta", "GO:1904645", down_entrez, "Down in AD"),
  test_category("Apoptotic process", "GO:0006915", up_entrez, "Up in AD"),
  test_category("Apoptotic process", "GO:0006915", down_entrez, "Down in AD")
)

rq3$FDR <- p.adjust(rq3$p_value, method = "BH")
rq3$significant <- rq3$FDR < 0.05
rq3 <- rq3 %>% arrange(p_value)
print(rq3)
write.csv(rq3, file.path(OUTDIR, "RQ3_AD_process_tests.csv"), row.names = FALSE)

p_rq3 <- ggplot(rq3, aes(x = -log10(FDR), y = reorder(category, -log10(FDR)), fill = direction)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_vline(xintercept = -log10(0.05), linetype = 2) +
  scale_fill_manual(values = c("Up in AD" = "red3", "Down in AD" = "royalblue")) +
  labs(x = "-log10(FDR), one-sided Fisher's exact test", y = NULL,
       title = "AD-related processes among DEGs (RQ3)",
       subtitle = "Dashed line = FDR 0.05; bars to the right of it are significant") +
  theme_bw(base_size = 11)
print(p_rq3)
save_ggplot(p_rq3, "13_RQ3_AD_processes.png", 9, 5.5)

# 30. SAVE FILES AND SUMMARY FOR THE PAPER
section("SUMMARY FOR THE PAPER")
summary_lines <- c(
  paste("Design:", "~ pair + condition"),
  paste("Genes before / after prefilter:", genes_before, "/", genes_after),
  paste("PCA: PC1 =", percentVar[1], "%, PC2 =", percentVar[2], "%"),
  paste("PERMANOVA: R2 =", round(permanova$R2[1], 3), ", p =", permanova$`Pr(>F)`[1]),
  paste("Genes with padj < 0.05:", n_significant, "of", n_tested, "tested"),
  paste("DEGs (padj <", PADJ_THRESHOLD, "& |log2FC| >", LFC_THRESHOLD, "):", nrow(sigs)),
  paste("Up in AD:", nrow(upregulated), "; Down in AD:", nrow(downregulated)),
  paste("Top up genes:", paste(head(upregulated$label, 10), collapse = ", ")),
  paste("Top down genes:", paste(head(downregulated$label, 10), collapse = ", ")),
  paste("GO BP up (top 5):", paste(head(as.data.frame(go_bp_up)$Description, 5), collapse = "; ")),
  paste("GO BP down (top 5):", paste(head(as.data.frame(go_bp_down)$Description, 5), collapse = "; ")),
  paste("KEGG up (top 5):", paste(head(as.data.frame(kegg_up)$Description, 5), collapse = "; ")),
  paste("KEGG down (top 5):", paste(head(as.data.frame(kegg_down)$Description, 5), collapse = "; ")),
  paste("RQ3 significant:", paste(rq3$category[rq3$significant], rq3$direction[rq3$significant], collapse = "; "))
)
cat(summary_lines, sep = "\n")
writeLines(summary_lines, file.path(OUTDIR, "analysis_summary.txt"))

saveRDS(dds, file.path(OUTDIR, "dds_final.rds"))
write.csv(as.data.frame(colData(dds)), file.path(OUTDIR, "sample_metadata_used_in_model.csv"), row.names = TRUE)
writeLines(capture.output(sessionInfo()), file.path(OUTDIR, "sessionInfo.txt"))