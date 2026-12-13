
# ============================================================
# RNA-seq Differential Expression Analysis
# Dataset: Airway (Bioconductor)
# Comparison: Dexamethasone-treated vs Untreated
# ============================================================


# 1. LOAD REQUIRED PACKAGES
# ------------------------------------------------------------

library(tidyverse)
library(airway)
library(DESeq2)
library(EnhancedVolcano)
library(pheatmap)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(clusterProfiler)
library(enrichplot)


# 2. DATA LOADING AND EXPLORATION
# ------------------------------------------------------------

# Load the Airway RNA-seq dataset
data("airway", package = "airway")

# Extract raw gene expression count matrix
# Rows represent genes and columns represent samples
counts <- assay(airway)

# Extract sample-level metadata
sample_info <- as.data.frame(colData(airway))

# Explore the experimental groups
table(sample_info$dex)
table(sample_info$cell)

# Check the count matrix dimensions
dim(counts)


# 3. DIFFERENTIAL GENE EXPRESSION ANALYSIS
# ------------------------------------------------------------

# Create a DESeqDataSet object.
# The design accounts for cell type and treatment condition.
dds <- DESeqDataSet(
  airway,
  design = ~ cell + dex
)

# Perform differential expression analysis
dds <- DESeq(dds)

# Compare dexamethasone-treated samples with untreated samples
res1 <- results(
  dds,
  contrast = c("dex", "trt", "untrt")
)

# Convert results into a data frame
results_data <- as.data.frame(res1)

# Preserve Ensembl gene IDs as an explicit column
results_data$gene_id <- rownames(results_data)

# Summarize differential expression results
summary(res1)


# 4. IDENTIFICATION OF SIGNIFICANT GENES
# ------------------------------------------------------------

# Select genes with adjusted p-value below 0.05
significant_genes <- results_data %>%
  filter(!is.na(padj)) %>%
  filter(padj < 0.05) %>%
  arrange(padj)

# Count significant genes
nrow(significant_genes)

# Display the top 10 significant genes
head(significant_genes, 10)

# Export significant gene results
write.csv(
  significant_genes,
  "significant_genes.csv",
  row.names = FALSE
)


# 5. DATA VISUALIZATION
# ------------------------------------------------------------

# 5.1 Volcano Plot
# Visualize log2 fold changes against adjusted p-values

EnhancedVolcano(
  res1,
  lab = rownames(res1),
  x = "log2FoldChange",
  y = "padj",
  pCutoff = 0.05,
  FCcutoff = 1,
  title = "Dexamethasone vs Untreated",
  subtitle = "Airway gene expression analysis"
)


# 5.2 Variance Stabilizing Transformation and PCA
# VST helps reduce the dependence of variance on mean expression

vsd <- vst(dds, blind = FALSE)

# Visualize sample clustering based on treatment condition
plotPCA(vsd, intgroup = "dex")


# 5.3 Heatmap of Top Differentially Expressed Genes

# Select the top 20 significant genes
top_genes <- head(significant_genes$gene_id, 20)

# Extract normalized expression values
gene_matrix <- assay(vsd)[top_genes, ]

# Generate heatmap with row-wise scaling
pheatmap(
  gene_matrix,
  scale = "row",
  annotation_col = as.data.frame(
    colData(vsd)[, "dex", drop = FALSE]
  ),
  main = "Top 20 Differentially Expressed Genes"
)


# 6. IDENTIFICATION OF UPREGULATED AND DOWNREGULATED GENES
# ------------------------------------------------------------

# Positive log2FoldChange indicates upregulation
upregulated <- significant_genes %>%
  filter(log2FoldChange > 0)

# Negative log2FoldChange indicates downregulation
downregulated <- significant_genes %>%
  filter(log2FoldChange < 0)

# Count genes in each category
nrow(upregulated)
nrow(downregulated)


# 7. GENE ANNOTATION
# ------------------------------------------------------------

# Extract Ensembl IDs of significant genes
gene_ids <- significant_genes$gene_id

# Convert Ensembl IDs into gene symbols
gene_symbols <- mapIds(
  org.Hs.eg.db,
  keys = gene_ids,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

# Add gene symbols to the results table
significant_genes$gene_symbol <- unname(gene_symbols)

# Display annotated gene results
head(
  significant_genes %>%
    select(gene_id, gene_symbol, log2FoldChange, padj),
  10
)


# 8. GENE ONTOLOGY (GO) ENRICHMENT ANALYSIS
# ------------------------------------------------------------

# Define background genes:
# All genes with available adjusted p-values
all_gene_ids <- results_data$gene_id[
  !is.na(results_data$padj)
]

# Perform GO enrichment analysis for Biological Processes
ego <- enrichGO(
  gene = gene_ids,
  universe = all_gene_ids,
  OrgDb = org.Hs.eg.db,
  keyType = "ENSEMBL",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  readable = TRUE
)

# Display the top enriched biological processes
head(as.data.frame(ego), 10)

# Visualize enriched GO terms
dotplot(ego, showCategory = 15) +
  ggtitle("GO Biological Process Enrichment")


# 9. FINAL SUMMARY TABLE
# ------------------------------------------------------------

# Prepare a clean table of the top 10 significant genes
top10_clean <- significant_genes %>%
  select(
    gene_id,
    gene_symbol,
    baseMean,
    log2FoldChange,
    padj
  ) %>%
  arrange(padj) %>%
  slice_head(n = 10) %>%
  as_tibble()

# Display the final summary
print(top10_clean)

# Export the final summary table
write.csv(
  top10_clean,
  "top10_significant_genes.csv",
  row.names = FALSE
)
