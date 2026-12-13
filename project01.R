library(tidyverse)
library(airway)
library(DESeq2)

data("airway", package = "airway")
airway
View(airway)
#colData(airway)
counts <- assay(airway)
#head(counts)
sample_info <- as.data.frame(colData(airway))
table(sample_info$dex)
table(sample_info$cell)

dds <- DESeqDataSet(
  airway,
  design = ~ cell + dex
)                                                                                                   
dds <- DESeq(dds)

res1 <- results(dds,
  contrast = c("dex", "trt", "untrt")
)

results_data <- as.data.frame(res1)

head(results_data)

summary(res1)

significant_genes <- results_data %>%
  filter(!is.na(padj)) %>%
  filter(padj < 0.05) %>%
  arrange(padj)
nrow(significant_genes)
head(significant_genes, 10)
write.csv(
  significant_genes,
  "significant_genes.csv",
  row.names = TRUE
)

library(EnhancedVolcano)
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
vsd <- vst(dds, blind = FALSE)
plotPCA(vsd, intgroup = "dex") 

install.packages(c("pheatmap", "RColorBrewer"))
library(pheatmap)
top_genes <- head(rownames(significant_genes), 20)
gene_matrix <- assay(vsd)[top_genes, ]
pheatmap(
  gene_matrix,
  scale = "row",
  annotation_col = as.data.frame(colData(vsd)["dex"]),
  main = "Top 20 Differentially Expressed Genes"
)
upregulated <- significant_genes %>%
  filter(log2FoldChange > 0)

downregulated <- significant_genes %>%
  filter(log2FoldChange < 0)

nrow(upregulated)
nrow(downregulated)
BiocManager::install("org.Hs.eg.db")

library(org.Hs.eg.db)
library(AnnotationDbi)
gene_ids <- rownames(significant_genes)
gene_symbols <- mapIds(
  org.Hs.eg.db,
  keys = gene_ids,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)
significant_genes$gene_symbol <- gene_symbols
head(significant_genes[, c(
  "gene_symbol",
  "log2FoldChange",
  "padj"
)], 10)
gene_ids <- rownames(significant_genes)
all_gene_ids <- rownames(results_data)
all_gene_ids <- all_gene_ids[!is.na(results_data$padj)]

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
head(as.data.frame(ego), 10)
dotplot(ego, showCategory = 15) +
  ggtitle("GO Biological Process Enrichment")
dotplot(ego, showCategory = 15) +
  ggtitle("GO Biological Process Enrichment")

top10_clean <- significant_genes %>%
  select(gene_symbol, baseMean, log2FoldChange, padj) %>%
  arrange(padj) %>%
  slice_head(n = 10) %>%
  as_tibble()

print(top10_clean)
view(top10_clean)
