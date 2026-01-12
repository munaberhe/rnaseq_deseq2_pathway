#!/usr/bin/env Rscript

# 02_pathway_analysis.R
# GO enrichment analysis of DE genes using clusterProfiler

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(tidyverse)
})

# Load DESeq2 results
res_file <- "results/deseq2_results_airway.csv"
if (!file.exists(res_file)) {
  stop("Could not find ", res_file, ". Please run 01_deseq2_analysis.R first.")
}

res_df <- read.csv(res_file)

# Filter significantly up/down-regulated genes
sig_genes <- res_df %>%
  filter(!is.na(padj), padj < 0.05, abs(log2FoldChange) > 1)

cat("Number of significant genes (padj < 0.05, |log2FC| > 1): ",
    nrow(sig_genes), "\n")

# Map gene identifiers to Entrez IDs for clusterProfiler
# airway dataset uses Ensembl IDs as rownames originally – here we assume 'gene'
# column holds Ensembl-like IDs; adjust mapping as needed.
genes <- sig_genes$gene

# Try mapping with org.Hs.eg.db (ENSEMBL -> ENTREZID)
mapped <- bitr(genes,
               fromType = "ENSEMBL",
               toType = "ENTREZID",
               OrgDb = org.Hs.eg.db)

entrez_ids <- unique(mapped$ENTREZID)
cat("Number of mapped Entrez IDs: ", length(entrez_ids), "\n")

if (length(entrez_ids) == 0) {
  stop("No Entrez IDs could be mapped. Check gene ID formats.")
}

# GO enrichment (Biological Process)
ego_bp <- enrichGO(
  gene          = entrez_ids,
  OrgDb         = org.Hs.eg.db,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  readable      = TRUE
)

# Save results
if (!dir.exists("results")) dir.create("results", recursive = TRUE)
write.csv(as.data.frame(ego_bp),
          file = "results/go_enrichment_airway_BP.csv",
          row.names = FALSE)

cat("Top enriched GO terms (BP):\n")
print(head(as.data.frame(ego_bp)[, c("ID", "Description", "p.adjust")], 10))

# Simple barplot of top GO terms
if (!dir.exists("figures")) dir.create("figures", recursive = TRUE)

p_bar <- barplot(ego_bp, showCategory = 10) +
  ggplot2::ggtitle("Top GO BP terms for DE genes (airway)")

ggplot2::ggsave("figures/go_bp_barplot_airway.png", p_bar, width = 7, height = 5, dpi = 300)

cat("GO enrichment analysis complete. Results saved in 'results/' and 'figures/'.\n")

