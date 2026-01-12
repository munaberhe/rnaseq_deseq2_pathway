#!/usr/bin/env Rscript

# 01_deseq2_analysis.R
# Differential expression analysis on the airway RNA-seq dataset using DESeq2

suppressPackageStartupMessages({
  library(DESeq2)
  library(airway)
  library(tidyverse)
})

cat("Loading airway dataset...\n")
data("airway")

# airway: SummarizedExperiment with counts + sample metadata
se <- airway

# Make sure metadata has the condition column we want
colData(se)$dex <- relevel(colData(se)$dex, ref = "untrt")
table(colData(se)$dex)

# Construct DESeqDataSet
dds <- DESeqDataSet(se, design = ~ dex)

# Pre-filter: keep genes with a minimum count
keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]

cat("Running DESeq2...\n")
dds <- DESeq(dds)

# Get results for treated vs untreated
res <- results(dds, contrast = c("dex", "trt", "untrt"))
res <- lfcShrink(dds, coef = "dex_trt_vs_untrt", res = res, type = "apeglm")

# Order by adjusted p value
res_ordered <- res[order(res$padj), ]
res_df <- as.data.frame(res_ordered) %>%
  rownames_to_column("gene")

# Save results
if (!dir.exists("results")) dir.create("results", recursive = TRUE)
write.csv(res_df, file = "results/deseq2_results_airway.csv", row.names = FALSE)

cat("Top 10 differentially expressed genes:\n")
print(head(res_df, 10))

# Volcano plot
if (!dir.exists("figures")) dir.create("figures", recursive = TRUE)

cat("Creating volcano plot...\n")

res_df <- res_df %>%
  mutate(
    neg_log10_padj = -log10(padj),
    sig = ifelse(padj < 0.05 & abs(log2FoldChange) > 1, "significant", "not_significant")
  )

p_volcano <- ggplot(res_df, aes(x = log2FoldChange, y = neg_log10_padj, color = sig)) +
  geom_point(alpha = 0.6, size = 1) +
  scale_color_manual(values = c("significant" = "red", "not_significant" = "grey50")) +
  theme_minimal() +
  labs(
    title = "Volcano plot: airway (trt vs untrt)",
    x = "log2 fold-change",
    y = "-log10 adjusted p-value",
    color = "Significance"
  )

ggsave("figures/volcano_airway_deseq2.png", p_volcano, width = 6, height = 4, dpi = 300)

cat("DESeq2 analysis complete. Results saved in 'results/' and 'figures/'.\n")

