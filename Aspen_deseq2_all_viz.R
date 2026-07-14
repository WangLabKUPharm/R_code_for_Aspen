#!/usr/bin/env Rscript
# =============================================================================
# PBL vs NBI (ACC) -- full pipeline: load counts -> DESeq2 -> all visualizations
# =============================================================================
# CONFIG
# =============================================================================
INPUT_CSV     <- "PBL5_vs_NBI6.csv"   # Gene_name + 5 PBL + 6 NBI raw counts
OUT_DIR       <- "."
CONTRAST_NAME <- "PBL_vs_NBI"
N_PBL         <- 5
N_NBI         <- 6
PADJ_CUTOFF   <- 0.05
LFC_CUTOFF    <- 0.6
TOP_LABEL_N   <- 30      # genes labeled on volcano
TOP_N_HEATMAP <- 50      # top DE genes in heatmap

# =============================================================================
# INSTALL (run once; safe to leave in -- skips anything already installed)
# =============================================================================
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("DESeq2", quietly = TRUE)) BiocManager::install("DESeq2", update = FALSE, ask = FALSE)
for (pkg in c("ggplot2", "ggrepel", "dplyr", "tibble", "pheatmap", "RColorBrewer")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
  library(dplyr)
  library(pheatmap)
  library(RColorBrewer)
})

# =============================================================================
# LOAD DATA
# =============================================================================
raw <- read.csv(file.path(OUT_DIR, INPUT_CSV), stringsAsFactors = FALSE, check.names = FALSE)

# Duplicate column names (from featureCounts export) -> assign explicit sample names
stopifnot(ncol(raw) == 1 + N_PBL + N_NBI)
sample_names <- c(paste0("PBL_", seq_len(N_PBL)), paste0("NBI_", seq_len(N_NBI)))
colnames(raw) <- c("Gene_name", sample_names)

# ---------------------------------------------------------------------------
# Sanity filter: drop contaminating non-count rows.
# ---------------------------------------------------------------------------
count_cols <- sample_names
is_numeric_row <- apply(raw[, count_cols], 1, function(x) all(!is.na(suppressWarnings(as.numeric(x)))))

if (any(!is_numeric_row)) {
  dropped <- raw[!is_numeric_row, ]
  cat(sprintf("\n[WARNING] Dropping %d non-numeric row(s) from counts table (likely leaked featureCounts .summary stats or header rows):\n",
              nrow(dropped)))
  print(dropped[, 1, drop = FALSE])
  write.csv(dropped, file.path(OUT_DIR, paste0("DROPPED_rows_", CONTRAST_NAME, ".csv")), row.names = FALSE)
}

raw_clean <- raw[is_numeric_row, ]
raw_clean[, count_cols] <- lapply(raw_clean[, count_cols], as.numeric)

# Collapse duplicate gene symbols by summing counts
counts_df <- raw_clean %>%
  group_by(Gene_name) %>%
  summarise(across(everything(), sum), .groups = "drop")

counts_mat <- as.matrix(counts_df[, -1])
rownames(counts_mat) <- counts_df$Gene_name
mode(counts_mat) <- "integer"

# =============================================================================
# COLDATA / DESeq2
# =============================================================================
condition <- factor(c(rep("PBL", N_PBL), rep("NBI", N_NBI)), levels = c("NBI", "PBL"))
coldata <- data.frame(row.names = sample_names, condition = condition)

dds <- DESeqDataSetFromMatrix(countData = counts_mat, colData = coldata, design = ~condition)
dds <- dds[rowSums(counts(dds)) > 0, ]   # drop all-zero genes
dds <- DESeq(dds)

res <- results(dds, contrast = c("condition", "PBL", "NBI"), alpha = PADJ_CUTOFF)
res_df <- as.data.frame(res) %>%
  tibble::rownames_to_column("Gene_name") %>%
  arrange(padj)

write.csv(res_df, file.path(OUT_DIR, paste0("DESeq2_", CONTRAST_NAME, ".csv")), row.names = FALSE)

# =============================================================================
# VOLCANO PLOT
# =============================================================================
plot_df <- res_df %>%
  filter(!is.na(padj), !is.na(log2FoldChange)) %>%
  mutate(
    sig = case_when(
      padj < PADJ_CUTOFF & log2FoldChange >=  LFC_CUTOFF ~ "Up in PBL",
      padj < PADJ_CUTOFF & log2FoldChange <= -LFC_CUTOFF ~ "Up in NBI",
      TRUE ~ "NS"
    ),
    neg_log10_padj = -log10(padj)
  )

label_genes <- plot_df %>%
  filter(sig != "NS") %>%
  arrange(padj) %>%
  slice_head(n = TOP_LABEL_N)

cols <- c("Up in PBL" = "#d73027", "Up in NBI" = "#4575b4", "NS" = "grey75")

p_volcano <- ggplot(plot_df, aes(x = log2FoldChange, y = neg_log10_padj, color = sig)) +
  geom_point(alpha = 0.6, size = 1.3) +
  scale_color_manual(values = cols) +
  geom_vline(xintercept = c(-LFC_CUTOFF, LFC_CUTOFF), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(PADJ_CUTOFF), linetype = "dashed", color = "grey40") +
  geom_text_repel(data = label_genes, aes(label = Gene_name),
                  size = 3, max.overlaps = 20, color = "black",
                  segment.size = 0.3, show.legend = FALSE) +
  labs(
    title = "PBL vs NBI (ACC)",
    x = expression(log[2]~"Fold Change (PBL / NBI)"),
    y = expression(-log[10]~"adjusted p-value"),
    color = NULL
  ) +
  theme_bw(base_size = 13) +
  theme(panel.grid.minor = element_blank(), legend.position = "top")

ggsave(file.path(OUT_DIR, paste0("volcano_", CONTRAST_NAME, ".png")), p_volcano, width = 7, height = 6.5, dpi = 300)

# =============================================================================
# PCA PLOT (variance-stabilized data)
# =============================================================================
vsd <- vst(dds, blind = TRUE)

pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
pct_var <- round(100 * attr(pca_data, "percentVar"))

p_pca <- ggplot(pca_data, aes(PC1, PC2, color = condition, label = name)) +
  geom_point(size = 3.5, alpha = 0.85) +
  geom_text_repel(size = 3, show.legend = FALSE) +
  scale_color_manual(values = c("PBL" = "#d73027", "NBI" = "#4575b4")) +
  labs(
    title = "PCA — variance-stabilized counts",
    x = paste0("PC1: ", pct_var[1], "% variance"),
    y = paste0("PC2: ", pct_var[2], "% variance"),
    color = "Condition"
  ) +
  theme_bw(base_size = 13) +
  theme(panel.grid.minor = element_blank())

ggsave(file.path(OUT_DIR, paste0("PCA_", CONTRAST_NAME, ".png")), p_pca, width = 6.5, height = 5.5, dpi = 300)

# =============================================================================
# SAMPLE-TO-SAMPLE DISTANCE HEATMAP
# =============================================================================
sample_dists <- dist(t(assay(vsd)))
dist_mat <- as.matrix(sample_dists)

png(file.path(OUT_DIR, paste0("sample_distance_heatmap_", CONTRAST_NAME, ".png")),
    width = 6, height = 5.5, units = "in", res = 300)
pheatmap(
  dist_mat,
  clustering_distance_rows = sample_dists,
  clustering_distance_cols = sample_dists,
  col = colorRampPalette(rev(brewer.pal(9, "Blues")))(255),
  main = "Sample-to-sample distances (VST)"
)
dev.off()

# =============================================================================
# MA PLOT
# =============================================================================
ma_df <- res_df %>%
  filter(!is.na(padj), !is.na(baseMean)) %>%
  mutate(sig = padj < PADJ_CUTOFF)

p_ma <- ggplot(ma_df, aes(x = log10(baseMean + 1), y = log2FoldChange, color = sig)) +
  geom_point(alpha = 0.5, size = 1.1) +
  scale_color_manual(values = c("TRUE" = "#d73027", "FALSE" = "grey70"),
                     labels = c("TRUE" = paste0("padj < ", PADJ_CUTOFF), "FALSE" = "NS"),
                     name = NULL) +
  geom_hline(yintercept = 0, color = "grey30", linetype = "dashed") +
  labs(
    title = "MA plot",
    x = expression(log[10]~"(mean normalized counts + 1)"),
    y = expression(log[2]~"Fold Change (PBL / NBI)")
  ) +
  theme_bw(base_size = 13) +
  theme(panel.grid.minor = element_blank(), legend.position = "top")

ggsave(file.path(OUT_DIR, paste0("MA_plot_", CONTRAST_NAME, ".png")), p_ma, width = 6.5, height = 5.5, dpi = 300)

# =============================================================================
# DISPERSION ESTIMATES (built-in DESeq2 diagnostic)
# =============================================================================
png(file.path(OUT_DIR, paste0("dispersion_", CONTRAST_NAME, ".png")),
    width = 6, height = 5.5, units = "in", res = 300)
plotDispEsts(dds, main = "Dispersion estimates")
dev.off()

# =============================================================================
# TOP-DE-GENE HEATMAP (z-scored VST values)
# =============================================================================
top_genes <- res_df %>%
  filter(!is.na(padj)) %>%
  arrange(padj) %>%
  slice_head(n = TOP_N_HEATMAP) %>%
  pull(Gene_name)

vsd_mat <- assay(vsd)[top_genes, , drop = FALSE]
vsd_z <- t(scale(t(vsd_mat)))   # row z-score

annotation_col <- data.frame(
  Condition = colData(dds)$condition,
  row.names = colnames(vsd_z)
)
ann_colors <- list(Condition = c(PBL = "#d73027", NBI = "#4575b4"))

png(file.path(OUT_DIR, paste0("top_DEgene_heatmap_", CONTRAST_NAME, ".png")),
    width = 7, height = 9, units = "in", res = 300)
pheatmap(
  vsd_z,
  annotation_col = annotation_col,
  annotation_colors = ann_colors,
  color = colorRampPalette(c("#4575b4", "white", "#d73027"))(255),
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = TRUE,
  fontsize_row = 6,
  main = paste0("Top ", TOP_N_HEATMAP, " DE genes (row z-score, VST)")
)
dev.off()

# =============================================================================
# SUMMARY
# =============================================================================
n_up_pbl <- sum(plot_df$sig == "Up in PBL")
n_up_nbi <- sum(plot_df$sig == "Up in NBI")
cat(sprintf("\nDESeq2 complete: %d genes tested, %d up in PBL, %d up in NBI (padj<%.2f, |log2FC|>=%.1f)\n",
            nrow(res_df), n_up_pbl, n_up_nbi, PADJ_CUTOFF, LFC_CUTOFF))
cat("\nFigures written:\n")
cat(sprintf(" - volcano_%s.png\n", CONTRAST_NAME))
cat(sprintf(" - PCA_%s.png\n", CONTRAST_NAME))
cat(sprintf(" - sample_distance_heatmap_%s.png\n", CONTRAST_NAME))
cat(sprintf(" - MA_plot_%s.png\n", CONTRAST_NAME))
cat(sprintf(" - dispersion_%s.png\n", CONTRAST_NAME))
cat(sprintf(" - top_DEgene_heatmap_%s.png\n", CONTRAST_NAME))
cat(sprintf("\nAll outputs written to: %s\n", normalizePath(OUT_DIR)))