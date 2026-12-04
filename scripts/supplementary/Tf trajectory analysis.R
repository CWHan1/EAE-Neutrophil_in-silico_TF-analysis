# ============================================================
# TF Trajectory Analysis – GSE195887 Neutrophils
# Option 1: SCENIC regulon activity along DC2 trajectory
#
# DC2 confirmed as inflammatory trajectory axis:
#   Subcluster 0 (inflammatory) = most negative DC2
#   Subclusters 1-5 (non-inflammatory) = positive DC2
#
# Workflow:
#   1. Load libraries & data
#   2. Verify DC2 captures inflammatory axis
#   3. Correlate SCENIC regulon activity with DC2
#   4. Scatter plot: DC2 correlation vs log2FC
#   5. Waterfall plots: top inflammatory/non-inflammatory TFs
# ============================================================


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 1 – LIBRARIES & DATA                                ║
# ╚══════════════════════════════════════════════════════════════╝

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(pheatmap)
  library(RColorBrewer)
})

# ── Paths ────────────────────────────────────────────────────
OUT_DIR <- "D:/GSE195887/outputs/scATAC"

# ── Load objects ─────────────────────────────────────────────
seurat_neutro  <- readRDS("D:/GSE195887/outputs/GSE195887_neutro_subset_final.rds")
auc_scores     <- read.csv(file.path(OUT_DIR, "SCENIC/auc_scores.csv"),
                           row.names = 1)
regulon_diff   <- read.csv(file.path(OUT_DIR, "SCENIC_regulon_inflam_vs_noninflam.csv"))

# Clean AUCell regulon names
colnames(auc_scores) <- gsub("\\.+$",      "", colnames(auc_scores))
colnames(auc_scores) <- gsub("\\.\\.\\..+", "", colnames(auc_scores))

message("Objects loaded:")
message("  Seurat neutrophil object : ", ncol(seurat_neutro), " cells")
message("  AUCell scores            : ", nrow(auc_scores), " cells x ",
        ncol(auc_scores), " regulons")
message("  Regulon diff             : ", nrow(regulon_diff), " regulons")


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 2 – VERIFY DC2 CAPTURES INFLAMMATORY AXIS          ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n-- Verifying DC2 captures inflammatory trajectory --")

# DC coordinates are stored as metadata columns (not a reduction)
dc_summary <- seurat_neutro@meta.data %>%
  dplyr::group_by(RNA_snn_res.0.3) %>%
  dplyr::summarise(
    mean_DC1 = mean(DC1),
    mean_DC2 = mean(DC2),
    mean_DC3 = mean(DC3),
    mean_Inflammatory_Score = mean(Inflammatory_Score1),
    .groups = "drop"
  ) %>%
  dplyr::arrange(mean_DC2)

message("DC2 values per subcluster (ascending — subcluster 0 should be most negative):")
print(dc_summary)

# Confirm which DC best correlates with inflammatory score
dcs <- c("DC1", "DC2", "DC3", "DC4", "DC5")
dc_cors <- sapply(dcs, function(dc) {
  cor(seurat_neutro@meta.data[[dc]],
      seurat_neutro@meta.data$Inflammatory_Score1,
      method = "spearman")
})

message("\nSpearman correlation of each DC with Inflammatory_Score1:")
print(round(dc_cors, 3))
message("DC2 confirmed as inflammatory axis: r = ", round(dc_cors["DC2"], 3))


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 3 – DC2 CORRELATION WITH SCENIC REGULONS           ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n-- DC2 correlation with SCENIC regulon activity --")

# Match cells
dc2         <- seurat_neutro@meta.data$DC2
names(dc2)  <- colnames(seurat_neutro)
common_cells <- intersect(rownames(auc_scores), names(dc2))
message("Cells matched: ", length(common_cells))

# Spearman correlation per regulon
regulon_dc2_cor <- sapply(colnames(auc_scores), function(reg) {
  cor(auc_scores[common_cells, reg],
      dc2[common_cells],
      method = "spearman",
      use    = "complete.obs")
})

# Build results table
regulon_dc2_df <- data.frame(
  regulon = names(regulon_dc2_cor),
  DC2_cor = regulon_dc2_cor
) %>%
  dplyr::left_join(
    regulon_diff %>%
      dplyr::select(regulon, log2FC, inflam_mean, noninflam_mean),
    by = "regulon"
  ) %>%
  dplyr::arrange(DC2_cor)   # ascending — most negative = most inflammatory

write.csv(regulon_dc2_df,
          file.path(OUT_DIR, "SCENIC_regulon_DC2_correlation.csv"),
          row.names = FALSE)

message("\nTop TFs driving inflammatory state (most negative DC2 correlation):")
print(head(regulon_dc2_df %>% dplyr::filter(DC2_cor < 0), 15))

message("\nTop TFs associated with non-inflammatory state (most positive DC2 correlation):")
print(head(regulon_dc2_df %>%
             dplyr::arrange(desc(DC2_cor)) %>%
             dplyr::filter(DC2_cor > 0), 15))


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 4 – SCATTER PLOT: DC2 CORRELATION VS LOG2FC        ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n-- Scatter plot --")

# Label TFs with strong DC2 correlation OR strong log2FC
top_label <- regulon_dc2_df %>%
  dplyr::filter(abs(DC2_cor) > 0.2 | abs(log2FC) > 2) %>%
  dplyr::pull(regulon)

p_scatter <- ggplot(regulon_dc2_df,
                    aes(x = log2FC, y = DC2_cor, label = regulon)) +
  geom_point(aes(colour = DC2_cor), size = 2, alpha = 0.8) +
  scale_colour_gradient2(
    low      = "firebrick",
    mid      = "lightgrey",
    high     = "steelblue",
    midpoint = 0,
    name     = "DC2 correlation"
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_text_repel(
    data         = regulon_dc2_df %>% dplyr::filter(regulon %in% top_label),
    size         = 3,
    max.overlaps = 20
  ) +
  labs(
    title    = "TF regulon activity along inflammatory trajectory",
    subtitle = "Bottom-right = inflammatory drivers | Top-left = non-inflammatory drivers",
    x        = "log2FC (inflammatory vs non-inflammatory)",
    y        = "Spearman correlation with DC2\n(negative = inflammatory end)"
  ) +
  theme_minimal() +
  theme(panel.grid = element_blank())

ggsave(file.path(OUT_DIR, "TF_DC2_scatter.pdf"),
       p_scatter, width = 10, height = 8)
message("Scatter plot saved.")


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 5 – WATERFALL PLOTS                                 ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n-- Waterfall plots --")

top_n <- 20

# Prepare waterfall data — top 20 each end
waterfall_df <- regulon_dc2_df %>%
  dplyr::arrange(DC2_cor) %>%
  dplyr::mutate(
    direction = ifelse(DC2_cor < 0, "Inflammatory", "Non-inflammatory")
  )

waterfall_top <- bind_rows(
  head(waterfall_df, top_n),
  tail(waterfall_df, top_n)
) %>%
  dplyr::mutate(regulon = factor(regulon, levels = regulon))

# ── Panel A: DC2 correlation ──────────────────────────────────
p_dc2_bar <- ggplot(waterfall_top,
                    aes(x = regulon, y = DC2_cor, fill = direction)) +
  geom_col() +
  scale_fill_manual(values = c("Inflammatory"     = "firebrick",
                               "Non-inflammatory" = "steelblue")) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  coord_flip() +
  labs(x = NULL, y = "Spearman correlation with DC2", fill = NULL) +
  theme_minimal() +
  theme(
    panel.grid      = element_blank(),
    axis.text.y     = element_text(size = 8),
    legend.position = "none"
  )

# ── Panel B: log2FC ───────────────────────────────────────────
p_lfc_bar <- ggplot(waterfall_top,
                    aes(x = regulon, y = log2FC, fill = direction)) +
  geom_col() +
  scale_fill_manual(values = c("Inflammatory"     = "firebrick",
                               "Non-inflammatory" = "steelblue")) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  coord_flip() +
  labs(x = NULL, y = "log2FC (inflam vs non-inflam)", fill = NULL) +
  theme_minimal() +
  theme(
    panel.grid      = element_blank(),
    axis.text.y     = element_blank(),
    axis.ticks.y    = element_blank(),
    legend.position = "none"
  )

# ── Combined ──────────────────────────────────────────────────
p_waterfall <- p_dc2_bar + p_lfc_bar +
  plot_layout(ncol = 2, widths = c(2, 1)) +
  plot_annotation(
    title    = "TF regulons: DC2 trajectory correlation and inflammatory enrichment",
    subtitle = paste0("Top ", top_n,
                      " inflammatory + top ", top_n,
                      " non-inflammatory drivers")
  )

ggsave(file.path(OUT_DIR, "TF_DC2_waterfall.pdf"),
       p_waterfall, width = 12, height = 10)
message("Waterfall plot saved.")

message("\nDONE. Outputs -> ", OUT_DIR)
message("  SCENIC_regulon_DC2_correlation.csv")
message("  TF_DC2_scatter.pdf")
message("  TF_DC2_waterfall.pdf")