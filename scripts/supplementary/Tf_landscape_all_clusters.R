# ============================================================
# TF Regulatory Landscape — C0, C1, C2, C3
# GSE195887 Neutrophils
#
# For each cluster:
#   1. Open chromatin landscape
#      DA_peaks_CX_vs_rest.csv (More_open_CX)
#      Peaks significantly more open in CX vs all others
#
#   2. Enriched motifs in those open regions
#      PeakMotif_enrichment_CX.csv
#
#   3. Expression filter
#      Keep motif TFs that are also DE (Higher_CX) in that cluster
#      from DE_all_comparisons.csv
#
#   4. Final TF list per cluster
#      Motif enriched in open chromatin AND TF DE in same cluster
#
#   5. Overlap with CellOracle TF input list
#      How many per cluster were tested? How many missed?
#
# Plots:
#   A. Per cluster — motif enrichment vs TF expression scatter
#   B. Per cluster — top TF candidates bar plot
#   C. Cross-cluster heatmap — TF regulatory landscape across trajectory
#   D. CellOracle overlap bar chart — tested vs missed per cluster
# ============================================================


# ============================================================
# PARAMETERS
# ============================================================

PARAMS <- list(
  
  seurat_path  = "D:/GSE195887/outputs/GSE195887_neutro_subset_final.rds",
  de_path      = "D:/GSE195887/outputs/depth_analysis/scRNA/DE_all_comparisons.csv",
  tf_list_path = "D:/GSE195887/outputs/depth_analysis/CellOracle/export/TF_list_full_summary.csv",
  atac_dir     = "D:/GSE195887/outputs/depth_analysis/scATAC/ATAC_depth/",
  out_dir      = "D:/GSE195887/outputs/depth_analysis/TF_landscape/",
  
  cluster_col  = "RNA_snn_res.0.3",
  clusters     = c("0", "1", "2", "3"),
  cluster_labels = c(
    "0" = "C0_Inflammatory",
    "1" = "C1_Transitional1",
    "2" = "C2_Transitional2",
    "3" = "C3_Proliferative"
  ),
  traj_order = c("C3_Proliferative", "C2_Transitional2",
                 "C1_Transitional1", "C0_Inflammatory"),
  
  # Motif enrichment thresholds
  motif_padj        = 0.05,
  motif_min_fe      = 1.5,   # minimum fold enrichment
  
  # DE expression thresholds
  de_padj           = 0.05,
  de_lfc            = 0.25,
  
  # Per-cluster minimum number of pairwise comparisons
  # a gene must be DE in to be considered cluster-specific
  # C0/C3 are distinct states — require all 3 comparisons
  # C1/C2 are transitional — lower threshold
  de_min_comparisons = c("0"=3, "1"=2, "2"=1, "3"=3),
  # Number of TFs to label/show in plots
  top_n_label       = 30,
  top_n_bar         = 40
)

CLUSTER_COLORS <- c(
  "C0_Inflammatory"  = "#D55E00",
  "C1_Transitional1" = "#0072B2",
  "C2_Transitional2" = "#009E73",
  "C3_Proliferative" = "#F0E442"
)

dir.create(PARAMS$out_dir, recursive = TRUE, showWarnings = FALSE)
out      <- function(...) file.path(PARAMS$out_dir, ...)
atac_f   <- function(template, cl) {
  file.path(PARAMS$atac_dir, gsub("\\{CL\\}", cl, template))
}


# ============================================================
# LIBRARIES
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(Seurat)
  library(ggplot2)
  library(ggrepel)
  library(ComplexHeatmap)
  library(circlize)
})


# ============================================================
# LOAD SHARED DATA
# ============================================================

message("Loading shared data...")

rna     <- readRDS(PARAMS$seurat_path)
de_all  <- read.csv(PARAMS$de_path)
tf_list <- read.csv(PARAMS$tf_list_path)

Idents(rna) <- PARAMS$cluster_col
rna <- subset(rna, idents = PARAMS$clusters)

# Expression matrix
expr_mat    <- GetAssayData(rna, layer = "data")
cluster_ids <- Idents(rna)

# CellOracle TF list — title case for matching
oracle_tfs <- stringr::str_to_title(tf_list$gene) %>% unique()

message("RNA cells: ", ncol(rna))
message("CellOracle TFs: ", length(oracle_tfs))
message("DE results: ", nrow(de_all), " rows")
print(table(de_all$direction))


# ============================================================
# MAIN LOOP
# ============================================================

tf_per_cluster <- list()   # store final TF lists

for (cl in PARAMS$clusters) {
  
  cl_label   <- paste0("C", cl)
  cl_name    <- PARAMS$cluster_labels[cl]
  direction  <- paste0("More_open_", cl_label)
  de_dir     <- paste0("Higher_", cl_label)
  
  message("\n", paste(rep("=", 55), collapse = ""))
  message(cl_label, " — ", cl_name)
  message(paste(rep("=", 55), collapse = ""))
  
  
  # ----------------------------------------------------------
  # STEP 1: Load DA peaks — open chromatin landscape
  # ----------------------------------------------------------
  
  da_path <- atac_f("DA_peaks_{CL}_vs_rest.csv", cl_label)
  da <- read.csv(da_path) %>%
    dplyr::filter(direction == !!direction,
                  p_val_adj < 0.05,
                  avg_log2FC > 0.25)
  
  message("Open chromatin peaks (", direction, "): ", nrow(da))
  
  
  # ----------------------------------------------------------
  # STEP 2: Enriched motifs in open regions
  # ----------------------------------------------------------
  
  motif_path <- atac_f("PeakMotif_enrichment_{CL}.csv", cl_label)
  motif_raw  <- read.csv(motif_path)
  
  motif_sig <- motif_raw %>%
    dplyr::filter(p.adjust        <  PARAMS$motif_padj,
                  fold.enrichment >= PARAMS$motif_min_fe) %>%
    dplyr::mutate(
      TF_clean = motif.name %>%
        gsub("\\(.*\\)", "", .) %>%
        gsub("\\s.*",   "", .) %>%
        gsub("::.*",    "", .) %>%
        stringr::str_to_title()
    ) %>%
    # Keep best motif per TF
    dplyr::group_by(TF_clean) %>%
    dplyr::slice_max(fold.enrichment, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup()
  
  message("Enriched motifs (FE >= ", PARAMS$motif_min_fe,
          ", p.adj < ", PARAMS$motif_padj, "): ", nrow(motif_sig))
  
  
  # ----------------------------------------------------------
  # STEP 3: Expression filter — TF must be DE in same cluster
  # ----------------------------------------------------------
  
  # DE genes upregulated in this cluster
  # Note: Higher_C3 genes have negative avg_log2FC because pairwise
  # comparisons use other clusters as ident1, so C3-high genes
  # appear with negative LFC. All other clusters use positive LFC.
  #
  # Consistency filter: gene must be DE in minimum n pairwise comparisons
  #   C0/C3 (distinct states)  -> n_comp >= 3
  #   C1    (transitional)     -> n_comp >= 2
  #   C2    (transitional)     -> n_comp >= 1
  n_comp_min <- PARAMS$de_min_comparisons[cl]
  
  de_cl <- de_all %>%
    dplyr::filter(direction == de_dir,
                  p_val_adj <  PARAMS$de_padj) %>%
    dplyr::filter(if (cl == "3") avg_log2FC < -PARAMS$de_lfc
                  else           avg_log2FC >  PARAMS$de_lfc) %>%
    dplyr::group_by(gene) %>%
    dplyr::summarise(n_comp = n_distinct(comparison), .groups = "drop") %>%
    dplyr::filter(n_comp >= n_comp_min) %>%
    dplyr::pull(gene)
  
  message("DE genes (", de_dir, ", n_comp >= ", n_comp_min, "): ",
          length(de_cl))
  
  # Average expression and % expressing in this cluster
  cl_cells   <- names(cluster_ids)[cluster_ids == cl]
  cl_expr    <- expr_mat[, cl_cells]
  avg_expr   <- rowMeans(cl_expr)
  pct_expr   <- rowSums(cl_expr > 0) / ncol(cl_expr)
  
  # Filter motif TFs to those also DE in this cluster
  tf_final <- motif_sig %>%
    dplyr::filter(TF_clean %in% de_cl) %>%
    dplyr::mutate(
      avg_expr_cl = avg_expr[TF_clean],
      pct_expr_cl = pct_expr[TF_clean],
      in_oracle   = TF_clean %in% oracle_tfs,
      cluster     = cl_label,
      cluster_label = cl_name
    ) %>%
    dplyr::arrange(desc(fold.enrichment))
  
  message("TFs with enriched motif AND DE in ", cl_label, ": ",
          nrow(tf_final))
  message("  In CellOracle:     ",
          sum(tf_final$in_oracle))
  message("  NOT in CellOracle: ",
          sum(!tf_final$in_oracle))
  
  # Save per-cluster TF list
  write.csv(tf_final,
            out(paste0("TF_landscape_", cl_label, ".csv")),
            row.names = FALSE)
  
  tf_per_cluster[[cl_label]] <- tf_final
  
  
  # ----------------------------------------------------------
  # PLOT A: Scatter — motif enrichment vs expression
  # ----------------------------------------------------------
  
  label_df <- tf_final %>%
    dplyr::slice_max(fold.enrichment, n = PARAMS$top_n_label)
  
  p_scatter <- ggplot(
    tf_final,
    aes(x = fold.enrichment,
        y = avg_expr_cl,
        color = in_oracle,
        size  = pct_expr_cl)
  ) +
    geom_point(alpha = 0.8) +
    geom_text_repel(
      data         = label_df,
      aes(label    = TF_clean),
      size         = 3,
      max.overlaps = 20,
      segment.color = "gray60",
      segment.size  = 0.3
    ) +
    scale_color_manual(
      values = c("TRUE" = "#d73027", "FALSE" = "#2166ac"),
      labels = c("TRUE" = "In CellOracle", "FALSE" = "NOT in CellOracle"),
      name   = NULL
    ) +
    scale_size_continuous(
      name  = "% cells\nexpressing",
      range = c(2, 7)
    ) +
    labs(
      title    = paste0(cl_label, " — TFs with enriched motifs in open chromatin"),
      subtitle = paste0(
        "X = motif fold enrichment in ", cl_label, " open peaks\n",
        "Y = average TF expression in ", cl_label, "\n",
        "Only TFs that are also DE (Higher_", cl_label, ") are shown"
      ),
      x = "Motif fold enrichment",
      y = paste0("Average expression in ", cl_label)
    ) +
    theme_minimal(base_size = 12) +
    theme(plot.subtitle   = element_text(size = 8, color = "gray40"),
          legend.position = "right")
  
  ggsave(out(paste0("plotA_scatter_", cl_label, ".pdf")),
         p_scatter, width = 10, height = 7)
  message("  Saved: plotA_scatter_", cl_label, ".pdf")
  
  
  # ----------------------------------------------------------
  # PLOT B: Bar — top TFs by motif fold enrichment
  # ----------------------------------------------------------
  
  top_bar <- tf_final %>%
    dplyr::slice_max(fold.enrichment, n = PARAMS$top_n_bar) %>%
    dplyr::mutate(
      TF_clean  = factor(TF_clean, levels = rev(unique(TF_clean))),
      oracle_label = ifelse(in_oracle,
                            "In CellOracle", "NOT in CellOracle")
    )
  
  p_bar <- ggplot(top_bar,
                  aes(x = fold.enrichment, y = TF_clean,
                      fill = oracle_label)) +
    geom_col() +
    scale_fill_manual(
      values = c("In CellOracle"     = "#d73027",
                 "NOT in CellOracle" = "#2166ac"),
      name   = NULL
    ) +
    labs(
      title    = paste0(cl_label, " — Top TF regulators"),
      subtitle = paste0(
        "Enriched motif in ", cl_label, " open chromatin + DE in ", cl_label, "\n",
        "Ranked by motif fold enrichment"
      ),
      x = "Motif fold enrichment", y = NULL
    ) +
    theme_minimal(base_size = 11) +
    theme(axis.text.y   = element_text(size = 8),
          plot.subtitle = element_text(size = 8, color = "gray40"))
  
  ggsave(out(paste0("plotB_bar_", cl_label, ".pdf")),
         p_bar, width = 8, height = max(5, nrow(top_bar) * 0.28))
  message("  Saved: plotB_bar_", cl_label, ".pdf")
}


# ============================================================
# CROSS-CLUSTER SUMMARY
# ============================================================

message("\n", paste(rep("=", 55), collapse = ""))
message("Cross-cluster summary")
message(paste(rep("=", 55), collapse = ""))

all_tf_df <- bind_rows(tf_per_cluster)
write.csv(all_tf_df,
          out("TF_landscape_all_clusters.csv"),
          row.names = FALSE)


# ----------------------------------------------------------
# PLOT C: Cross-cluster heatmap — TF regulatory landscape
# ----------------------------------------------------------

message("\nBuilding cross-cluster heatmap...")

# Union of all TFs found across clusters
all_tfs <- unique(all_tf_df$TF_clean)
message("Total unique TFs across all clusters: ", length(all_tfs))

# Wide matrix: TF x cluster, value = fold enrichment
# 0 if TF not a candidate in that cluster
fe_matrix <- all_tf_df %>%
  dplyr::select(TF_clean, cluster, fold.enrichment) %>%
  tidyr::pivot_wider(
    names_from   = cluster,
    values_from  = fold.enrichment,
    values_fill  = 0
  ) %>%
  tibble::column_to_rownames("TF_clean")

# Reorder columns by trajectory
col_order  <- intersect(paste0("C", c("3","2","1","0")),
                        colnames(fe_matrix))
fe_matrix  <- fe_matrix[, col_order, drop = FALSE]
colnames(fe_matrix) <- PARAMS$cluster_labels[
  sub("C", "", colnames(fe_matrix))
]

# Row annotation — in CellOracle or not
oracle_status <- ifelse(rownames(fe_matrix) %in% oracle_tfs,
                        "In CellOracle", "NOT in CellOracle")

row_ann <- rowAnnotation(
  CellOracle = oracle_status,
  col = list(
    CellOracle = c("In CellOracle"     = "#d73027",
                   "NOT in CellOracle" = "#2166ac")
  ),
  annotation_legend_param = list(title = "CellOracle"),
  width = unit(0.4, "cm")
)

col_ann <- HeatmapAnnotation(
  Cluster = colnames(fe_matrix),
  col     = list(Cluster = CLUSTER_COLORS[colnames(fe_matrix)]),
  show_annotation_name    = FALSE,
  annotation_legend_param = list(title = "Cluster")
)

col_fun <- colorRamp2(
  c(0, max(fe_matrix) / 2, max(fe_matrix)),
  c("white", "#fdbb84", "#d7301f")
)

ht <- Heatmap(
  as.matrix(fe_matrix),
  name             = "Motif fold\nenrichment",
  col              = col_fun,
  top_annotation   = col_ann,
  right_annotation = row_ann,
  column_title     = "TF Regulatory Landscape — C3 \u2192 C2 \u2192 C1 \u2192 C0",
  column_title_gp  = gpar(fontsize = 12, fontface = "bold"),
  column_names_rot = 45,
  column_names_gp  = gpar(fontsize = 10),
  row_names_gp     = gpar(fontsize = max(5, min(8, 300 / nrow(fe_matrix)))),
  cluster_columns  = FALSE,
  cluster_rows     = TRUE,
  show_row_dend    = TRUE,
  row_dend_width   = unit(1.5, "cm"),
  width            = unit(6, "cm"),
  heatmap_legend_param = list(legend_height = unit(3, "cm"))
)

fig_height <- max(6, nrow(fe_matrix) * 0.2)
pdf(out("plotC_TF_landscape_heatmap.pdf"),
    width = 9, height = fig_height)
draw(ht, padding = unit(c(8, 5, 5, 5), "mm"))
dev.off()
message("Saved: plotC_TF_landscape_heatmap.pdf")


# ----------------------------------------------------------
# PLOT D: CellOracle overlap bar chart
# ----------------------------------------------------------

message("\nBuilding CellOracle overlap summary...")

overlap_summary <- bind_rows(lapply(names(tf_per_cluster), function(cl) {
  df <- tf_per_cluster[[cl]]
  data.frame(
    cluster          = cl,
    cluster_label    = PARAMS$cluster_labels[sub("C", "", cl)],
    n_total_TFs      = nrow(df),
    n_in_oracle      = sum(df$in_oracle),
    n_not_in_oracle  = sum(!df$in_oracle),
    pct_covered      = round(sum(df$in_oracle) / nrow(df) * 100, 1),
    tfs_in_oracle    = paste(df$TF_clean[df$in_oracle],  collapse = ";"),
    tfs_not_in_oracle = paste(df$TF_clean[!df$in_oracle], collapse = ";"),
    stringsAsFactors = FALSE
  )
}))

write.csv(overlap_summary,
          out("CellOracle_overlap_summary.csv"),
          row.names = FALSE)

message("\nCellOracle coverage per cluster:")
print(overlap_summary %>%
        dplyr::select(cluster, n_total_TFs,
                      n_in_oracle, n_not_in_oracle, pct_covered))

# Plot
plot_overlap <- overlap_summary %>%
  dplyr::select(cluster_label, n_in_oracle, n_not_in_oracle) %>%
  tidyr::pivot_longer(
    cols      = c(n_in_oracle, n_not_in_oracle),
    names_to  = "status",
    values_to = "n"
  ) %>%
  dplyr::mutate(
    cluster_label = factor(cluster_label, levels = PARAMS$traj_order),
    status_label  = ifelse(status == "n_in_oracle",
                           "In CellOracle", "NOT in CellOracle")
  )

p_overlap <- ggplot(plot_overlap,
                    aes(x = cluster_label, y = n,
                        fill = status_label)) +
  geom_col(position = "stack", width = 0.6) +
  geom_text(
    data = overlap_summary %>%
      dplyr::mutate(
        cluster_label = factor(cluster_label, levels = PARAMS$traj_order)
      ),
    aes(x = cluster_label, y = n_total_TFs,
        label = paste0(pct_covered, "%\ncovered")),
    inherit.aes = FALSE,
    vjust = -0.3, size = 3.5, color = "gray30"
  ) +
  scale_fill_manual(
    values = c("In CellOracle"     = "#d73027",
               "NOT in CellOracle" = "#2166ac"),
    name   = NULL
  ) +
  scale_x_discrete(limits = PARAMS$traj_order) +
  labs(
    title    = "CellOracle Coverage of TF Regulatory Landscape",
    subtitle = paste0(
      "TFs with enriched motif in open chromatin AND DE in that cluster\n",
      "% = fraction already tested in CellOracle perturbation analysis"
    ),
    x = NULL,
    y = "Number of TFs"
  ) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x  = element_text(angle = 45, hjust = 1),
        plot.subtitle = element_text(size = 8, color = "gray40"))

ggsave(out("plotD_CellOracle_overlap.pdf"),
       p_overlap, width = 8, height = 6)
message("Saved: plotD_CellOracle_overlap.pdf")


# ============================================================
# DONE
# ============================================================

message("\n", paste(rep("=", 55), collapse = ""))
message("DONE")
message(paste(rep("=", 55), collapse = ""))
message("\nOutputs in: ", PARAMS$out_dir)
message("\nPer cluster:")
for (cl in paste0("C", PARAMS$clusters)) {
  message("  TF_landscape_", cl, ".csv")
  message("  plotA_scatter_", cl, ".pdf")
  message("  plotB_bar_", cl, ".pdf")
}
message("\nCross-cluster:")
message("  TF_landscape_all_clusters.csv")
message("  plotC_TF_landscape_heatmap.pdf")
message("  plotD_CellOracle_overlap.pdf")
message("  CellOracle_overlap_summary.csv")