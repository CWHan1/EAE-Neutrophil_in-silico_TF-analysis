# ============================================================
# TF Trajectory Depth Analysis – GSE195887 Neutrophils
# Integrates scRNA DE, SCENIC regulon, and scATAC motif evidence
# to build final TF candidate list for CellOracle
#
# Three independent assays:
#   1. scRNA DE       — cluster-specific gene expression
#   2. SCENIC regulon — cluster-specific regulon activity (AUCell)
#   3. scATAC motif   — cluster-specific open chromatin motif enrichment
#
# Tier system based on number of assays with cluster-specific evidence:
#   Tier 1 — Triple evidence (all three assays, same cluster)
#   Tier 2 — Double evidence (any two assays, same cluster)
#   Tier 3 — Single evidence (one assay only)
#
# DC2 correlation retained as DESCRIPTIVE output only —
# NOT used for TF ranking or tier assignment.
#
# Loads outputs from:
#   scRNA_depth.R     -> TF_candidates_from_DE.csv
#                     -> DE_all_comparisons.csv
#   SCENIC_depth.R    -> TF_combined_evidence.csv
#                     -> regulon_DE_all_comparisons.csv
#                     -> regulon_DC2_correlation.csv (descriptive only)
#   scATAC_depth.R    -> TF_triple_evidence.csv
#                     -> ATAC_TF_evidence_per_cluster.csv
#
# Does NOT rerun any upstream analysis.
# ============================================================


# ============================================================
# SECTION 1 - PARAMETERS
# ============================================================

PARAMS_TF <- list(
  
  # Input
  scrna_tf_path      = "D:/GSE195887/outputs/depth_analysis/scRNA/TF_candidates_from_DE.csv",
  scrna_de_path      = "D:/GSE195887/outputs/depth_analysis/scRNA/DE_all_comparisons.csv",
  scenic_combined    = "D:/GSE195887/outputs/depth_analysis/SCENIC/TF_combined_evidence.csv",
  regulon_de_path    = "D:/GSE195887/outputs/depth_analysis/SCENIC/regulon_DE_all_comparisons.csv",
  dc2_cor_path       = "D:/GSE195887/outputs/depth_analysis/SCENIC/regulon_DC2_correlation.csv",
  atac_triple_path   = "D:/GSE195887/outputs/depth_analysis/scATAC/ATAC_depth/TF_triple_evidence.csv",
  atac_tf_path       = "D:/GSE195887/outputs/depth_analysis/scATAC/ATAC_depth/ATAC_TF_evidence_per_cluster.csv",
  
  # Output
  out_dir            = "D:/GSE195887/outputs/depth_analysis/TF_trajectory",
  celloracle_out     = "D:/GSE195887/outputs/depth_analysis/CellOracle",
  
  # Cluster settings
  clusters           = c("0", "1", "2", "3"),
  cluster_labels     = c(
    "0" = "C0_Inflammatory",
    "1" = "C1_Transitional1",
    "2" = "C2_Transitional2",
    "3" = "C3_Proliferative"
  )
)


# ============================================================
# SECTION 2 - LIBRARIES
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(pheatmap)
  library(RColorBrewer)
})

dir.create(PARAMS_TF$out_dir,        recursive = TRUE, showWarnings = FALSE)
dir.create(PARAMS_TF$celloracle_out, recursive = TRUE, showWarnings = FALSE)
out    <- function(...) file.path(PARAMS_TF$out_dir, ...)
co_out <- function(...) file.path(PARAMS_TF$celloracle_out, ...)

message("TF trajectory outputs -> ", PARAMS_TF$out_dir)

cb_palette <- c(
  "0" = "#D55E00", "1" = "#0072B2",
  "2" = "#009E73", "3" = "#F0E442"
)
cluster_colours <- c(
  "C0" = "#D55E00", "C1" = "#0072B2",
  "C2" = "#009E73", "C3" = "#F0E442",
  "None" = "grey70"
)

extract_tf <- function(reg) {
  stringr::str_trim(stringr::str_extract(reg, "^[^_(]+"))
}


# ============================================================
# SECTION 3 - LOAD ALL EVIDENCE
# ============================================================

message("\n-- Loading evidence tables --")

scrna_tf    <- read.csv(PARAMS_TF$scrna_tf_path)
scrna_de    <- read.csv(PARAMS_TF$scrna_de_path)
scenic_comb <- read.csv(PARAMS_TF$scenic_combined)
regulon_de  <- read.csv(PARAMS_TF$regulon_de_path)
dc2_cor     <- read.csv(PARAMS_TF$dc2_cor_path)

# ATAC evidence — graceful fallback if not yet available
atac_triple <- tryCatch(
  read.csv(PARAMS_TF$atac_triple_path),
  error = function(e) {
    message("  ATAC triple evidence not found — ATAC assay excluded")
    NULL
  }
)

has_atac <- !is.null(atac_triple) && nrow(atac_triple) > 0

message("scRNA DE TF candidates : ", nrow(scrna_tf))
message("SCENIC combined        : ", nrow(scenic_comb))
message("ATAC evidence          : ",
        ifelse(has_atac, nrow(atac_triple), "NOT AVAILABLE"))


# ============================================================
# SECTION 4 - BUILD INTEGRATED EVIDENCE MATRIX
# ============================================================

message("\n-- Building integrated evidence matrix --")

# scRNA DE evidence
scrna_ev <- scrna_tf %>%
  dplyr::select(
    gene,
    scRNA_C0 = C0_specific,
    scRNA_C1 = C1_specific,
    scRNA_C2 = C2_specific,
    scRNA_C3 = C3_specific
  )

# scRNA per-comparison log2FC
scrna_lfc <- scrna_de %>%
  dplyr::filter(gene %in% scrna_tf$gene) %>%
  dplyr::select(gene, comparison, avg_log2FC) %>%
  tidyr::pivot_wider(
    names_from  = comparison,
    values_from = avg_log2FC,
    names_prefix = "scRNA_lfc_"
  )

# SCENIC evidence
scenic_ev <- scenic_comb %>%
  dplyr::select(
    gene,
    SCENIC_regulon,
    has_regulon,
    SCENIC_C0 = SCENIC_C0_specific,
    SCENIC_C1 = SCENIC_C1_specific,
    SCENIC_C2 = SCENIC_C2_specific,
    SCENIC_C3 = SCENIC_C3_specific
  )

# Regulon per-comparison log2FC
regulon_lfc <- regulon_de %>%
  dplyr::mutate(tf_name = extract_tf(regulon)) %>%
  dplyr::filter(tf_name %in% scrna_tf$gene) %>%
  dplyr::select(tf_name, comparison, log2FC) %>%
  tidyr::pivot_wider(
    names_from  = comparison,
    values_from = log2FC,
    names_prefix = "regulon_lfc_"
  ) %>%
  dplyr::rename(gene = tf_name)

# ATAC evidence
if (has_atac) {
  atac_ev <- atac_triple %>%
    dplyr::select(
      gene,
      dplyr::any_of(c("ATAC_C0", "ATAC_C1", "ATAC_C2", "ATAC_C3",
                      "max_fold_enrichment"))
    ) %>%
    dplyr::distinct(gene, .keep_all = TRUE)
} else {
  atac_ev <- scrna_ev %>%
    dplyr::select(gene) %>%
    dplyr::mutate(
      ATAC_C0 = FALSE, ATAC_C1 = FALSE,
      ATAC_C2 = FALSE, ATAC_C3 = FALSE,
      max_fold_enrichment = NA_real_
    )
}

# DC2 correlation — descriptive only
dc2_ev <- dc2_cor %>%
  dplyr::select(tf_name, DC2_cor) %>%
  dplyr::rename(gene = tf_name) %>%
  dplyr::group_by(gene) %>%
  dplyr::slice_min(DC2_cor, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup()

# Combine
integrated <- scrna_ev %>%
  dplyr::left_join(scenic_ev,   by = "gene") %>%
  dplyr::left_join(atac_ev,     by = "gene") %>%
  dplyr::left_join(scrna_lfc,   by = "gene") %>%
  dplyr::left_join(regulon_lfc, by = "gene") %>%
  dplyr::left_join(dc2_ev,      by = "gene") %>%
  dplyr::mutate(
    
    # Replace NA logicals with FALSE
    dplyr::across(
      c(scRNA_C0, scRNA_C1, scRNA_C2, scRNA_C3,
        SCENIC_C0, SCENIC_C1, SCENIC_C2, SCENIC_C3,
        ATAC_C0, ATAC_C1, ATAC_C2, ATAC_C3),
      ~ tidyr::replace_na(., FALSE)
    ),
    
    # Per-cluster assay count (0-3)
    n_assays_C0 = as.integer(scRNA_C0) +
      as.integer(SCENIC_C0) +
      as.integer(ATAC_C0),
    n_assays_C1 = as.integer(scRNA_C1) +
      as.integer(SCENIC_C1) +
      as.integer(ATAC_C1),
    n_assays_C2 = as.integer(scRNA_C2) +
      as.integer(SCENIC_C2) +
      as.integer(ATAC_C2),
    n_assays_C3 = as.integer(scRNA_C3) +
      as.integer(SCENIC_C3) +
      as.integer(ATAC_C3),
    
    max_assays = pmax(n_assays_C0, n_assays_C1,
                      n_assays_C2, n_assays_C3),
    
    # Cluster assignment — highest assay count
    # Ties broken by biological priority: C0 > C3 > C1 > C2
    cluster_assignment = dplyr::case_when(
      n_assays_C0 == max_assays & max_assays > 0 ~ "C0",
      n_assays_C3 == max_assays & max_assays > 0 ~ "C3",
      n_assays_C1 == max_assays & max_assays > 0 ~ "C1",
      n_assays_C2 == max_assays & max_assays > 0 ~ "C2",
      TRUE ~ "None"
    ),
    
    # Tier: 1=triple, 2=double, 3=single
    tier = dplyr::case_when(
      max_assays == 3 ~ 1L,
      max_assays == 2 ~ 2L,
      max_assays == 1 ~ 3L,
      TRUE            ~ NA_integer_
    ),
    
    triple_C0 = n_assays_C0 == 3,
    triple_C3 = n_assays_C3 == 3,
    double_C0 = n_assays_C0 == 2,
    double_C3 = n_assays_C3 == 2
    
  ) %>%
  dplyr::filter(!is.na(tier)) %>%
  dplyr::arrange(tier, cluster_assignment, gene)

write.csv(integrated, out("TF_integrated_evidence.csv"),
          row.names = FALSE)

message("\nIntegrated evidence: ", nrow(integrated), " TFs")
message("Tier distribution:")
print(table(integrated$tier))
message("Cluster assignment:")
print(table(integrated$cluster_assignment))
message("Triple evidence — C0: ",
        sum(integrated$triple_C0, na.rm = TRUE),
        " | C3: ",
        sum(integrated$triple_C3, na.rm = TRUE))


# ============================================================
# SECTION 5 - VISUALISATIONS
# ============================================================

message("\n-- Visualisations --")

# 5A. Per-cluster evidence barchart
tier_colours <- c("Tier 1" = "#D55E00",
                  "Tier 2" = "#0072B2",
                  "Tier 3" = "#009E73")

for (cl_num in PARAMS_TF$clusters) {
  cl    <- paste0("C", cl_num)
  n_col <- paste0("n_assays_", cl)
  lbl   <- PARAMS_TF$cluster_labels[[cl_num]]
  
  cl_tfs <- integrated %>%
    dplyr::filter(cluster_assignment == cl) %>%
    dplyr::arrange(desc(.data[[n_col]]), gene) %>%
    dplyr::slice_head(n = 40) %>%
    dplyr::mutate(
      gene     = factor(gene, levels = rev(gene)),
      tier_lbl = paste0("Tier ", tier)
    )
  
  if (nrow(cl_tfs) == 0) next
  
  ggsave(
    out(paste0("TF_evidence_barchart_", cl, ".pdf")),
    ggplot(cl_tfs,
           aes(x = .data[[n_col]], y = gene,
               fill = tier_lbl)) +
      geom_col(width = 0.7) +
      scale_fill_manual(values = tier_colours, name = "Tier") +
      scale_x_continuous(breaks = 0:3, limits = c(0, 3.5)) +
      geom_vline(xintercept = 0, linewidth = 0.3) +
      labs(
        title    = paste0(cl, " (", lbl, ") — TF evidence"),
        subtitle = "Assays: scRNA DE | SCENIC regulon | scATAC motif",
        x        = "Number of assays with cluster-specific evidence",
        y        = NULL
      ) +
      theme_minimal(base_size = 9) +
      theme(panel.grid.major.y = element_blank(),
            legend.position    = "bottom"),
    width  = 9,
    height = max(5, nrow(cl_tfs) * 0.28 + 2)
  )
  message("  Barchart saved: ", cl)
}


# 5B. Evidence heatmap — Tier 1 and Tier 2 only
heat_tfs <- integrated %>%
  dplyr::filter(tier <= 2) %>%
  dplyr::arrange(cluster_assignment, tier, gene)

if (nrow(heat_tfs) >= 4) {
  
  heat_mat <- heat_tfs %>%
    dplyr::transmute(
      gene,
      RNA_C0    = as.integer(scRNA_C0),
      RNA_C1    = as.integer(scRNA_C1),
      RNA_C2    = as.integer(scRNA_C2),
      RNA_C3    = as.integer(scRNA_C3),
      SCENIC_C0 = as.integer(SCENIC_C0),
      SCENIC_C1 = as.integer(SCENIC_C1),
      SCENIC_C2 = as.integer(SCENIC_C2),
      SCENIC_C3 = as.integer(SCENIC_C3),
      ATAC_C0   = as.integer(ATAC_C0),
      ATAC_C1   = as.integer(ATAC_C1),
      ATAC_C2   = as.integer(ATAC_C2),
      ATAC_C3   = as.integer(ATAC_C3)
    ) %>%
    tibble::column_to_rownames("gene") %>%
    as.matrix()
  
  row_ann <- heat_tfs %>%
    dplyr::select(gene, Cluster = cluster_assignment,
                  Tier = tier) %>%
    dplyr::mutate(Tier = paste0("T", Tier)) %>%
    tibble::column_to_rownames("gene")
  
  col_ann <- data.frame(
    Assay   = rep(c("RNA", "SCENIC", "ATAC"), each = 4),
    Cluster = rep(c("C0","C1","C2","C3"), 3),
    row.names = colnames(heat_mat)
  )
  
  ann_cols <- list(
    Cluster = cluster_colours,
    Tier    = c("T1" = "#D55E00", "T2" = "#0072B2"),
    Assay   = c("RNA"    = "#E69F00",
                "SCENIC" = "#56B4E9",
                "ATAC"   = "#009E73")
  )
  
  pdf(out("TF_evidence_heatmap.pdf"),
      width  = 12,
      height = max(6, nrow(heat_mat) * 0.22 + 3))
  pheatmap(
    heat_mat,
    annotation_row    = row_ann,
    annotation_col    = col_ann,
    annotation_colors = ann_cols,
    color             = c("white", "#2C7BB6"),
    cluster_rows      = FALSE,
    cluster_cols      = FALSE,
    gaps_col          = c(4, 8),
    fontsize_row = 7, fontsize_col = 9,
    legend_breaks = c(0, 1),
    legend_labels = c("No", "Yes"),
    main = "TF evidence matrix — Tier 1 and 2\n(RNA | SCENIC | ATAC)"
  )
  dev.off()
  message("Evidence heatmap saved: ", nrow(heat_tfs), " TFs")
}


# 5C. Tier summary barplot
tier_summary <- integrated %>%
  dplyr::count(cluster_assignment, tier) %>%
  dplyr::filter(cluster_assignment != "None") %>%
  dplyr::mutate(tier_lbl = paste0("Tier ", tier))

ggsave(out("TF_tier_summary_barplot.pdf"),
       ggplot(tier_summary,
              aes(x = cluster_assignment, y = n,
                  fill = tier_lbl)) +
         geom_col(position = "stack", width = 0.7) +
         scale_fill_manual(values = tier_colours, name = "Tier") +
         scale_x_discrete(limits = c("C0","C1","C2","C3")) +
         labs(title = "TF candidates per cluster by evidence tier",
              x = NULL, y = "Number of TFs") +
         theme_minimal() +
         theme(panel.grid.major.x = element_blank()),
       width = 7, height = 5)
message("Tier summary barplot saved.")


# 5D. scRNA vs regulon log2FC scatters — all 6 comparisons
comparisons_list <- list(
  C0vsC1 = c("0","1"), C0vsC2 = c("0","2"), C0vsC3 = c("0","3"),
  C1vsC2 = c("1","2"), C1vsC3 = c("1","3"), C2vsC3 = c("2","3")
)

for (comp_name in names(comparisons_list)) {
  sc_col  <- paste0("scRNA_lfc_",   comp_name)
  reg_col <- paste0("regulon_lfc_", comp_name)
  if (!sc_col %in% colnames(integrated) ||
      !reg_col %in% colnames(integrated)) next
  
  scatter_df <- integrated %>%
    dplyr::filter(!is.na(.data[[sc_col]]),
                  !is.na(.data[[reg_col]])) %>%
    dplyr::mutate(
      label_gene = ifelse(tier <= 2, gene, NA_character_)
    )
  
  if (nrow(scatter_df) < 5) next
  pair <- comparisons_list[[comp_name]]
  
  ggsave(
    out(paste0("Scatter_scRNA_vs_regulon_", comp_name, ".pdf")),
    ggplot(scatter_df,
           aes(x = .data[[sc_col]], y = .data[[reg_col]],
               colour = cluster_assignment,
               shape  = factor(tier))) +
      geom_point(size = 2.5, alpha = 0.85) +
      scale_colour_manual(values = cluster_colours,
                          name = "Cluster") +
      scale_shape_manual(
        values = c("1" = 17, "2" = 16, "3" = 1),
        name = "Tier"
      ) +
      geom_hline(yintercept = 0, linetype = "dashed",
                 linewidth = 0.3) +
      geom_vline(xintercept = 0, linetype = "dashed",
                 linewidth = 0.3) +
      ggrepel::geom_text_repel(
        aes(label = label_gene),
        size = 2.8, max.overlaps = 20,
        na.rm = TRUE, show.legend = FALSE
      ) +
      labs(
        title    = paste0("scRNA vs regulon log2FC — ", comp_name),
        subtitle = "Labelled: Tier 1 and Tier 2 TFs",
        x = paste0("scRNA avg log2FC (C", pair[1],
                   " vs C", pair[2], ")"),
        y = paste0("Regulon AUCell log2FC (C", pair[1],
                   " vs C", pair[2], ")")
      ) +
      theme_minimal() +
      theme(panel.grid = element_blank()),
    width = 9, height = 7
  )
}
message("Scatter plots saved.")


# 5E. DC2 correlation — descriptive context only
dc2_plot <- dc2_cor %>%
  dplyr::mutate(
    in_tier12 = tf_name %in%
      (integrated %>% dplyr::filter(tier <= 2) %>% dplyr::pull(gene))
  ) %>%
  dplyr::arrange(DC2_cor)

dc2_show <- dplyr::bind_rows(
  head(dc2_plot, 30), tail(dc2_plot, 30)
) %>%
  dplyr::distinct(regulon, .keep_all = TRUE) %>%
  dplyr::mutate(
    regulon   = factor(regulon, levels = unique(regulon)),
    direction = ifelse(DC2_cor < 0,
                       "Negative (toward C0)",
                       "Positive (away from C0)")
  )

ggsave(out("DC2_correlation_descriptive.pdf"),
       ggplot(dc2_show,
              aes(x = DC2_cor, y = regulon,
                  fill  = direction,
                  alpha = ifelse(in_tier12, 1, 0.45))) +
         geom_col() +
         scale_fill_manual(
           values = c("Negative (toward C0)" = "#D55E00",
                      "Positive (away from C0)" = "#0072B2"),
           name = "DC2 direction"
         ) +
         scale_alpha_identity() +
         geom_vline(xintercept = 0, linewidth = 0.3) +
         geom_text(
           data = dplyr::filter(dc2_show, in_tier12),
           aes(label = "*",
               x = DC2_cor + sign(DC2_cor) * 0.015),
           size = 4, colour = "black"
         ) +
         labs(
           title    = "Regulon DC2 correlation (DESCRIPTIVE ONLY)",
           subtitle = "* = Tier 1 or Tier 2 TF  |  Not used for tier assignment",
           x = "Spearman correlation with DC2", y = NULL
         ) +
         theme_minimal(base_size = 8) +
         theme(panel.grid.major.y = element_blank(),
               legend.position    = "bottom"),
       width = 9, height = 12)
message("DC2 descriptive plot saved.")


# ============================================================
# SECTION 6 - CELLORACLE TF INPUT LIST
# ============================================================

message("\n-- Building CellOracle TF input list --")

celloracle_tfs <- integrated %>%
  dplyr::filter(!is.na(tier)) %>%
  dplyr::arrange(tier, cluster_assignment, gene) %>%
  dplyr::select(
    gene, tier, cluster_assignment,
    n_assays_C0, n_assays_C1, n_assays_C2, n_assays_C3,
    max_assays,
    scRNA_C0, scRNA_C1, scRNA_C2, scRNA_C3,
    SCENIC_C0, SCENIC_C1, SCENIC_C2, SCENIC_C3,
    ATAC_C0, ATAC_C1, ATAC_C2, ATAC_C3,
    triple_C0, triple_C3, double_C0, double_C3,
    DC2_cor,
    dplyr::contains("scRNA_lfc_"),
    dplyr::contains("regulon_lfc_")
  )

message("CellOracle TF list:")
message("  Tier 1 (triple): ", sum(celloracle_tfs$tier == 1))
message("  Tier 2 (double): ", sum(celloracle_tfs$tier == 2))
message("  Tier 3 (single): ", sum(celloracle_tfs$tier == 3))
message("  Total          : ", nrow(celloracle_tfs))

message("\nTier 1 TFs:")
print(celloracle_tfs %>%
        dplyr::filter(tier == 1) %>%
        dplyr::select(gene, cluster_assignment,
                      n_assays_C0, n_assays_C1,
                      n_assays_C2, n_assays_C3))

message("\nTier 2 TFs:")
print(celloracle_tfs %>%
        dplyr::filter(tier == 2) %>%
        dplyr::select(gene, cluster_assignment,
                      n_assays_C0, n_assays_C1,
                      n_assays_C2, n_assays_C3))

write.csv(celloracle_tfs,
          co_out("CellOracle_TF_input_depth.csv"),
          row.names = FALSE)

write.csv(
  celloracle_tfs %>%
    dplyr::select(gene, tier, cluster_assignment,
                  max_assays, DC2_cor),
  co_out("CellOracle_TF_simple_list.csv"),
  row.names = FALSE
)

message("\nTF lists saved -> ", PARAMS_TF$celloracle_out)


# ============================================================
# SECTION 7 - SESSION INFO
# ============================================================

tryCatch({
  sink(out("sessionInfo.txt"))
  sessionInfo()
  sink()
}, error = function(e) {
  sink()
})

message("\n✓ TF trajectory depth analysis complete.")
message("  Outputs -> ", PARAMS_TF$out_dir)
message("\nFiles generated:")
message("  TF_integrated_evidence.csv         -- full evidence matrix")
message("  TF_evidence_barchart_C[N].pdf      -- per-cluster assay counts")
message("  TF_evidence_heatmap.pdf            -- RNA|SCENIC|ATAC binary heatmap")
message("  TF_tier_summary_barplot.pdf        -- tier counts per cluster")
message("  Scatter_scRNA_vs_regulon_[comp].pdf-- concordance scatters")
message("  DC2_correlation_descriptive.pdf    -- DC2 context only")
message("\nCellOracle inputs -> ", PARAMS_TF$celloracle_out)
message("  CellOracle_TF_input_depth.csv      -- full tiered TF list")
message("  CellOracle_TF_simple_list.csv      -- gene + tier + cluster")
message("\nNext: Cicero_baseGRN.R -> TSS_annotation.py -> Motif_scan.py -> CellOracle rerun")