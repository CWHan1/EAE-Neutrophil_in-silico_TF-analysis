# ============================================================
# Transition TF Identification — C3→C2 and C2→C1
# GSE195887 Neutrophils
#
# Goal: Identify TFs to simulate KO in CellOracle at each
#       trajectory transition point
#
# Logic per transition:
#   1. DE genes — genes significantly higher in the later cluster
#      C3→C2: Higher_C2 in C2vsC3 comparison
#      C2→C1: Higher_C1 in C1vsC2 comparison
#
#   2. Enriched motifs — TF binding sites over-represented in
#      open chromatin of the later cluster
#      PeakMotif_enrichment_C2.csv / C1.csv
#
#   3. Intersection — TFs that are both:
#      - Motif enriched in later cluster open chromatin
#      - DE (expressed higher) in later cluster vs previous
#
#   4. Cross-reference with CellOracle TF input list
#      Flag already tested vs new candidates
#
#   5. Output clean TF lists ready for CellOracle
#
# Outputs:
#   transition_TFs_C3toC2.csv     — TFs for C3→C2 KO simulation
#   transition_TFs_C2toC1.csv     — TFs for C2→C1 KO simulation
#   transition_TFs_combined.csv   — both transitions combined
#   plotA_scatter_C3toC2.pdf      — motif FE vs expression
#   plotA_scatter_C2toC1.pdf
#   plotB_bar_C3toC2.pdf          — ranked bar
#   plotB_bar_C2toC1.pdf
#   plotC_CellOracle_overlap.pdf  — overlap with oracle input
# ============================================================


# ============================================================
# PARAMETERS
# ============================================================

PARAMS <- list(
  
  seurat_path  = "D:/GSE195887/outputs/GSE195887_neutro_subset_final.rds",
  de_path      = "D:/GSE195887/outputs/depth_analysis/scRNA/DE_all_comparisons.csv",
  tf_list_path = "D:/GSE195887/outputs/depth_analysis/CellOracle/export/TF_list_full_summary.csv",
  atac_dir     = "D:/GSE195887/outputs/depth_analysis/scATAC/ATAC_depth/",
  out_dir      = "D:/GSE195887/outputs/depth_analysis/TF_transitions/",
  
  cluster_col  = "RNA_snn_res.0.3",
  clusters     = c("0", "1", "2", "3"),
  
  # Transitions to analyse
  # Each entry: list(
  #   label       = display name
  #   comparison  = comparison column value in DE file
  #   direction   = direction column value for later cluster
  #   motif_cl    = which cluster's motif file to use (later cluster)
  #   expr_cl     = which cluster to compute expression in
  # )
  transitions = list(
    C3toC2 = list(
      label      = "C3 \u2192 C2",
      comparison = "C2vsC3",
      direction  = "Higher_C2",
      motif_cl   = "C2",
      expr_cl    = "2"
    ),
    C2toC1 = list(
      label      = "C2 \u2192 C1",
      comparison = "C1vsC2",
      direction  = "Higher_C1",
      motif_cl   = "C1",
      expr_cl    = "1"
    )
  ),
  
  # Thresholds
  de_padj      = 0.05,
  de_lfc       = 0.25,
  motif_padj   = 0.05,
  motif_min_fe = 1.5,
  
  # Plot settings
  top_n_label  = 30,
  top_n_bar    = 40
)

CLUSTER_COLORS <- c(
  "C0_Inflammatory"  = "#D55E00",
  "C1_Transitional1" = "#0072B2",
  "C2_Transitional2" = "#009E73",
  "C3_Proliferative" = "#F0E442"
)

TRANSITION_COLORS <- c(
  "C3 \u2192 C2" = "#009E73",
  "C2 \u2192 C1" = "#0072B2"
)

dir.create(PARAMS$out_dir, recursive = TRUE, showWarnings = FALSE)
out    <- function(...) file.path(PARAMS$out_dir, ...)
atac_f <- function(cl_label) {
  file.path(PARAMS$atac_dir,
            paste0("PeakMotif_enrichment_", cl_label, ".csv"))
}


# ============================================================
# LIBRARIES
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(Seurat)
  library(ggplot2)
  library(ggrepel)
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

expr_mat    <- GetAssayData(rna, layer = "data")
cluster_ids <- Idents(rna)

oracle_tfs  <- stringr::str_to_title(tf_list$gene) %>% unique()

message("RNA cells:      ", ncol(rna))
message("CellOracle TFs: ", length(oracle_tfs))
message("DE comparisons: ", paste(unique(de_all$comparison),
                                  collapse = ", "))


# ============================================================
# MAIN LOOP — ONE ITERATION PER TRANSITION
# ============================================================

transition_results <- list()

for (trans_name in names(PARAMS$transitions)) {
  
  tr     <- PARAMS$transitions[[trans_name]]
  cl     <- tr$expr_cl
  cl_lab <- tr$motif_cl
  
  message("\n", paste(rep("=", 55), collapse = ""))
  message("Transition: ", tr$label)
  message(paste(rep("=", 55), collapse = ""))
  
  
  # ----------------------------------------------------------
  # STEP 1: DE genes higher in later cluster vs previous
  # ----------------------------------------------------------
  
  de_trans <- de_all %>%
    dplyr::filter(
      comparison == tr$comparison,
      direction  == tr$direction,
      p_val_adj  <  PARAMS$de_padj,
      avg_log2FC >  PARAMS$de_lfc
    ) %>%
    dplyr::arrange(desc(avg_log2FC))
  
  de_genes <- unique(de_trans$gene)
  
  message("DE genes (", tr$direction, " in ", tr$comparison, "): ",
          length(de_genes))
  
  
  # ----------------------------------------------------------
  # STEP 2: Enriched motifs in later cluster open chromatin
  # ----------------------------------------------------------
  
  motif_raw  <- read.csv(atac_f(cl_lab))
  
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
    dplyr::group_by(TF_clean) %>%
    dplyr::slice_max(fold.enrichment, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup()
  
  message("Enriched motifs in ", cl_lab, " open chromatin: ",
          nrow(motif_sig))
  
  
  # ----------------------------------------------------------
  # STEP 3: Intersect — motif TFs that are also DE
  # ----------------------------------------------------------
  
  # Expression stats in the later cluster
  cl_cells <- names(cluster_ids)[cluster_ids == cl]
  cl_expr  <- expr_mat[, cl_cells]
  avg_expr <- rowMeans(cl_expr)
  pct_expr <- rowSums(cl_expr > 0) / ncol(cl_expr)
  
  tf_final <- motif_sig %>%
    dplyr::filter(TF_clean %in% de_genes) %>%
    dplyr::mutate(
      avg_expr_cl   = avg_expr[TF_clean],
      pct_expr_cl   = pct_expr[TF_clean],
      log2FC_de     = de_trans$avg_log2FC[
        match(TF_clean, de_trans$gene)
      ],
      in_oracle     = TF_clean %in% oracle_tfs,
      transition    = tr$label,
      later_cluster = cl_lab
    ) %>%
    dplyr::arrange(desc(fold.enrichment))
  
  message("TFs with enriched motif AND DE at ", tr$label,
          " transition: ", nrow(tf_final))
  message("  In CellOracle:     ", sum(tf_final$in_oracle))
  message("  NOT in CellOracle: ", sum(!tf_final$in_oracle))
  
  if (nrow(tf_final) > 0) {
    message("  TF list:")
    message("    In oracle:  ",
            paste(tf_final$TF_clean[tf_final$in_oracle],
                  collapse = ", "))
    message("    New:        ",
            paste(tf_final$TF_clean[!tf_final$in_oracle],
                  collapse = ", "))
  }
  
  # Save per-transition TF list
  write.csv(tf_final,
            out(paste0("transition_TFs_", trans_name, ".csv")),
            row.names = FALSE)
  
  transition_results[[trans_name]] <- tf_final
  
  
  # ----------------------------------------------------------
  # PLOT A: Scatter — motif enrichment vs expression
  # ----------------------------------------------------------
  
  if (nrow(tf_final) < 2) {
    message("  Too few TFs for scatter plot — skipping")
  } else {
    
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
        data          = label_df,
        aes(label     = TF_clean),
        size          = 3,
        max.overlaps  = 20,
        segment.color = "gray60",
        segment.size  = 0.3
      ) +
      scale_color_manual(
        values = c("TRUE"  = "#d73027",
                   "FALSE" = "#2166ac"),
        labels = c("TRUE"  = "In CellOracle",
                   "FALSE" = "NOT in CellOracle"),
        name   = NULL
      ) +
      scale_size_continuous(
        name  = paste0("% ", cl_lab, " cells\nexpressing"),
        range = c(2, 7)
      ) +
      labs(
        title    = paste0("Transition TFs — ", tr$label),
        subtitle = paste0(
          "X = motif fold enrichment in ", cl_lab, " open chromatin\n",
          "Y = average TF expression in ", cl_lab, "\n",
          "Only TFs also DE (", tr$direction,
          " in ", tr$comparison, ") shown"
        ),
        x = "Motif fold enrichment",
        y = paste0("Average expression in ", cl_lab)
      ) +
      theme_minimal(base_size = 12) +
      theme(plot.subtitle   = element_text(size = 8, color = "gray40"),
            legend.position = "right")
    
    ggsave(out(paste0("plotA_scatter_", trans_name, ".pdf")),
           p_scatter, width = 10, height = 7)
    message("  Saved: plotA_scatter_", trans_name, ".pdf")
  }
  
  
  # ----------------------------------------------------------
  # PLOT B: Bar — top TFs ranked by motif fold enrichment
  # ----------------------------------------------------------
  
  if (nrow(tf_final) < 2) {
    message("  Too few TFs for bar plot — skipping")
  } else {
    
    top_bar <- tf_final %>%
      dplyr::slice_max(fold.enrichment, n = PARAMS$top_n_bar) %>%
      dplyr::mutate(
        TF_clean     = factor(TF_clean, levels = rev(unique(TF_clean))),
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
        title    = paste0("Transition TFs — ", tr$label),
        subtitle = paste0(
          "Enriched motif in ", cl_lab,
          " open chromatin AND DE at transition\n",
          "Ranked by motif fold enrichment"
        ),
        x = "Motif fold enrichment", y = NULL
      ) +
      theme_minimal(base_size = 11) +
      theme(axis.text.y   = element_text(size = 8),
            plot.subtitle = element_text(size = 8, color = "gray40"))
    
    ggsave(out(paste0("plotB_bar_", trans_name, ".pdf")),
           p_bar,
           width  = 8,
           height = max(4, nrow(top_bar) * 0.28))
    message("  Saved: plotB_bar_", trans_name, ".pdf")
  }
}


# ============================================================
# COMBINED OUTPUT + CELLORACLE OVERLAP PLOT
# ============================================================

message("\n", paste(rep("=", 55), collapse = ""))
message("Combined summary")
message(paste(rep("=", 55), collapse = ""))

all_trans_df <- bind_rows(transition_results)
write.csv(all_trans_df,
          out("transition_TFs_combined.csv"),
          row.names = FALSE)

message("\nAll transition TFs:")
print(all_trans_df %>%
        dplyr::select(transition, TF_clean,
                      fold.enrichment, avg_expr_cl,
                      pct_expr_cl, in_oracle) %>%
        dplyr::arrange(transition, desc(fold.enrichment)))


# CellOracle overlap summary
overlap_summary <- bind_rows(lapply(names(transition_results), function(tn) {
  df <- transition_results[[tn]]
  if (nrow(df) == 0) return(NULL)
  data.frame(
    transition       = PARAMS$transitions[[tn]]$label,
    n_total_TFs      = nrow(df),
    n_in_oracle      = sum(df$in_oracle),
    n_not_in_oracle  = sum(!df$in_oracle),
    pct_covered      = round(sum(df$in_oracle) / nrow(df) * 100, 1),
    tfs_in_oracle    = paste(df$TF_clean[df$in_oracle],  collapse = "; "),
    tfs_not_oracle   = paste(df$TF_clean[!df$in_oracle], collapse = "; "),
    stringsAsFactors = FALSE
  )
}))

write.csv(overlap_summary,
          out("CellOracle_overlap_transitions.csv"),
          row.names = FALSE)

message("\nCellOracle coverage:")
print(overlap_summary %>%
        dplyr::select(transition, n_total_TFs,
                      n_in_oracle, n_not_in_oracle, pct_covered))
message("\nTFs in CellOracle:")
for (i in seq_len(nrow(overlap_summary))) {
  message("  ", overlap_summary$transition[i], ": ",
          overlap_summary$tfs_in_oracle[i])
}
message("\nNEW TFs not in CellOracle:")
for (i in seq_len(nrow(overlap_summary))) {
  message("  ", overlap_summary$transition[i], ": ",
          overlap_summary$tfs_not_oracle[i])
}


# Plot C — CellOracle overlap stacked bar
if (nrow(overlap_summary) > 0 &&
    sum(overlap_summary$n_total_TFs) > 0) {
  
  plot_overlap <- overlap_summary %>%
    dplyr::select(transition, n_in_oracle, n_not_in_oracle) %>%
    tidyr::pivot_longer(
      cols      = c(n_in_oracle, n_not_in_oracle),
      names_to  = "status",
      values_to = "n"
    ) %>%
    dplyr::mutate(
      status_label = ifelse(status == "n_in_oracle",
                            "In CellOracle", "NOT in CellOracle"),
      transition   = factor(transition,
                            levels = c("C3 \u2192 C2", "C2 \u2192 C1"))
    )
  
  p_overlap <- ggplot(plot_overlap,
                      aes(x = transition, y = n,
                          fill = status_label)) +
    geom_col(position = "stack", width = 0.5) +
    geom_text(
      data = overlap_summary %>%
        dplyr::mutate(
          transition = factor(transition,
                              levels = c("C3 \u2192 C2", "C2 \u2192 C1"))
        ),
      aes(x     = transition,
          y     = n_total_TFs,
          label = paste0(pct_covered, "%\ncovered")),
      inherit.aes = FALSE,
      vjust = -0.3, size = 4, color = "gray30"
    ) +
    scale_fill_manual(
      values = c("In CellOracle"     = "#d73027",
                 "NOT in CellOracle" = "#2166ac"),
      name   = NULL
    ) +
    labs(
      title    = "CellOracle Coverage — Transition TFs",
      subtitle = paste0(
        "TFs with enriched motif in later cluster open chromatin\n",
        "AND DE at that transition point"
      ),
      x = NULL, y = "Number of TFs"
    ) +
    theme_minimal(base_size = 12) +
    theme(plot.subtitle = element_text(size = 8, color = "gray40"))
  
  ggsave(out("plotC_CellOracle_overlap.pdf"),
         p_overlap, width = 6, height = 6)
  message("\nSaved: plotC_CellOracle_overlap.pdf")
}


# ============================================================
# CELLORACLE INPUT LISTS — READY TO USE
# ============================================================

message("\n-- CellOracle-ready TF lists --")

for (tn in names(transition_results)) {
  df       <- transition_results[[tn]]
  tr_label <- PARAMS$transitions[[tn]]$label
  
  if (nrow(df) == 0) next
  
  # All TFs for this transition (for new CellOracle runs)
  new_tfs <- df %>%
    dplyr::filter(!in_oracle) %>%
    dplyr::pull(TF_clean)
  
  all_tfs <- df$TF_clean
  
  write.csv(
    data.frame(TF = all_tfs),
    out(paste0("CellOracle_input_", tn, "_all.csv")),
    row.names = FALSE
  )
  write.csv(
    data.frame(TF = new_tfs),
    out(paste0("CellOracle_input_", tn, "_new_only.csv")),
    row.names = FALSE
  )
  
  message("  ", tr_label, " — all TFs:     ",
          out(paste0("CellOracle_input_", tn, "_all.csv")))
  message("  ", tr_label, " — new TFs only: ",
          out(paste0("CellOracle_input_", tn, "_new_only.csv")))
}


# ============================================================
# DONE
# ============================================================

message("\n", paste(rep("=", 55), collapse = ""))
message("DONE")
message(paste(rep("=", 55), collapse = ""))
message("\nOutputs in: ", PARAMS$out_dir)
message("\nPer transition:")
message("  transition_TFs_C3toC2.csv")
message("  transition_TFs_C2toC1.csv")
message("  plotA_scatter_C3toC2.pdf")
message("  plotA_scatter_C2toC1.pdf")
message("  plotB_bar_C3toC2.pdf")
message("  plotB_bar_C2toC1.pdf")
message("\nCombined:")
message("  transition_TFs_combined.csv")
message("  CellOracle_overlap_transitions.csv")
message("  plotC_CellOracle_overlap.pdf")
message("\nCellOracle-ready input lists:")
message("  CellOracle_input_C3toC2_all.csv")
message("  CellOracle_input_C3toC2_new_only.csv")
message("  CellOracle_input_C2toC1_all.csv")
message("  CellOracle_input_C2toC1_new_only.csv")