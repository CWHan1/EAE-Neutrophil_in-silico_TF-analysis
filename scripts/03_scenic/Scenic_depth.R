# ============================================================
# SCENIC Depth Analysis – GSE195887 Neutrophils
# Per-cluster pairwise regulon activity analysis
#
# Loads existing pySCENIC AUCell scores — does NOT rerun SCENIC.
#
# Analyses:
#   1.  Libraries & parameters
#   2.  Load AUCell scores and Seurat object
#   3.  Per-cluster regulon activity summary
#   4.  Pairwise regulon comparisons (same 6 as scRNA DE)
#   5.  Cluster-specific regulon identification
#   6.  Regulon activity heatmaps
#   7.  DC embedding plots — top regulons per cluster
#   8.  Cross-reference with scRNA DE TF candidates
#   9.  Combined evidence table
#   10. Save outputs
# ============================================================


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 1 – PARAMETERS                                      ║
# ╚══════════════════════════════════════════════════════════════╝

PARAMS_SCENIC <- list(
  
  # ── Input ───────────────────────────────────────────────────
  neutro_obj_path = "D:/GSE195887/outputs/GSE195887_neutro_subset_final.rds",
  auc_path        = "D:/GSE195887/outputs/scATAC/SCENIC/auc_scores.csv",
  de_tf_path      = "D:/GSE195887/outputs/depth_analysis/scRNA/TF_candidates_from_DE.csv",
  tf_list_path    = "D:/GSE195887/scATACseq/filtered_peak_bc_matrix/SCENIC_databases/allTFs_mgi.txt",
  
  # ── Output ──────────────────────────────────────────────────
  out_dir         = "D:/GSE195887/outputs/depth_analysis/SCENIC",
  
  # ── Cluster settings ─────────────────────────────────────────
  cluster_col     = "RNA_snn_res.0.3",
  clusters        = c("0", "1", "2", "3"),   # >100 cells only
  cluster_order   = c("3", "2", "1", "0"),   # left to right in heatmaps
  
  # ── Pairwise comparisons — same as scRNA DE ──────────────────
  comparisons = list(
    C0vsC1 = c("0", "1"),
    C0vsC2 = c("0", "2"),
    C0vsC3 = c("0", "3"),
    C1vsC2 = c("1", "2"),
    C1vsC3 = c("1", "3"),
    C2vsC3 = c("2", "3")
  ),
  
  # ── Thresholds ───────────────────────────────────────────────
  lfc_thresh      = 0.5,    # log2FC threshold for regulon DE
  padj_thresh     = 0.05,
  
  # ── Plots ────────────────────────────────────────────────────
  top_n_heatmap   = 50,     # top variable regulons in heatmap
  top_n_dc        = 6       # top regulons per cluster to plot on DC
)


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 2 – LIBRARIES                                       ║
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

dir.create(PARAMS_SCENIC$out_dir, recursive = TRUE, showWarnings = FALSE)
out <- function(...) file.path(PARAMS_SCENIC$out_dir, ...)
message("SCENIC depth outputs → ", PARAMS_SCENIC$out_dir)

# Colorblind palette — consistent with scRNA_depth.R
cb_palette <- c(
  "0" = "#D55E00",
  "1" = "#0072B2",
  "2" = "#009E73",
  "3" = "#F0E442",
  "4" = "#56B4E9",
  "5" = "#CC79A7"
)


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 3 – LOAD DATA                                       ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n── Loading data ──")

seurat_neutro <- readRDS(PARAMS_SCENIC$neutro_obj_path)
Idents(seurat_neutro) <- PARAMS_SCENIC$cluster_col

auc_scores <- read.csv(PARAMS_SCENIC$auc_path, row.names = 1)

# Clean regulon names — remove trailing dots and target gene suffixes
colnames(auc_scores) <- gsub("\\.+$",      "", colnames(auc_scores))
colnames(auc_scores) <- gsub("\\.\\.\\..+", "", colnames(auc_scores))

# Match cells between AUCell and Seurat
common_cells <- intersect(rownames(auc_scores), colnames(seurat_neutro))
message("AUCell cells     : ", nrow(auc_scores))
message("Seurat cells     : ", ncol(seurat_neutro))
message("Matched cells    : ", length(common_cells))
message("Regulons         : ", ncol(auc_scores))

# Subset to matched cells in clusters of interest
cluster_labels <- as.character(Idents(seurat_neutro))[
  colnames(seurat_neutro) %in% common_cells
]
names(cluster_labels) <- colnames(seurat_neutro)[
  colnames(seurat_neutro) %in% common_cells
]

cells_keep    <- names(cluster_labels)[
  cluster_labels %in% PARAMS_SCENIC$clusters
]
auc_sub       <- auc_scores[cells_keep, , drop = FALSE]
cluster_sub   <- cluster_labels[cells_keep]

message("Cells in clusters 0-3: ", length(cells_keep))
print(table(cluster_sub))

# Load DE TF candidates from scRNA depth analysis
de_tf <- read.csv(PARAMS_SCENIC$de_tf_path)
message("DE TF candidates loaded: ", nrow(de_tf))


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 4 – PER-CLUSTER REGULON ACTIVITY SUMMARY           ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n── Per-cluster regulon activity ──")

# Mean AUCell score per regulon per cluster
regulon_mean <- lapply(PARAMS_SCENIC$clusters, function(cl) {
  cells_cl <- names(cluster_sub)[cluster_sub == cl]
  colMeans(auc_sub[cells_cl, , drop = FALSE])
})
names(regulon_mean) <- paste0("C", PARAMS_SCENIC$clusters)
regulon_mean_df     <- as.data.frame(do.call(cbind, regulon_mean))
regulon_mean_df$regulon <- rownames(regulon_mean_df)

write.csv(regulon_mean_df,
          out("regulon_mean_per_cluster.csv"),
          row.names = FALSE)
message("Mean regulon activity saved.")

# Heatmap — all regulons, clusters in trajectory order
col_order <- paste0("C", rev(PARAMS_SCENIC$cluster_order))  # C3,C2,C1,C0 left→right
regulon_mat <- t(as.matrix(regulon_mean_df[, col_order]))

col_ann <- data.frame(
  Cluster   = gsub("^C", "", col_order),
  row.names = col_order
)
cl_cols <- setNames(
  c("#F0E442", "#009E73", "#0072B2", "#D55E00"),
  c("3",       "2",       "1",       "0")
)

# Top variable regulons
top_var <- names(sort(apply(regulon_mat, 2, var),
                      decreasing = TRUE))[
                        1:min(PARAMS_SCENIC$top_n_heatmap, ncol(regulon_mat))
                      ]

pdf(out("regulon_heatmap_top50_variable.pdf"), width = 14, height = 12)
pheatmap(
  regulon_mat[, top_var],
  annotation_row    = col_ann,
  annotation_colors = list(Cluster = cl_cols),
  color             = colorRampPalette(c("navy", "white", "firebrick"))(100),
  cluster_rows      = FALSE,
  clustering_method = "ward.D2",
  fontsize_row = 9, fontsize_col = 7,
  main = "Top 50 variable regulons — per cluster mean AUCell\n(C3 to C0 trajectory order)"
)
dev.off()
message("Regulon heatmap saved.")


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 5 – PAIRWISE REGULON COMPARISONS                   ║
# ╚══════════════════════════════════════════════════════════════╝
# Wilcoxon test per regulon for each pairwise comparison.
# Matches exactly the 6 comparisons in scRNA_depth.R.

message("\n── Pairwise regulon comparisons ──")

regulon_de <- list()

for (comp_name in names(PARAMS_SCENIC$comparisons)) {
  
  pair   <- PARAMS_SCENIC$comparisons[[comp_name]]
  cl1    <- pair[1]
  cl2    <- pair[2]
  
  cache_path <- out(paste0("regulon_DE_", comp_name, ".csv"))
  
  if (file.exists(cache_path)) {
    message("  Loading cached: ", comp_name)
    regulon_de[[comp_name]] <- read.csv(cache_path)
    next
  }
  
  message("  Running: ", comp_name, " (C", cl1, " vs C", cl2, ")")
  
  cells1 <- names(cluster_sub)[cluster_sub == cl1]
  cells2 <- names(cluster_sub)[cluster_sub == cl2]
  
  res <- lapply(colnames(auc_sub), function(reg) {
    v1 <- auc_sub[cells1, reg]
    v2 <- auc_sub[cells2, reg]
    
    wt       <- wilcox.test(v1, v2, exact = FALSE)
    mean1    <- mean(v1)
    mean2    <- mean(v2)
    log2fc   <- log2((mean1 + 1e-6) / (mean2 + 1e-6))
    
    data.frame(
      regulon    = reg,
      mean_C1    = mean1,
      mean_C2    = mean2,
      log2FC     = log2fc,
      p_val      = wt$p.value,
      stringsAsFactors = FALSE
    )
  })
  
  res_df <- dplyr::bind_rows(res) %>%
    dplyr::rename(
      !!paste0("mean_C", cl1) := mean_C1,
      !!paste0("mean_C", cl2) := mean_C2
    ) %>%
    dplyr::mutate(
      comparison = comp_name,
      ident1     = cl1,
      ident2     = cl2,
      p_val_adj  = p.adjust(p_val, method = "BH"),
      direction  = dplyr::case_when(
        log2FC >  PARAMS_SCENIC$lfc_thresh &
          p_val_adj < PARAMS_SCENIC$padj_thresh ~ paste0("Higher_C", cl1),
        log2FC < -PARAMS_SCENIC$lfc_thresh &
          p_val_adj < PARAMS_SCENIC$padj_thresh ~ paste0("Higher_C", cl2),
        TRUE ~ "NS"
      )
    ) %>%
    dplyr::arrange(desc(log2FC))
  
  write.csv(res_df, cache_path, row.names = FALSE)
  regulon_de[[comp_name]] <- res_df
  
  message("    Sig (FDR<0.05): ", sum(res_df$p_val_adj < PARAMS_SCENIC$padj_thresh),
          "  |  Up C", cl1, ": ",
          sum(res_df$direction == paste0("Higher_C", cl1)),
          "  |  Up C", cl2, ": ",
          sum(res_df$direction == paste0("Higher_C", cl2)))
}

# Combined table
all_regulon_de <- dplyr::bind_rows(regulon_de)
write.csv(all_regulon_de,
          out("regulon_DE_all_comparisons.csv"),
          row.names = FALSE)
message("\nCombined regulon DE: ", nrow(all_regulon_de), " rows")


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 6 – CLUSTER-SPECIFIC REGULONS                      ║
# ╚══════════════════════════════════════════════════════════════╝
# A regulon is cluster-specific if significantly higher in that
# cluster vs ALL other clusters (0, 1, 2, 3).
# No trajectory assumption — purely descriptive.

message("\n── Cluster-specific regulons ──")

# Build per-direction significant sets
sig_higher_reg <- list()
for (comp_name in names(regulon_de)) {
  pair <- PARAMS_SCENIC$comparisons[[comp_name]]
  cl1  <- pair[1]
  cl2  <- pair[2]
  res  <- regulon_de[[comp_name]]
  
  sig_higher_reg[[paste0("C", cl1, "_vs_C", cl2)]] <-
    res %>%
    dplyr::filter(direction == paste0("Higher_C", cl1)) %>%
    dplyr::pull(regulon)
  
  sig_higher_reg[[paste0("C", cl2, "_vs_C", cl1)]] <-
    res %>%
    dplyr::filter(direction == paste0("Higher_C", cl2)) %>%
    dplyr::pull(regulon)
}

# Cluster-specific: higher vs ALL other clusters
cluster_specific_reg <- lapply(PARAMS_SCENIC$clusters, function(cl) {
  other_clusters <- setdiff(PARAMS_SCENIC$clusters, cl)
  candidate_sets <- lapply(other_clusters, function(other) {
    key <- paste0("C", cl, "_vs_C", other)
    if (key %in% names(sig_higher_reg)) sig_higher_reg[[key]]
    else character(0)
  })
  Reduce(intersect, candidate_sets)
})
names(cluster_specific_reg) <- paste0("C", PARAMS_SCENIC$clusters, "_specific")

for (nm in names(cluster_specific_reg)) {
  regs <- cluster_specific_reg[[nm]]
  message(nm, ": ", length(regs), " regulons")
  if (length(regs) > 0)
    message("  ", paste(head(regs, 10), collapse = ", "))
}

# Build regulon overlap summary
all_reg_genes <- unique(unlist(sig_higher_reg))

regulon_overlap <- data.frame(regulon = all_reg_genes) %>%
  dplyr::mutate(
    C0_vs_C1    = regulon %in% sig_higher_reg[["C0_vs_C1"]],
    C0_vs_C2    = regulon %in% sig_higher_reg[["C0_vs_C2"]],
    C0_vs_C3    = regulon %in% sig_higher_reg[["C0_vs_C3"]],
    C1_vs_C0    = regulon %in% sig_higher_reg[["C1_vs_C0"]],
    C1_vs_C2    = regulon %in% sig_higher_reg[["C1_vs_C2"]],
    C1_vs_C3    = regulon %in% sig_higher_reg[["C1_vs_C3"]],
    C2_vs_C0    = regulon %in% sig_higher_reg[["C2_vs_C0"]],
    C2_vs_C1    = regulon %in% sig_higher_reg[["C2_vs_C1"]],
    C2_vs_C3    = regulon %in% sig_higher_reg[["C2_vs_C3"]],
    C3_vs_C0    = regulon %in% sig_higher_reg[["C3_vs_C0"]],
    C3_vs_C1    = regulon %in% sig_higher_reg[["C3_vs_C1"]],
    C3_vs_C2    = regulon %in% sig_higher_reg[["C3_vs_C2"]],
    C0_specific = regulon %in% cluster_specific_reg[["C0_specific"]],
    C1_specific = regulon %in% cluster_specific_reg[["C1_specific"]],
    C2_specific = regulon %in% cluster_specific_reg[["C2_specific"]],
    C3_specific = regulon %in% cluster_specific_reg[["C3_specific"]],
    n_specific  = C0_specific + C1_specific + C2_specific + C3_specific
  ) %>%
  dplyr::arrange(desc(n_specific), desc(C0_specific))

write.csv(regulon_overlap,
          out("regulon_overlap_summary.csv"),
          row.names = FALSE)

message("\nRegulon overlap summary: ", nrow(regulon_overlap), " regulons")
message("  C0-specific: ", sum(regulon_overlap$C0_specific))
message("  C1-specific: ", sum(regulon_overlap$C1_specific))
message("  C2-specific: ", sum(regulon_overlap$C2_specific))
message("  C3-specific: ", sum(regulon_overlap$C3_specific))


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 7 – CLUSTER-SPECIFIC HEATMAPS                      ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n── Cluster-specific regulon heatmaps ──")

specific_regs <- unique(c(
  cluster_specific_reg[["C0_specific"]],
  cluster_specific_reg[["C1_specific"]],
  cluster_specific_reg[["C2_specific"]],
  cluster_specific_reg[["C3_specific"]]
))

if (length(specific_regs) >= 4) {
  
  spec_mat <- t(as.matrix(regulon_mean_df[
    regulon_mean_df$regulon %in% specific_regs,
    col_order
  ]))
  
  # Row annotation — which cluster is this regulon specific to
  reg_ann <- regulon_overlap %>%
    dplyr::filter(regulon %in% specific_regs) %>%
    dplyr::mutate(
      Specific_to = dplyr::case_when(
        C0_specific ~ "C0",
        C1_specific ~ "C1",
        C2_specific ~ "C2",
        C3_specific ~ "C3",
        TRUE ~ "Multiple"
      )
    ) %>%
    dplyr::select(regulon, Specific_to) %>%
    tibble::column_to_rownames("regulon")
  
  spec_ann_colors <- list(
    Cluster     = cl_cols,
    Specific_to = c("C0" = "#D55E00", "C1" = "#0072B2",
                    "C2" = "#009E73", "C3" = "#F0E442",
                    "Multiple" = "grey70")
  )
  
  pdf(out("regulon_heatmap_cluster_specific.pdf"), width = 14, height = 10)
  pheatmap(
    spec_mat,
    annotation_row    = col_ann,
    annotation_col    = reg_ann,
    annotation_colors = spec_ann_colors,
    color             = colorRampPalette(c("navy", "white", "firebrick"))(100),
    cluster_rows      = FALSE,
    clustering_method = "ward.D2",
    fontsize_row = 9, fontsize_col = 7,
    main = "Cluster-specific regulons — mean AUCell per cluster"
  )
  dev.off()
  message("Cluster-specific heatmap saved: ", length(specific_regs), " regulons")
  
} else {
  message("Too few cluster-specific regulons for heatmap — check thresholds.")
}


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 8 – DC EMBEDDING PLOTS: TOP REGULONS               ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n── DC embedding plots for top regulons ──")

# Add AUCell scores to Seurat metadata for plotting
for (reg in colnames(auc_sub)) {
  col_nm <- paste0("AUC_", gsub("[^A-Za-z0-9]", "_", reg))
  seurat_neutro@meta.data[common_cells, col_nm] <-
    auc_sub[common_cells, reg]
}

plot_dc_regulon <- function(reg, cluster_label) {
  col_nm  <- paste0("AUC_", gsub("[^A-Za-z0-9]", "_", reg))
  if (!col_nm %in% colnames(seurat_neutro@meta.data)) return(NULL)
  
  vals    <- seurat_neutro@meta.data[[col_nm]]
  mid_val <- median(vals, na.rm = TRUE)
  
  ggplot(seurat_neutro@meta.data,
         aes(x = DC1, y = DC2, colour = .data[[col_nm]])) +
    geom_point(size = 0.6, alpha = 0.8) +
    scale_colour_gradient2(
      low = "navy", mid = "white", high = "firebrick",
      midpoint = mid_val, name = "AUCell"
    ) +
    ggtitle(paste0(reg, "\n(", cluster_label, "-specific)")) +
    theme_minimal(base_size = 8) +
    theme(panel.grid = element_blank(),
          plot.title = element_text(size = 7))
}

for (cl in PARAMS_SCENIC$clusters) {
  spec_key  <- paste0("C", cl, "_specific")
  spec_regs <- cluster_specific_reg[[spec_key]]
  
  if (length(spec_regs) == 0) {
    message("  No specific regulons for C", cl, " — skipping DC plots")
    next
  }
  
  # Plot top N by mean AUCell in this cluster
  top_regs <- regulon_mean_df %>%
    dplyr::filter(regulon %in% spec_regs) %>%
    dplyr::arrange(desc(.data[[paste0("C", cl)]])) %>%
    dplyr::slice_head(n = PARAMS_SCENIC$top_n_dc) %>%
    dplyr::pull(regulon)
  
  plots <- lapply(top_regs, plot_dc_regulon,
                  cluster_label = paste0("C", cl))
  plots <- Filter(Negate(is.null), plots)
  
  if (length(plots) == 0) next
  
  n_col   <- min(3, length(plots))
  n_row   <- ceiling(length(plots) / n_col)
  
  ggsave(out(paste0("DC_regulons_C", cl, "_specific.pdf")),
         patchwork::wrap_plots(plots, ncol = n_col),
         width  = n_col * 4,
         height = n_row * 3.5)
  
  message("  C", cl, " DC plots saved: ", length(plots), " regulons")
}


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 9 – CROSS-REFERENCE WITH scRNA DE TF CANDIDATES    ║
# ╚══════════════════════════════════════════════════════════════╝
# High-confidence TF candidates = DE at gene expression level
# (scRNA_depth.R) AND differential regulon activity (SCENIC).
# No trajectory assumption — cluster-specific in both analyses.

message("\n── Cross-reference: scRNA DE x SCENIC regulons ──")

# Extract TF name from regulon name
# pySCENIC regulon names are typically "TFname" or "TFname_extended"
extract_tf <- function(reg) {
  stringr::str_trim(stringr::str_extract(reg, "^[^_(]+"))
}

regulon_overlap$tf_name <- extract_tf(regulon_overlap$regulon)

# Join scRNA DE TF candidates with SCENIC regulon overlap
# Match on gene name (scRNA) = tf_name (SCENIC)
combined <- de_tf %>%
  dplyr::select(gene, C0_specific, C1_specific,
                C2_specific, C3_specific) %>%
  dplyr::rename(
    scRNA_C0_specific = C0_specific,
    scRNA_C1_specific = C1_specific,
    scRNA_C2_specific = C2_specific,
    scRNA_C3_specific = C3_specific
  ) %>%
  dplyr::left_join(
    regulon_overlap %>%
      dplyr::select(regulon, tf_name,
                    C0_specific, C1_specific,
                    C2_specific, C3_specific) %>%
      dplyr::rename(
        SCENIC_regulon    = regulon,
        SCENIC_C0_specific = C0_specific,
        SCENIC_C1_specific = C1_specific,
        SCENIC_C2_specific = C2_specific,
        SCENIC_C3_specific = C3_specific
      ),
    by = c("gene" = "tf_name")
  ) %>%
  dplyr::mutate(
    # High confidence = specific in same cluster in BOTH analyses
    HC_C0 = scRNA_C0_specific & !is.na(SCENIC_C0_specific) & SCENIC_C0_specific,
    HC_C1 = scRNA_C1_specific & !is.na(SCENIC_C1_specific) & SCENIC_C1_specific,
    HC_C2 = scRNA_C2_specific & !is.na(SCENIC_C2_specific) & SCENIC_C2_specific,
    HC_C3 = scRNA_C3_specific & !is.na(SCENIC_C3_specific) & SCENIC_C3_specific,
    high_confidence = HC_C0 | HC_C1 | HC_C2 | HC_C3,
    # Also flag TFs with SCENIC regulon in ANY cluster even if not specific
    has_regulon = !is.na(SCENIC_regulon)
  ) %>%
  dplyr::arrange(desc(high_confidence), desc(HC_C0),
                 desc(HC_C3), gene)

write.csv(combined,
          out("TF_combined_evidence.csv"),
          row.names = FALSE)

message("\n=== HIGH-CONFIDENCE TF CANDIDATES ===")
message("Total TFs with DE evidence     : ", nrow(de_tf))
message("TFs with SCENIC regulon        : ",
        sum(combined$has_regulon, na.rm = TRUE))
message("High-confidence (both analyses): ",
        sum(combined$high_confidence, na.rm = TRUE))
message("  HC C0-specific: ", sum(combined$HC_C0, na.rm = TRUE))
message("  HC C1-specific: ", sum(combined$HC_C1, na.rm = TRUE))
message("  HC C2-specific: ", sum(combined$HC_C2, na.rm = TRUE))
message("  HC C3-specific: ", sum(combined$HC_C3, na.rm = TRUE))

message("\nHigh-confidence TFs:")
print(combined %>%
        dplyr::filter(high_confidence) %>%
        dplyr::select(gene, SCENIC_regulon,
                      HC_C0, HC_C1, HC_C2, HC_C3))

# Also show TFs DE in scRNA but no SCENIC regulon
# These may still be CellOracle candidates but with weaker evidence
no_regulon <- combined %>%
  dplyr::filter(!has_regulon,
                scRNA_C0_specific | scRNA_C1_specific |
                  scRNA_C2_specific | scRNA_C3_specific)

message("\nCluster-specific TFs in scRNA DE but no SCENIC regulon: ",
        nrow(no_regulon))
if (nrow(no_regulon) > 0) {
  message("  (These may have been filtered by pySCENIC GRN thresholds)")
  message("  ", paste(no_regulon$gene, collapse = ", "))
}


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 10 – DC2 CORRELATION PER REGULON                   ║
# ╚══════════════════════════════════════════════════════════════╝
# Spearman correlation of each regulon with DC2 across all cells.
# Purely descriptive — no trajectory assumption.
# Negative DC2 = inflammatory end, positive = non-inflammatory end.

message("\n── DC2 correlation per regulon ──")

dc2        <- seurat_neutro@meta.data$DC2
names(dc2) <- colnames(seurat_neutro)
dc2_common <- dc2[common_cells]

dc2_cor <- sapply(colnames(auc_sub), function(reg) {
  cor(auc_sub[common_cells, reg],
      dc2_common,
      method = "spearman",
      use    = "complete.obs")
})

dc2_cor_df <- data.frame(
  regulon = names(dc2_cor),
  DC2_cor = dc2_cor,
  tf_name = extract_tf(names(dc2_cor))
) %>%
  dplyr::arrange(DC2_cor)

write.csv(dc2_cor_df,
          out("regulon_DC2_correlation.csv"),
          row.names = FALSE)

message("Most negative DC2 correlation (associated with inflammatory end):")
print(head(dc2_cor_df, 10))
message("\nMost positive DC2 correlation (associated with non-inflammatory end):")
print(tail(dc2_cor_df, 10))

# Scatter: DC2 correlation vs mean log2FC across C0vsC1
c0vc1_lfc <- regulon_de[["C0vsC1"]] %>%
  dplyr::select(regulon, log2FC) %>%
  dplyr::rename(log2FC_C0vsC1 = log2FC)

dc2_scatter_df <- dc2_cor_df %>%
  dplyr::left_join(c0vc1_lfc, by = "regulon") %>%
  dplyr::left_join(
    regulon_overlap %>%
      dplyr::select(regulon, C0_specific, C1_specific,
                    C2_specific, C3_specific),
    by = "regulon"
  )

top_label <- dc2_scatter_df %>%
  dplyr::filter(abs(DC2_cor) > 0.15 | abs(log2FC_C0vsC1) > 1) %>%
  dplyr::pull(regulon)

ggsave(out("regulon_DC2_vs_C0vsC1_scatter.pdf"),
       ggplot(dc2_scatter_df %>% tidyr::drop_na(log2FC_C0vsC1),
              aes(x = log2FC_C0vsC1, y = DC2_cor,
                  colour = DC2_cor)) +
         geom_point(size = 1.5, alpha = 0.8) +
         scale_colour_gradient2(low = "firebrick", mid = "lightgrey",
                                high = "steelblue", midpoint = 0) +
         geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
         geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3) +
         ggrepel::geom_text_repel(
           data = dc2_scatter_df %>%
             tidyr::drop_na(log2FC_C0vsC1) %>%
             dplyr::filter(regulon %in% top_label),
           aes(label = regulon), size = 2.5, max.overlaps = 20,
           show.legend = FALSE
         ) +
         labs(title    = "Regulon activity: DC2 correlation vs C0vsC1 log2FC",
              subtitle = "Bottom-right = inflammatory  |  Top-left = non-inflammatory",
              x        = "log2FC (C0 vs C1 AUCell)",
              y        = "Spearman correlation with DC2") +
         theme_minimal() +
         theme(panel.grid = element_blank()),
       width = 9, height = 7)
message("DC2 scatter plot saved.")


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 11 – SAVE SESSION                                   ║
# ╚══════════════════════════════════════════════════════════════╝

tryCatch({
  sink(out("sessionInfo.txt"))
  sessionInfo()
  sink()
}, error = function(e) {
  sink()
  message("sessionInfo skipped: ", conditionMessage(e))
})

message("\n✓ SCENIC depth analysis complete.")
message("  Outputs → ", PARAMS_SCENIC$out_dir)
message("\nFiles generated:")
message("  regulon_mean_per_cluster.csv       — mean AUCell per cluster")
message("  regulon_heatmap_top50_variable.pdf — top variable regulon heatmap")
message("  regulon_DE_[comparison].csv        — pairwise regulon DE results")
message("  regulon_DE_all_comparisons.csv     — combined regulon DE table")
message("  regulon_overlap_summary.csv        — cluster-specific regulon flags")
message("  regulon_heatmap_cluster_specific.pdf")
message("  DC_regulons_C[N]_specific.pdf      — DC plots per cluster")
message("  TF_combined_evidence.csv           — scRNA DE x SCENIC cross-reference")
message("  regulon_DC2_correlation.csv        — DC2 correlation per regulon")
message("  regulon_DC2_vs_C0vsC1_scatter.pdf  — scatter plot")
message("\nKey output: TF_combined_evidence.csv")
message("Next: run TF_trajectory_depth.R")