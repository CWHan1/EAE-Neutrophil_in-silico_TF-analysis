# Create depth analysis folder structure
base <- "D:/GSE195887/outputs/depth_analysis"

dirs <- c(
  file.path(base, "scRNA"),
  file.path(base, "scATAC"),
  file.path(base, "SCENIC"),
  file.path(base, "CellOracle", "results"),
  file.path(base, "CellChat")
)

for (d in dirs) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  message("Created: ", d)
}

message("Folder structure ready.")

# ============================================================
# scRNA-seq Depth Analysis – GSE195887 Neutrophils
# Per-cluster pairwise DE and GSVA
#
# Loads existing neutrophil subset RDS — does NOT rerun QC,
# subsetting, diffusion map or scoring (already done).
#
# New analyses:
#   1.  Libraries & parameters
#   2.  Load existing object
#   3.  Pairwise DE: C0vC1, C0vC2, C1vC2, C2vC3
#   4.  Per-comparison volcano plots
#   5.  Upset plot — TF overlap across comparisons
#   6.  Per-cluster GSVA (pseudobulk per cluster per sample)
#   7.  Per-cluster GSVA heatmaps and barplots
#   8.  Key pathway scores on diffusion map (per cluster)
#   9.  Summary TF candidate table
# ============================================================


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 1 – PARAMETERS                                      ║
# ╚══════════════════════════════════════════════════════════════╝

PARAMS_DEPTH <- list(
  
  # ── Input ───────────────────────────────────────────────────
  neutro_obj_path = "D:/GSE195887/outputs/GSE195887_neutro_subset_final.rds",
  
  # ── Output ──────────────────────────────────────────────────
  out_dir         = "D:/GSE195887/outputs/depth_analysis/scRNA",
  
  # ── Cluster resolution ───────────────────────────────────────
  cluster_col     = "RNA_snn_res.0.3",
  
  # ── Pairwise comparisons (ident.1 vs ident.2) ───────────────
  # All 6 pairwise combinations of clusters 0, 1, 2, 3
  # C4 and C5 excluded — too few cells (<100) for reliable DE
  #
  # Trajectory: C3 → C2 → C1 → C0 (inflammatory)
  #
  # Adjacent steps:
  #   C2vsC3 — trajectory entry (leaving proliferative state)
  #   C1vsC2 — mid transition
  #   C0vsC1 — final inflammatory commitment
  #
  # Span comparisons:
  #   C0vsC2 — inflammatory vs mid-stage
  #   C0vsC3 — inflammatory vs earliest precursor (full magnitude)
  #   C1vsC3 — late non-inflammatory vs earliest
  comparisons = list(
    C0vsC1 = c("0", "1"),   # final commitment step
    C0vsC2 = c("0", "2"),   # inflammatory vs mid-stage
    C0vsC3 = c("0", "3"),   # full trajectory magnitude
    C1vsC2 = c("1", "2"),   # mid transition step
    C1vsC3 = c("1", "3"),   # late vs early
    C2vsC3 = c("2", "3")    # trajectory entry step
  ),
  
  # ── DE thresholds ───────────────────────────────────────────
  lfc_thresh      = 0.25,
  min_pct         = 0.10,
  padj_thresh     = 0.05,
  
  # ── GSVA ────────────────────────────────────────────────────
  sample_col      = "orig.ident",
  gsva_min_cells  = 10,
  
  # ── Cluster order for heatmap columns ───────────────────────
  # Left (least committed) to right (most inflammatory)
  cluster_order   = c("3", "2", "1", "0"),
  
  # ── Plots ───────────────────────────────────────────────────
  top_label_n     = 15,    # genes to label on volcano
  umap_seed       = 42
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
  library(GSVA)
  library(limma)
  library(msigdbr)
})

dir.create(PARAMS_DEPTH$out_dir, recursive = TRUE, showWarnings = FALSE)
out <- function(...) file.path(PARAMS_DEPTH$out_dir, ...)
message("Depth analysis outputs → ", PARAMS_DEPTH$out_dir)


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 3 – LOAD EXISTING OBJECT                            ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n── Loading neutrophil subset ──")

seurat_neutro <- readRDS(PARAMS_DEPTH$neutro_obj_path)
Idents(seurat_neutro) <- PARAMS_DEPTH$cluster_col

message("Cells      : ", ncol(seurat_neutro))
message("Clusters   : ", paste(sort(unique(Idents(seurat_neutro))), collapse = ", "))

# Confirm cell counts per cluster
cluster_counts <- table(Idents(seurat_neutro))
message("\nCells per cluster:")
print(cluster_counts)

# Warn if any comparison cluster has < 50 cells
for (comp_name in names(PARAMS_DEPTH$comparisons)) {
  pair <- PARAMS_DEPTH$comparisons[[comp_name]]
  for (cl in pair) {
    n <- sum(Idents(seurat_neutro) == cl)
    if (n < 50)
      warning(comp_name, ": cluster ", cl, " has only ", n,
              " cells — DE results may be unreliable.")
  }
}

# Colorblind-friendly palette (Wong 2011) — consistent across all plots
cb_palette <- c(
  "0" = "#D55E00",   # vermillion — inflammatory
  "1" = "#0072B2",   # blue
  "2" = "#009E73",   # bluish green
  "3" = "#F0E442",   # yellow
  "4" = "#56B4E9",   # sky blue
  "5" = "#CC79A7"    # reddish purple
)

# UMAP coloured by cluster — reference plot
ggsave(out("UMAP_clusters_reference.pdf"),
       DimPlot(seurat_neutro, reduction = "umap",
               cols = cb_palette, label = TRUE,
               pt.size = 0.5) +
         ggtitle("Neutrophil subclusters — reference") +
         theme(panel.grid = element_blank()),
       width = 8, height = 7)

# DC embedding coloured by cluster — reference plot
dc_ref_df <- seurat_neutro@meta.data %>%
  dplyr::mutate(cluster = as.character(.data[[PARAMS_DEPTH$cluster_col]]))

dc_centroids <- dc_ref_df %>%
  dplyr::group_by(cluster) %>%
  dplyr::summarise(DC1 = mean(DC1), DC2 = mean(DC2),
                   n   = n(), .groups = "drop")

ggsave(out("DC_clusters_reference.pdf"),
       ggplot(dc_ref_df, aes(x = DC1, y = DC2, colour = cluster)) +
         geom_point(size = 0.6, alpha = 0.6) +
         scale_colour_manual(values = cb_palette, name = "Cluster") +
         geom_label(data = dc_centroids,
                    aes(label = paste0("C", cluster, "\n(n=", n, ")"),
                        fill  = cluster),
                    colour = "white", size = 3, fontface = "bold",
                    show.legend = FALSE) +
         scale_fill_manual(values = cb_palette) +
         labs(title    = "Neutrophil subclusters — DC embedding",
              subtitle = "Trajectory: C3 → C2 → C1 → C0 (inflammatory)",
              x = "DC1", y = "DC2 (negative = inflammatory)") +
         theme_minimal() +
         theme(panel.grid = element_blank()),
       width = 8, height = 7)


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 4 – PAIRWISE DE                                     ║
# ╚══════════════════════════════════════════════════════════════╝
# FindMarkers for each comparison pair.
# ident.1 is listed first in each pair — positive log2FC means
# higher in ident.1.
#
# Biological interpretation per comparison:
#   C0vsC1: positive log2FC → higher in inflammatory (C0)
#   C0vsC2: positive log2FC → higher in inflammatory (C0)
#   C1vsC2: positive log2FC → higher in late non-inflam (C1)
#   C2vsC3: positive log2FC → higher in mid-stage (C2)

message("\n── Pairwise DE ──")

de_results <- list()

for (comp_name in names(PARAMS_DEPTH$comparisons)) {
  
  pair    <- PARAMS_DEPTH$comparisons[[comp_name]]
  ident1  <- pair[1]
  ident2  <- pair[2]
  
  cache_path <- out(paste0("DE_", comp_name, ".csv"))
  
  if (file.exists(cache_path)) {
    message("  Loading cached DE: ", comp_name)
    de_results[[comp_name]] <- read.csv(cache_path)
    next
  }
  
  message("  Running DE: ", comp_name,
          " (C", ident1, " vs C", ident2, ")")
  
  res <- FindMarkers(
    seurat_neutro,
    ident.1         = ident1,
    ident.2         = ident2,
    test.use        = "wilcox",
    min.pct         = PARAMS_DEPTH$min_pct,
    logfc.threshold = PARAMS_DEPTH$lfc_thresh,
    verbose         = FALSE
  ) %>%
    tibble::rownames_to_column("gene") %>%
    dplyr::mutate(
      comparison  = comp_name,
      ident1      = ident1,
      ident2      = ident2,
      direction   = dplyr::case_when(
        avg_log2FC >  PARAMS_DEPTH$lfc_thresh &
          p_val_adj < PARAMS_DEPTH$padj_thresh ~ paste0("Higher_C", ident1),
        avg_log2FC < -PARAMS_DEPTH$lfc_thresh &
          p_val_adj < PARAMS_DEPTH$padj_thresh ~ paste0("Higher_C", ident2),
        TRUE ~ "NS"
      )
    ) %>%
    dplyr::arrange(desc(avg_log2FC))
  
  write.csv(res, cache_path, row.names = FALSE)
  de_results[[comp_name]] <- res
  
  message("    Significant (FDR<0.05): ",
          sum(res$p_val_adj < PARAMS_DEPTH$padj_thresh),
          "  |  Up C", ident1, ": ",
          sum(res$direction == paste0("Higher_C", ident1)),
          "  |  Up C", ident2, ": ",
          sum(res$direction == paste0("Higher_C", ident2)))
}

# Save combined DE table
# Force ident1/ident2 to character to avoid integer vs character
# mismatch between cached (CSV-read) and freshly computed results
de_results <- lapply(de_results, function(df) {
  df$ident1 <- as.character(df$ident1)
  df$ident2 <- as.character(df$ident2)
  df
})
all_de <- dplyr::bind_rows(de_results)
write.csv(all_de, out("DE_all_comparisons.csv"), row.names = FALSE)
message("\nCombined DE table: ", nrow(all_de), " rows")


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 5 – VOLCANO PLOTS                                   ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n── Volcano plots ──")

volcano_colors <- list(
  C0vsC1 = c("Higher_C0" = "#D55E00", "Higher_C1" = "#0072B2", "NS" = "lightgrey"),
  C0vsC2 = c("Higher_C0" = "#D55E00", "Higher_C2" = "#009E73", "NS" = "lightgrey"),
  C0vsC3 = c("Higher_C0" = "#D55E00", "Higher_C3" = "#F0E442", "NS" = "lightgrey"),
  C1vsC2 = c("Higher_C1" = "#0072B2", "Higher_C2" = "#009E73", "NS" = "lightgrey"),
  C1vsC3 = c("Higher_C1" = "#0072B2", "Higher_C3" = "#F0E442", "NS" = "lightgrey"),
  C2vsC3 = c("Higher_C2" = "#009E73", "Higher_C3" = "#F0E442", "NS" = "lightgrey")
)

for (comp_name in names(de_results)) {
  
  res  <- de_results[[comp_name]]
  pair <- PARAMS_DEPTH$comparisons[[comp_name]]
  
  # Top genes to label
  top_genes <- res %>%
    dplyr::filter(p_val_adj < PARAMS_DEPTH$padj_thresh) %>%
    dplyr::arrange(desc(abs(avg_log2FC))) %>%
    dplyr::slice_head(n = PARAMS_DEPTH$top_label_n) %>%
    dplyr::pull(gene)
  
  p_vol <- ggplot(res,
                  aes(x = avg_log2FC,
                      y = -log10(p_val_adj + 1e-300),
                      colour = direction)) +
    geom_point(size = 0.7, alpha = 0.7) +
    scale_colour_manual(values = volcano_colors[[comp_name]],
                        name   = NULL) +
    geom_hline(yintercept = -log10(PARAMS_DEPTH$padj_thresh),
               linetype = "dashed", linewidth = 0.3) +
    geom_vline(xintercept = c(-PARAMS_DEPTH$lfc_thresh,
                              PARAMS_DEPTH$lfc_thresh),
               linetype = "dashed", linewidth = 0.3) +
    ggrepel::geom_text_repel(
      data         = dplyr::filter(res, gene %in% top_genes),
      aes(label    = gene),
      size         = 2.8,
      max.overlaps = 20,
      show.legend  = FALSE
    ) +
    labs(
      title    = paste0("DE: Cluster ", pair[1], " vs Cluster ", pair[2]),
      subtitle = paste0("Positive log2FC = higher in C", pair[1],
                        "  |  n sig = ",
                        sum(res$p_val_adj < PARAMS_DEPTH$padj_thresh)),
      x        = paste0("avg log2FC  (C", pair[1], " / C", pair[2], ")"),
      y        = "-log10(adj p-value)"
    ) +
    theme_minimal() +
    theme(panel.grid = element_blank(),
          legend.position = "top")
  
  ggsave(out(paste0("Volcano_", comp_name, ".pdf")),
         p_vol, width = 8, height = 7)
}
message("Volcano plots saved.")


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 6 – TOP MARKER DOTPLOT PER COMPARISON              ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n── Dotplots: top DE genes per comparison ──")

for (comp_name in names(de_results)) {
  
  res  <- de_results[[comp_name]]
  pair <- PARAMS_DEPTH$comparisons[[comp_name]]
  
  top_up <- res %>%
    dplyr::filter(direction == paste0("Higher_C", pair[1])) %>%
    dplyr::arrange(desc(avg_log2FC)) %>%
    dplyr::slice_head(n = 10) %>%
    dplyr::pull(gene)
  
  top_dn <- res %>%
    dplyr::filter(direction == paste0("Higher_C", pair[2])) %>%
    dplyr::arrange(avg_log2FC) %>%
    dplyr::slice_head(n = 10) %>%
    dplyr::pull(gene)
  
  plot_genes <- unique(c(top_up, top_dn))
  plot_genes <- plot_genes[plot_genes %in% rownames(seurat_neutro)]
  
  if (length(plot_genes) < 4) {
    message("  Skipping dotplot for ", comp_name, " — too few DE genes")
    next
  }
  
  # Subset to the two clusters only for cleaner plot
  seurat_sub <- subset(seurat_neutro,
                       idents = pair)
  Idents(seurat_sub) <- PARAMS_DEPTH$cluster_col
  
  p_dot <- DotPlot(seurat_sub,
                   features = plot_genes,
                   cols     = c("lightgrey", "firebrick")) +
    RotatedAxis() +
    ggtitle(paste0("Top DE genes: C", pair[1], " vs C", pair[2])) +
    theme(axis.text.x = element_text(size = 8))
  
  ggsave(out(paste0("Dotplot_", comp_name, ".pdf")),
         p_dot, width = 14, height = 5)
}
message("Dotplots saved.")


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 7 – DE GENE OVERLAP ACROSS COMPARISONS             ║
# ╚══════════════════════════════════════════════════════════════╝
# Identifies genes that are DE in multiple comparisons —
# these are the most robust candidates for trajectory analysis.

message("\n── DE gene overlap ──")

# ── Per-comparison significant gene sets ─────────────────────
# For each comparison, collect genes significantly higher in
# each cluster (both directions).
# No trajectory assumption — purely descriptive.

# Genes significantly higher in ident.1 per comparison
sig_higher <- list()
for (comp_name in names(de_results)) {
  pair <- PARAMS_DEPTH$comparisons[[comp_name]]
  cl1  <- pair[1]
  cl2  <- pair[2]
  res  <- de_results[[comp_name]]
  
  sig_higher[[paste0("C", cl1, "_vs_C", cl2)]] <-
    res %>%
    dplyr::filter(direction == paste0("Higher_C", cl1),
                  p_val_adj  < PARAMS_DEPTH$padj_thresh) %>%
    dplyr::pull(gene)
  
  sig_higher[[paste0("C", cl2, "_vs_C", cl1)]] <-
    res %>%
    dplyr::filter(direction == paste0("Higher_C", cl2),
                  p_val_adj  < PARAMS_DEPTH$padj_thresh) %>%
    dplyr::pull(gene)
}

# ── Cluster-specific genes ────────────────────────────────────
# A gene is cluster-specific if it is significantly higher in
# that cluster vs ALL other clusters (0, 1, 2, 3).
# No trajectory directionality assumed.

clusters <- c("0", "1", "2", "3")

cluster_specific <- lapply(clusters, function(cl) {
  # All comparisons where this cluster is compared to another
  other_clusters <- setdiff(clusters, cl)
  candidate_sets <- lapply(other_clusters, function(other) {
    key <- paste0("C", cl, "_vs_C", other)
    if (key %in% names(sig_higher)) sig_higher[[key]]
    else character(0)
  })
  # Gene must be higher in cl vs ALL other clusters
  Reduce(intersect, candidate_sets)
})
names(cluster_specific) <- paste0("C", clusters, "_specific")

for (nm in names(cluster_specific)) {
  message(nm, ": ", length(cluster_specific[[nm]]), " genes")
  if (length(cluster_specific[[nm]]) > 0)
    message("  ", paste(head(cluster_specific[[nm]], 15), collapse = ", "))
}

# ── All DE genes (union across all comparisons/directions) ────
all_de_genes <- unique(unlist(sig_higher))

# ── Build overlap summary ─────────────────────────────────────
overlap_summary <- data.frame(gene = all_de_genes) %>%
  dplyr::mutate(
    # Per-comparison flags — higher in which cluster
    C0_vs_C1 = gene %in% sig_higher[["C0_vs_C1"]],
    C0_vs_C2 = gene %in% sig_higher[["C0_vs_C2"]],
    C0_vs_C3 = gene %in% sig_higher[["C0_vs_C3"]],
    C1_vs_C0 = gene %in% sig_higher[["C1_vs_C0"]],
    C1_vs_C2 = gene %in% sig_higher[["C1_vs_C2"]],
    C1_vs_C3 = gene %in% sig_higher[["C1_vs_C3"]],
    C2_vs_C0 = gene %in% sig_higher[["C2_vs_C0"]],
    C2_vs_C1 = gene %in% sig_higher[["C2_vs_C1"]],
    C2_vs_C3 = gene %in% sig_higher[["C2_vs_C3"]],
    C3_vs_C0 = gene %in% sig_higher[["C3_vs_C0"]],
    C3_vs_C1 = gene %in% sig_higher[["C3_vs_C1"]],
    C3_vs_C2 = gene %in% sig_higher[["C3_vs_C2"]],
    # Cluster-specific flags — higher vs ALL other clusters
    C0_specific = gene %in% cluster_specific[["C0_specific"]],
    C1_specific = gene %in% cluster_specific[["C1_specific"]],
    C2_specific = gene %in% cluster_specific[["C2_specific"]],
    C3_specific = gene %in% cluster_specific[["C3_specific"]],
    # How many clusters this gene is specifically higher in
    n_specific  = C0_specific + C1_specific + C2_specific + C3_specific
  ) %>%
  dplyr::arrange(desc(n_specific), desc(C0_specific))

write.csv(overlap_summary, out("DE_gene_overlap_summary.csv"),
          row.names = FALSE)
message("\nOverlap summary saved: ", nrow(overlap_summary), " genes")
message("  C0-specific: ", sum(overlap_summary$C0_specific))
message("  C1-specific: ", sum(overlap_summary$C1_specific))
message("  C2-specific: ", sum(overlap_summary$C2_specific))
message("  C3-specific: ", sum(overlap_summary$C3_specific))


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 8 – PER-CLUSTER GSVA                                ║
# ╚══════════════════════════════════════════════════════════════╝
# Pseudobulk per cluster per sample — clusters 0, 1, 2, 3 only.
# Cluster 4 and 5 excluded due to low cell numbers.

message("\n── Per-cluster GSVA ──")

Idents(seurat_neutro) <- PARAMS_DEPTH$cluster_col

# Keep only clusters 0-3
seurat_gsva <- subset(seurat_neutro,
                      idents = PARAMS_DEPTH$cluster_order)
message("Cells for GSVA (clusters 0-3): ", ncol(seurat_gsva))

# Build pseudobulk IDs
if (!PARAMS_DEPTH$sample_col %in% colnames(seurat_gsva@meta.data)) {
  warning("Sample column '", PARAMS_DEPTH$sample_col,
          "' not found — running without replicates.")
  seurat_gsva$pseudobulk_id <- paste0(
    "C", as.character(Idents(seurat_gsva))
  )
} else {
  seurat_gsva$pseudobulk_id <- paste0(
    "C", as.character(Idents(seurat_gsva)),
    "_", seurat_gsva@meta.data[[PARAMS_DEPTH$sample_col]]
  )
}

raw_counts <- GetAssayData(seurat_gsva, layer = "counts")

pseudobulk_list <- lapply(unique(seurat_gsva$pseudobulk_id), function(pb) {
  cells <- colnames(seurat_gsva)[seurat_gsva$pseudobulk_id == pb]
  if (length(cells) < PARAMS_DEPTH$gsva_min_cells) {
    message("  Skipping ", pb, " (", length(cells), " cells)")
    return(NULL)
  }
  Matrix::rowSums(raw_counts[, cells, drop = FALSE])
})
names(pseudobulk_list) <- unique(seurat_gsva$pseudobulk_id)
pseudobulk_list        <- Filter(Negate(is.null), pseudobulk_list)

pseudobulk_mat      <- do.call(cbind, pseudobulk_list)
pseudobulk_cpm      <- sweep(pseudobulk_mat, 2,
                             colSums(pseudobulk_mat) / 1e6, "/")
pseudobulk_cpm_filt <- pseudobulk_cpm[
  rowSums(pseudobulk_cpm > 0.5) >= 2, ]

message("Pseudobulk matrix: ", nrow(pseudobulk_cpm_filt),
        " genes × ", ncol(pseudobulk_cpm_filt), " samples")

# ── Gene sets ─────────────────────────────────────────────────
message("Fetching MSigDB gene sets...")

hallmark_sets <- msigdbr(species = "Mus musculus", category = "H") %>%
  split(f = .$gs_name) %>% lapply(function(x) x$gene_symbol)

neutro_go_keywords <- c("NEUTROPHIL", "OXIDATIVE_BURST", "DEGRANULATION",
                        "RESPIRATORY_BURST", "PHAGOCYTOSIS", "CHEMOTAXIS",
                        "INFLAMMATORY", "CYTOKINE", "INTERFERON",
                        "APOPTOSIS", "EFFEROCYTOSIS", "REACTIVE_OXYGEN",
                        "LEUKOCYTE", "MYELOID", "GRANULE")

go_bp_sets <- msigdbr(species = "Mus musculus",
                      category = "C5", subcategory = "GO:BP") %>%
  split(f = .$gs_name) %>% lapply(function(x) x$gene_symbol)

neutro_go_sets <- go_bp_sets[
  stringr::str_detect(names(go_bp_sets),
                      paste(neutro_go_keywords, collapse = "|"))
]

reactome_keywords <- c("NEUTROPHIL", "DEGRANULATION", "PHAGOCYTOSIS",
                       "INNATE_IMMUNE", "TOLL_LIKE_RECEPTOR",
                       "INTERLEUKIN", "INTERFERON", "CYTOKINE",
                       "APOPTOSIS", "REACTIVE_OXYGEN", "ROS",
                       "OXIDATIVE", "CHEMOKINE", "MYELOID",
                       "GRANULOCYTE", "INFLAMMATORY", "NF_KB",
                       "NFKB", "JAK_STAT", "MAPK", "PI3K",
                       "MTOR", "FCGAMMA", "COMPLEMENT",
                       "PATTERN_RECOGNITION", "SIGNALING")

all_reactome_sets <- msigdbr(species = "Mus musculus",
                             category = "C2", subcategory = "CP:REACTOME") %>%
  split(f = .$gs_name) %>% lapply(function(x) x$gene_symbol)

neutro_reactome_sets <- all_reactome_sets[
  stringr::str_detect(names(all_reactome_sets),
                      paste(reactome_keywords, collapse = "|"))
]

all_gene_sets <- c(hallmark_sets, neutro_go_sets, neutro_reactome_sets)
message("Gene sets: Hallmark=", length(hallmark_sets),
        "  GO:BP=",   length(neutro_go_sets),
        "  Reactome=", length(neutro_reactome_sets))

# ── Run GSVA ──────────────────────────────────────────────────
message("Running GSVA...")
gsva_scores <- gsva(ssgseaParam(
  exprData = as.matrix(pseudobulk_cpm_filt),
  geneSets = all_gene_sets,
  minSize  = 15,
  maxSize  = 500
), verbose = FALSE)

message("GSVA complete: ", nrow(gsva_scores), " pathways")
write.csv(as.data.frame(gsva_scores),
          out("GSVA_scores_per_cluster.csv"))


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 9 – GSVA HEATMAPS                                   ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n── GSVA heatmaps ──")

# Order columns: C3 → C2 → C1 → C0 (trajectory order)
ordered_cols <- data.frame(
  col_name  = colnames(gsva_scores),
  cluster   = stringr::str_extract(colnames(gsva_scores), "^C[0-9]") %>%
    stringr::str_remove("^C"),
  stringsAsFactors = FALSE
) %>%
  dplyr::mutate(
    cluster = factor(cluster,
                     levels = rev(PARAMS_DEPTH$cluster_order),
                     ordered = TRUE)
  ) %>%
  dplyr::arrange(cluster) %>%
  dplyr::pull(col_name)

gsva_ordered <- gsva_scores[, ordered_cols, drop = FALSE]

col_ann <- data.frame(
  Cluster = stringr::str_extract(ordered_cols, "^C[0-9]") %>%
    stringr::str_remove("^C"),
  row.names = ordered_cols
)

n_cl    <- length(PARAMS_DEPTH$cluster_order)
cl_cols <- setNames(
  c("#F0E442", "#009E73", "#0072B2", "#D55E00"),
  c("3",       "2",       "1",       "0")
)

# Top 50 variable pathways
top_var <- names(sort(apply(gsva_ordered, 1, var),
                      decreasing = TRUE))[1:min(50, nrow(gsva_ordered))]
clean_labels <- top_var %>%
  stringr::str_remove("^HALLMARK_|^GOBP_|^REACTOME_") %>%
  stringr::str_replace_all("_", " ") %>%
  stringr::str_to_title() %>%
  stringr::str_trunc(60)

pdf(out("GSVA_heatmap_top50_variable.pdf"), width = 13, height = 15)
pheatmap(gsva_ordered[top_var, ],
         labels_row        = clean_labels,
         annotation_col    = col_ann,
         annotation_colors = list(Cluster = cl_cols),
         color             = colorRampPalette(c("navy", "white", "firebrick"))(100),
         cluster_cols      = FALSE,
         clustering_method = "ward.D2",
         fontsize_row = 7, fontsize_col = 8,
         main = "Top 50 variable pathways — per cluster GSVA\n(C3→C2→C1→C0 trajectory order)")
dev.off()

# Hallmark only
hl_rows <- rownames(gsva_ordered)[
  stringr::str_starts(rownames(gsva_ordered), "HALLMARK_")
]
if (length(hl_rows) >= 5) {
  pdf(out("GSVA_heatmap_Hallmark.pdf"), width = 11, height = 10)
  pheatmap(gsva_ordered[hl_rows, ],
           labels_row = hl_rows %>%
             stringr::str_remove("^HALLMARK_") %>%
             stringr::str_replace_all("_", " ") %>%
             stringr::str_to_title(),
           annotation_col    = col_ann,
           annotation_colors = list(Cluster = cl_cols),
           color             = colorRampPalette(c("navy", "white", "firebrick"))(100),
           cluster_cols      = FALSE,
           clustering_method = "ward.D2",
           fontsize_row = 8, fontsize_col = 8,
           main = "Hallmark pathways — per cluster GSVA")
  dev.off()
  message("Hallmark heatmap saved.")
}

# Reactome top 50 variable
react_rows <- rownames(gsva_ordered)[
  stringr::str_starts(rownames(gsva_ordered), "REACTOME_")
]
if (length(react_rows) >= 5) {
  react_var <- names(sort(apply(gsva_ordered[react_rows, ], 1, var),
                          decreasing = TRUE))[1:min(50, length(react_rows))]
  pdf(out("GSVA_heatmap_Reactome_top50.pdf"), width = 13, height = 15)
  pheatmap(gsva_ordered[react_var, ],
           labels_row = react_var %>%
             stringr::str_remove("^REACTOME_") %>%
             stringr::str_replace_all("_", " ") %>%
             stringr::str_to_title() %>%
             stringr::str_trunc(65),
           annotation_col    = col_ann,
           annotation_colors = list(Cluster = cl_cols),
           color             = colorRampPalette(c("navy", "white", "firebrick"))(100),
           cluster_cols      = FALSE,
           clustering_method = "ward.D2",
           fontsize_row = 7, fontsize_col = 8,
           main = "Top 50 variable Reactome pathways — per cluster GSVA")
  dev.off()
  message("Reactome heatmap saved.")
}


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 10 – LIMMA DIFFERENTIAL PATHWAY TESTING            ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n── limma: differential pathways per comparison ──")

pb_metadata <- data.frame(
  pseudobulk_id = colnames(gsva_scores),
  cluster       = stringr::str_extract(colnames(gsva_scores), "^C[0-9]") %>%
    stringr::str_remove("^C"),
  stringsAsFactors = FALSE
)

has_replicates <- all(table(pb_metadata$cluster) >= 2)

if (has_replicates) {
  
  design <- model.matrix(~ 0 + cluster, data = pb_metadata)
  colnames(design) <- stringr::str_remove(colnames(design), "^cluster")
  
  # Pairwise contrasts matching DE comparisons — all 6 combinations
  contrast_strings <- c("0-1", "0-2", "0-3", "1-2", "1-3", "2-3")
  contrast_strings <- contrast_strings[
    sapply(contrast_strings, function(c) {
      parts <- strsplit(c, "-")[[1]]
      all(parts %in% colnames(design))
    })
  ]
  
  if (length(contrast_strings) > 0) {
    fit2 <- eBayes(contrasts.fit(
      lmFit(gsva_scores, design),
      makeContrasts(contrasts = contrast_strings, levels = design)
    ))
    
    for (cont in contrast_strings) {
      comp_label <- paste0("C", gsub("-", "vsC", cont))
      res_limma  <- topTable(fit2, coef = cont,
                             number = Inf, sort.by = "P") %>%
        tibble::rownames_to_column("pathway") %>%
        dplyr::mutate(comparison = comp_label)
      
      write.csv(res_limma,
                out(paste0("GSVA_limma_", comp_label, ".csv")),
                row.names = FALSE)
      
      n_sig <- sum(res_limma$adj.P.Val < 0.05)
      message("  ", comp_label, ": ", n_sig,
              " significant pathways (FDR<0.05)")
      
      # Barplot top pathways
      top_pw <- res_limma %>%
        dplyr::filter(adj.P.Val < 0.05) %>%
        dplyr::mutate(
          direction = ifelse(logFC > 0,
                             paste0("Higher C", strsplit(cont, "-")[[1]][1]),
                             paste0("Higher C", strsplit(cont, "-")[[1]][2])),
          label = pathway %>%
            stringr::str_remove("^HALLMARK_|^GOBP_|^REACTOME_") %>%
            stringr::str_replace_all("_", " ") %>%
            stringr::str_to_title() %>%
            stringr::str_trunc(55)
        )
      
      if (nrow(top_pw) >= 4) {
        top_plot <- dplyr::bind_rows(
          dplyr::filter(top_pw, logFC > 0) %>%
            dplyr::arrange(adj.P.Val) %>%
            dplyr::slice_head(n = 15),
          dplyr::filter(top_pw, logFC < 0) %>%
            dplyr::arrange(adj.P.Val) %>%
            dplyr::slice_head(n = 15)
        ) %>%
          dplyr::mutate(label = forcats::fct_reorder(label, logFC))
        
        ggsave(out(paste0("GSVA_barplot_", comp_label, ".pdf")),
               ggplot(top_plot,
                      aes(x = logFC, y = label, fill = direction)) +
                 geom_col() +
                 geom_vline(xintercept = 0, linewidth = 0.3) +
                 scale_fill_manual(
                   values = setNames(
                     c(cb_palette[strsplit(cont, "-")[[1]][1]],
                       cb_palette[strsplit(cont, "-")[[1]][2]]),
                     unique(top_plot$direction)
                   )
                 ) +
                 labs(title   = paste0("Differential pathways: C",
                                       gsub("-", " vs C", cont)),
                      x = "GSVA logFC", y = NULL, fill = NULL,
                      caption = paste0("FDR < 0.05  |  n = ", nrow(top_pw))) +
                 theme_minimal(base_size = 9) +
                 theme(legend.position = "bottom"),
               width = 10, height = 7)
      }
    }
  } else {
    message("⚠  No valid contrasts found — check cluster labels in pseudobulk IDs.")
  }
} else {
  message("⚠  Insufficient replicates per cluster — skipping limma.")
}


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 11 – KEY PATHWAY SCORES ON DIFFUSION MAP           ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n── Key pathway scores on diffusion map ──")

key_hallmark <- c(
  "HALLMARK_INFLAMMATORY_RESPONSE",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  "HALLMARK_APOPTOSIS",
  "HALLMARK_IL6_JAK_STAT3_SIGNALING",
  "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY",
  "HALLMARK_MYC_TARGETS_V1",
  "HALLMARK_G2M_CHECKPOINT",
  "HALLMARK_E2F_TARGETS"
)
key_hallmark <- key_hallmark[key_hallmark %in% rownames(gsva_scores)]

for (pw in key_hallmark) {
  pw_genes <- all_gene_sets[[pw]]
  pw_genes <- pw_genes[pw_genes %in% rownames(seurat_neutro)]
  if (length(pw_genes) < 5) next
  
  short_nm  <- pw %>%
    stringr::str_remove("^HALLMARK_") %>%
    stringr::str_trunc(20, ellipsis = "")
  col_nm    <- paste0("PW_H_", short_nm)
  
  seurat_neutro <- AddModuleScore(
    seurat_neutro,
    features = list(pw_genes),
    name     = col_nm,
    seed     = PARAMS_DEPTH$umap_seed
  )
  actual_col <- paste0(col_nm, "1")
  mid_val    <- median(seurat_neutro@meta.data[[actual_col]])
  
  file_stem <- pw %>%
    stringr::str_replace_all("[^A-Za-z0-9]", "_") %>%
    stringr::str_trunc(55, ellipsis = "")
  
  ggsave(out(paste0("DiffMap_", file_stem, ".pdf")),
         ggplot(seurat_neutro@meta.data,
                aes(x = DC1, y = DC2,
                    colour = .data[[actual_col]])) +
           geom_point(size = 0.7, alpha = 0.8) +
           scale_colour_gradient2(
             low      = "navy", mid = "white",
             high     = "firebrick", midpoint = mid_val
           ) +
           ggtitle(pw %>%
                     stringr::str_remove("^HALLMARK_") %>%
                     stringr::str_replace_all("_", " ") %>%
                     stringr::str_to_title()) +
           theme_minimal(base_size = 9) +
           theme(panel.grid = element_blank()),
         width = 7, height = 6)
}
message("Diffusion map pathway plots saved.")


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 12 – SUMMARY TF CANDIDATE TABLE                     ║
# ╚══════════════════════════════════════════════════════════════╝
# Identifies DE genes that are known TFs.
# Uses allTFs_mgi.txt — same list as pySCENIC for consistency.
# A TF is cluster-specific if higher vs ALL other clusters.
# No trajectory assumption — purely descriptive.

message("\n── Summary TF candidate table ──")

tf_list_path <- "D:/GSE195887/scATACseq/filtered_peak_bc_matrix/SCENIC_databases/allTFs_mgi.txt"
if (!file.exists(tf_list_path)) {
  stop("allTFs_mgi.txt not found at: ", tf_list_path)
}
all_tfs_mgi <- trimws(readLines(tf_list_path))
all_tfs_mgi <- all_tfs_mgi[nchar(all_tfs_mgi) > 0]
message("Mouse TF list loaded: ", length(all_tfs_mgi), " TFs")

tf_candidates <- overlap_summary %>%
  dplyr::filter(gene %in% all_tfs_mgi) %>%
  dplyr::arrange(desc(C0_specific), desc(C1_specific),
                 desc(C2_specific), desc(C3_specific))

write.csv(tf_candidates,
          out("TF_candidates_from_DE.csv"),
          row.names = FALSE)

message("TF candidates from DE: ", nrow(tf_candidates))
message("  C0-specific TFs: ", sum(tf_candidates$C0_specific))
message("  C1-specific TFs: ", sum(tf_candidates$C1_specific))
message("  C2-specific TFs: ", sum(tf_candidates$C2_specific))
message("  C3-specific TFs: ", sum(tf_candidates$C3_specific))

message("\nTop TF candidates (C0-specific):")
print(head(tf_candidates %>%
             dplyr::filter(C0_specific) %>%
             dplyr::select(gene, C0_specific, C1_specific,
                           C2_specific, C3_specific), 20))

message("\nTop TF candidates (C1-specific):")
print(head(tf_candidates %>%
             dplyr::filter(C1_specific) %>%
             dplyr::select(gene, C0_specific, C1_specific,
                           C2_specific, C3_specific), 20))

message("\nTop TF candidates (C2-specific):")
print(head(tf_candidates %>%
             dplyr::filter(C2_specific) %>%
             dplyr::select(gene, C0_specific, C1_specific,
                           C2_specific, C3_specific), 20))

message("\nTop TF candidates (C3-specific):")
print(head(tf_candidates %>%
             dplyr::filter(C3_specific) %>%
             dplyr::select(gene, C0_specific, C1_specific,
                           C2_specific, C3_specific), 20))


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 13 – SAVE SESSION                                   ║
# ╚══════════════════════════════════════════════════════════════╝

# Save updated seurat object with pathway module scores
saveRDS(seurat_neutro,
        out("GSE195887_neutro_depth_scores.rds"))

tryCatch({
  sink(out("sessionInfo.txt"))
  sessionInfo()
  sink()
}, error = function(e) {
  sink()
  message("sessionInfo skipped: ", conditionMessage(e))
})

message("\n✓ scRNA depth analysis complete.")
message("  Outputs → ", PARAMS_DEPTH$out_dir)
message("\nFiles generated:")
message("  DE_[comparison].csv          — pairwise DE results")
message("  DE_all_comparisons.csv       — combined DE table")
message("  DE_gene_overlap_summary.csv  — genes DE across comparisons")
message("  TF_candidates_from_DE.csv    — TF candidates for CellOracle")
message("  Volcano_[comparison].pdf     — volcano plots")
message("  Dotplot_[comparison].pdf     — top DE gene dotplots")
message("  GSVA_scores_per_cluster.csv  — GSVA scores")
message("  GSVA_heatmap_*.pdf           — pathway heatmaps")
message("  GSVA_limma_*.csv             — differential pathway results")
message("  GSVA_barplot_*.pdf           — differential pathway barplots")
message("  DiffMap_*.pdf                — pathway scores on diffusion map")
message("  GSE195887_neutro_depth_scores.rds — updated Seurat object")
message("\nNext: run SCENIC_depth.R")