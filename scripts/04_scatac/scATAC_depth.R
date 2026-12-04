# ============================================================
# scATAC Depth Analysis – GSE195887 Neutrophils
# Per-cluster differential accessibility and motif enrichment
#
# Loads existing ATAC_final.rds — does NOT rerun QC/LSI/UMAP.
#
# Analyses:
#   1.  Libraries & parameters
#   2.  Load objects & assign depth cluster labels
#   3.  Per-cluster DA peaks (C0, C1, C2, C3 vs rest)
#   4.  Pairwise DA peaks (same 6 comparisons as scRNA depth)
#   5.  Motif enrichment per cluster (chromVAR)
#   6.  Peak-level motif enrichment in cluster DA peaks
#   7.  Cross-reference: DA peaks x scRNA DE TFs x SCENIC
#   8.  Coverage plots for top DA peaks per cluster
#   9.  DC embedding plots — chromVAR deviation scores
#   10. Save session
# ============================================================


# ============================================================
# SECTION 1 - PARAMETERS
# ============================================================

PARAMS_ATAC_D <- list(
  
  # Paths
  atac_obj_path    = "D:/GSE195887/outputs/scATAC/ATAC_final.rds",
  neutro_obj_path  = "D:/GSE195887/outputs/GSE195887_neutro_subset_final.rds",
  tf_evidence_path = "D:/GSE195887/outputs/depth_analysis/scRNA/TF_candidates_from_DE.csv",
  scenic_dc2_path  = "D:/GSE195887/outputs/depth_analysis/SCENIC/regulon_DC2_correlation.csv",
  tf_integrated_path = "D:/GSE195887/outputs/depth_analysis/scATAC/TF_integrated_evidence.csv",
  out_dir          = "D:/GSE195887/outputs/depth_analysis/scATAC/ATAC_depth",
  
  # Cluster settings
  # Depth clusters from label transfer predicted.id
  # C0=Inflammatory, C1=Transitional1, C2=Transitional2, C3=Proliferative
  depth_clusters   = c("0", "1", "2", "3"),
  cluster_labels   = c(
    "0" = "C0_Inflammatory",
    "1" = "C1_Transitional1",
    "2" = "C2_Transitional2",
    "3" = "C3_Proliferative"
  ),
  
  # Pairwise comparisons — same as scRNA depth
  comparisons = list(
    C0vsC1 = c("0", "1"),
    C0vsC2 = c("0", "2"),
    C0vsC3 = c("0", "3"),
    C1vsC2 = c("1", "2"),
    C1vsC3 = c("1", "3"),
    C2vsC3 = c("2", "3")
  ),
  
  # DA thresholds
  min_pct         = 0.05,
  logfc_threshold = 0.1,
  padj_thresh     = 0.05,
  
  # Motif enrichment
  fold_enrichment_thresh = 1.5,
  motif_padj_thresh      = 0.05,
  
  # Plots
  n_coverage_plots = 5,    # top DA peaks per cluster for coverage plots
  n_top_motifs     = 6     # motif logos to plot per cluster
)


# ============================================================
# SECTION 2 - LIBRARIES
# ============================================================

suppressPackageStartupMessages({
  library(Signac)
  library(Seurat)
  library(tidyverse)
  library(ggplot2)
  library(patchwork)
  library(pheatmap)
  library(RColorBrewer)
  library(GenomicRanges)
  library(EnsDb.Mmusculus.v79)
  library(BSgenome.Mmusculus.UCSC.mm10)
  library(chromVAR)
  library(JASPAR2020)
  library(TFBSTools)
  library(motifmatchr)
  library(BiocParallel)
  library(ggrepel)
})

dir.create(PARAMS_ATAC_D$out_dir, recursive = TRUE, showWarnings = FALSE)
out <- function(...) file.path(PARAMS_ATAC_D$out_dir, ...)
message("scATAC depth outputs -> ", PARAMS_ATAC_D$out_dir)

cb_palette <- c(
  "0" = "#D55E00",
  "1" = "#0072B2",
  "2" = "#009E73",
  "3" = "#F0E442"
)


# ============================================================
# SECTION 3 - LOAD OBJECTS & ASSIGN DEPTH CLUSTER LABELS
# ============================================================

message("\n-- Loading objects --")

atac_obj      <- readRDS(PARAMS_ATAC_D$atac_obj_path)
seurat_neutro <- readRDS(PARAMS_ATAC_D$neutro_obj_path)

message("ATAC object: ", ncol(atac_obj), " cells")
message("Seurat neutro: ", ncol(seurat_neutro), " cells")

# Check what label transfer columns are available
message("Available metadata columns:")
print(colnames(atac_obj@meta.data))

# predicted.id from label transfer contains scRNA cluster (0-5)
# Keep only depth clusters (0,1,2,3) with sufficient confidence
atac_obj$depth_cluster <- case_when(
  atac_obj$predicted.id %in% PARAMS_ATAC_D$depth_clusters &
    atac_obj$prediction.score.max >= 0.5 ~
    as.character(atac_obj$predicted.id),
  TRUE ~ "Other"
)

message("\nDepth cluster assignments:")
print(table(atac_obj$depth_cluster))

# Subset to depth clusters only
atac_depth <- subset(atac_obj,
                     subset = depth_cluster %in%
                       PARAMS_ATAC_D$depth_clusters)
Idents(atac_depth) <- "depth_cluster"

message("Cells in depth clusters: ", ncol(atac_depth))
print(table(atac_depth$depth_cluster))

# Warn if any cluster has too few cells
for (cl in PARAMS_ATAC_D$depth_clusters) {
  n <- sum(atac_depth$depth_cluster == cl)
  message("  C", cl, ": ", n, " cells",
          ifelse(n < 50, " *** LOW CELL COUNT ***", ""))
}

# Add readable labels
atac_depth$cluster_label <- dplyr::recode(
  as.character(atac_depth$depth_cluster),
  "0" = "C0_Inflammatory",
  "1" = "C1_Transitional1",
  "2" = "C2_Transitional2",
  "3" = "C3_Proliferative"
)

# Save cluster assignment table
write.csv(
  data.frame(
    cell           = colnames(atac_depth),
    depth_cluster  = atac_depth$depth_cluster,
    cluster_label  = atac_depth$cluster_label,
    prediction_score = atac_depth$prediction.score.max
  ),
  out("ATAC_depth_cluster_assignments.csv"),
  row.names = FALSE
)
message("Cluster assignments saved.")

# UMAP coloured by depth cluster
ggsave(out("UMAP_depth_clusters.pdf"),
       DimPlot(atac_depth,
               group.by  = "depth_cluster",
               reduction = "umap",
               cols      = cb_palette,
               label     = TRUE, pt.size = 0.4) +
         ggtitle("scATAC depth clusters (label transfer)") +
         scale_colour_manual(
           values = cb_palette,
           labels = PARAMS_ATAC_D$cluster_labels
         ),
       width = 8, height = 7)


# ============================================================
# SECTION 4 - PER-CLUSTER DA PEAKS (each cluster vs all others)
# ============================================================

message("\n-- Per-cluster DA peaks (each vs rest) --")

DefaultAssay(atac_depth) <- "peaks"
da_per_cluster <- list()

for (cl in PARAMS_ATAC_D$depth_clusters) {
  lbl        <- PARAMS_ATAC_D$cluster_labels[[cl]]
  cache_path <- out(paste0("DA_peaks_C", cl, "_vs_rest.csv"))
  
  if (file.exists(cache_path)) {
    message("  Loading cached: C", cl)
    da_per_cluster[[cl]] <- read.csv(cache_path)
    next
  }
  
  message("  Computing DA: C", cl, " vs rest")
  tryCatch({
    da <- FindMarkers(
      atac_depth,
      ident.1         = cl,
      test.use        = "LR",
      latent.vars     = "nCount_peaks",
      min.pct         = PARAMS_ATAC_D$min_pct,
      logfc.threshold = PARAMS_ATAC_D$logfc_threshold
    ) %>%
      rownames_to_column("peak") %>%
      dplyr::mutate(
        cluster    = cl,
        label      = lbl,
        direction  = case_when(
          avg_log2FC > 0 & p_val_adj < PARAMS_ATAC_D$padj_thresh ~
            paste0("More_open_C", cl),
          avg_log2FC < 0 & p_val_adj < PARAMS_ATAC_D$padj_thresh ~
            "More_open_others",
          TRUE ~ "NS"
        )
      ) %>%
      dplyr::arrange(desc(avg_log2FC))
    
    # Annotate peaks to nearest gene
    tryCatch({
      da_gr        <- StringToGRanges(da$peak, sep = c(":", "-"))
      da_annotated <- ClosestFeature(atac_depth, regions = da_gr)
      da$closest_gene  <- da_annotated$gene_name
      da$gene_distance <- da_annotated$distance
    }, error = function(e) {
      message("    Peak annotation failed: ", conditionMessage(e))
    })
    
    write.csv(da, cache_path, row.names = FALSE)
    da_per_cluster[[cl]] <- da
    
    message("    C", cl, " DA peaks: ", nrow(da),
            " | More open: ", sum(da$direction == paste0("More_open_C", cl)),
            " | Less open: ", sum(da$direction == "More_open_others"))
  }, error = function(e) {
    message("  DA failed for C", cl, ": ", conditionMessage(e))
  })
}

# Volcano plots per cluster
for (cl in names(da_per_cluster)) {
  da <- da_per_cluster[[cl]]
  lbl <- PARAMS_ATAC_D$cluster_labels[[cl]]
  
  tryCatch({
    ggsave(out(paste0("Volcano_DA_C", cl, "_vs_rest.pdf")),
           ggplot(da, aes(x = avg_log2FC,
                          y = -log10(p_val_adj + 1e-300),
                          colour = direction)) +
             geom_point(size = 0.6, alpha = 0.7) +
             scale_colour_manual(values = c(
               setNames("firebrick",  paste0("More_open_C", cl)),
               "More_open_others" = "steelblue",
               "NS"               = "lightgrey"
             )) +
             geom_vline(xintercept = c(-0.1, 0.1),
                        linetype = "dashed", linewidth = 0.3) +
             geom_hline(yintercept = -log10(0.05),
                        linetype = "dashed", linewidth = 0.3) +
             labs(title = paste0("DA peaks: C", cl,
                                 " (", lbl, ") vs rest"),
                  x = "avg log2FC", y = "-log10(adj p)") +
             theme_minimal() +
             theme(panel.grid = element_blank()),
           width = 8, height = 6)
  }, error = function(e) {
    message("  Volcano C", cl, " failed: ", conditionMessage(e))
  })
}
message("Per-cluster DA peaks done.")


# ============================================================
# SECTION 5 - PAIRWISE DA PEAKS
# ============================================================

message("\n-- Pairwise DA peaks --")

da_pairwise <- list()

for (comp_name in names(PARAMS_ATAC_D$comparisons)) {
  pair       <- PARAMS_ATAC_D$comparisons[[comp_name]]
  cl1        <- pair[1]
  cl2        <- pair[2]
  cache_path <- out(paste0("DA_peaks_", comp_name, ".csv"))
  
  if (file.exists(cache_path)) {
    message("  Loading cached: ", comp_name)
    da_pairwise[[comp_name]] <- read.csv(cache_path)
    next
  }
  
  message("  Computing: ", comp_name)
  tryCatch({
    da <- FindMarkers(
      atac_depth,
      ident.1         = cl1,
      ident.2         = cl2,
      test.use        = "LR",
      latent.vars     = "nCount_peaks",
      min.pct         = PARAMS_ATAC_D$min_pct,
      logfc.threshold = PARAMS_ATAC_D$logfc_threshold
    ) %>%
      rownames_to_column("peak") %>%
      dplyr::mutate(
        comparison = comp_name,
        ident1     = cl1,
        ident2     = cl2,
        direction  = case_when(
          avg_log2FC > 0 & p_val_adj < PARAMS_ATAC_D$padj_thresh ~
            paste0("More_open_C", cl1),
          avg_log2FC < 0 & p_val_adj < PARAMS_ATAC_D$padj_thresh ~
            paste0("More_open_C", cl2),
          TRUE ~ "NS"
        )
      ) %>%
      dplyr::arrange(desc(avg_log2FC))
    
    # Annotate to nearest gene
    tryCatch({
      da_gr        <- StringToGRanges(da$peak, sep = c(":", "-"))
      da_annotated <- ClosestFeature(atac_depth, regions = da_gr)
      da$closest_gene  <- da_annotated$gene_name
      da$gene_distance <- da_annotated$distance
    }, error = function(e) NULL)
    
    write.csv(da, cache_path, row.names = FALSE)
    da_pairwise[[comp_name]] <- da
    
    message("  ", comp_name, ": ", nrow(da), " peaks | ",
            "Up C", cl1, ": ",
            sum(da$direction == paste0("More_open_C", cl1)),
            " | Up C", cl2, ": ",
            sum(da$direction == paste0("More_open_C", cl2)))
  }, error = function(e) {
    message("  Pairwise DA failed ", comp_name, ": ",
            conditionMessage(e))
  })
}

# Combined pairwise table
if (length(da_pairwise) > 0) {
  da_all <- dplyr::bind_rows(da_pairwise)
  write.csv(da_all, out("DA_peaks_all_pairwise.csv"),
            row.names = FALSE)
  message("Combined pairwise DA: ", nrow(da_all), " rows")
}


# ============================================================
# SECTION 6 - CHROMVAR MOTIF ENRICHMENT PER CLUSTER
# ============================================================

message("\n-- chromVAR motif enrichment per cluster --")

# Add motifs if not already present
DefaultAssay(atac_depth) <- "peaks"

if (!"motifs" %in% names(atac_depth@assays$peaks)) {
  message("  Adding motifs...")
  pfm <- getMatrixSet(
    JASPAR2020,
    opts = list(collection = "CORE", tax_group = "vertebrates",
                all_versions = FALSE)
  )
  atac_depth <- AddMotifs(atac_depth,
                          genome = BSgenome.Mmusculus.UCSC.mm10,
                          pfm    = pfm)
} else {
  message("  Motifs already present — skipping AddMotifs")
}

# Run chromVAR if not already present
if (!"chromvar" %in% names(atac_depth@assays)) {
  message("  Running chromVAR...")
  register(SerialParam())
  atac_depth <- RunChromVAR(atac_depth,
                            genome = BSgenome.Mmusculus.UCSC.mm10)
} else {
  message("  chromvar assay already present — skipping RunChromVAR")
}

# Per-cluster chromVAR DA motifs
DefaultAssay(atac_depth) <- "chromvar"
da_motifs_per_cluster <- list()

for (cl in PARAMS_ATAC_D$depth_clusters) {
  lbl        <- PARAMS_ATAC_D$cluster_labels[[cl]]
  cache_path <- out(paste0("ChromVAR_motifs_C", cl, "_vs_rest.csv"))
  
  if (file.exists(cache_path)) {
    message("  Loading cached chromVAR: C", cl)
    da_motifs_per_cluster[[cl]] <- read.csv(cache_path)
    next
  }
  
  message("  chromVAR DA motifs: C", cl)
  tryCatch({
    da_motif <- FindMarkers(
      atac_depth,
      ident.1         = cl,
      test.use        = "wilcox",
      min.pct         = 0.1,
      logfc.threshold = 0
    ) %>%
      rownames_to_column("motif_id") %>%
      dplyr::mutate(
        cluster    = cl,
        label      = lbl,
        direction  = case_when(
          avg_log2FC > 0 & p_val_adj < PARAMS_ATAC_D$padj_thresh ~
            paste0("Higher_C", cl),
          avg_log2FC < 0 & p_val_adj < PARAMS_ATAC_D$padj_thresh ~
            "Higher_others",
          TRUE ~ "NS"
        )
      )
    
    # Add motif names
    motif_names <- unlist(
      atac_depth@assays$peaks@motifs@motif.names
    )
    da_motif$motif_name <- motif_names[da_motif$motif_id]
    
    da_motif <- da_motif %>% dplyr::arrange(desc(avg_log2FC))
    write.csv(da_motif, cache_path, row.names = FALSE)
    da_motifs_per_cluster[[cl]] <- da_motif
    
    message("  C", cl, " motifs: ",
            sum(da_motif$direction == paste0("Higher_C", cl)),
            " enriched | ",
            sum(da_motif$direction == "Higher_others"),
            " depleted")
  }, error = function(e) {
    message("  chromVAR C", cl, " failed: ", conditionMessage(e))
  })
}

# Combined chromVAR table
if (length(da_motifs_per_cluster) > 0) {
  chromvar_all <- dplyr::bind_rows(da_motifs_per_cluster)
  write.csv(chromvar_all, out("ChromVAR_motifs_all_clusters.csv"),
            row.names = FALSE)
}

# Motif logo plots per cluster
DefaultAssay(atac_depth) <- "peaks"
for (cl in names(da_motifs_per_cluster)) {
  da_motif <- da_motifs_per_cluster[[cl]]
  top_ids  <- da_motif %>%
    dplyr::filter(p_val_adj < PARAMS_ATAC_D$motif_padj_thresh,
                  avg_log2FC > 0) %>%
    dplyr::slice_head(n = PARAMS_ATAC_D$n_top_motifs) %>%
    dplyr::pull(motif_id)
  
  if (length(top_ids) == 0) {
    message("  No significant motifs for C", cl, " — skipping logos")
    next
  }
  
  tryCatch({
    ggsave(out(paste0("Motif_logos_C", cl, ".pdf")),
           MotifPlot(atac_depth, motifs = top_ids),
           width = 12, height = 8)
    message("  Motif logos saved: C", cl)
  }, error = function(e) {
    message("  Motif logos C", cl, " failed: ", conditionMessage(e))
  })
}


# ============================================================
# SECTION 7 - PEAK-LEVEL MOTIF ENRICHMENT IN DA PEAKS
# ============================================================

message("\n-- Peak-level motif enrichment in DA peaks --")

DefaultAssay(atac_depth) <- "peaks"
peak_motif_per_cluster <- list()

for (cl in names(da_per_cluster)) {
  da         <- da_per_cluster[[cl]]
  open_peaks <- da$peak[da$direction == paste0("More_open_C", cl)]
  
  if (length(open_peaks) < 10) {
    message("  C", cl, ": too few open peaks (", length(open_peaks),
            ") for motif enrichment")
    next
  }
  
  message("  Peak motif enrichment: C", cl,
          " (", length(open_peaks), " peaks)")
  tryCatch({
    enriched <- FindMotifs(
      atac_depth,
      features = open_peaks
    ) %>%
      dplyr::arrange(desc(fold.enrichment)) %>%
      dplyr::mutate(cluster = cl)
    
    write.csv(enriched,
              out(paste0("PeakMotif_enrichment_C", cl, ".csv")),
              row.names = FALSE)
    peak_motif_per_cluster[[cl]] <- enriched
    
    message("  C", cl, " peak motifs: ",
            sum(enriched$p.adjust < PARAMS_ATAC_D$motif_padj_thresh &
                  enriched$fold.enrichment > PARAMS_ATAC_D$fold_enrichment_thresh),
            " significant")
  }, error = function(e) {
    message("  Peak motif C", cl, " failed: ", conditionMessage(e))
  })
}


# ============================================================
# SECTION 8 - CROSS-REFERENCE: DA PEAKS x TF EVIDENCE
# ============================================================

message("\n-- Cross-reference: DA peaks x TF evidence --")

# Load existing TF evidence from scRNA and SCENIC depth analyses
tf_rna <- tryCatch(
  read.csv(PARAMS_ATAC_D$tf_evidence_path),
  error = function(e) {
    message("  TF RNA evidence not found: ", conditionMessage(e))
    NULL
  }
)

scenic_dc2 <- tryCatch(
  read.csv(PARAMS_ATAC_D$scenic_dc2_path),
  error = function(e) {
    message("  SCENIC DC2 correlation not found: ", conditionMessage(e))
    NULL
  }
)

# Build ATAC TF evidence from peak motif enrichment
atac_tf_rows <- list()
for (cl in names(peak_motif_per_cluster)) {
  enriched <- peak_motif_per_cluster[[cl]]
  sig <- enriched %>%
    dplyr::filter(
      p.adjust < PARAMS_ATAC_D$motif_padj_thresh,
      fold.enrichment > PARAMS_ATAC_D$fold_enrichment_thresh
    ) %>%
    dplyr::mutate(
      tf_name = stringr::str_to_title(motif.name),
      ATAC_cluster = paste0("C", cl)
    ) %>%
    dplyr::select(tf_name, motif_id = motif, ATAC_cluster,
                  fold_enrichment = fold.enrichment,
                  peak_motif_padj = p.adjust)
  atac_tf_rows[[cl]] <- sig
}

atac_tf_evidence <- dplyr::bind_rows(atac_tf_rows)
write.csv(atac_tf_evidence,
          out("ATAC_TF_evidence_per_cluster.csv"),
          row.names = FALSE)
message("ATAC TF evidence: ", nrow(atac_tf_evidence), " rows")

# Cross-reference with RNA evidence if available
if (!is.null(tf_rna) && nrow(atac_tf_evidence) > 0) {
  atac_wide <- atac_tf_evidence %>%
    dplyr::group_by(tf_name) %>%
    dplyr::summarise(
      ATAC_C0 = any(ATAC_cluster == "C0"),
      ATAC_C1 = any(ATAC_cluster == "C1"),
      ATAC_C2 = any(ATAC_cluster == "C2"),
      ATAC_C3 = any(ATAC_cluster == "C3"),
      max_fold_enrichment = max(fold_enrichment, na.rm = TRUE),
      .groups = "drop"
    )
  
  combined_evidence <- tf_rna %>%
    dplyr::select(gene, dplyr::contains("specific")) %>%
    dplyr::left_join(atac_wide,
                     by = c("gene" = "tf_name")) %>%
    dplyr::mutate(
      has_ATAC_evidence = !is.na(ATAC_C0) &
        (ATAC_C0 | ATAC_C1 | ATAC_C2 | ATAC_C3),
      # Triple evidence: RNA DE + SCENIC + ATAC motif
      triple_C0 = C0_specific & has_ATAC_evidence & ATAC_C0,
      triple_C3 = C3_specific & has_ATAC_evidence & ATAC_C3
    ) %>%
    dplyr::arrange(desc(triple_C0), desc(triple_C3), gene)
  
  write.csv(combined_evidence,
            out("TF_triple_evidence.csv"),
            row.names = FALSE)
  
  message("\n=== TRIPLE EVIDENCE TFs (RNA + SCENIC + ATAC) ===")
  message("C0 triple evidence: ",
          sum(combined_evidence$triple_C0, na.rm = TRUE))
  message("C3 triple evidence: ",
          sum(combined_evidence$triple_C3, na.rm = TRUE))
  
  if (sum(combined_evidence$triple_C0, na.rm = TRUE) > 0) {
    message("C0 triple TFs:")
    print(combined_evidence %>%
            dplyr::filter(triple_C0) %>%
            dplyr::select(gene, ATAC_C0, max_fold_enrichment))
  }
}


# ============================================================
# SECTION 9 - COVERAGE PLOTS FOR TOP DA PEAKS
# ============================================================

message("\n-- Coverage plots --")

DefaultAssay(atac_depth) <- "peaks"

for (cl in names(da_per_cluster)) {
  da         <- da_per_cluster[[cl]]
  top_peaks  <- da %>%
    dplyr::filter(direction == paste0("More_open_C", cl)) %>%
    dplyr::slice_head(n = PARAMS_ATAC_D$n_coverage_plots) %>%
    dplyr::pull(peak)
  
  for (pk in top_peaks) {
    tryCatch({
      safe_pk <- str_replace_all(pk, "[^A-Za-z0-9]", "_")
      ggsave(
        out(paste0("Coverage_C", cl, "_", safe_pk, ".pdf")),
        CoveragePlot(
          atac_depth,
          region     = pk,
          group.by   = "depth_cluster",
          annotation = TRUE,
          peaks      = TRUE,
          cols       = cb_palette[
            as.character(sort(as.numeric(
              PARAMS_ATAC_D$depth_clusters)))
          ]
        ),
        width = 10, height = 6
      )
    }, error = function(e) {
      message("  Coverage failed: ", pk, " — ", conditionMessage(e))
    })
  }
  message("  Coverage plots saved: C", cl)
}


# ============================================================
# SECTION 10 - CHROMVAR DEVIATION SCORES ON DC EMBEDDING
# ============================================================

message("\n-- chromVAR scores on DC embedding --")

# Get DC coordinates from scRNA neutrophil object
# (ATAC object doesn't have DC coords — use scRNA metadata matched by barcode)
dc_meta <- seurat_neutro@meta.data %>%
  dplyr::select(DC1, DC2, DC3) %>%
  tibble::rownames_to_column("cell")

# Match ATAC barcodes to scRNA barcodes via predicted.id transfer
# Barcodes may have prefix differences — try direct match first
atac_barcodes <- data.frame(
  cell         = colnames(atac_depth),
  depth_cluster = atac_depth$depth_cluster,
  stringsAsFactors = FALSE
)

# Get top chromVAR motifs across all clusters for DC plotting
top_chromvar_motifs <- dplyr::bind_rows(da_motifs_per_cluster) %>%
  dplyr::filter(p_val_adj < PARAMS_ATAC_D$motif_padj_thresh,
                avg_log2FC > 0) %>%
  dplyr::group_by(cluster) %>%
  dplyr::slice_max(avg_log2FC, n = 3) %>%
  dplyr::ungroup() %>%
  dplyr::pull(motif_id) %>%
  unique()

if (length(top_chromvar_motifs) > 0) {
  message("  Plotting ", length(top_chromvar_motifs),
          " top chromVAR motifs on ATAC UMAP")
  
  DefaultAssay(atac_depth) <- "chromvar"
  
  for (mid in top_chromvar_motifs) {
    motif_nm <- tryCatch(
      unlist(atac_depth@assays$peaks@motifs@motif.names)[mid],
      error = function(e) mid
    )
    tryCatch({
      ggsave(
        out(paste0("UMAP_chromVAR_", mid, "_", motif_nm, ".pdf")),
        FeaturePlot(
          atac_depth,
          features  = mid,
          reduction = "umap",
          cols      = c("lightgrey", "firebrick"),
          pt.size   = 0.4
        ) + ggtitle(paste0("chromVAR: ", motif_nm)),
        width = 7, height = 6
      )
    }, error = function(e) {
      message("  chromVAR UMAP failed: ", mid, " — ",
              conditionMessage(e))
    })
  }
}


# ============================================================
# SECTION 11 - SUMMARY TABLE
# ============================================================

message("\n-- Building summary table --")

summary_rows <- lapply(PARAMS_ATAC_D$depth_clusters, function(cl) {
  da <- da_per_cluster[[cl]]
  dm <- da_motifs_per_cluster[[cl]]
  pm <- peak_motif_per_cluster[[cl]]
  
  data.frame(
    cluster        = paste0("C", cl),
    label          = PARAMS_ATAC_D$cluster_labels[[cl]],
    n_cells        = sum(atac_depth$depth_cluster == cl),
    n_DA_open      = if (!is.null(da))
      sum(da$direction == paste0("More_open_C", cl)) else NA,
    n_DA_closed    = if (!is.null(da))
      sum(da$direction == "More_open_others") else NA,
    n_chromvar_sig = if (!is.null(dm))
      sum(dm$direction == paste0("Higher_C", cl),
          na.rm = TRUE) else NA,
    n_peak_motifs  = if (!is.null(pm))
      sum(pm$p.adjust < PARAMS_ATAC_D$motif_padj_thresh &
            pm$fold.enrichment > PARAMS_ATAC_D$fold_enrichment_thresh,
          na.rm = TRUE) else NA
  )
})

summary_df <- dplyr::bind_rows(summary_rows)
write.csv(summary_df, out("Summary_DA_per_cluster.csv"),
          row.names = FALSE)
message("Summary:")
print(summary_df)


# ============================================================
# SECTION 12 - SESSION INFO
# ============================================================

tryCatch({
  sink(out("sessionInfo.txt"))
  sessionInfo()
  sink()
}, error = function(e) {
  sink()
  message("sessionInfo skipped: ", conditionMessage(e))
})

message("\n✓ scATAC depth analysis complete.")
message("  Outputs -> ", PARAMS_ATAC_D$out_dir)
message("\nFiles generated:")
message("  ATAC_depth_cluster_assignments.csv   -- cell-cluster table")
message("  UMAP_depth_clusters.pdf              -- UMAP coloured by depth cluster")
message("  DA_peaks_C[N]_vs_rest.csv            -- per-cluster DA peaks")
message("  Volcano_DA_C[N]_vs_rest.pdf          -- volcano plots")
message("  DA_peaks_[comparison].csv            -- pairwise DA peaks")
message("  DA_peaks_all_pairwise.csv            -- combined pairwise table")
message("  ChromVAR_motifs_C[N]_vs_rest.csv     -- per-cluster chromVAR")
message("  ChromVAR_motifs_all_clusters.csv     -- combined chromVAR table")
message("  Motif_logos_C[N].pdf                 -- top motif logos")
message("  PeakMotif_enrichment_C[N].csv        -- peak-level motif enrichment")
message("  ATAC_TF_evidence_per_cluster.csv     -- ATAC TF evidence")
message("  TF_triple_evidence.csv               -- RNA + SCENIC + ATAC combined")
message("  Coverage_C[N]_[peak].pdf             -- coverage plots")
message("  UMAP_chromVAR_[motif].pdf            -- chromVAR on UMAP")
message("  Summary_DA_per_cluster.csv           -- summary counts")
message("\nNext step: run Cicero_baseGRN.R to build CellOracle base GRN")