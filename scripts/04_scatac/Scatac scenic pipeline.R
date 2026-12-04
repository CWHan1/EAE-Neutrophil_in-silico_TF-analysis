# ============================================================
# scATAC-seq Analysis Pipeline – GSE195887 Control
# EAE Mouse Spleen
#
# Workflow:
#   1.  Libraries & parameters
#   2.  Load & create Signac object
#   3.  QC & filtering
#   4.  Normalisation & dimensionality reduction (LSI)
#   5.  Clustering & UMAP
#   6.  Gene activity scores
#   7.  Label transfer from scRNA-seq
#   8.  Differential accessibility
#   9.  Motif enrichment (chromVAR)
#   10. SCENIC TF regulon analysis (pySCENIC via scRNA-seq)
#   11. Integration: chromVAR motifs ∩ SCENIC regulons
# ============================================================


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 1 – PARAMETERS                                      ║
# ╚══════════════════════════════════════════════════════════════╝

PARAMS_ATAC <- list(
  
  # ── Paths ───────────────────────────────────────────────────
  atac_dir        = "D:/GSE195887/scATACseq/filtered_peak_bc_matrix",
  fragments_path  = "D:/GSE195887/scATACseq/GSM5855861_Control_fragments.tsv.gz",
  neutro_obj_path = "D:/GSE195887/outputs/GSE195887_neutro_subset_final.rds",
  full_obj_path   = "D:/GSE195887/outputs/GSE195887_full_processed.rds",
  out_dir         = "D:/GSE195887/outputs/scATAC",
  
  # ── Genome ──────────────────────────────────────────────────
  genome          = "mm10",
  
  # ── QC thresholds ───────────────────────────────────────────
  min_peaks       = 200,
  max_peaks       = 15000,
  min_frip        = 0.15,
  max_blacklist   = 0.05,
  min_tss         = 2,
  max_nucleosome  = 4,
  
  # ── LSI ─────────────────────────────────────────────────────
  n_lsi_dims      = 30,
  lsi_dims_use    = 2:20,   # exclude dim 1 (sequencing depth)
  
  # ── Clustering ──────────────────────────────────────────────
  resolutions     = c(0.2, 0.3, 0.5, 0.8),
  working_res     = "peaks_snn_res.0.5",
  
  # ── Neutrophil subcluster assignments ───────────────────────
  inflam_clusters    = "0",
  noninflam_clusters = c("1", "2", "3", "4", "5"),
  
  # ── SCENIC ──────────────────────────────────────────────────
  scenic_cores    = 4,
  umap_seed       = 42
)


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 2 – LIBRARIES                                       ║
# ╚══════════════════════════════════════════════════════════════╝
# Install missing packages:
#   BiocManager::install(c("Signac", "EnsDb.Mmusculus.v79",
#     "BSgenome.Mmusculus.UCSC.mm10", "chromVAR",
#     "JASPAR2020", "TFBSTools", "motifmatchr"))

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
})

dir.create(PARAMS_ATAC$out_dir, recursive = TRUE, showWarnings = FALSE)
atac_out <- function(...) file.path(PARAMS_ATAC$out_dir, ...)
message("Outputs -> ", PARAMS_ATAC$out_dir)


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 3 – LOAD & CREATE SIGNAC OBJECT                     ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n-- Loading scATAC-seq data --")

# Find folder containing matrix.mtx and barcodes.tsv
atac_matrix_dir <- PARAMS_ATAC$atac_dir
subdirs <- list.dirs(PARAMS_ATAC$atac_dir, recursive = FALSE,
                     full.names = TRUE)
for (d in subdirs) {
  if (all(c("matrix.mtx", "barcodes.tsv") %in% list.files(d))) {
    atac_matrix_dir <- d
    break
  }
}
message("Matrix directory: ", atac_matrix_dir)

# Read matrix components separately
counts <- Matrix::readMM(file.path(atac_matrix_dir, "matrix.mtx"))

# Read barcodes
barcodes <- read.table(file.path(atac_matrix_dir, "barcodes.tsv"),
                       header = FALSE, stringsAsFactors = FALSE)$V1

# Read peaks and construct chr:start-end names
peaks <- read.table(file.path(atac_matrix_dir, "peaks.bed"),
                    sep = "\t", header = FALSE,
                    stringsAsFactors = FALSE)
peak_names <- paste0(peaks$V1, ":", peaks$V2, "-", peaks$V3)

rownames(counts) <- peak_names
colnames(counts) <- barcodes

message("Peaks : ", nrow(counts))
message("Cells : ", ncol(counts))

# Gene annotations for mm10
annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Mmusculus.v79)
seqlevelsStyle(annotations) <- "UCSC"
genome(annotations) <- "mm10"

# Index fragments file if .tbi not already present
if (!file.exists(paste0(PARAMS_ATAC$fragments_path, ".tbi"))) {
  Rsamtools::indexTabix(file   = PARAMS_ATAC$fragments_path,
                        format = "bed")
}

# Create ChromatinAssay
chrom_assay <- CreateChromatinAssay(
  counts       = counts,
  sep          = c(":", "-"),
  fragments    = PARAMS_ATAC$fragments_path,
  annotation   = annotations,
  min.cells    = 10,
  min.features = 200
)

atac_obj <- CreateSeuratObject(
  counts  = chrom_assay,
  assay   = "peaks",
  project = "GSE195887_ATAC"
)

message("Signac object created: ", ncol(atac_obj), " cells")


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 4 – QC & FILTERING                                  ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n-- QC --")

atac_obj <- NucleosomeSignal(atac_obj)
atac_obj <- TSSEnrichment(atac_obj, fast = FALSE)

# Blacklist ratio (FRiP not computable without raw fragment counts)
atac_obj$blacklist_ratio <- FractionCountsInRegion(
  object  = atac_obj,
  assay   = "peaks",
  regions = blacklist_mm10
)

# QC violin plots before filtering
ggsave(atac_out("QC_violin_before_filter.pdf"),
       VlnPlot(atac_obj,
               features = c("nCount_peaks", "nFeature_peaks",
                            "TSS.enrichment", "nucleosome_signal",
                            "blacklist_ratio"),
               ncol = 3, pt.size = 0),
       width = 15, height = 8)

ggsave(atac_out("TSS_enrichment.pdf"),
       TSSPlot(atac_obj) + ggtitle("TSS enrichment"),
       width = 8, height = 5)

# Apply filters
atac_obj <- subset(
  atac_obj,
  subset = nFeature_peaks    > PARAMS_ATAC$min_peaks      &
    nFeature_peaks    < PARAMS_ATAC$max_peaks      &
    blacklist_ratio   < PARAMS_ATAC$max_blacklist  &
    TSS.enrichment    > PARAMS_ATAC$min_tss        &
    nucleosome_signal < PARAMS_ATAC$max_nucleosome
)

message("Cells after QC filtering: ", ncol(atac_obj))

ggsave(atac_out("QC_violin_after_filter.pdf"),
       VlnPlot(atac_obj,
               features = c("nCount_peaks", "nFeature_peaks",
                            "TSS.enrichment", "nucleosome_signal"),
               ncol = 2, pt.size = 0),
       width = 10, height = 8)


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 5 – NORMALISATION & LSI                             ║
# ╚══════════════════════════════════════════════════════════════╝
# Dim 1 of LSI almost always correlates with sequencing depth —
# excluded by default via lsi_dims_use = 2:20.
# Inspect LSI_depth_correlation.pdf and adjust lsi_dims_use if needed.

message("\n-- Normalisation & LSI --")

atac_obj <- RunTFIDF(atac_obj)
atac_obj <- FindTopFeatures(atac_obj, min.cutoff = "q0")
atac_obj <- RunSVD(atac_obj, n = PARAMS_ATAC$n_lsi_dims)

ggsave(atac_out("LSI_depth_correlation.pdf"),
       DepthCor(atac_obj), width = 8, height = 5)

atac_obj <- RunUMAP(atac_obj, reduction = "lsi",
                    dims     = PARAMS_ATAC$lsi_dims_use,
                    seed.use = PARAMS_ATAC$umap_seed)

atac_obj <- FindNeighbors(atac_obj, reduction = "lsi",
                          dims = PARAMS_ATAC$lsi_dims_use)

for (res in PARAMS_ATAC$resolutions) {
  atac_obj <- FindClusters(atac_obj, resolution = res,
                           algorithm = 3, verbose = FALSE)
  message("  res ", res, " -> ",
          length(unique(Idents(atac_obj))), " clusters")
}

Idents(atac_obj) <- PARAMS_ATAC$working_res

ggsave(atac_out("UMAP_ATAC_clusters.pdf"),
       DimPlot(atac_obj, reduction = "umap",
               label = TRUE, pt.size = 0.3) +
         ggtitle("scATAC-seq clusters"),
       width = 8, height = 7)


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 6 – GENE ACTIVITY SCORES                            ║
# ╚══════════════════════════════════════════════════════════════╝
# Estimates gene expression from chromatin accessibility.
# Used as bridge for label transfer from scRNA-seq.

message("\n-- Gene activity scores --")

gene_activities <- GeneActivity(atac_obj)
atac_obj[["RNA"]] <- CreateAssayObject(counts = gene_activities)
atac_obj <- NormalizeData(atac_obj, assay = "RNA",
                          normalization.method = "LogNormalize",
                          scale.factor = median(atac_obj$nCount_RNA))

DefaultAssay(atac_obj) <- "RNA"
neutro_check <- c("Ly6g", "S100a8", "Ngp", "Csf3r", "Mpo")
neutro_check <- neutro_check[neutro_check %in% rownames(atac_obj[["RNA"]])]
if (length(neutro_check) >= 2) {
  ggsave(atac_out("GeneActivity_neutrophil_markers.pdf"),
         FeaturePlot(atac_obj, features = neutro_check,
                     reduction = "umap",
                     cols = c("lightgrey", "firebrick"),
                     pt.size = 0.3, ncol = 3),
         width = 14, height = 5)
}
DefaultAssay(atac_obj) <- "peaks"


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 7 – LABEL TRANSFER FROM scRNA-seq                   ║
# ╚══════════════════════════════════════════════════════════════╝
# Projects neutrophil subcluster labels from scRNA-seq onto ATAC
# using gene activity scores as a bridge.

message("\n-- Label transfer from scRNA-seq --")

seurat_neutro <- readRDS(PARAMS_ATAC$neutro_obj_path)
seurat_neutro <- NormalizeData(seurat_neutro)

transfer_anchors <- FindTransferAnchors(
  reference       = seurat_neutro,
  query           = atac_obj,
  features        = VariableFeatures(seurat_neutro),
  reference.assay = "RNA",
  query.assay     = "RNA",
  reduction       = "cca"
)

predicted_labels <- TransferData(
  anchorset        = transfer_anchors,
  refdata          = Idents(seurat_neutro),
  weight.reduction = atac_obj[["lsi"]],
  dims             = PARAMS_ATAC$lsi_dims_use
)

atac_obj <- AddMetaData(atac_obj, metadata = predicted_labels)

message("Label transfer complete.")
message("Prediction score summary:")
print(summary(atac_obj$prediction.score.max))

ggsave(atac_out("UMAP_predicted_neutro_subclusters.pdf"),
       DimPlot(atac_obj, group.by = "predicted.id",
               reduction = "umap", label = TRUE, pt.size = 0.3) +
         ggtitle("Predicted neutrophil subclusters (label transfer)"),
       width = 8, height = 7)

ggsave(atac_out("UMAP_label_transfer_confidence.pdf"),
       FeaturePlot(atac_obj, features = "prediction.score.max",
                   reduction = "umap",
                   cols = c("lightgrey", "firebrick"), pt.size = 0.3) +
         ggtitle("Label transfer confidence score"),
       width = 8, height = 7)

# Filter low-confidence cells before assigning neutro_state
atac_obj$neutro_state <- case_when(
  atac_obj$predicted.id %in% PARAMS_ATAC$inflam_clusters &
    atac_obj$prediction.score.max >= 0.5                  ~ "Neutro_inflammatory",
  atac_obj$predicted.id %in% PARAMS_ATAC$noninflam_clusters &
    atac_obj$prediction.score.max >= 0.5                  ~ "Neutro_noninflammatory",
  TRUE ~ "Other"
)

message("Neutrophil state assignments:")
print(table(atac_obj$neutro_state))

saveRDS(atac_obj, atac_out("ATAC_labeltransferred.rds"))


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 8 – DIFFERENTIAL ACCESSIBILITY                      ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n-- Differential accessibility --")

atac_neutro <- subset(atac_obj, subset = neutro_state != "Other")
Idents(atac_neutro) <- "neutro_state"

message("Neutrophil ATAC cells : ", ncol(atac_neutro))
message("  Inflammatory        : ",
        sum(atac_neutro$neutro_state == "Neutro_inflammatory"))
message("  Non-inflammatory    : ",
        sum(atac_neutro$neutro_state == "Neutro_noninflammatory"))

da_peaks <- FindMarkers(
  atac_neutro,
  ident.1         = "Neutro_inflammatory",
  ident.2         = "Neutro_noninflammatory",
  test.use        = "LR",
  latent.vars     = "nCount_peaks",
  min.pct         = 0.05,
  logfc.threshold = 0.1
) %>%
  rownames_to_column("peak") %>%
  arrange(desc(avg_log2FC))

da_peaks$direction <- case_when(
  da_peaks$avg_log2FC > 0 & da_peaks$p_val_adj < 0.05 ~ "Inflammatory",
  da_peaks$avg_log2FC < 0 & da_peaks$p_val_adj < 0.05 ~ "Non-inflammatory",
  TRUE ~ "NS"
)

write.csv(da_peaks, atac_out("DA_peaks_inflam_vs_noninflam.csv"),
          row.names = FALSE)

message("DA peaks total       : ", nrow(da_peaks))
message("  More open inflam   : ",
        sum(da_peaks$direction == "Inflammatory"))
message("  More open noninflam: ",
        sum(da_peaks$direction == "Non-inflammatory"))

# Volcano plot
ggsave(atac_out("DA_peaks_volcano.pdf"),
       ggplot(da_peaks, aes(x = avg_log2FC, y = -log10(p_val_adj),
                            colour = direction)) +
         geom_point(size = 0.6, alpha = 0.7) +
         scale_colour_manual(values = c("Inflammatory"     = "firebrick",
                                        "Non-inflammatory" = "steelblue",
                                        "NS"               = "lightgrey")) +
         geom_vline(xintercept = c(-0.1, 0.1),
                    linetype = "dashed", linewidth = 0.3) +
         geom_hline(yintercept = -log10(0.05),
                    linetype = "dashed", linewidth = 0.3) +
         labs(title = "DA peaks: Inflammatory vs Non-inflammatory",
              x = "avg log2FC", y = "-log10(adj p-value)") +
         theme_minimal() + theme(panel.grid = element_blank()),
       width = 9, height = 7)

# Annotate peaks to nearest gene
da_peaks_gr  <- StringToGRanges(da_peaks$peak, sep = c(":", "-"))
da_annotated <- ClosestFeature(atac_neutro, regions = da_peaks_gr)
da_peaks$closest_gene  <- da_annotated$gene_name
da_peaks$gene_distance <- da_annotated$distance
da_peaks$gene_biotype  <- da_annotated$gene_biotype
write.csv(da_peaks, atac_out("DA_peaks_annotated.csv"), row.names = FALSE)

# Coverage plots for top DA peaks
for (pk in head(da_peaks$peak[da_peaks$direction == "Inflammatory"], 5)) {
  tryCatch({
    ggsave(atac_out(paste0("Coverage_inflam_",
                           str_replace_all(pk, "[^A-Za-z0-9]", "_"), ".pdf")),
           CoveragePlot(atac_neutro, region = pk,
                        group.by = "neutro_state",
                        annotation = TRUE, peaks = TRUE),
           width = 10, height = 5)
  }, error = function(e) message("Coverage failed: ", pk))
}

for (pk in head(da_peaks$peak[da_peaks$direction == "Non-inflammatory"], 5)) {
  tryCatch({
    ggsave(atac_out(paste0("Coverage_noninflam_",
                           str_replace_all(pk, "[^A-Za-z0-9]", "_"), ".pdf")),
           CoveragePlot(atac_neutro, region = pk,
                        group.by = "neutro_state",
                        annotation = TRUE, peaks = TRUE),
           width = 10, height = 5)
  }, error = function(e) message("Coverage failed: ", pk))
}


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 9 – MOTIF ENRICHMENT (chromVAR)                     ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n-- Motif enrichment (chromVAR) --")

pfm <- getMatrixSet(
  JASPAR2020,
  opts = list(collection = "CORE", tax_group = "vertebrates",
              all_versions = FALSE)
)

DefaultAssay(atac_neutro) <- "peaks"
atac_neutro <- AddMotifs(atac_neutro,
                         genome = BSgenome.Mmusculus.UCSC.mm10,
                         pfm    = pfm)

# Run chromVAR with single core to avoid memory issues
register(SerialParam())
atac_neutro <- RunChromVAR(atac_neutro,
                           genome = BSgenome.Mmusculus.UCSC.mm10)

# Per-cell motif deviation scores
DefaultAssay(atac_neutro) <- "chromvar"
da_motifs <- FindMarkers(
  atac_neutro,
  ident.1         = "Neutro_inflammatory",
  ident.2         = "Neutro_noninflammatory",
  test.use        = "wilcox",
  min.pct         = 0.1,
  logfc.threshold = 0
) %>%
  rownames_to_column("motif_id") %>%
  arrange(desc(avg_log2FC))

motif_names <- unlist(atac_neutro@assays$peaks@motifs@motif.names)
da_motifs$motif_name <- motif_names[da_motifs$motif_id]
write.csv(da_motifs, atac_out("DA_motifs_inflam_vs_noninflam.csv"),
          row.names = FALSE)

message("Top motifs enriched in inflammatory neutrophils:")
print(head(da_motifs %>%
             dplyr::filter(avg_log2FC > 0, p_val_adj < 0.05) %>%
             dplyr::select(motif_id, motif_name, avg_log2FC, p_val_adj), 10))
message("Top motifs enriched in non-inflammatory neutrophils:")
print(head(da_motifs %>%
             dplyr::filter(avg_log2FC < 0, p_val_adj < 0.05) %>%
             dplyr::arrange(avg_log2FC) %>%
             dplyr::select(motif_id, motif_name, avg_log2FC, p_val_adj), 10))

# Peak-level motif enrichment in DA peaks
DefaultAssay(atac_neutro) <- "peaks"

sig_inflam_peaks    <- da_peaks$peak[da_peaks$direction == "Inflammatory"]
sig_noninflam_peaks <- da_peaks$peak[da_peaks$direction == "Non-inflammatory"]

if (length(sig_inflam_peaks) >= 10) {
  enriched_inflam <- FindMotifs(atac_neutro,
                                features = sig_inflam_peaks) %>%
    arrange(desc(fold.enrichment))
  write.csv(enriched_inflam,
            atac_out("Motif_enrichment_inflammatory_peaks.csv"),
            row.names = FALSE)
}

if (length(sig_noninflam_peaks) >= 10) {
  enriched_noninflam <- FindMotifs(atac_neutro,
                                   features = sig_noninflam_peaks) %>%
    arrange(desc(fold.enrichment))
  write.csv(enriched_noninflam,
            atac_out("Motif_enrichment_noninflammatory_peaks.csv"),
            row.names = FALSE)
}

# Motif logo plots for top hits
top_motif_ids <- da_motifs %>%
  dplyr::filter(p_val_adj < 0.05) %>%
  arrange(desc(abs(avg_log2FC))) %>%
  slice_head(n = 6) %>%
  pull(motif_id)

if (length(top_motif_ids) > 0) {
  ggsave(atac_out("Top_motif_logos.pdf"),
         MotifPlot(atac_neutro, motifs = top_motif_ids),
         width = 12, height = 8)
}

saveRDS(atac_neutro, atac_out("ATAC_neutro_chromVAR.rds"))


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 10 – SCENIC TF REGULON ANALYSIS (via pySCENIC)      ║
# ╚══════════════════════════════════════════════════════════════╝
# SCENIC is run externally via Python (pySCENIC) on the scRNA-seq
# count matrix. This section:
#   A. Exports the scRNA-seq count matrix for pySCENIC
#   B. *** PAUSE — run pySCENIC_neutrophil.py in command prompt ***
#   C. Loads AUCell scores back from pySCENIC output
#   D. Computes regulon activity per subcluster
#   E. Compares inflammatory vs non-inflammatory regulon activity

message("\n-- SCENIC TF regulon analysis --")

# ── A: Export scRNA-seq count matrix for pySCENIC ────────────
scenic_out_dir <- atac_out("SCENIC")
dir.create(scenic_out_dir, showWarnings = FALSE)

seurat_neutro <- readRDS(PARAMS_ATAC$neutro_obj_path)
Idents(seurat_neutro) <- "RNA_snn_res.0.3"

expr_mat <- GetAssayData(seurat_neutro, layer = "counts") %>%
  as.matrix()

message("Full scRNA-seq matrix: ", nrow(expr_mat), " genes x ",
        ncol(expr_mat), " cells")

# Export full matrix without gene filtering
# pySCENIC does its own internal filtering
# Full gene set needed for regulon target gene coverage
counts_csv <- file.path(scenic_out_dir, "neutro_counts.csv")
data.table::fwrite(
  data.table::as.data.table(as.matrix(expr_mat),
                            keep.rownames = TRUE),
  counts_csv
)

message("Count matrix exported: ", nrow(expr_mat), " genes x ",
        ncol(expr_mat), " cells")

# ── B: RUN pySCENIC EXTERNALLY ───────────────────────────────
message("\n*** PAUSE HERE ***")
message("Run pySCENIC_neutrophil.py in command prompt:")
message("  cd D:/GSE195887")
message("  python pySCENIC_neutrophil.py")
message("Then re-run this script from Section 10C onwards.")
message("Expected output: D:/GSE195887/outputs/scATAC/SCENIC/auc_scores.csv")
message("Press Enter to continue if auc_scores.csv already exists...")

auc_path <- file.path(scenic_out_dir, "auc_scores.csv")
if (!file.exists(auc_path)) {
  stop("auc_scores.csv not found. Run pySCENIC first then re-run from Section 10C.")
}

# ── C: Load pySCENIC AUCell scores ───────────────────────────
auc_scores <- read.csv(auc_path, row.names = 1)
message("AUCell matrix loaded: ", nrow(auc_scores), " cells x ",
        ncol(auc_scores), " regulons")

# Clean regulon names — remove trailing dots and target gene count suffixes
colnames(auc_scores) <- gsub("\\.+$",     "", colnames(auc_scores))
colnames(auc_scores) <- gsub("\\.\\.\\..+", "", colnames(auc_scores))
message("Regulons: ", paste(colnames(auc_scores), collapse = ", "))

# ── D: Add AUCell scores to Seurat & compute per-subcluster means ──
common_cells <- intersect(rownames(auc_scores), colnames(seurat_neutro))
message("Cells matched between AUCell and Seurat: ", length(common_cells))

for (reg in colnames(auc_scores)) {
  seurat_neutro@meta.data[common_cells, paste0("SCENIC_", reg)] <-
    auc_scores[common_cells, reg]
}

regulon_cols <- paste0("SCENIC_", colnames(auc_scores))
regulon_cols <- regulon_cols[regulon_cols %in% colnames(seurat_neutro@meta.data)]

regulon_mean <- seurat_neutro@meta.data %>%
  dplyr::mutate(subcluster = as.character(RNA_snn_res.0.3)) %>%
  dplyr::group_by(subcluster) %>%
  dplyr::summarise(dplyr::across(all_of(regulon_cols), mean),
                   .groups = "drop")

write.csv(regulon_mean,
          atac_out("SCENIC_regulon_activity_per_subcluster.csv"),
          row.names = FALSE)

# Heatmap of regulon activity per subcluster
regulon_mat <- as.matrix(regulon_mean[, regulon_cols, drop = FALSE])
rownames(regulon_mat) <- regulon_mean$subcluster
colnames(regulon_mat) <- gsub("SCENIC_", "", colnames(regulon_mat))
regulon_mat <- t(regulon_mat)   # regulons x subclusters

pdf(atac_out("SCENIC_regulon_heatmap.pdf"), width = 8, height = 10)
pheatmap(
  regulon_mat,
  color             = colorRampPalette(c("navy", "white", "firebrick"))(100),
  clustering_method = "ward.D2",
  fontsize_row = 8, fontsize_col = 9,
  main = "SCENIC regulon activity per neutrophil subcluster"
)
dev.off()
message("SCENIC heatmap saved.")

# Top 50 most variable regulons — cleaner visualisation
top_var <- names(sort(apply(regulon_mat, 1, var), decreasing = TRUE))[1:50]

pdf(atac_out("SCENIC_regulon_heatmap_top50.pdf"), width = 8, height = 10)
pheatmap(
  regulon_mat[top_var, ],
  color             = colorRampPalette(c("navy", "white", "firebrick"))(100),
  clustering_method = "ward.D2",
  fontsize_row = 9, fontsize_col = 10,
  main = "Top 50 variable regulons per neutrophil subcluster"
)
dev.off()
message("SCENIC heatmap top50 saved.")

# ── E: Inflammatory vs non-inflammatory regulon comparison ───
inflam_cells    <- intersect(
  colnames(seurat_neutro)[Idents(seurat_neutro) %in%
                            PARAMS_ATAC$inflam_clusters],
  common_cells)
noninflam_cells <- intersect(
  colnames(seurat_neutro)[Idents(seurat_neutro) %in%
                            PARAMS_ATAC$noninflam_clusters],
  common_cells)

message("Inflammatory cells for SCENIC: ", length(inflam_cells))
message("Non-inflammatory cells       : ", length(noninflam_cells))

regulon_diff <- data.frame(
  regulon        = colnames(auc_scores),
  inflam_mean    = colMeans(auc_scores[inflam_cells,    , drop = FALSE]),
  noninflam_mean = colMeans(auc_scores[noninflam_cells, , drop = FALSE])
) %>%
  dplyr::mutate(
    log2FC = log2((inflam_mean + 1e-6) / (noninflam_mean + 1e-6))
  ) %>%
  dplyr::arrange(desc(log2FC))

write.csv(regulon_diff,
          atac_out("SCENIC_regulon_inflam_vs_noninflam.csv"),
          row.names = FALSE)

message("\nTop regulons in inflammatory neutrophils:")
print(head(regulon_diff %>% dplyr::filter(log2FC > 0) %>%
             dplyr::select(regulon, inflam_mean, noninflam_mean, log2FC), 10))
message("\nTop regulons in non-inflammatory neutrophils:")
print(head(regulon_diff %>% dplyr::filter(log2FC < 0) %>%
             dplyr::arrange(log2FC) %>%
             dplyr::select(regulon, inflam_mean, noninflam_mean, log2FC), 10))


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 11 – INTEGRATION: chromVAR MOTIFS + SCENIC          ║
# ╚══════════════════════════════════════════════════════════════╝
# High-confidence TFs = enriched motif in DA peaks (ATAC evidence)
#                     AND active regulon in scRNA-seq (expression evidence)

message("\n-- Integration: chromVAR motifs + SCENIC regulons --")

extract_tf <- function(x) str_trim(str_extract(x, "^[^(]+"))
library(stringr)
# Motif TFs from peak-level enrichment
inflam_motif_tfs <- if (exists("enriched_inflam")) {
  enriched_inflam %>%
    dplyr::filter(p.adjust < 0.05, fold.enrichment > 1.5) %>%
    dplyr::pull(motif.name) %>% str_to_title()
} else character(0)

noninflam_motif_tfs <- if (exists("enriched_noninflam")) {
  enriched_noninflam %>%
    dplyr::filter(p.adjust < 0.05, fold.enrichment > 1.5) %>%
    dplyr::pull(motif.name) %>% str_to_title()
} else character(0)

# SCENIC TFs
inflam_scenic_tfs    <- regulon_diff %>%
  dplyr::filter(log2FC >  0.5) %>%
  dplyr::mutate(tf = extract_tf(regulon)) %>%
  dplyr::pull(tf)
noninflam_scenic_tfs <- regulon_diff %>%
  dplyr::filter(log2FC < -0.5) %>%
  dplyr::mutate(tf = extract_tf(regulon)) %>%
  dplyr::pull(tf)

# Intersection — high confidence TFs
inflam_integrated    <- intersect(inflam_motif_tfs,    inflam_scenic_tfs)
noninflam_integrated <- intersect(noninflam_motif_tfs, noninflam_scenic_tfs)

message("\n=== HIGH-CONFIDENCE TFs: INFLAMMATORY NEUTROPHILS ===")
message(if (length(inflam_integrated) > 0)
  paste(inflam_integrated, collapse = ", ")
  else "None — consider relaxing thresholds")

message("\n=== HIGH-CONFIDENCE TFs: NON-INFLAMMATORY NEUTROPHILS ===")
message(if (length(noninflam_integrated) > 0)
  paste(noninflam_integrated, collapse = ", ")
  else "None — consider relaxing thresholds")

# Full evidence summary table
all_tfs    <- union(union(inflam_motif_tfs, noninflam_motif_tfs),
                    union(inflam_scenic_tfs, noninflam_scenic_tfs))
tf_summary <- data.frame(TF = all_tfs) %>%
  dplyr::mutate(
    chromVAR_inflam    = TF %in% inflam_motif_tfs,
    chromVAR_noninflam = TF %in% noninflam_motif_tfs,
    SCENIC_inflam      = TF %in% inflam_scenic_tfs,
    SCENIC_noninflam   = TF %in% noninflam_scenic_tfs,
    high_confidence    = TF %in% c(inflam_integrated, noninflam_integrated)
  ) %>%
  dplyr::arrange(desc(high_confidence), TF)

write.csv(tf_summary,
          atac_out("TF_evidence_summary.csv"), row.names = FALSE)

write.csv(
  bind_rows(
    data.frame(TF = inflam_integrated,    state = "Inflammatory",
               evidence = "chromVAR + SCENIC"),
    data.frame(TF = noninflam_integrated, state = "Non-inflammatory",
               evidence = "chromVAR + SCENIC")
  ),
  atac_out("Integrated_TF_candidates.csv"), row.names = FALSE
)

message("High-confidence TFs total: ", sum(tf_summary$high_confidence))

# ── Final save ────────────────────────────────────────────────
saveRDS(atac_obj,    atac_out("ATAC_final.rds"))
saveRDS(atac_neutro, atac_out("ATAC_neutro_final.rds"))
tryCatch(
  { sink(atac_out("sessionInfo.txt")); sessionInfo(); sink() },
  error = function(e) {
    sink()
    message("sessionInfo skipped: ", conditionMessage(e))
  }
)
message("\nDONE. All outputs -> ", PARAMS_ATAC$out_dir)