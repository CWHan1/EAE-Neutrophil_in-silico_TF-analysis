# ============================================================
# CellOracle Export — Depth Analysis
# GSE195887 Neutrophils
#
# Exports matrices and metadata for the CellOracle rerun.
# Uses the tiered TF list from TF_trajectory_depth.R.
#
# Loads existing neutrophil subset RDS — does NOT rerun
# clustering, diffusion map, or scoring.
#
# Exports:
#   1.  Count matrix (raw counts)
#   2.  Normalised matrix (log-normalised)
#   3.  Cell metadata (cluster, DC coordinates, scores)
#   4.  UMAP coordinates
#   5.  DC coordinates
#   6.  TF input lists (per tier and combined)
#   7.  Cluster annotation table
#
# NOTE: Python CellOracle run script will be written separately
# after Cicero base GRN pipeline is complete.
# Do NOT run Python CellOracle until base GRN is rebuilt.
# ============================================================


# ============================================================
# SECTION 1 - PARAMETERS
# ============================================================

PARAMS_CO <- list(
  
  # Input
  neutro_obj_path  = "D:/GSE195887/outputs/GSE195887_neutro_subset_final.rds",
  tf_input_path    = "D:/GSE195887/outputs/depth_analysis/CellOracle/CellOracle_TF_input_depth.csv",
  tf_simple_path   = "D:/GSE195887/outputs/depth_analysis/CellOracle/CellOracle_TF_simple_list.csv",
  
  # Output
  out_dir          = "D:/GSE195887/outputs/depth_analysis/CellOracle/export",
  
  # Cluster settings
  cluster_col      = "RNA_snn_res.0.3",
  clusters_use     = c("0", "1", "2", "3")
)


# ============================================================
# SECTION 2 - LIBRARIES
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(Matrix)
})

dir.create(PARAMS_CO$out_dir, recursive = TRUE, showWarnings = FALSE)
out <- function(...) file.path(PARAMS_CO$out_dir, ...)
message("CellOracle export outputs -> ", PARAMS_CO$out_dir)


# ============================================================
# SECTION 3 - LOAD DATA
# ============================================================

message("\n-- Loading data --")

seurat_neutro <- readRDS(PARAMS_CO$neutro_obj_path)
Idents(seurat_neutro) <- PARAMS_CO$cluster_col

tf_input  <- read.csv(PARAMS_CO$tf_input_path)
tf_simple <- read.csv(PARAMS_CO$tf_simple_path)

message("Seurat object: ", ncol(seurat_neutro), " cells")
message("TF input list: ", nrow(tf_input), " TFs")
message("  Tier 1 (triple evidence): ", sum(tf_input$tier == 1))
message("  Tier 2 (double evidence): ", sum(tf_input$tier == 2))
message("  Tier 3 (single evidence): ", sum(tf_input$tier == 3))

# Verify column names — TF_trajectory_depth.R exports 'gene' column
message("\nTF simple list columns: ",
        paste(colnames(tf_simple), collapse = ", "))
if (!"gene" %in% colnames(tf_simple)) {
  stop("Expected 'gene' column in TF simple list. ",
       "Check TF_trajectory_depth.R output — ",
       "re-run TF_trajectory_depth.R if needed.")
}

# Subset to clusters of interest
seurat_sub <- subset(seurat_neutro,
                     idents = PARAMS_CO$clusters_use)
message("\nCells in C0-C3: ", ncol(seurat_sub))
print(table(Idents(seurat_sub)))


# ============================================================
# SECTION 4 - EXPORT COUNT MATRIX
# ============================================================

message("\n-- Exporting count matrix --")

raw_counts <- GetAssayData(seurat_sub, layer = "counts")
Matrix::writeMM(raw_counts, out("counts.mtx"))
write.csv(data.frame(gene    = rownames(raw_counts)),
          out("genes.csv"),    row.names = FALSE)
write.csv(data.frame(barcode = colnames(raw_counts)),
          out("barcodes.csv"), row.names = FALSE)
message("Raw counts: ", nrow(raw_counts), " genes x ",
        ncol(raw_counts), " cells")

norm_counts <- GetAssayData(seurat_sub, layer = "data")
Matrix::writeMM(norm_counts, out("norm_counts.mtx"))
message("Normalised counts exported.")


# ============================================================
# SECTION 5 - EXPORT CELL METADATA
# ============================================================

message("\n-- Exporting cell metadata --")

meta <- seurat_sub@meta.data %>%
  tibble::rownames_to_column("barcode") %>%
  dplyr::mutate(
    cluster = as.character(.data[[PARAMS_CO$cluster_col]])
  ) %>%
  dplyr::select(
    barcode, cluster,
    dplyr::any_of(c("DC1", "DC2", "DC3",
                    "UMAP_1", "UMAP_2",
                    "inflammatory_score",
                    "maturation_score",
                    "orig.ident",
                    "nCount_RNA",
                    "nFeature_RNA"))
  )

# Add UMAP from reduction if not already in metadata
if (!"UMAP_1" %in% colnames(meta)) {
  if ("umap" %in% names(seurat_sub@reductions)) {
    umap_df <- as.data.frame(
      Embeddings(seurat_sub, reduction = "umap")
    )
    colnames(umap_df) <- c("UMAP_1", "UMAP_2")
    umap_df$barcode   <- rownames(umap_df)
    meta <- dplyr::left_join(meta, umap_df, by = "barcode")
  }
}

write.csv(meta, out("cell_metadata.csv"), row.names = FALSE)
message("Cell metadata: ", nrow(meta), " cells x ",
        ncol(meta), " columns")
message("Columns: ", paste(colnames(meta), collapse = ", "))


# ============================================================
# SECTION 6 - EXPORT DIMENSION REDUCTION COORDINATES
# ============================================================

message("\n-- Exporting dimension reduction coordinates --")

# DC coordinates
if ("dm" %in% names(seurat_sub@reductions)) {
  dc_df <- as.data.frame(Embeddings(seurat_sub, reduction = "dm"))
  dc_df$barcode <- rownames(dc_df)
  write.csv(dc_df, out("dc_coords.csv"), row.names = FALSE)
  message("DC coordinates from 'dm' reduction: ",
          nrow(dc_df), " cells")
} else if (all(c("DC1", "DC2") %in% colnames(seurat_sub@meta.data))) {
  dc_df <- seurat_sub@meta.data %>%
    tibble::rownames_to_column("barcode") %>%
    dplyr::select(barcode, dplyr::starts_with("DC"))
  write.csv(dc_df, out("dc_coords.csv"), row.names = FALSE)
  message("DC coordinates from metadata: ",
          nrow(dc_df), " cells")
} else {
  message("WARNING: DC coordinates not found.")
  message("Available reductions: ",
          paste(names(seurat_sub@reductions), collapse = ", "))
}

# UMAP coordinates
if ("umap" %in% names(seurat_sub@reductions)) {
  umap_df <- as.data.frame(
    Embeddings(seurat_sub, reduction = "umap")
  )
  colnames(umap_df) <- c("UMAP_1", "UMAP_2")
  umap_df$barcode   <- rownames(umap_df)
  write.csv(umap_df, out("umap_coords.csv"), row.names = FALSE)
  message("UMAP coordinates: ", nrow(umap_df), " cells")
}

# Cluster labels
write.csv(
  data.frame(barcode = colnames(seurat_sub),
             cluster = as.character(Idents(seurat_sub))),
  out("cluster_labels.csv"),
  row.names = FALSE
)
message("Cluster labels exported.")


# ============================================================
# SECTION 7 - EXPORT TF LISTS
# ============================================================
# tf_simple uses 'gene' column (from updated TF_trajectory_depth.R)

message("\n-- Exporting TF lists --")

# All tiers
all_tfs <- tf_simple$gene
write.csv(data.frame(TF = all_tfs),
          out("TF_list_all_tiers.csv"), row.names = FALSE)
message("All tiers: ", length(all_tfs), " TFs")

# Tier 1 only — triple evidence
tier1_tfs <- tf_simple %>%
  dplyr::filter(tier == 1) %>%
  dplyr::pull(gene)
write.csv(data.frame(TF = tier1_tfs),
          out("TF_list_tier1_only.csv"), row.names = FALSE)
message("Tier 1 only: ", length(tier1_tfs), " TFs")

# Tier 1 + 2 — recommended for CellOracle run
tier1_2_tfs <- tf_simple %>%
  dplyr::filter(tier %in% c(1, 2)) %>%
  dplyr::pull(gene)
write.csv(data.frame(TF = tier1_2_tfs),
          out("TF_list_tier1_2.csv"), row.names = FALSE)
message("Tier 1+2: ", length(tier1_2_tfs), " TFs")

# Per-cluster TF lists
for (cl in c("C0", "C1", "C2", "C3", "None")) {
  cl_tfs <- tf_simple %>%
    dplyr::filter(cluster_assignment == cl) %>%
    dplyr::pull(gene)
  if (length(cl_tfs) == 0) next
  write.csv(data.frame(TF = cl_tfs),
            out(paste0("TF_list_", cl, ".csv")),
            row.names = FALSE)
  message("  ", cl, ": ", length(cl_tfs), " TFs")
}

# Full summary
write.csv(tf_simple, out("TF_list_full_summary.csv"),
          row.names = FALSE)
message("Full TF summary saved.")


# ============================================================
# SECTION 8 - CLUSTER ANNOTATION TABLE
# ============================================================

message("\n-- Cluster annotation table --")

cluster_ann <- data.frame(
  cluster = c("0", "1", "2", "3"),
  label   = c("Inflammatory", "Transitional_1",
              "Transitional_2", "Proliferative"),
  n_cells = as.integer(
    table(Idents(seurat_sub))[c("0","1","2","3")]
  ),
  trajectory_hypothesis = c(
    "End state (putative)",
    "Intermediate (putative)",
    "Intermediate (putative)",
    "Entry state (putative)"
  ),
  velocity_confirmed = c(FALSE, FALSE, FALSE, FALSE)
)

write.csv(cluster_ann, out("cluster_annotation.csv"),
          row.names = FALSE)
message("Cluster annotation saved.")
print(cluster_ann %>%
        dplyr::select(cluster, label, n_cells,
                      trajectory_hypothesis))


# ============================================================
# SECTION 9 - VERIFY EXPORTS
# ============================================================

message("\n-- Verifying exports --")

files_expected <- c(
  "counts.mtx", "genes.csv", "barcodes.csv",
  "norm_counts.mtx",
  "cell_metadata.csv",
  "dc_coords.csv", "umap_coords.csv", "cluster_labels.csv",
  "TF_list_all_tiers.csv", "TF_list_tier1_only.csv",
  "TF_list_tier1_2.csv", "TF_list_full_summary.csv",
  "cluster_annotation.csv"
)

all_ok <- TRUE
for (f in files_expected) {
  path   <- out(f)
  exists <- file.exists(path)
  status <- ifelse(
    exists,
    paste0("OK      (", round(file.size(path)/1024, 1), " KB)"),
    "MISSING"
  )
  message("  ", status, "  ", f)
  if (!exists) all_ok <- FALSE
}

if (all_ok) {
  message("\nAll exports verified.")
} else {
  message("\nWARNING: Some files missing — check above.")
}

message("\n── TF list summary ──────────────────────────")
message("  Tier 1 (triple evidence): ", length(tier1_tfs))
message("  Tier 1+2 (recommended)  : ", length(tier1_2_tfs))
message("  All tiers               : ", length(all_tfs))


# ============================================================
# SECTION 10 - SESSION INFO
# ============================================================

tryCatch({
  sink(out("sessionInfo.txt"))
  sessionInfo()
  sink()
}, error = function(e) {
  sink()
  message("sessionInfo skipped: ", conditionMessage(e))
})

message("\n✓ CellOracle export complete.")
message("  Exports -> ", PARAMS_CO$out_dir)
message("\nFiles exported:")
message("  counts.mtx / genes.csv / barcodes.csv  — raw count matrix")
message("  norm_counts.mtx                        — log-normalised matrix")
message("  cell_metadata.csv                      — cluster + coords + scores")
message("  dc_coords.csv / umap_coords.csv        — embeddings")
message("  cluster_labels.csv                     — cluster per cell")
message("  TF_list_*.csv                          — TF lists by tier")
message("  cluster_annotation.csv                 — cluster descriptions")
message("\n*** IMPORTANT — DO NOT RUN PYTHON CELLORACLE YET ***")
message("Remaining steps before Python run:")
message("  1. Cicero_baseGRN.R    — co-accessibility (needs cicero installed)")
message("  2. TSS_annotation.py   — peak-gene links")
message("  3. Motif_scan.py       — TF motif scan -> base GRN matrix")
message("  4. CellOracle_v2.py    — full rerun with ATAC base GRN")