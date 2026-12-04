# ============================================================
# Cicero Base GRN Construction – GSE195887 Neutrophils
# EAE Mouse Spleen
#
# Follows CellOracle tutorial Option 1 (scATAC-seq via Cicero)
# Loads ATAC_final.rds, runs Cicero co-accessibility analysis,
# and exports all_peaks.csv + cicero_connections.csv for
# TSS annotation step (TSS_annotation.py).
#
# Workflow:
#   1.  Libraries & parameters
#   2.  Load Signac object & extract counts
#   3.  Create CDS object (binarized)
#   4.  Preprocess CDS (LSI + UMAP)
#   5.  Make Cicero CDS
#   6.  Load chromosome lengths
#   7.  Run Cicero
#   8.  Save outputs
# ============================================================


# ============================================================
# SECTION 1 - PARAMETERS
# ============================================================

PARAMS_CICERO <- list(
  
  # Paths
  atac_obj_path        = "D:/GSE195887/outputs/scATAC/ATAC_final.rds",
  out_dir              = "D:/GSE195887/outputs/depth_analysis/CellOracle/baseGRN",
  chrom_length_path    = "D:/GSE195887/outputs/depth_analysis/CellOracle/baseGRN/mm10_chromosome_length.txt",
  
  # Cicero parameters
  cicero_k             = 50,      # nearest neighbours for cell aggregation
  coaccess_thresh      = 0.8,     # threshold for significant co-accessibility
  
  # Cell subsetting
  use_depth_cells      = TRUE,
  depth_clusters       = c("0", "1", "2", "3"),
  min_prediction_score = 0.5,
  
  # Cell count filter (broad — already QC-filtered in ATAC_final.rds)
  min_count            = 200,
  max_count            = 50000
)


# ============================================================
# SECTION 2 - LIBRARIES
# ============================================================

suppressPackageStartupMessages({
  library(Signac)
  library(Seurat)
  library(cicero)    # install: devtools::install_github("cole-trapnell-lab/cicero-release", ref = "monocle3")
  library(monocle3)
  library(GenomicRanges)
  library(EnsDb.Mmusculus.v79)
  library(tidyverse)
  library(Matrix)
})

dir.create(PARAMS_CICERO$out_dir, recursive = TRUE, showWarnings = FALSE)
out <- function(...) file.path(PARAMS_CICERO$out_dir, ...)
message("Cicero outputs -> ", PARAMS_CICERO$out_dir)


# ============================================================
# SECTION 3 - LOAD SIGNAC OBJECT & EXTRACT COUNTS
# ============================================================

message("\n-- Loading ATAC object --")

atac_obj <- readRDS(PARAMS_CICERO$atac_obj_path)
message("ATAC object: ", ncol(atac_obj), " cells, ",
        nrow(atac_obj), " peaks")

# Subset to depth cluster cells only
if (PARAMS_CICERO$use_depth_cells) {
  depth_cells <- colnames(atac_obj)[
    atac_obj$predicted.id %in% PARAMS_CICERO$depth_clusters &
      atac_obj$prediction.score.max >= PARAMS_CICERO$min_prediction_score
  ]
  message("Depth cluster cells: ", length(depth_cells))
  atac_sub <- subset(atac_obj, cells = depth_cells)
} else {
  atac_sub  <- atac_obj
  depth_cells <- colnames(atac_obj)
}
message("Subset: ", ncol(atac_sub), " cells")

# Extract peak count matrix
DefaultAssay(atac_sub) <- "peaks"
indata <- GetAssayData(atac_sub, layer = "counts")
message("Count matrix: ", nrow(indata), " peaks x ",
        ncol(indata), " cells")

# Binarize — following tutorial exactly
indata@x[indata@x > 0] <- 1
message("Matrix binarized.")

# Format peak names: chr:start-end -> chr_start_end
peak_names_raw    <- rownames(indata)
peak_names_cicero <- gsub("[:-]", "_", peak_names_raw)
rownames(indata)  <- peak_names_cicero
message("Peak name example: ", head(rownames(indata), 1))


# ============================================================
# SECTION 4 - CREATE CDS OBJECT
# ============================================================

message("\n-- Creating CDS object --")

cellinfo <- data.frame(cells     = colnames(indata),
                       row.names = colnames(indata))

peakinfo <- data.frame(site_name = rownames(indata),
                       row.names = rownames(indata))

input_cds <- suppressWarnings(
  new_cell_data_set(
    expression_data = indata,
    cell_metadata   = cellinfo,
    gene_metadata   = peakinfo
  )
)

# Detect genes and remove zero-count peaks
input_cds <- monocle3::detect_genes(input_cds)
input_cds <- input_cds[Matrix::rowSums(exprs(input_cds)) != 0, ]
message("Peaks after zero filter: ", nrow(input_cds))

# Filter cells by peak count (tutorial step)
cell_counts <- Matrix::colSums(exprs(input_cds))
message("Cell peak count distribution:")
print(summary(cell_counts))

input_cds <- input_cds[,
                       cell_counts >= PARAMS_CICERO$min_count &
                         cell_counts <= PARAMS_CICERO$max_count
]
message("Cells after count filter: ", ncol(input_cds))


# ============================================================
# SECTION 5 - PREPROCESS CDS
# ============================================================

message("\n-- Preprocessing CDS (LSI + UMAP) --")

set.seed(2017)

input_cds <- detect_genes(input_cds)
input_cds <- estimate_size_factors(input_cds)
input_cds <- preprocess_cds(input_cds, method = "LSI")

input_cds <- reduce_dimension(
  input_cds,
  reduction_method  = "UMAP",
  preprocess_method = "LSI"
)

umap_coords <- reducedDims(input_cds)$UMAP
message("UMAP computed: ", nrow(umap_coords), " cells")


# ============================================================
# SECTION 6 - MAKE CICERO CDS
# ============================================================

message("\n-- Making Cicero CDS --")
message("  k = ", PARAMS_CICERO$cicero_k)

cicero_cds <- make_cicero_cds(
  input_cds,
  reduced_coordinates = umap_coords,
  k                   = PARAMS_CICERO$cicero_k
)
message("Cicero CDS created.")


# ============================================================
# SECTION 7 - LOAD CHROMOSOME LENGTHS
# ============================================================

message("\n-- Loading chromosome lengths --")

if (!file.exists(PARAMS_CICERO$chrom_length_path)) {
  message("  Downloading mm10 chromosome lengths from CellOracle repo...")
  download.file(
    url      = "https://raw.githubusercontent.com/morris-lab/CellOracle/master/docs/demo_data/mm10_chromosome_length.txt",
    destfile = PARAMS_CICERO$chrom_length_path
  )
}

chromosome_length <- read.table(PARAMS_CICERO$chrom_length_path)
message("Chromosome lengths loaded: ", nrow(chromosome_length),
        " entries")
print(head(chromosome_length))


# ============================================================
# SECTION 8 - RUN CICERO
# ============================================================

message("\n-- Running Cicero --")
message("  This may take 30-60 minutes...")

set.seed(42)
conns <- run_cicero(cicero_cds, chromosome_length)

message("Cicero complete.")
message("  Total connections      : ", nrow(conns))
message("  Significant (>",
        PARAMS_CICERO$coaccess_thresh, ")    : ",
        sum(conns$coaccess > PARAMS_CICERO$coaccess_thresh,
            na.rm = TRUE))

# Distribution plot
tryCatch({
  pdf(out("coaccess_score_distribution.pdf"), width = 7, height = 5)
  hist(conns$coaccess[!is.na(conns$coaccess)],
       breaks = 50,
       main   = "Co-accessibility score distribution",
       xlab   = "Co-accessibility score",
       col    = "steelblue", border = "white")
  abline(v   = PARAMS_CICERO$coaccess_thresh,
         col = "firebrick", lty = 2, lwd = 2)
  legend("topright",
         legend = paste0("Threshold = ",
                         PARAMS_CICERO$coaccess_thresh),
         col = "firebrick", lty = 2)
  dev.off()
}, error = function(e) {
  if (dev.cur() > 1) dev.off()
  message("Distribution plot failed: ", conditionMessage(e))
})


# ============================================================
# SECTION 9 - SAVE OUTPUTS
# ============================================================

message("\n-- Saving outputs --")

# All peaks — needed for TSS annotation step
all_peaks <- row.names(exprs(input_cds))
write.csv(all_peaks,
          out("all_peaks.csv"),
          row.names = FALSE)
message("all_peaks.csv: ", length(all_peaks), " peaks")

# All Cicero connections — needed for TSS annotation step
write.csv(conns,
          out("cicero_connections.csv"),
          row.names = FALSE)
message("cicero_connections.csv: ", nrow(conns), " connections")

# Filtered connections for reference
conns_sig <- conns %>%
  dplyr::filter(!is.na(coaccess),
                coaccess > PARAMS_CICERO$coaccess_thresh)
write.csv(conns_sig,
          out("cicero_connections_filtered.csv"),
          row.names = FALSE)
message("cicero_connections_filtered.csv: ",
        nrow(conns_sig), " significant pairs")

# Save input CDS for reference
saveRDS(input_cds, out("cicero_input_cds.rds"))
message("cicero_input_cds.rds saved.")

# Summary
summary_df <- data.frame(
  metric = c(
    "ATAC cells total",
    "Depth cluster cells used",
    "Cells after count filter",
    "Peaks after zero filter",
    "Total Cicero connections",
    "Significant connections (>0.8)",
    "All peaks saved"
  ),
  value = c(
    ncol(atac_obj),
    length(depth_cells),
    ncol(input_cds),
    nrow(input_cds),
    nrow(conns),
    nrow(conns_sig),
    length(all_peaks)
  )
)
write.csv(summary_df, out("cicero_summary.csv"),
          row.names = FALSE)
message("\nSummary:")
print(summary_df)

# Session info
tryCatch({
  sink(out("sessionInfo.txt"))
  sessionInfo()
  sink()
}, error = function(e) {
  sink()
})

message("\n✓ Cicero complete.")
message("  Outputs -> ", PARAMS_CICERO$out_dir)
message("\nFiles needed for TSS_annotation.py:")
message("  all_peaks.csv          -> all_peaks")
message("  cicero_connections.csv -> conns")
message("\nNext step: TSS_annotation.py")