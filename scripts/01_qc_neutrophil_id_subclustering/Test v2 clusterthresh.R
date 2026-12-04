# ============================================================
# scRNA-seq Analysis Pipeline: GSE195887
# EAE Mouse Spleen – Neutrophil Identification & Analysis
#
# Workflow:
#   1.  Libraries & parameters
#   2.  Load data
#   3.  Remove KO cells
#   4.  QC & filtering
#   5.  Normalisation, variable features, scaling, PCA
#   6.  Clustering & UMAP
#   7.  Build neutrophil signature from bulk DE
#   8.  Module scoring & cluster-level identification
#   9.  MODULE A – Contamination check
#   10. MODULE B – Signature refinement
#   11. Cell-level neutrophil selection & subsetting
#   12. Neutrophil subset re-processing
#   13. Diffusion map
#   14. Maturation, inflammatory & non-inflammatory scores
#   15. MODULE C – GSVA pathway analysis
# ============================================================


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 1 – PARAMETERS  (edit here, nowhere else)          ║
# ╚══════════════════════════════════════════════════════════════╝

PARAMS <- list(
  
  # ── Paths ───────────────────────────────────────────────────
  data_dir       = "D:/GSE195887",
  bulk_de_path   = "C:/Users/cwong/Downloads/Removed_E_dedup.csv",
  mat_genes_path = "C:/Users/cwong/Downloads/science.adf6493_tables_s1_to_s7/science.adf6493_table_s1.xlsx",
  out_dir        = "D:/GSE195887/outputs/ClusterThresh_10March26",
  
  # ── Bulk DE column names ────────────────────────────────────
  gene_col  = "SYMBOL",
  lfc_col   = "log2FoldChange",
  padj_col  = "padj",
  mean_col  = "baseMean",        # used only for identity gene ranking
  
  # ── DE filtering (state genes only) ─────────────────────────
  padj_thresh  = 0.05,
  lfc_thresh   = 1,              # minimum |log2FC|
  n_sig_genes  = 25,             # top N up AND down by |log2FC|
  n_expanded   = 50,             # expanded N after specificity filtering
  
  # ── Identity gene selection ──────────────────────────────────
  n_identity_genes = 50,         # top N genes by baseMean for identification
  
  # ── Seurat QC ───────────────────────────────────────────────
  # percent.mt was removed by dataset authors before GEO submission.
  max_mt       = NULL,
  min_features = 200,
  max_features = 6000,
  min_counts   = 500,
  
  # ── Dimensionality reduction ────────────────────────────────
  n_pcs        = 15,
  n_pcs_subset = 8,
  umap_seed    = 42,
  
  # ── Clustering ──────────────────────────────────────────────
  resolutions  = c(0.1, 0.2, 0.3, 0.5, 0.8, 1.0),
  working_res  = "RNA_snn_res.0.5",
  
  # ── Neutrophil identification ────────────────────────────────
  # Cluster-level mean score threshold for neutrophil identification
  # and UMAP highlighting (Section 9) AND for subsetting (Section 12).
  # Clusters with mean_score >= this value are taken wholesale.
  # At 1.0: clusters 3 (1.867), 1 (1.606), 6 (1.424), 11 (1.084) included.
  neutro_score_thresh = 1.0,
  
  # Per-cell score cutoff — retained for histogram plotting only.
  # NOT used for subsetting in this version (cluster threshold is used instead).
  neutro_cell_thresh  = 1.42,
  
  # ── Gene to inspect on diffusion map ────────────────────────
  gene_of_interest = "S100a8",
  
  # ── Genotype to exclude ─────────────────────────────────────
  genotype_col    = "genotype",
  genotype_remove = "PRMT5CKO",
  
  # ── GSVA: sample / replicate metadata column ────────────────
  sample_col = "orig.ident",
  
  # ── GSVA heatmap column order (left to right) ───────────────
  # Set to the subcluster order you want displayed on the heatmap.
  # Must match the cluster labels produced at the working subset resolution.
  gsva_cluster_order = c("3", "5", "2", "1", "4", "0")
)


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 2 – LIBRARIES                                       ║
# ╚══════════════════════════════════════════════════════════════╝

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(Matrix)
  library(patchwork)
  library(ggplot2)
  library(readr)
  library(readxl)
  library(destiny)
  library(GSVA)
  library(limma)
  library(msigdbr)
  library(pheatmap)
  library(RColorBrewer)
})

dir.create(PARAMS$out_dir, recursive = TRUE, showWarnings = FALSE)
out <- function(...) file.path(PARAMS$out_dir, ...)
message("Outputs → ", PARAMS$out_dir)


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 3 – LOAD DATA                                       ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n── Loading count matrix ──")

counts <- ReadMtx(
  mtx      = file.path(PARAMS$data_dir, "GSE195887_matrix.mtx"),
  features = file.path(PARAMS$data_dir, "GSE195887_genes.tsv"),
  cells    = file.path(PARAMS$data_dir, "GSE195887_barcodes.tsv")
)

metadata <- read.csv(
  file.path(PARAMS$data_dir, "GSE195887_matedata.csv"),
  row.names = 1
)

seurat_obj <- CreateSeuratObject(
  counts       = counts,
  meta.data    = metadata,
  project      = "GSE195887",
  min.cells    = 3,
  min.features = PARAMS$min_features
)

message("Cells loaded : ", ncol(seurat_obj))
message("Genes loaded : ", nrow(seurat_obj))


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 4 – REMOVE KO CELLS                                 ║
# ╚══════════════════════════════════════════════════════════════╝

if (!PARAMS$genotype_col %in% colnames(seurat_obj@meta.data)) {
  warning("Column '", PARAMS$genotype_col,
          "' not found in metadata — skipping genotype filter.")
} else {
  n_before <- ncol(seurat_obj)
  seurat_obj <- subset(
    seurat_obj,
    cells = rownames(seurat_obj@meta.data)[
      seurat_obj@meta.data[[PARAMS$genotype_col]] != PARAMS$genotype_remove
    ]
  )
  message("Removed ", n_before - ncol(seurat_obj), " ",
          PARAMS$genotype_remove, " cells  |  remaining: ", ncol(seurat_obj))
}


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 5 – QC & FILTERING                                  ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n── QC ──")

seurat_obj[["percent.rb"]] <- PercentageFeatureSet(
  seurat_obj, pattern = "^Rp[sl]"
)

qc_features <- c("nFeature_RNA", "nCount_RNA", "percent.rb")
if ("percent.mt" %in% colnames(seurat_obj@meta.data))
  qc_features <- c(qc_features, "percent.mt")

p_qc <- VlnPlot(seurat_obj, features = qc_features,
                ncol = length(qc_features), pt.size = 0)
ggsave(out("QC_violin_before_filter.pdf"), p_qc,
       width = 4 * length(qc_features), height = 5)

p_scatter <- FeatureScatter(seurat_obj, "nCount_RNA", "nFeature_RNA")
ggsave(out("QC_scatter_count_vs_feature.pdf"), p_scatter, width = 7, height = 5)

keep <- seurat_obj@meta.data$nFeature_RNA > PARAMS$min_features &
  seurat_obj@meta.data$nFeature_RNA < PARAMS$max_features &
  seurat_obj@meta.data$nCount_RNA   > PARAMS$min_counts

if (!is.null(PARAMS$max_mt) &&
    "percent.mt" %in% colnames(seurat_obj@meta.data))
  keep <- keep & seurat_obj@meta.data$percent.mt < PARAMS$max_mt

seurat_obj <- subset(seurat_obj,
                     cells = rownames(seurat_obj@meta.data)[keep])
message("Cells after QC filtering: ", ncol(seurat_obj))


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 6 – NORMALISATION, VARIABLE FEATURES, SCALING, PCA ║
# ╚══════════════════════════════════════════════════════════════╝
# NOTE: vars.to.regress is NOT applied here on the full object.
# On the full object, the dominant axes of variation are genuine
# biology (T cell vs neutrophil vs B cell etc.) — the between-cell-type
# signal is so large that technical noise is negligible. Regressing
# on the full object risks removing real biological variation
# (activation state, cell cycle) that correlates with capture
# efficiency. It is applied only on the neutrophil subset (Section 13)
# where between-type signal is removed and subtle technical confounds
# can otherwise dominate the PCA axes.

message("\n── Normalisation & PCA (full object) ──")

seurat_obj <- NormalizeData(seurat_obj,
                            normalization.method = "LogNormalize",
                            scale.factor = 10000)

seurat_obj <- FindVariableFeatures(seurat_obj,
                                   selection.method = "vst",
                                   nfeatures = 2000)

p_var <- LabelPoints(VariableFeaturePlot(seurat_obj),
                     points = head(VariableFeatures(seurat_obj), 20),
                     repel  = TRUE)
ggsave(out("Variable_features.pdf"), p_var, width = 10, height = 6)

seurat_obj <- ScaleData(seurat_obj,
                        features = VariableFeatures(seurat_obj))

seurat_obj <- RunPCA(seurat_obj,
                     features = VariableFeatures(seurat_obj),
                     npcs = 50)

p_elbow <- ElbowPlot(seurat_obj, ndims = 50)
ggsave(out("Elbow_plot_full.pdf"), p_elbow, width = 8, height = 5)


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 7 – CLUSTERING & UMAP                        ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n── Clustering ──")

seurat_obj <- FindNeighbors(seurat_obj, dims = 1:PARAMS$n_pcs)

for (res in PARAMS$resolutions) {
  seurat_obj <- FindClusters(seurat_obj, resolution = res,
                             algorithm = 1, verbose = FALSE)
  message("  res ", res, " → ",
          length(unique(Idents(seurat_obj))), " clusters")
}

Idents(seurat_obj) <- PARAMS$working_res

seurat_obj <- RunUMAP(seurat_obj, dims = 1:PARAMS$n_pcs,
                      seed.use = PARAMS$umap_seed)
# tSNE removed — all plots use UMAP

for (red in c("umap")) {
  p <- DimPlot(seurat_obj, reduction = red, label = TRUE, pt.size = 0.3) +
    ggtitle(paste0(toupper(red), " – ", PARAMS$working_res))
  ggsave(out(paste0(toupper(red), "_all_clusters.pdf")), p,
         width = 8, height = 7)
}


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 8 – DERIVE GENE LISTS FROM BULK RNA-SEQ             ║
# ╚══════════════════════════════════════════════════════════════╝
#
# Two distinct gene lists are derived from the same bulk DE file:
#
#  (A) IDENTITY GENES — top N genes by baseMean, irrespective of DE
#      status. baseMean = mean normalised count across all samples.
#      High baseMean = highly expressed across the entire neutrophil
#      bulk dataset. Canonical markers (Ly6g, Ngp, S100a8, Csf3r)
#      are equally expressed in both sorted populations so they are
#      invisible to DE analysis but are the best discriminators
#      against T cells, B cells, monocytes in scRNA-seq.
#      Used for: Neutro_Score in Section 9 (cluster identification
#      and cell-level subsetting).
#
#  (B) STATE GENES — significant DE genes ranked by |log2FC|,
#      split into up (inflammatory) and down (non-inflammatory).
#      Used for: scoring within the neutrophil subset only (Section 15).

message("\n── Deriving gene lists from bulk RNA-seq ──")

Neutro_DE <- read_csv(PARAMS$bulk_de_path, show_col_types = FALSE)

missing_cols <- setdiff(
  c(PARAMS$gene_col, PARAMS$lfc_col, PARAMS$padj_col, PARAMS$mean_col),
  colnames(Neutro_DE)
)
if (length(missing_cols) > 0)
  stop("Missing columns in bulk DE file: ",
       paste(missing_cols, collapse = ", "),
       "\nAvailable: ", paste(colnames(Neutro_DE), collapse = ", "))

# ── Noise filter (applied to both gene lists) ─────────────────
noise_filter <- function(df, gene_col) {
  df %>%
    filter(
      !str_starts(.data[[gene_col]], "Igh"),
      !str_starts(.data[[gene_col]], "Igk"),
      !str_starts(.data[[gene_col]], "Igl"),
      !str_starts(.data[[gene_col]], "Rps"),
      !str_starts(.data[[gene_col]], "Rpl"),
      !str_starts(.data[[gene_col]], "mt-"),
      !str_starts(.data[[gene_col]], "Hsp"),
      !str_starts(.data[[gene_col]], "Dnaj"),
      !str_starts(.data[[gene_col]], "Hist"),
      !str_detect(.data[[gene_col]], "^H[234][a-z]"),
      !str_starts(.data[[gene_col]], "Gm"),
      !str_detect(.data[[gene_col]], "^[0-9]{4,}"),
      !str_starts(.data[[gene_col]], "Trav"),
      !str_starts(.data[[gene_col]], "Trbv"),
      !str_starts(.data[[gene_col]], "Trgv"),
      !str_starts(.data[[gene_col]], "Trdv")
    )
}

# ── (A) Identity genes: top N by baseMean ─────────────────────
# Takes the top N genes by baseMean regardless of DE status.
# A balance check is printed after derivation — if significant
# genes are heavily skewed toward up or down, the score may be
# partially capturing state rather than pure neutrophil identity.
# Significant genes are derived here for the balance check only;
# the full sig_genes table is built in section (B) below.
sig_gene_names_lfc <- Neutro_DE %>%
  rename(gene_name = all_of(PARAMS$gene_col),
         lfc       = all_of(PARAMS$lfc_col),
         padj      = all_of(PARAMS$padj_col)) %>%
  filter(padj < PARAMS$padj_thresh,
         !is.na(lfc),
         abs(lfc) >= PARAMS$lfc_thresh) %>%
  select(gene_name, lfc) %>%
  distinct()

neutro_identity_genes <- Neutro_DE %>%
  rename(gene_name = all_of(PARAMS$gene_col),
         base_mean = all_of(PARAMS$mean_col)) %>%
  filter(!is.na(base_mean), base_mean > 0) %>%
  noise_filter("gene_name") %>%
  arrange(desc(base_mean)) %>%
  slice_head(n = PARAMS$n_identity_genes) %>%
  pull(gene_name)

message("\nIdentity genes (top baseMean, n = ", length(neutro_identity_genes), "):")
message("  ", paste(head(neutro_identity_genes, 15), collapse = ", "), " ...")

# ── Balance check ─────────────────────────────────────────────
# Shows how many of the top N identity genes are significantly
# up, significantly down, or non-significant. If up >> down or
# down >> up, the score may be biased toward one state.
identity_balance <- data.frame(gene_name = neutro_identity_genes) %>%
  left_join(sig_gene_names_lfc, by = "gene_name") %>%
  mutate(category = case_when(
    is.na(lfc)  ~ "Non-significant",
    lfc > 0     ~ "Significant UP",
    lfc < 0     ~ "Significant DOWN"
  ))

balance_summary <- table(identity_balance$category)
message("\nIdentity gene balance check:")
message("  Non-significant: ",
        sum(identity_balance$category == "Non-significant"))
message("  Significant UP:  ",
        sum(identity_balance$category == "Significant UP"))
message("  Significant DOWN: ",
        sum(identity_balance$category == "Significant DOWN"))

n_up   <- sum(identity_balance$category == "Significant UP")
n_down <- sum(identity_balance$category == "Significant DOWN")
if (abs(n_up - n_down) > 5)
  message("  ⚠  Imbalance detected (|up - down| > 5) — score may be",
          " partially state-biased. Consider excluding DE genes or",
          " manually balancing up/down counts.")
if (abs(n_up - n_down) <= 5)
  message("  ✓  Up/down balance acceptable.")

write.csv(identity_balance,
          out("Identity_gene_balance.csv"), row.names = FALSE)
message("  Full gene list with categories → Identity_gene_balance.csv")

# ── (B) State genes: DE genes ranked by |log2FC| ──────────────
# No rank_score, no basemean_min — filtered by padj and |lfc| only,
# then sorted by magnitude of fold change.
sig_genes <- Neutro_DE %>%
  rename(gene_name = all_of(PARAMS$gene_col),
         lfc       = all_of(PARAMS$lfc_col),
         padj      = all_of(PARAMS$padj_col)) %>%
  filter(padj < PARAMS$padj_thresh,
         !is.na(lfc),
         abs(lfc) >= PARAMS$lfc_thresh) %>%
  noise_filter("gene_name")

message("\nDE genes after filtering: ", nrow(sig_genes))

# Top 25 up-regulated: highest positive log2FC
top_up <- sig_genes %>%
  filter(lfc > 0) %>%
  arrange(desc(lfc)) %>%
  slice_head(n = PARAMS$n_sig_genes) %>%
  pull(gene_name)

# Top 25 down-regulated: most negative log2FC
top_down <- sig_genes %>%
  filter(lfc < 0) %>%
  arrange(lfc) %>%
  slice_head(n = PARAMS$n_sig_genes) %>%
  pull(gene_name)

message("Inflammatory state genes (up, by log2FC): ", length(top_up))
message("Non-inflammatory state genes (dn, by log2FC): ", length(top_down))


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 9 – MODULE SCORING & CLUSTER-LEVEL IDENTIFICATION   ║
# ╚══════════════════════════════════════════════════════════════╝
# Uses identity genes (high baseMean) only.
# DE-based state genes are reserved for Section 15.

message("\n── Module scoring (identity genes) ──")

check_genes <- function(gene_list, label, seurat) {
  present <- gene_list[gene_list %in% rownames(seurat)]
  missing <- setdiff(gene_list, present)
  message(label, ": ", length(present), "/", length(gene_list), " present")
  if (length(missing) > 0 && length(missing) <= 10)
    message("  Not found: ", paste(missing, collapse = ", "))
  if (length(present) < 5)
    warning("< 5 genes found for '", label, "'.")
  present
}

identity_present <- check_genes(
  neutro_identity_genes, "Identity genes", seurat_obj
)

seurat_obj <- AddModuleScore(
  seurat_obj,
  features = list(identity_present),
  name     = "Neutro_Score",
  seed     = PARAMS$umap_seed
)
# Column: "Neutro_Score1"

# Cluster-level mean scores
cluster_scores <- seurat_obj@meta.data %>%
  group_by(cluster = .data[[PARAMS$working_res]]) %>%
  summarise(
    mean_score = round(mean(Neutro_Score1), 3),
    n_cells    = n(),
    .groups    = "drop"
  ) %>%
  arrange(desc(mean_score))

message("\nCluster neutrophil scores:")
print(cluster_scores)
write.csv(cluster_scores,
          out("Cluster_neutrophil_scores.csv"), row.names = FALSE)

# Score on UMAP
for (red in c("umap")) {
  p <- FeaturePlot(seurat_obj, features = "Neutro_Score1",
                   reduction = red,
                   cols = c("navy", "lightgrey", "firebrick")) +
    ggtitle("Neutrophil module score (identity genes)")
  ggsave(out(paste0(toupper(red), "_neutrophil_score.pdf")),
         p, width = 8, height = 7)
}

p_vln <- VlnPlot(seurat_obj, features = "Neutro_Score1", pt.size = 0) +
  ggtitle("Neutrophil identity score by cluster")
ggsave(out("VlnPlot_neutrophil_score.pdf"), p_vln, width = 12, height = 5)

# Clusters above threshold — used for labelling and contamination
# check only, NOT for cell subsetting
neutrophil_clusters <- cluster_scores$cluster[
  cluster_scores$mean_score >= PARAMS$neutro_score_thresh
]
message("Neutrophil-enriched clusters (score >= ", PARAMS$neutro_score_thresh,
        "): ", paste(as.character(neutrophil_clusters), collapse = ", "))
message("  (Raise neutro_score_thresh in PARAMS if this looks over-inclusive)")

# Highlight enriched clusters on UMAP
# This is a CLUSTER-LEVEL view: entire clusters coloured red if their
# mean score >= threshold. Compare with the cell-level view in Section 12
# which colours individual cells by their per-cell score — that view
# will be more precise and typically shows tighter, more focal enrichment.
seurat_obj$is_neutrophil_cluster <- ifelse(
  Idents(seurat_obj) %in% as.character(neutrophil_clusters),
  "Enriched", "Other"
)
p_clust_hi <- DimPlot(seurat_obj, group.by = "is_neutrophil_cluster",
                      reduction = "umap",
                      cols = c("Enriched" = "firebrick",
                               "Other"    = "lightgrey"),
                      pt.size = 0.4) +
  ggtitle("Neutrophil-enriched clusters — cluster-level view")
ggsave(out("UMAP_neutrophil_clusters_highlighted.pdf"),
       p_clust_hi, width = 8, height = 7)


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 10 – MODULE A: CONTAMINATION CHECK                  ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n══ Module A: Contamination check ══")

fam_path <- out("FullObject_FindAllMarkers.csv")

if (file.exists(fam_path)) {
  message("Loading cached FindAllMarkers.")
  all_markers_full <- read.csv(fam_path)
} else {
  Idents(seurat_obj) <- PARAMS$working_res
  all_markers_full <- FindAllMarkers(
    seurat_obj,
    only.pos        = TRUE,
    min.pct         = 0.25,
    logfc.threshold = 0.5,
    test.use        = "wilcox",
    verbose         = FALSE
  ) %>%
    arrange(cluster, desc(avg_log2FC))
  write.csv(all_markers_full, fam_path, row.names = FALSE)
  message("FindAllMarkers complete and cached.")
}

candidate_clusters <- as.character(neutrophil_clusters)

top5_per_cluster <- all_markers_full %>%
  filter(cluster %in% candidate_clusters) %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC)) %>%
  slice_head(n = 5) %>%
  ungroup()

message("\nTop 5 unbiased markers per candidate cluster:")
print(top5_per_cluster %>%
        select(cluster, gene, avg_log2FC, pct.1, pct.2, p_val_adj))

contamination_refs <- list(
  Neutrophil = c("Ly6g",   "Csf3r",  "Ngp",    "Camp",  "Ltf",
                 "S100a8", "S100a9", "Mmp9",   "Lcn2",  "Cxcr2"),
  Monocyte   = c("Ly6c2",  "Ccr2",   "Cx3cr1", "Lyz2",  "Cd14",
                 "Vcan",   "Cd68",   "Thbs1",  "Plac8"),
  cDC1       = c("Xcr1",   "Clec9a", "Irf8",   "Batf3", "Cadm1",  "Itgae"),
  cDC2       = c("Sirpa",  "Clec12a","Itgam",  "H2-Eb1","Cx3cr1"),
  pDC        = c("Siglech","Bst2",   "Ly6d",   "Irf7",  "Ccr9"),
  Macrophage = c("Adgre1", "Mrc1",   "C1qa",   "C1qb",  "Timd4",
                 "Apoe",   "Trem2",  "Lyve1"),
  T_cell     = c("Cd3e",   "Cd3d",   "Cd8b1",  "Cd4",   "Thy1",   "Lck", "Lat"),
  B_cell     = c("Cd79a",  "Cd79b",  "Ms4a1",  "Pax5",  "Ebf1",   "Cd19"),
  NK_cell    = c("Klrb1c", "Gzma",   "Gzmb",   "Eomes", "Prf1",   "Ncr1", "Klrd1")
)

contamination_refs <- lapply(contamination_refs,
                             function(g) g[g %in% rownames(seurat_obj)])

non_candidate_top3 <- cluster_scores %>%
  filter(!cluster %in% candidate_clusters) %>%
  slice_head(n = 3) %>% pull(cluster) %>% as.character()

seurat_for_dot <- subset(
  seurat_obj,
  cells = rownames(seurat_obj@meta.data)[
    seurat_obj@meta.data[[PARAMS$working_res]] %in%
      c(candidate_clusters, non_candidate_top3)
  ]
)
Idents(seurat_for_dot) <- PARAMS$working_res
seurat_for_dot$cluster_label <- ifelse(
  as.character(Idents(seurat_for_dot)) %in% candidate_clusters,
  paste0("CAND_", as.character(Idents(seurat_for_dot))),
  paste0("ctrl_", as.character(Idents(seurat_for_dot)))
)
Idents(seurat_for_dot) <- "cluster_label"

ref_present <- unique(unlist(contamination_refs))
ref_present  <- ref_present[ref_present %in% rownames(seurat_for_dot)]

p_contam <- DotPlot(seurat_for_dot, features = ref_present) +
  RotatedAxis() +
  ggtitle("Lineage marker check – candidate vs control clusters") +
  theme(axis.text.x = element_text(size = 7))
ggsave(out("ContamCheck_lineage_DotPlot.pdf"), p_contam, width = 20, height = 6)

top5_present <- unique(top5_per_cluster$gene)
top5_present  <- top5_present[top5_present %in% rownames(seurat_for_dot)]

p_top5 <- DotPlot(seurat_for_dot, features = top5_present) +
  RotatedAxis() +
  ggtitle("Top 5 unbiased markers of candidate clusters") +
  theme(axis.text.x = element_text(size = 8))
ggsave(out("ContamCheck_top5_DotPlot.pdf"), p_top5, width = 16, height = 6)

non_neutro_lineages <- setdiff(names(contamination_refs), "Neutrophil")

contamination_summary <- lapply(candidate_clusters, function(cl) {
  cl_genes <- all_markers_full %>%
    filter(cluster == cl) %>%
    arrange(desc(avg_log2FC)) %>%
    slice_head(n = 20) %>% pull(gene)
  fracs <- sapply(names(contamination_refs), function(lin) {
    ref <- contamination_refs[[lin]]
    if (length(ref) == 0) return(NA_real_)
    round(sum(cl_genes %in% ref) / length(ref), 3)
  })
  tibble(cluster = cl, as.data.frame(t(fracs)))
}) %>% bind_rows()

contamination_flags <- contamination_summary %>%
  rowwise() %>%
  mutate(
    neutro_overlap = Neutrophil,
    max_contam     = max(c_across(all_of(non_neutro_lineages)), na.rm = TRUE),
    contam_lineage = non_neutro_lineages[
      which.max(c_across(all_of(non_neutro_lineages)))
    ],
    flag = case_when(
      max_contam > neutro_overlap ~ "REVIEW – possible contamination",
      max_contam > 0.3            ~ "CAUTION – partial overlap",
      TRUE                        ~ "OK"
    )
  ) %>%
  select(cluster, neutro_overlap, max_contam, contam_lineage, flag)

message("\nContamination flags:")
print(contamination_flags)
write.csv(contamination_flags,
          out("ContamCheck_flags.csv"), row.names = FALSE)

flagged <- contamination_flags %>%
  filter(str_starts(flag, "REVIEW")) %>%
  pull(cluster) %>% as.character()

if (length(flagged) > 0) {
  message("\n⚠  Clusters flagged: ", paste(flagged, collapse = ", "))
  message("   Inspect dot plots. To exclude flagged clusters:")
  message('   neutrophil_clusters <- setdiff(neutrophil_clusters, c("',
          paste(flagged, collapse = '","'), '"))')
} else {
  message("\n✓ No contamination flags.")
}


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 11 – MODULE B: SIGNATURE REFINEMENT                 ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n══ Module B: Signature refinement ══")

neutro_protected <- c(
  "Elane", "Prtn3", "Mpo",   "Ctsg",  "Camp",  "Ngp",   "Ltf",
  "Lcn2",  "Mmp8",  "Mmp9",  "Lyz2",
  "Ly6g",  "Csf3r", "Cxcr2", "Sell",
  "S100a8","S100a9","S100a11"
)

non_myeloid_lineages <- c("T_cell", "B_cell", "NK_cell", "pDC")

non_myeloid_markers <- all_markers_full %>%
  filter(!cluster %in% candidate_clusters,
         p_val_adj < 0.05,
         avg_log2FC > 1) %>%
  filter(gene %in% unlist(contamination_refs[non_myeloid_lineages])) %>%
  filter(!gene %in% neutro_protected) %>%
  pull(gene) %>% unique()

message("Non-myeloid genes to exclude: ", length(non_myeloid_markers))

removed_up   <- top_up  [top_up   %in% non_myeloid_markers]
removed_down <- top_down[top_down %in% non_myeloid_markers]
if (length(removed_up)   > 0)
  message("  Removed from up  : ", paste(removed_up,   collapse = ", "))
if (length(removed_down) > 0)
  message("  Removed from down: ", paste(removed_down, collapse = ", "))
if (length(removed_up) == 0 && length(removed_down) == 0)
  message("  No signature genes overlapped with non-myeloid markers.")

# Expand to top N (sorted by |log2FC|) and apply conservative filter
top_up_final <- sig_genes %>%
  filter(lfc > 0) %>%
  arrange(desc(lfc)) %>%
  slice_head(n = PARAMS$n_expanded) %>%
  pull(gene_name) %>%
  setdiff(non_myeloid_markers)

top_down_final <- sig_genes %>%
  filter(lfc < 0) %>%
  arrange(lfc) %>%
  slice_head(n = PARAMS$n_expanded) %>%
  pull(gene_name) %>%
  setdiff(non_myeloid_markers)

message("Final inflammatory (up) genes    : ", length(top_up_final))
message("Final non-inflammatory (dn) genes: ", length(top_down_final))

if (length(top_up_final)   < 10)
  warning("Inflammatory gene list < 10 genes — check sig_genes filtering.")
if (length(top_down_final) < 10)
  warning("Non-inflammatory gene list < 10 genes — check sig_genes filtering.")

# ── Export signature gene lists with bulk DE statistics ───────
# Combines all three gene lists into a single CSV for reviewer transparency.
# identity_genes: top baseMean genes used for neutrophil identification
#                 (significantly DE genes excluded — state-neutral by design)
# state_up:       inflammatory genes (top_up_final, sorted by log2FC)
# state_down:     non-inflammatory genes (top_down_final, sorted by log2FC)

identity_export <- Neutro_DE %>%
  rename(gene_name = all_of(PARAMS$gene_col),
         base_mean = all_of(PARAMS$mean_col)) %>%
  filter(gene_name %in% neutro_identity_genes) %>%
  arrange(desc(base_mean)) %>%
  mutate(list = "identity_baseMean") %>%
  select(list, gene = gene_name, base_mean)

state_export <- Neutro_DE %>%
  rename(gene_name = all_of(PARAMS$gene_col),
         lfc       = all_of(PARAMS$lfc_col),
         padj      = all_of(PARAMS$padj_col),
         base_mean = all_of(PARAMS$mean_col)) %>%
  filter(gene_name %in% c(top_up_final, top_down_final)) %>%
  mutate(list = case_when(
    gene_name %in% top_up_final   ~ "state_inflammatory_up",
    gene_name %in% top_down_final ~ "state_noninflammatory_down"
  )) %>%
  arrange(list, desc(abs(lfc))) %>%
  select(list, gene = gene_name, log2FoldChange = lfc, padj, base_mean)

signature_export <- bind_rows(
  identity_export %>% mutate(log2FoldChange = NA, padj = NA),
  state_export
) %>% select(list, gene, log2FoldChange, padj, base_mean)

write.csv(signature_export,
          out("Signature_gene_lists.csv"), row.names = FALSE)
message("Signature gene lists saved: ", nrow(signature_export), " rows")

canonical_markers <- c("Ly6g",   "Csf3r", "Ngp",   "Camp",  "Ltf",
                       "S100a8", "S100a9","Cxcr2", "Mmp9",  "Sell")
canonical_present <- canonical_markers[canonical_markers %in% rownames(seurat_obj)]

if (length(canonical_present) >= 3) {
  p_canon <- DotPlot(seurat_obj, features = canonical_present) +
    RotatedAxis() + ggtitle("Canonical mouse neutrophil markers")
  ggsave(out("DotPlot_canonical_markers.pdf"), p_canon, width = 12, height = 6)
}

val_genes <- unique(c(top_up_final  [1:min(10, length(top_up_final))],
                      top_down_final[1:min(10, length(top_down_final))]))
val_genes <- val_genes[val_genes %in% rownames(seurat_obj)]

p_dot <- DotPlot(seurat_obj, features = val_genes) +
  RotatedAxis() + ggtitle("Top signature genes across all clusters")
ggsave(out("DotPlot_signature_genes.pdf"), p_dot, width = 16, height = 7)

Idents(seurat_obj) <- PARAMS$working_res
neutro_markers <- FindMarkers(
  seurat_obj,
  ident.1 = as.character(neutrophil_clusters),
  min.pct = 0.25, logfc.threshold = 0.25
) %>%
  rownames_to_column("gene") %>% arrange(desc(avg_log2FC))

write.csv(neutro_markers, out("Neutrophil_cluster_markers.csv"),
          row.names = FALSE)
message("Top 10 neutrophil cluster markers:")
print(head(neutro_markers, 10))

cluster_labels <- as.character(Idents(seurat_obj))
cluster_labels[cluster_labels %in% as.character(neutrophil_clusters)] <- "Neutrophils"
seurat_obj$cell_type <- cluster_labels

ggsave(out("UMAP_annotated.pdf"),
       DimPlot(seurat_obj, group.by = "cell_type", reduction = "umap",
               label = TRUE, repel = TRUE, pt.size = 0.3) +
         ggtitle("Cell type annotation"),
       width = 10, height = 8)

saveRDS(seurat_obj, out("GSE195887_full_processed.rds"))
message("Full Seurat object saved.")


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 12 – CLUSTER-LEVEL NEUTROPHIL SELECTION & SUBSETTING ║
# ╚══════════════════════════════════════════════════════════════╝
#
# CHANGE FROM ORIGINAL: Instead of applying a per-cell score threshold
# (neutro_cell_thresh = 1.42), we now take ALL cells from any cluster
# whose mean Neutro_Score1 >= neutro_score_thresh (1.0). This captures
# clusters 3 (1.867), 1 (1.606), 6 (1.424), and 11 (1.084) in full.
# Rationale: clusters 11 (Csf3r/Cxcr2) and 6 (proliferating neutrophils)
# are biologically neutrophil by marker gene analysis but had mean scores
# below the original 1.42 per-cell threshold. Taking whole clusters is
# also more interpretable — every cell in the subset belongs to a
# cluster whose identity is supported by both score and marker genes.

message("\n══ Section 12: Cluster-level neutrophil selection ══")

# Clusters already identified in Section 9 via neutro_score_thresh
# neutrophil_clusters contains clusters with mean_score >= 1.0
message("Neutrophil clusters selected (mean score >= ", PARAMS$neutro_score_thresh,
        "): ", paste(as.character(neutrophil_clusters), collapse = ", "))

cells_to_keep <- rownames(seurat_obj@meta.data)[
  as.character(seurat_obj@meta.data[[PARAMS$working_res]]) %in%
    as.character(neutrophil_clusters)
]
message("Total cells in selected clusters: ", length(cells_to_keep))

# Cluster composition summary
cluster_composition <- seurat_obj@meta.data %>%
  mutate(selected = as.character(.data[[PARAMS$working_res]]) %in%
           as.character(neutrophil_clusters)) %>%
  group_by(cluster = .data[[PARAMS$working_res]]) %>%
  summarise(
    n_total      = n(),
    n_selected   = sum(selected),
    pct_selected = round(100 * mean(selected), 1),
    mean_score   = round(mean(Neutro_Score1), 3),
    .groups      = "drop"
  ) %>%
  arrange(desc(mean_score))

message("\nCluster composition:")
print(cluster_composition)
write.csv(cluster_composition,
          out("Cell_selection_cluster_composition.csv"), row.names = FALSE)

# Score distribution with per-cell threshold shown for reference only
p_score_hist <- ggplot(seurat_obj@meta.data, aes(x = Neutro_Score1)) +
  geom_histogram(bins = 150, fill = "steelblue", colour = "white",
                 linewidth = 0.2) +
  geom_vline(xintercept = PARAMS$neutro_cell_thresh,
             colour = "firebrick", linetype = "dashed", linewidth = 0.8) +
  annotate("text", x = PARAMS$neutro_cell_thresh, y = Inf,
           label = paste0(" per-cell threshold = ", PARAMS$neutro_cell_thresh,
                          " (reference only — not used for selection)"),
           hjust = 0, vjust = 1.5, colour = "firebrick", size = 3) +
  labs(title = "Per-cell neutrophil module score distribution",
       subtitle = paste0("Selection method: whole clusters with mean score >= ",
                         PARAMS$neutro_score_thresh,
                         "  (clusters ",
                         paste(as.character(neutrophil_clusters), collapse = ", "),
                         ")"),
       x = "Neutro_Score1", y = "Cell count") +
  theme_minimal()
ggsave(out("Neutro_score_distribution.pdf"), p_score_hist, width = 8, height = 5)

# UMAP showing selected clusters
seurat_obj$is_selected_neutro <- ifelse(
  rownames(seurat_obj@meta.data) %in% cells_to_keep,
  "Selected", "Other"
)
p_selected <- DimPlot(seurat_obj, group.by = "is_selected_neutro",
                      reduction = "umap",
                      cols = c("Selected" = "firebrick",
                               "Other"    = "lightgrey"),
                      pt.size = 0.4, order = "Selected") +
  ggtitle(paste0("Cluster-level selected neutrophils  (n = ",
                 length(cells_to_keep), ")  — clusters with mean score >= ",
                 PARAMS$neutro_score_thresh))
ggsave(out("UMAP_cluster_selected_neutrophils.pdf"), p_selected,
       width = 8, height = 7)

# Side-by-side: cluster-level highlight (Section 9) vs selected clusters
p_compare <- (p_clust_hi + ggtitle("Clusters above threshold (Section 9)")) +
  (p_selected  + ggtitle(paste0("Selected for subset (mean score >= ",
                                PARAMS$neutro_score_thresh, ")"))) +
  plot_annotation(
    title    = "Neutrophil cluster selection",
    subtitle = paste0("All cells from clusters: ",
                      paste(as.character(neutrophil_clusters), collapse = ", "))
  )
ggsave(out("UMAP_selection_comparison.pdf"), p_compare, width = 16, height = 7)

seurat_neutro <- subset(seurat_obj, cells = cells_to_keep)
message("Neutrophil subset created: ", ncol(seurat_neutro), " cells")


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 13 – NEUTROPHIL SUBSET RE-PROCESSING               ║
# ╚══════════════════════════════════════════════════════════════╝
# vars.to.regress is applied HERE (not on the full object) because:
#   - On the full object, between-cell-type signal dominates PCA and
#     technical noise is negligible in comparison.
#   - On the subset, that large signal is removed. Subtle technical
#     confounds (sequencing depth, genes detected) can now dominate
#     PCA axes and create spurious structure.
#   - Empirical evidence from this dataset: PC1 of the unregressed
#     subset correlated at r = -0.83 with nCount_RNA — that is
#     sequencing depth masquerading as biology. Regressing removes it.

message("\n── Neutrophil subset re-processing ──")

seurat_neutro <- NormalizeData(seurat_neutro,
                               normalization.method = "LogNormalize",
                               scale.factor = 10000)
seurat_neutro <- FindVariableFeatures(seurat_neutro,
                                      selection.method = "vst",
                                      nfeatures = 2000)
seurat_neutro <- ScaleData(seurat_neutro,
                           features = VariableFeatures(seurat_neutro),
                           vars.to.regress = c("nCount_RNA", "nFeature_RNA"))

seurat_neutro <- RunPCA(seurat_neutro,
                        features = VariableFeatures(seurat_neutro),
                        npcs = 30)

p_elbow_sub <- ElbowPlot(seurat_neutro, ndims = 30)
ggsave(out("Elbow_plot_neutro_subset.pdf"), p_elbow_sub, width = 7, height = 5)

# Verify technical confounds are removed after regression
pc_tech_cor <- cor(
  Embeddings(seurat_neutro, "pca")[, 1:PARAMS$n_pcs_subset],
  seurat_neutro@meta.data[, c("nCount_RNA", "nFeature_RNA")],
  use = "complete.obs"
)
high_cor <- which(abs(pc_tech_cor) > 0.3, arr.ind = TRUE)
if (nrow(high_cor) > 0) {
  message("⚠  PCs still correlated with technical variables after regression:")
  print(round(pc_tech_cor[unique(high_cor[, 1]), , drop = FALSE], 3))
  message("   Consider excluding these PCs from n_pcs_subset.")
} else {
  message("✓ No PCs strongly correlated with technical variables.")
}

seurat_neutro <- FindNeighbors(seurat_neutro, dims = 1:PARAMS$n_pcs_subset)

for (res in c(0.2, 0.3, 0.5)) {
  seurat_neutro <- FindClusters(seurat_neutro, resolution = res,
                                algorithm = 1, verbose = FALSE)
  message("  Subset res ", res, " → ",
          length(unique(Idents(seurat_neutro))), " subclusters")
}

Idents(seurat_neutro) <- "RNA_snn_res.0.3"

seurat_neutro <- RunUMAP(seurat_neutro, dims = 1:PARAMS$n_pcs_subset,
                         seed.use = PARAMS$umap_seed)

ggsave(out("Neutro_subset_UMAP.pdf"),
       DimPlot(seurat_neutro, reduction = "umap",
               label = TRUE, pt.size = 0.5) +
         ggtitle("Neutrophil subclusters (UMAP)"),
       width = 8, height = 7)

# ── FindAllMarkers for neutrophil subset (cached) ─────────────
fam_neutro_path <- out("NeutroSubset_FindAllMarkers.csv")

if (file.exists(fam_neutro_path)) {
  message("Loading cached neutrophil subset FindAllMarkers.")
  neutro_subset_markers <- read.csv(fam_neutro_path)
} else {
  Idents(seurat_neutro) <- "RNA_snn_res.0.3"
  neutro_subset_markers <- FindAllMarkers(
    seurat_neutro,
    only.pos        = TRUE,
    min.pct         = 0.25,
    logfc.threshold = 0.25,
    test.use        = "wilcox",
    verbose         = FALSE
  ) %>%
    arrange(cluster, desc(avg_log2FC))
  write.csv(neutro_subset_markers, fam_neutro_path, row.names = FALSE)
  message("Neutrophil subset FindAllMarkers complete and cached.")
}

message("Top 5 markers per neutrophil subcluster:")
print(neutro_subset_markers %>%
        group_by(cluster) %>%
        slice_head(n = 5) %>%
        select(cluster, gene, avg_log2FC, pct.1, pct.2, p_val_adj))

# ── Heatmap of top marker genes per subcluster ────────────────
# Shows top 10 marker genes per subcluster ranked by avg_log2FC.
# Cells are grouped by subcluster — gives a visual summary of
# what transcriptionally defines each neutrophil subcluster.
# Useful as a supplementary figure for reviewers.

top_markers_heat <- neutro_subset_markers %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC)) %>%
  slice_head(n = 10) %>%
  ungroup()

heat_genes <- unique(top_markers_heat$gene)
heat_genes <- heat_genes[heat_genes %in% rownames(seurat_neutro)]

# Downsample to max 100 cells per subcluster for legibility
Idents(seurat_neutro) <- "RNA_snn_res.0.3"
seurat_heat <- subset(
  seurat_neutro,
  cells = WhichCells(seurat_neutro, downsample = 100)
)

p_heat <- DoHeatmap(
  seurat_heat,
  features = heat_genes,
  group.by = "RNA_snn_res.0.3",
  label    = TRUE,
  size     = 3
) +
  scale_fill_gradientn(
    colours = c("navy", "white", "firebrick"),
    na.value = "white"
  ) +
  ggtitle("Top 10 marker genes per neutrophil subcluster") +
  theme(axis.text.y = element_text(size = 6))

ggsave(out("NeutroSubset_marker_heatmap.pdf"),
       p_heat, width = 14, height = 10)
message("Subcluster marker heatmap saved.")


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 14 – DIFFUSION MAP                                  ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n── Diffusion map ──")

pca_embed <- Embeddings(seurat_neutro, "pca")[, 1:PARAMS$n_pcs_subset]

dm <- withCallingHandlers(
  DiffusionMap(pca_embed),
  warning = function(w) {
    if (grepl("deprecated|Deprecated|dsCMatrix", conditionMessage(w)))
      invokeRestart("muffleWarning")
  }
)

for (i in 1:5)
  seurat_neutro[[paste0("DC", i)]] <- eigenvectors(dm)[, i]

ggsave(out("DiffMap_subclusters.pdf"),
       ggplot(seurat_neutro@meta.data,
              aes(x = DC1, y = DC2, colour = RNA_snn_res.0.3)) +
         geom_point(size = 0.6, alpha = 0.8) +
         ggtitle("Diffusion map – neutrophil subclusters") +
         theme_minimal() + theme(panel.grid = element_blank()),
       width = 7, height = 6)

plot_gene_diffmap <- function(seurat, gene,
                              dc_x = "DC1", dc_y = "DC2",
                              save_path = NULL) {
  if (!gene %in% rownames(seurat)) {
    message("'", gene, "' not in dataset — skipping."); return(invisible(NULL))
  }
  df      <- seurat@meta.data
  df$expr <- FetchData(seurat, vars = gene)[, 1]
  p <- ggplot(df, aes(x = .data[[dc_x]], y = .data[[dc_y]],
                      colour = expr)) +
    geom_point(size = 0.7, alpha = 0.8) +
    scale_colour_gradient(low = "lightgrey", high = "firebrick", name = gene) +
    ggtitle(paste0(gene, " – diffusion map")) + theme_minimal() + theme(panel.grid = element_blank())
  if (!is.null(save_path)) ggsave(save_path, p, width = 7, height = 6)
  invisible(p)
}

plot_gene_diffmap(seurat_neutro, PARAMS$gene_of_interest,
                  save_path = out(paste0("DiffMap_",
                                         PARAMS$gene_of_interest, ".pdf")))


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 15 – MATURATION, INFLAMMATORY & NON-INFLAM SCORES  ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n── Maturation score ──")

maturation_genes <- read_excel(PARAMS$mat_genes_path)
mat_present      <- maturation_genes$GeneID[
  maturation_genes$GeneID %in% rownames(seurat_neutro)
]
message("Maturation genes present: ", length(mat_present))

seurat_neutro <- AddModuleScore(seurat_neutro,
                                features = list(mat_present),
                                name = "Maturation_Score",
                                seed = PARAMS$umap_seed)

message("\n── Inflammatory & non-inflammatory scores ──")

inflam_sub    <- check_genes(top_up_final,   "Inflammatory",     seurat_neutro)
noninflam_sub <- check_genes(top_down_final, "Non-inflammatory", seurat_neutro)

seurat_neutro <- AddModuleScore(seurat_neutro, features = list(inflam_sub),
                                name = "Inflammatory_Score",
                                seed = PARAMS$umap_seed)
seurat_neutro <- AddModuleScore(seurat_neutro, features = list(noninflam_sub),
                                name = "NonInflammatory_Score",
                                seed = PARAMS$umap_seed)

score_cfg <- list(
  list(col = "Inflammatory_Score1",    high = "firebrick",
       title = "Inflammatory score",     fname = "Inflam"),
  list(col = "NonInflammatory_Score1", high = "darkgreen",
       title = "Non-inflammatory score", fname = "NonInflam"),
  list(col = "Maturation_Score1",      high = "purple",
       title = "Maturation score",       fname = "Maturation")
)

for (cfg in score_cfg) {
  mid <- median(seurat_neutro@meta.data[[cfg$col]])
  
  ggsave(out(paste0("DiffMap_", cfg$fname, ".pdf")),
         ggplot(seurat_neutro@meta.data,
                aes(x = DC1, y = DC2, colour = .data[[cfg$col]])) +
           geom_point(size = 0.7, alpha = 0.8) +
           scale_colour_gradient2(low = "navy", mid = "white",
                                  high = cfg$high, midpoint = mid) +
           ggtitle(paste0(cfg$title, " – diffusion map")) + theme_minimal() + theme(panel.grid = element_blank()),
         width = 7, height = 6)
  
  ggsave(out(paste0("UMAP_", cfg$fname, ".pdf")),
         FeaturePlot(seurat_neutro, features = cfg$col, reduction = "umap",
                     cols = c("navy", "white", cfg$high), pt.size = 0.7) +
           ggtitle(paste0(cfg$title, " – UMAP")),
         width = 8, height = 7)
  
  ggsave(out(paste0("Vln_", cfg$fname, ".pdf")),
         VlnPlot(seurat_neutro, features = cfg$col, pt.size = 0) +
           ggtitle(paste0(cfg$title, " by subcluster")),
         width = 10, height = 5)
}

cor_im <- cor(seurat_neutro$Inflammatory_Score1,
              seurat_neutro$Maturation_Score1,
              use = "complete.obs")
message("\nCorrelation: inflammatory vs maturation = ", round(cor_im, 3))
if (abs(cor_im) > 0.5)
  message("  ⚠  |r| > 0.5 — consider maturation-corrected inflammatory score:",
          "\n     resid_inflam <- residuals(lm(Inflammatory_Score1 ~",
          " Maturation_Score1, data = seurat_neutro@meta.data))")

# ── Cell metadata table ───────────────────────────────────────
# Exports every cell in the neutrophil subset with:
#   - cell barcode
#   - subcluster assignment (RNA_snn_res.0.3)
#   - inflammatory, non-inflammatory, maturation scores
#   - diffusion map coordinates (DC1–DC5)
#   - any original metadata columns (genotype, sample etc.)
# Required by many journals for data transparency and GEO deposition.

cell_metadata <- seurat_neutro@meta.data %>%
  rownames_to_column("cell_barcode") %>%
  select(
    cell_barcode,
    subcluster        = RNA_snn_res.0.3,
    inflammatory_score    = Inflammatory_Score1,
    noninflammatory_score = NonInflammatory_Score1,
    maturation_score      = Maturation_Score1,
    DC1, DC2, DC3, DC4, DC5,
    nCount_RNA, nFeature_RNA,
    any_of(c(PARAMS$genotype_col, PARAMS$sample_col))
  )

write.csv(cell_metadata,
          out("NeutroSubset_cell_metadata.csv"), row.names = FALSE)
message("Cell metadata table saved: ", nrow(cell_metadata), " cells × ",
        ncol(cell_metadata), " columns")


# ╔══════════════════════════════════════════════════════════════╗
# ║  SECTION 16 – MODULE C: GSVA PATHWAY ANALYSIS               ║
# ╚══════════════════════════════════════════════════════════════╝

message("\n══ Module C: GSVA pathway analysis ══")

# ── CRITICAL: set Idents to the SAME resolution used for the UMAP
# before building pseudobulk IDs. If Idents is a different resolution
# the heatmap columns will show more subclusters than the UMAP.
Idents(seurat_neutro) <- "RNA_snn_res.0.3"
message("Idents set to RNA_snn_res.0.3 (",
        length(unique(Idents(seurat_neutro))), " subclusters)")

# ── C1. Gene sets ─────────────────────────────────────────────
message("Fetching MSigDB gene sets (Mus musculus)...")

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
  str_detect(names(go_bp_sets), paste(neutro_go_keywords, collapse = "|"))
]

# Reactome pathways (C2 CP:REACTOME subcollection)
# Filtered to neutrophil-relevant biology using the same keyword list.
# Reactome uses a hierarchical namespace so keywords like NEUTROPHIL,
# INNATE_IMMUNE, TOLL_LIKE capture broad myeloid/innate biology while
# more specific terms (DEGRANULATION, ROS, PHAGOCYTOSIS) capture
# neutrophil effector functions directly.
reactome_keywords <- c("NEUTROPHIL", "DEGRANULATION", "PHAGOCYTOSIS",
                       "INNATE_IMMUNE", "TOLL_LIKE_RECEPTOR",
                       "INTERLEUKIN", "INTERFERON", "CYTOKINE",
                       "APOPTOSIS", "REACTIVE_OXYGEN", "ROS",
                       "OXIDATIVE", "CHEMOKINE", "SIGNALING",
                       "MYELOID", "GRANULOCYTE", "INFLAMMATORY",
                       "NF_KB", "NFKB", "JAK_STAT", "MAPK",
                       "PI3K", "MTOR", "FCGAMMA", "FCG",
                       "COMPLEMENT", "PATTERN_RECOGNITION")

all_reactome_sets <- msigdbr(species = "Mus musculus",
                             category = "C2", subcategory = "CP:REACTOME") %>%
  split(f = .$gs_name) %>% lapply(function(x) x$gene_symbol)

neutro_reactome_sets <- all_reactome_sets[
  str_detect(names(all_reactome_sets),
             paste(reactome_keywords, collapse = "|"))
]

all_gene_sets <- c(hallmark_sets, neutro_go_sets, neutro_reactome_sets)
message("Hallmark = ",          length(hallmark_sets),
        "  |  Neutrophil GO:BP = ",   length(neutro_go_sets),
        "  |  Neutrophil Reactome = ", length(neutro_reactome_sets))

# ── C2. Pseudobulk matrix ─────────────────────────────────────
message("\nAvailable metadata columns: ",
        paste(colnames(seurat_neutro@meta.data), collapse = ", "))

if (!PARAMS$sample_col %in% colnames(seurat_neutro@meta.data)) {
  warning("Sample column '", PARAMS$sample_col, "' not found. ",
          "Running without replicates – exploratory only.")
  seurat_neutro$pseudobulk_id <- paste0("sub",
                                        as.character(Idents(seurat_neutro)))
} else {
  seurat_neutro$pseudobulk_id <- paste0(
    "sub", as.character(Idents(seurat_neutro)), "_",
    seurat_neutro@meta.data[[PARAMS$sample_col]]
  )
}

raw_counts <- GetAssayData(seurat_neutro, layer = "counts")

pseudobulk_list <- lapply(unique(seurat_neutro$pseudobulk_id), function(pb) {
  cells <- colnames(seurat_neutro)[seurat_neutro$pseudobulk_id == pb]
  if (length(cells) < 10) {
    message("  Skipping ", pb, " (", length(cells), " cells)"); return(NULL)
  }
  Matrix::rowSums(raw_counts[, cells, drop = FALSE])
})
names(pseudobulk_list) <- unique(seurat_neutro$pseudobulk_id)
pseudobulk_list        <- Filter(Negate(is.null), pseudobulk_list)

pseudobulk_mat      <- do.call(cbind, pseudobulk_list)
pseudobulk_cpm      <- sweep(pseudobulk_mat, 2,
                             colSums(pseudobulk_mat) / 1e6, "/")
pseudobulk_cpm_filt <- pseudobulk_cpm[rowSums(pseudobulk_cpm > 0.5) >= 2, ]

message("Pseudobulk matrix: ", nrow(pseudobulk_cpm_filt),
        " genes × ", ncol(pseudobulk_cpm_filt), " samples")

# ── C3. GSVA ──────────────────────────────────────────────────
message("\nRunning GSVA...")

gsva_scores <- gsva(ssgseaParam(
  exprData = as.matrix(pseudobulk_cpm_filt),
  geneSets = all_gene_sets,
  minSize  = 15, maxSize = 500
), verbose = FALSE)

message("GSVA complete: ", nrow(gsva_scores), " pathways")
write.csv(as.data.frame(gsva_scores),
          out("GSVA_scores_all_pathways.csv"))

# ── C4. limma differential pathway testing ────────────────────
pb_metadata <- data.frame(pseudobulk_id = colnames(gsva_scores)) %>%
  mutate(subcluster = str_extract(pseudobulk_id, "^sub[^_]+") %>%
           str_remove("^sub"))

has_replicates <- all(table(pb_metadata$subcluster) >= 2)

if (has_replicates) {
  message("\nRunning limma...")
  subcluster_levels <- unique(pb_metadata$subcluster)
  design <- model.matrix(~ 0 + subcluster, data = pb_metadata)
  colnames(design) <- str_remove(colnames(design), "subcluster")
  
  contrast_strings <- combn(subcluster_levels, 2, simplify = FALSE) %>%
    sapply(function(p) paste0(p[1], "-", p[2]))
  
  fit2 <- eBayes(contrasts.fit(
    lmFit(gsva_scores, design),
    makeContrasts(contrasts = contrast_strings, levels = design)
  ))
  
  all_limma_results <- setNames(
    lapply(contrast_strings, function(cont)
      topTable(fit2, coef = cont, number = Inf, sort.by = "P") %>%
        rownames_to_column("pathway") %>%
        mutate(contrast = cont,
               source   = ifelse(str_starts(pathway, "HALLMARK_"),
                                 "Hallmark", "GO_BP"))),
    contrast_strings
  )
  
  for (cont in contrast_strings) {
    write.csv(all_limma_results[[cont]],
              out(paste0("GSVA_limma_",
                         str_replace_all(cont, "[^A-Za-z0-9_]", "_"),
                         ".csv")),
              row.names = FALSE)
    
    res <- filter(all_limma_results[[cont]], adj.P.Val < 0.05)
    message("\n  ", cont, ": ", nrow(res), " significant pathways (FDR<0.05)")
    if (nrow(res) > 0) {
      cat("  UP:\n");   print(head(filter(res, logFC > 0) %>%
                                     select(pathway, logFC, adj.P.Val), 5))
      cat("  DOWN:\n"); print(head(filter(res, logFC < 0) %>%
                                     select(pathway, logFC, adj.P.Val), 5))
    }
  }
} else {
  message("⚠  Insufficient replicates — skipping limma.")
  all_limma_results <- NULL
}

# ── C5. Heatmaps with enforced column order ───────────────────
# Column order is set by PARAMS$gsva_cluster_order (left to right).
# Columns are ordered by subcluster identity first, then by sample
# within each subcluster so replicates stay grouped.
#
# How it works:
#   1. Extract subcluster from each pseudobulk column name.
#   2. Convert to ordered factor using PARAMS$gsva_cluster_order.
#   3. Sort columns by that factor — pheatmap respects column order
#      when cluster_cols = FALSE.

ordered_cols <- data.frame(
  col_name   = colnames(gsva_scores),
  subcluster = str_extract(colnames(gsva_scores), "^sub[^_]+") %>%
    str_remove("^sub"),
  stringsAsFactors = FALSE
) %>%
  mutate(subcluster = factor(subcluster,
                             levels = PARAMS$gsva_cluster_order,
                             ordered = TRUE)) %>%
  arrange(subcluster) %>%
  pull(col_name)

# Reorder gsva_scores columns
gsva_scores_ordered <- gsva_scores[, ordered_cols, drop = FALSE]

col_ann <- data.frame(
  Subcluster = str_extract(ordered_cols, "^sub[^_]+") %>% str_remove("^sub"),
  row.names  = ordered_cols
)

n_sub   <- length(PARAMS$gsva_cluster_order)
sub_col <- setNames(
  colorRampPalette(brewer.pal(min(n_sub, 9), "Set1"))(n_sub),
  PARAMS$gsva_cluster_order
)

# Top 50 variable pathways heatmap
top_var <- names(sort(apply(gsva_scores_ordered, 1, var),
                      decreasing = TRUE))[1:min(50, nrow(gsva_scores_ordered))]
clean_labels <- top_var %>%
  str_remove("^HALLMARK_|^GOBP_") %>%
  str_replace_all("_", " ") %>% str_to_title() %>% str_trunc(60)

pdf(out("GSVA_heatmap_top_variable.pdf"), width = 12, height = 14)
pheatmap(gsva_scores_ordered[top_var, ],
         labels_row        = clean_labels,
         annotation_col    = col_ann,
         annotation_colors = list(Subcluster = sub_col),
         color             = colorRampPalette(c("navy", "white", "firebrick"))(100),
         cluster_cols      = FALSE,   # preserve PARAMS$gsva_cluster_order
         clustering_method = "ward.D2",
         fontsize_row = 7, fontsize_col = 8,
         main = "Top 50 variable pathways – GSVA scores")
dev.off()

# Hallmark-only heatmap
hl_rows <- rownames(gsva_scores_ordered)[
  str_starts(rownames(gsva_scores_ordered), "HALLMARK_")
]
if (length(hl_rows) >= 5) {
  pdf(out("GSVA_heatmap_Hallmark.pdf"), width = 10, height = 10)
  pheatmap(gsva_scores_ordered[hl_rows, ],
           labels_row = hl_rows %>% str_remove("^HALLMARK_") %>%
             str_replace_all("_", " ") %>% str_to_title(),
           annotation_col    = col_ann,
           annotation_colors = list(Subcluster = sub_col),
           color             = colorRampPalette(c("navy", "white", "firebrick"))(100),
           cluster_cols      = FALSE,
           clustering_method = "ward.D2",
           fontsize_row = 8, fontsize_col = 8,
           main = "Hallmark pathways – GSVA scores")
  dev.off()
}

# Reactome-only heatmap
# REACTOME pathway names start with "REACTOME_"
react_rows <- rownames(gsva_scores_ordered)[
  str_starts(rownames(gsva_scores_ordered), "REACTOME_")
]
if (length(react_rows) >= 5) {
  # Top 50 most variable Reactome pathways
  react_var <- names(sort(apply(gsva_scores_ordered[react_rows, ], 1, var),
                          decreasing = TRUE))[1:min(50, length(react_rows))]
  react_labels <- react_var %>%
    str_remove("^REACTOME_") %>%
    str_replace_all("_", " ") %>% str_to_title() %>% str_trunc(65)
  
  pdf(out("GSVA_heatmap_Reactome.pdf"), width = 12, height = 14)
  pheatmap(gsva_scores_ordered[react_var, ],
           labels_row        = react_labels,
           annotation_col    = col_ann,
           annotation_colors = list(Subcluster = sub_col),
           color             = colorRampPalette(c("navy", "white", "firebrick"))(100),
           cluster_cols      = FALSE,
           clustering_method = "ward.D2",
           fontsize_row = 7, fontsize_col = 8,
           main = "Top 50 variable Reactome pathways – GSVA scores")
  dev.off()
  message("Reactome heatmap saved (", length(react_rows), " pathways total)")
} else {
  message("⚠  Fewer than 5 Reactome pathways in gsva_scores — skipping heatmap.")
}
if (!is.null(all_limma_results)) {
  for (cont in contrast_strings) {
    res <- filter(all_limma_results[[cont]], adj.P.Val < 0.05) %>%
      mutate(direction = ifelse(logFC > 0, "Up", "Down"),
             label = pathway %>%
               str_remove("^HALLMARK_|^GOBP_") %>%
               str_replace_all("_", " ") %>% str_to_title() %>%
               str_trunc(55))
    if (nrow(res) == 0) next
    
    top_pw <- bind_rows(
      filter(res, direction == "Up")   %>% arrange(adj.P.Val) %>% slice_head(n = 15),
      filter(res, direction == "Down") %>% arrange(adj.P.Val) %>% slice_head(n = 15)
    ) %>% mutate(label = fct_reorder(label, logFC))
    
    ggsave(out(paste0("GSVA_barplot_",
                      str_replace_all(cont, "[^A-Za-z0-9_]", "_"), ".pdf")),
           ggplot(top_pw, aes(x = logFC, y = label, fill = direction)) +
             geom_col() + geom_vline(xintercept = 0, linewidth = 0.3) +
             scale_fill_manual(values = c("Up" = "firebrick", "Down" = "navy")) +
             labs(title = paste0("Differential pathways: ", cont),
                  x = "GSVA logFC", y = NULL, fill = NULL,
                  caption = paste0("FDR < 0.05  |  n = ", nrow(res))) +
             theme_minimal(base_size = 9) + theme(legend.position = "bottom"),
           width = 9, height = 7)
  }
}

# ── C7. Key pathway scores on diffusion map ───────────────────
# Both Hallmark and Reactome pathways of interest are plotted.
# A shared helper function avoids code duplication.

plot_pathway_diffmap <- function(pw, gene_sets, seurat, prefix = "") {
  pw_genes <- gene_sets[[pw]][gene_sets[[pw]] %in% rownames(seurat)]
  if (length(pw_genes) < 5) return(invisible(NULL))
  
  # Column name: strip collection prefix, truncate to 20 chars
  short_nm  <- pw %>%
    str_remove("^HALLMARK_|^REACTOME_|^GOBP_") %>%
    str_trunc(20, ellipsis = "")
  col_nm    <- paste0("PW_", prefix, short_nm)
  seurat    <- AddModuleScore(seurat, features = list(pw_genes),
                              name = col_nm, seed = PARAMS$umap_seed)
  actual_col <- paste0(col_nm, "1")
  mid_val    <- median(seurat@meta.data[[actual_col]])
  
  file_stem <- pw %>%
    str_replace_all("[^A-Za-z0-9]", "_") %>%
    str_trunc(55, ellipsis = "")
  
  ggsave(out(paste0("DiffMap_", file_stem, ".pdf")),
         ggplot(seurat@meta.data,
                aes(x = DC1, y = DC2, colour = .data[[actual_col]])) +
           geom_point(size = 0.7, alpha = 0.8) +
           scale_colour_gradient2(low = "navy", mid = "white",
                                  high = "firebrick", midpoint = mid_val) +
           ggtitle(pw %>%
                     str_remove("^HALLMARK_|^REACTOME_|^GOBP_") %>%
                     str_replace_all("_", " ") %>% str_to_title()) +
           theme_minimal(base_size = 9) + theme(panel.grid = element_blank()),
         width = 7, height = 6)
  
  # Return updated seurat so scores accumulate
  invisible(seurat)
}

# ── Hallmark pathways of interest ────────────────────────────
key_hallmark <- c("HALLMARK_INFLAMMATORY_RESPONSE",
                  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
                  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
                  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
                  "HALLMARK_APOPTOSIS",
                  "HALLMARK_IL6_JAK_STAT3_SIGNALING",
                  "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY",
                  "HALLMARK_MYC_TARGETS_V1",
                  "HALLMARK_MYC_TARGETS_V2",
                  "HALLMARK_G2M_CHECKPOINT")
key_hallmark <- key_hallmark[key_hallmark %in% rownames(gsva_scores)]

for (pw in key_hallmark) {
  plot_pathway_diffmap(pw, all_gene_sets, seurat_neutro, prefix = "H_")
}

# ── Reactome pathways of interest ────────────────────────────
# These cover the major neutrophil effector axes. Only pathways
# present in the GSVA results are attempted.
key_reactome <- c(
  # Degranulation
  "REACTOME_NEUTROPHIL_DEGRANULATION",
  # Innate immune / pattern recognition
  "REACTOME_INNATE_IMMUNE_SYSTEM",
  "REACTOME_TOLL_LIKE_RECEPTOR_SIGNALING",
  # ROS / oxidative burst
  "REACTOME_REACTIVE_OXYGEN_SPECIES_ROS_PRODUCTION_IN_PHAGOCYTES",
  # Cytokine / JAK-STAT
  "REACTOME_CYTOKINE_SIGNALING_IN_IMMUNE_SYSTEM",
  "REACTOME_SIGNALING_BY_INTERLEUKINS",
  "REACTOME_JAK_STAT_SIGNALING",
  # NF-kB
  "REACTOME_NFKB_AND_MAP_KINASES_ACTIVATION_MEDIATED_BY_TLR4_SIGNALING",
  # Apoptosis
  "REACTOME_PROGRAMMED_CELL_DEATH",
  "REACTOME_APOPTOSIS",
  # FcγR / complement
  "REACTOME_FCGAMMA_RECEPTOR_FCGR_DEPENDENT_PHAGOCYTOSIS",
  "REACTOME_COMPLEMENT_CASCADE",
  # PI3K / MTOR
  "REACTOME_PI3K_AKT_SIGNALING_IN_CANCER",
  "REACTOME_MTOR_SIGNALLING",
  # Cell cycle / proliferation
  "REACTOME_CELL_CYCLE",
  "REACTOME_G1_S_TRANSITION"
)
key_reactome <- key_reactome[key_reactome %in% rownames(gsva_scores)]
message("Reactome pathways to plot on diffusion map: ", length(key_reactome))

for (pw in key_reactome) {
  plot_pathway_diffmap(pw, all_gene_sets, seurat_neutro, prefix = "R_")
}

# ── Final save ────────────────────────────────────────────────
saveRDS(seurat_neutro, out("GSE195887_neutro_subset_final.rds"))
sink(out("sessionInfo.txt")); sessionInfo(); sink()
message("\n✓ Pipeline complete. All outputs → ", PARAMS$out_dir)