# ============================================================
# Compare scaled vs unscaled gene-activity label transfer
# (scRNA neutrophil subclusters -> scATAC cells)
#
# Loads the cached post-clustering/post-GeneActivity ATAC object
# (ATAC_labeltransferred.rds) and re-runs FindTransferAnchors +
# TransferData twice from that same checkpoint:
#   (A) UNSCALED - current pipeline (NormalizeData only)
#   (B) SCALED   - Seurat vignette approach (+ ScaleData on activity assay)
#
# Outputs -> D:/GSE195887/outputs/scATAC/label_transfer_compare/
# ============================================================

suppressPackageStartupMessages({
  library(Signac)
  library(Seurat)
  library(ggplot2)
})

NEUTRO_OBJ_PATH <- "D:/GSE195887/outputs/GSE195887_neutro_subset_final.rds"
ATAC_CKPT_PATH  <- "D:/GSE195887/outputs/scATAC/ATAC_labeltransferred.rds"
OUT_DIR         <- "D:/GSE195887/outputs/scATAC/label_transfer_compare"
LSI_DIMS_USE    <- 2:20
INFLAM_CLUSTERS    <- "0"
NONINFLAM_CLUSTERS <- c("1", "2", "3", "4", "5")

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
out <- function(...) file.path(OUT_DIR, ...)

message("Loading checkpoint objects ...")
seurat_neutro <- readRDS(NEUTRO_OBJ_PATH)
seurat_neutro <- NormalizeData(seurat_neutro)
atac_ckpt     <- readRDS(ATAC_CKPT_PATH)   # already has GeneActivity "RNA" assay, normalised

run_transfer <- function(atac_obj, do_scale, label) {
  message("\n-- Running transfer: ", label, " (ScaleData=", do_scale, ") --")

  if (do_scale) {
    DefaultAssay(atac_obj) <- "RNA"
    atac_obj <- ScaleData(atac_obj, features = rownames(atac_obj[["RNA"]]))
  }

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
    dims             = LSI_DIMS_USE
  )

  atac_obj <- AddMetaData(atac_obj, metadata = predicted_labels)

  message("Prediction score summary (", label, "):")
  print(summary(atac_obj$prediction.score.max))

  ggsave(out(paste0("UMAP_predicted_neutro_subclusters_", label, ".pdf")),
         DimPlot(atac_obj, group.by = "predicted.id",
                 reduction = "umap", label = TRUE, pt.size = 0.3) +
           ggtitle(paste0("Predicted neutrophil subclusters (", label, ")")),
         width = 8, height = 7)

  ggsave(out(paste0("UMAP_label_transfer_confidence_", label, ".pdf")),
         FeaturePlot(atac_obj, features = "prediction.score.max",
                     reduction = "umap",
                     cols = c("lightgrey", "firebrick"), pt.size = 0.3) +
           ggtitle(paste0("Label transfer confidence (", label, ")")),
         width = 8, height = 7)

  atac_obj$neutro_state <- dplyr::case_when(
    atac_obj$predicted.id %in% INFLAM_CLUSTERS &
      atac_obj$prediction.score.max >= 0.5    ~ "Neutro_inflammatory",
    atac_obj$predicted.id %in% NONINFLAM_CLUSTERS &
      atac_obj$prediction.score.max >= 0.5    ~ "Neutro_noninflammatory",
    TRUE ~ "Other"
  )
  message("Neutro_state table (", label, "):")
  print(table(atac_obj$neutro_state))

  data.frame(
    cell            = colnames(atac_obj),
    predicted_id    = atac_obj$predicted.id,
    prediction_score = atac_obj$prediction.score.max,
    neutro_state    = atac_obj$neutro_state,
    condition       = label
  )
}

res_unscaled <- run_transfer(atac_ckpt, do_scale = FALSE, label = "unscaled")
res_scaled   <- run_transfer(atac_ckpt, do_scale = TRUE,  label = "scaled")

# ── Direct comparison ─────────────────────────────────────────
cmp <- merge(res_unscaled, res_scaled, by = "cell",
             suffixes = c("_unscaled", "_scaled"))
cmp$same_label <- cmp$predicted_id_unscaled == cmp$predicted_id_scaled

write.csv(cmp, out("scaled_vs_unscaled_comparison.csv"), row.names = FALSE)

message("\n=== SUMMARY ===")
message("Cells with identical predicted label (scaled vs unscaled): ",
        sum(cmp$same_label), " / ", nrow(cmp),
        " (", round(100 * mean(cmp$same_label), 1), "%)")
message("Mean |prediction score difference|: ",
        round(mean(abs(cmp$prediction_score_unscaled - cmp$prediction_score_scaled)), 4))

ggsave(out("prediction_score_scatter_scaled_vs_unscaled.pdf"),
       ggplot(cmp, aes(x = prediction_score_unscaled, y = prediction_score_scaled,
                        colour = same_label)) +
         geom_point(alpha = 0.5, size = 0.8) +
         geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
         labs(title = "Prediction score: scaled vs unscaled gene-activity assay",
              x = "Prediction score (unscaled)", y = "Prediction score (scaled)",
              colour = "Same label") +
         theme_minimal(base_size = 11),
       width = 7, height = 6)

message("\nOutputs written to: ", OUT_DIR)
