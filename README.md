# EAE Neutrophil *In Silico* TF Perturbation Workflow

Analysis pipeline for GSE195887 (mouse EAE spleen scRNA-seq + scATAC-seq), tracing
neutrophil identification through to *in silico* transcription factor knockout
simulation with [CellOracle](https://morris-lab.github.io/CellOracle.documentation/).

This repo documents the **methodology and scripts**, not the raw/processed data
(count matrices, Seurat/AnnData objects, fitted models are excluded — see
`.gitignore`). Paths in the scripts are absolute to the original analysis
environment (`D:/GSE195887/...`) and will need adjusting to reproduce elsewhere.

## Pipeline overview

```mermaid
flowchart TD
    A[Raw 10x scRNA-seq\nGSE195887_matrix.mtx] --> B[Stage 1\nQC, clustering, neutrophil ID,\nsubclustering, diffusion map,\ninflammatory/Hallmark module scores]
    B --> C[Stage 2\nscRNA differential expression\nTF candidates per cluster]
    C --> D[Stage 3\nSCENIC regulon analysis\npySCENIC to R integration]
    B --> E[Stage 4\nscATAC-seq QC, clustering,\nlabel transfer, motif enrichment]
    D --> F[Stage 5\nTF integration + tiering\n3-assay evidence synthesis]
    E --> F
    E --> G[Stage 6\nCellOracle base GRN\nCicero + TSS + motif scan]
    F --> H[Stage 7\nCellOracle fitting +\nKO simulation loop]
    G --> H
    H --> I[47 TF knockout figures +\nsummary perturbation scatter]
```

## Stages

### Stage 1 — QC, neutrophil identification, subclustering, module scores
**Script:** [`scripts/01_qc_neutrophil_id_subclustering/Test v2 clusterthresh.R`](scripts/01_qc_neutrophil_id_subclustering/Test%20v2%20clusterthresh.R)

- Seurat QC: `200 < nFeature_RNA < 6000`, `nCount_RNA > 500`; `LogNormalize`; PCA (50 PCs); clustering at multiple resolutions; UMAP
- **Neutrophil identification**: a 50-gene identity signature derived from an external bulk neutrophil DE reference (`padj<0.05`, `|log2FC|>1`, top genes by specificity/expression), scored per cell with `AddModuleScore()`. Clusters with mean score ≥ 1.5 and cells scoring ≥ 1.42 are called neutrophils.
- **Subclustering**: neutrophil cells re-normalised, re-scaled, PCA (8 PCs), diffusion map (`destiny`, k=30, 15 components) → DC1–DC3. Clusters at resolution 0.3 define the trajectory **C3 (proliferative root) → C2 → C1 → C0 (inflammatory terminal)**; C4/C5 excluded (<100 cells).
- **Inflammatory / non-inflammatory module scores**: `AddModuleScore()` on curated inflammatory/non-inflammatory gene lists (not GSVA) — plotted on UMAP/diffusion map/violin per cluster.
- **Hallmark pathway scores on diffusion map**: 10 selected MSigDB Hallmark gene sets (`INFLAMMATORY_RESPONSE`, `TNFA_SIGNALING_VIA_NFKB`, `INTERFERON_GAMMA_RESPONSE`, `OXIDATIVE_PHOSPHORYLATION`, `APOPTOSIS`, `IL6_JAK_STAT3_SIGNALING`, `REACTIVE_OXYGEN_SPECIES_PATHWAY`, `MYC_TARGETS_V1`, `G2M_CHECKPOINT`, `E2F_TARGETS`), each scored per-cell with `AddModuleScore()` and plotted on DC1 vs DC2 (`DiffMap_{pathway}.pdf`).
  - *Note:* the full pseudobulk **GSVA** scoring (Hallmark + GO:BP + Reactome ssGSEA, heatmaps, limma differential pathway testing) is a separate, more exploratory analysis and is **out of scope** for this write-up.

**Output:** `GSE195887_full_processed.rds`, `GSE195887_neutro_subset_final.rds` (cluster labels, DC1–3, UMAP, module scores)

---

### Stage 2 — scRNA differential expression → TF candidates
**Script:** [`scripts/02_scrna_de_tf_candidates/Scrna_depth.R`](scripts/02_scrna_de_tf_candidates/Scrna_depth.R)

- Loads the existing neutrophil subset (does not rerun QC/subclustering).
- Pairwise Wilcoxon DE across all 6 cluster comparisons (`min.pct=0.10`, `logfc.threshold=0.25`, `padj<0.05`).
- A gene is **cluster-specific** if significantly higher vs. all 3 other clusters.
- Cross-referenced against a mouse TF list (`allTFs_mgi.txt`) → `TF_candidates_from_DE.csv` (boolean `C0_specific … C3_specific` flags).

---

### Stage 3 — SCENIC regulon analysis
**Scripts:** [`scripts/03_scenic/pySCENIC_neutrophil.py`](scripts/03_scenic/pySCENIC_neutrophil.py) → [`scripts/03_scenic/Scenic_depth.R`](scripts/03_scenic/Scenic_depth.R)

Classic **pySCENIC** (RNA-only) was used — *not* SCENIC+ (no `scenicplus`/`pycistopic`/`pycistarget` anywhere in this codebase):
1. `grnboost2()` — TF–target co-expression network
2. `modules_from_adjacencies()` + `prune2df()` (RcisTarget, two mm10 motif-ranking databases) — motif-pruned regulons
3. `aucell()` — per-cell regulon activity

In R: per-cluster mean regulon activity, pairwise Wilcoxon (`lfc>0.5`, `padj<0.05`) → cluster-specific regulons → `TF_combined_evidence.csv`. DC2 correlation (`regulon_DC2_correlation.csv`) is computed for descriptive context only — **not** used in TF tiering.

---

### Stage 4 — scATAC-seq QC, label transfer, motif enrichment
**Scripts:** [`scripts/04_scatac/Scatac scenic pipeline.R`](scripts/04_scatac/Scatac%20scenic%20pipeline.R) → [`scripts/04_scatac/scATAC_depth.R`](scripts/04_scatac/scATAC_depth.R)

- Signac QC (FRIP, TSS enrichment, nucleosome signal), TF-IDF + LSI (dims 2–20, dim 1 excluded as a depth/sequencing-depth artifact), clustering, UMAP.
- **Label transfer from scRNA → scATAC** (GSE195887's scRNA and scATAC are *separate, unpaired* experiments — not 10x multiome):
  1. `GeneActivity()` — gene-body + promoter accessibility summarised into a pseudo-expression `"RNA"` assay
  2. `FindTransferAnchors(reduction="cca")` — reference = neutrophil scRNA subset, query = ATAC gene-activity assay, features = scRNA `VariableFeatures`
  3. `TransferData(weight.reduction = atac[["lsi"]], dims = 2:20)` — per-cell `predicted.id` + `prediction.score.max`
  4. Cells confidently assigned (`prediction.score.max ≥ 0.5`) to inflammatory (C0) vs non-inflammatory (C1–C5) states
  - **Verified:** we tested adding an explicit `ScaleData()` on the gene-activity assay before anchor-finding (as the Seurat vignette does) — see `scripts/supplementary/compare_scaled_label_transfer.R`. Result: **100% identical predicted labels**, mean prediction-score difference = 0. `FindTransferAnchors(reduction="cca")` re-centers/scales internally, so this is a confirmed non-issue, not an unresolved deviation.
  - No ground-truth accuracy validation / co-embedding step was performed, since (unlike the vignette's multiome demo dataset) there are no cell-matched RNA+ATAC labels to validate against.
- Differential accessibility per cluster (`FindMarkers`, LR test, `nCount_peaks` latent var) → peaks annotated to nearest genes.
- **chromVAR** motif enrichment (JASPAR2020) per cluster → `TF_triple_evidence.csv`.

---

### Stage 5 — TF integration & tiering
**Script:** [`scripts/05_tf_integration/TF_trajectory_depth.R`](scripts/05_tf_integration/TF_trajectory_depth.R)

Combines **three independent assays** per TF per cluster:

| Assay | Evidence |
|---|---|
| scRNA DE | cluster-specific differential expression |
| SCENIC | cluster-specific regulon activity |
| scATAC | cluster-specific motif enrichment |

- `n_assays_C{0-3}` = count of assays agreeing on that cluster (0–3)
- `cluster_assignment` = cluster with the highest assay count (ties broken **C0 > C3 > C1 > C2**)
- **Tier** = `max_assays` (1 = all 3 assays agree, 2 = 2 of 3, 3 = single assay — excluded downstream)
- DC2 correlation retained as descriptive context only, never used for tiering

**⚠ Important:** the 47 TFs fed into CellOracle were **not** chosen by CellOracle itself — they came entirely from this upstream multi-omic tiering (`TF_list_full_summary.csv`, filtered to tier ∈ {1, 2}). CellOracle's role is purely the downstream KO simulation.

---

### Stage 6 — CellOracle base GRN (scATAC-derived)
**Scripts:** [`scripts/06_celloracle_basegrn/Cicero_baseGRN.R`](scripts/06_celloracle_basegrn/Cicero_baseGRN.R) → [`TSS_annotation.py`](scripts/06_celloracle_basegrn/TSS_annotation.py) → [`Motif_scan.py`](scripts/06_celloracle_basegrn/Motif_scan.py)

1. **Cicero** co-accessibility network from binarized ATAC peaks (monocle3 CDS, LSI, k=50 cell aggregation) → `Peak1, Peak2, coaccess`
2. **TSS annotation**: peak↔gene linking by genomic overlap with CellOracle's bundled mm10 TSS BED, filtered to `coaccess ≥ 0.8`
3. **Motif scan**: CellOracle's pre-built mm10 promoter base GRN (`gimme.vertebrate.v5.0`, FPR=0.02) filtered to ATAC-accessible genes → long-format edge list

**Output:** `base_GRN_atac.csv` (`source` = TF, `target` = gene, `weight` = motif evidence) — this defines *which* TF→gene edges can exist; **edge weights/strength come from scRNA regression in Stage 7**, not from this file directly.

---

### Stage 7 — CellOracle fitting & KO simulation
**Scripts:** [`CellOracle_export_depth.R`](scripts/07_celloracle_ko_simulation/CellOracle_export_depth.R) → [`CellOracle_depth.py`](scripts/07_celloracle_ko_simulation/CellOracle_depth.py) → [`run_KO_figure.py`](scripts/07_celloracle_ko_simulation/run_KO_figure.py) → [`run_all_TFs.py`](scripts/07_celloracle_ko_simulation/run_all_TFs.py) / [`run_all_markov.py`](scripts/07_celloracle_ko_simulation/run_all_markov.py)

1. **Export**: counts, metadata, DC/UMAP coordinates, tiered TF list exported from the Seurat object for CellOracle (AnnData).
2. **GRN fitting**: HVG selection (top 3000, force-including all tier 1/2 TFs) + `import_TF_data(base_GRN_atac.csv)` + `oracle.fit()` — **this is where scRNA-seq expression determines the regression-weighted edge strengths** on top of the ATAC-derived topology.
3. **Per-TF KO loop** (tier 1/2 TFs only, resumable):
   - `simulate_shift(perturb_condition={TF: 0.0})` — zero out the TF, propagate through the GRN (`n_propagation=3`)
   - `estimate_transition_prob()` + `calculate_embedding_shift()` → perturbation vector field on the **R-derived diffusion map embedding** (substituted in place of CellOracle's own UMAP, for consistency with the rest of the project)
   - `calculate_p_mass()` / `calculate_mass_filter()` → grid density masking
   - Markov random-walk simulation (`n_steps=200`, CellOracle tutorial default) seeded separately from **C1, C2, and C3** to compare endpoint density by starting population
   - Per-cluster mean perturbation score via nearest-cell mapping of grid points (not natively supported by CellOracle)
4. **Outputs per TF**: `KO_{TF}_final.pdf` (3-panel: log1p imputed expression | perturbation score + flow | Markov density from C3), `KO_{TF}_markov_by_cluster.pdf` (C1/C2/C3 comparison), `ps_summary/KO_{TF}_ps_cluster.csv`
5. **Summary**: `summary_perturbation_scatter.pdf` — mean PS in C0 vs C3 across all 47 TFs, coloured by tier

**Key simulation parameters:** `N_PROPAGATION=3`, `N_NEIGHBORS_TP=40`, `SAMPLED_FRAC=0.5`, `SIGMA_CORR=0.05`, `N_GRID=40`, `SMOOTH=0.8`, `N_NEIGHBORS_PM=200`, `MIN_MASS=2400`, `MARKOV_N_STEPS=200`, `MARKOV_N_DUP=5`

---

## Deviations from standard CellOracle/Seurat tutorials

| Deviation | Reason |
|---|---|
| R-derived diffusion map embedding substituted for CellOracle's own UMAP | Consistency with the rest of the project's trajectory analyses |
| Pseudotime root = centroid of cluster 3 (not auto-selected) | C3 already established as the biological proliferative root elsewhere in the project |
| Manual matplotlib expression panel instead of `sc.pl.embedding()` | Needed to match a specific reference figure style |
| Grid→nearest-cell mapping for per-cluster perturbation scores | `inner_product` is only computed per grid point natively; no per-cluster summary exists without this |
| Markov simulation split by starting cluster (C1/C2/C3) | Default `prepare_markov_simulation()` samples uniformly across the whole embedding regardless of start population |
| No `ScaleData()` on the ATAC gene-activity assay before `FindTransferAnchors` | **Verified to make no difference** (see Stage 4) — CCA anchor-finding re-scales internally |
| No label-transfer ground-truth validation / co-embedding | Dataset is not multiome — no cell-matched ground truth exists to validate against |

## Repository layout

```
workflow_writeup/
├── README.md
├── .gitignore
├── .github/skills/eae-neutrophil-tf-workflow/SKILL.md
└── scripts/
    ├── 01_qc_neutrophil_id_subclustering/
    ├── 02_scrna_de_tf_candidates/
    ├── 03_scenic/
    ├── 04_scatac/
    ├── 05_tf_integration/
    ├── 06_celloracle_basegrn/
    ├── 07_celloracle_ko_simulation/
    └── supplementary/   (TF trajectory/transition/landscape visualizations,
                           scaled-vs-unscaled label transfer test)
```
