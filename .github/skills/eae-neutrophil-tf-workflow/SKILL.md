---
name: eae-neutrophil-tf-workflow
description: 'Multi-omic neutrophil trajectory + TF perturbation analysis workflow for GSE195887-style datasets (scRNA-seq + scATAC-seq). USE FOR: identifying a cell subtype from a larger scRNA-seq dataset via marker/signature scoring; subclustering with diffusion-map trajectory inference; integrating scRNA differential expression, SCENIC regulon activity, and scATAC motif enrichment into a tiered TF candidate list; building a CellOracle base GRN from scATAC data (Cicero + TSS linking + motif scan); running per-TF in silico knockout simulations with CellOracle and visualizing perturbation score + Markov trajectory density. DO NOT USE FOR: generic single-assay scRNA clustering with no trajectory/perturbation component; datasets already using SCENIC+ (this skill documents classic pySCENIC + separate scATAC, not a joint eRegulon model).'
---

# EAE Neutrophil TF Workflow

Reference methodology for tracing a cell population from a mixed scRNA-seq dataset
through subclustering, multi-omic TF evidence integration, and CellOracle-based
*in silico* TF knockout simulation. Based on the GSE195887 mouse EAE spleen
neutrophil analysis (see `README.md` in this repo for the full worked example).

## When to apply this skill

Use this when the task involves **all** of:
1. A scRNA-seq dataset containing a target cell population mixed with others
2. A desire to define a trajectory/pseudotime axis within that population
3. Combining RNA + regulon (SCENIC) + chromatin (scATAC) evidence to shortlist TFs
4. Simulating TF knockouts along that trajectory (CellOracle)

## Stage-by-stage recipe

### 1. Identify the target population
- Derive a signature gene list from an **external reference** (e.g. bulk RNA-seq of
  the sorted population): filter by significance + fold-change, then rank by
  specificity and/or expression level; take top N up/down genes.
- Score every cell with `Seurat::AddModuleScore()` using that signature.
- Call cells (and/or whole clusters) above a chosen score threshold — pick the
  threshold by inspecting the score distribution per existing cluster, not
  arbitrarily.

### 2. Subcluster + trajectory
- Re-normalise/re-scale/re-PCA on the isolated subpopulation only (do not reuse the
  full-dataset PCA).
- Use a **diffusion map** (e.g. `destiny::DiffusionMap`) rather than only UMAP when
  a continuous trajectory is expected — UMAP can distort trajectory topology.
- Anchor the trajectory direction biologically (e.g. proliferative markers = root,
  terminal effector markers = end), don't assume an arbitrary root.
- Drop clusters with too few cells (e.g. <100) from downstream DE/trajectory work.

### 3. Module scores for context (lightweight, not GSVA)
- For quick per-cell pathway/state scores (inflammatory score, Hallmark gene sets,
  etc.), use `AddModuleScore()` directly — fast, per-cell, good for diffusion-map
  overlays.
- Reserve full **GSVA/ssGSEA** (pseudobulk, `limma` differential testing) for a
  separate, more exploratory pathway-enrichment pass — don't conflate the two; they
  answer different questions (per-cell visualization vs. rigorous pseudobulk stats).

### 4. Three-assay TF evidence integration
Build **independent** assay evidence, then combine — don't let one assay's
threshold choices bias another:
- **scRNA DE**: pairwise Wilcoxon per cluster-vs-rest comparison; a gene is
  "cluster-specific" only if significant vs. *all* other clusters.
- **SCENIC** (classic pySCENIC: GRNBoost2 → RcisTarget → AUCell): per-cluster mean
  regulon activity, same pairwise comparisons as RNA.
- **scATAC**: label-transfer cluster identities from RNA (see §5), then run
  differential accessibility + chromVAR/motif enrichment per cluster.
- **Tier** = count of assays agreeing on the same cluster per TF (3/3 = tier 1,
  2/3 = tier 2, 1/3 = tier 3 — usually excluded downstream). Break cluster-identity
  ties by a documented biological priority order, not alphabetically/randomly.
- Keep any correlation-based metrics (e.g. trajectory-component correlation)
  **descriptive only** — do not fold them into the tier score unless explicitly
  intended as a ranking criterion.

### 5. scRNA → scATAC label transfer (unpaired datasets)
When scRNA and scATAC come from **different cells** (not multiome):
1. `Signac::GeneActivity()` → pseudo-expression assay from chromatin accessibility
2. `FindTransferAnchors(reduction = "cca", reference.assay = "RNA", query.assay = "RNA")`
   — CCA captures cross-modality shared structure better than PCA projection
3. `TransferData(weight.reduction = atac[["lsi"]], dims = 2:N)` — weight by the
   ATAC object's **own** LSI structure (excluding LSI dim 1, which usually
   correlates with sequencing depth), not the RNA's PCA
4. Threshold `prediction.score.max` (commonly ≥0.5) before trusting any transferred
   label downstream
5. **No ground-truth validation is possible** for unpaired data — don't attempt the
   accuracy-check / co-embedding steps from paired-multiome tutorials; they require
   cell-matched labels that don't exist here
6. If uncertain whether an extra `ScaleData()` step before anchor-finding matters:
   test it empirically on a cached checkpoint object rather than assuming — CCA
   anchor-finding re-scales internally, so it is often a no-op (verified in this
   project: 100% identical predictions, 0 score difference).

### 6. CellOracle base GRN from scATAC
1. **Cicero** co-accessibility on binarized peaks (monocle3 CDS + LSI + UMAP)
2. Link peaks to genes via **TSS proximity overlap**, filtered to a co-accessibility
   threshold (e.g. ≥0.8)
3. Intersect with a **pre-built motif-scanned promoter base GRN** (CellOracle ships
   one per genome) filtered to only ATAC-accessible genes
4. Output is a `source` (TF) → `target` (gene) → `weight` edge list — this defines
   **topology only**; it does not carry regulatory strength.

### 7. CellOracle fitting + KO simulation
- Fit the GRN with `oracle.fit()` using RNA expression — **this is where edge
  weights/strength come from**, not the base GRN file.
- Force-include your tiered TF shortlist in the HVG set so none get dropped before
  fitting.
- Per TF: `simulate_shift(perturb_condition={TF: 0.0})` → `estimate_transition_prob()`
  → `calculate_embedding_shift()` → grid density mask → Markov random walk.
- If you need a **per-cluster** perturbation score, note that CellOracle's
  `inner_product` is grid-point-level only — map valid grid points to their nearest
  real cell (e.g. `sklearn.neighbors.NearestNeighbors(n_neighbors=1)`) to get
  per-cluster/per-cell summaries.
- If comparing Markov density from multiple starting populations, don't rely on
  `prepare_markov_simulation()`'s default (uniform sampling across the whole
  embedding) — subset the starting cell indices to the population of interest
  before running the simulation.
- Make batch loops **resumable** (check for existing output files before
  recomputing) — CellOracle fitting and per-TF simulation are expensive, and
  production runs over dozens of TFs will hit interruptions (disk space, crashes).

## Common pitfalls (from this project's experience)

- **Cluster-label dtype mismatches**: a `cluster` column read from CSV may come
  back as `int` in one context and `str` in another (e.g. after `.astype(str)`
  upstream vs. not). Always normalise with `.astype(str)` before filtering/joining
  on cluster labels — a silent int-vs-str mismatch will produce an empty filtered
  result with no error.
- **`imputed_count` is not raw expression** — it's kNN-smoothed expression used
  internally by CellOracle for GRN fitting. Label any figure using it as "imputed",
  not "measured" expression.
- **SCENIC vs SCENIC+**: if the codebase imports `arboreto`, `pyscenic.prune`,
  `pyscenic.aucell` — that's classic pySCENIC (RNA-only). SCENIC+ requires
  `scenicplus`/`pycistopic`/`pycistarget` and jointly models RNA+ATAC through
  eRegulons — don't assume one implies the other.
