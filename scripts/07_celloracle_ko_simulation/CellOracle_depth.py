"""
CellOracle_depth.py — ATAC-derived base GRN perturbation pipeline
GSE195887 EAE Mouse Spleen Neutrophils

Pipeline position:
    1. Cicero_baseGRN.R      → all_peaks.csv + cicero_connections.csv
    2. TSS_annotation.py     → cicero_peak_gene_links.csv
    3. Motif_scan.py         → base_GRN_atac.csv
    4. CellOracle_depth.py   [HERE]

Base GRN:
    base_GRN_atac.csv (source=TF, target=gene, weight)
    Built from CellOracle pre-built mm10 promoter GRN filtered to
    Cicero-accessible genes.

TF list:
    CellOracle_TF_input_depth.csv — columns include 'gene', 'tier', 'DC2_cor'
    Full loop uses tier <= 2 TFs.

Pseudotime:
    DPT (diffusion pseudotime) from DC embedding.
    Root cell = medoid of cluster 3 in DC1/DC2 space.

Run modes:
    TEST_MODE = True   → single TF (TEST_TF), full diagnostics, param tuning
    TEST_MODE = False  → full tier-1/2 TF loop

Run in celloracle_env:
    D:\\GSE195887\\celloracle_env\\Scripts\\activate
    python CellOracle_depth.py
"""

import os
import sys
import pickle
import warnings
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.cm as _cm
from scipy.io import mmread
from scipy.sparse import csr_matrix
from scipy.spatial import ConvexHull
from sklearn.neighbors import NearestNeighbors as _NNB
import celloracle as co
from celloracle.applications import Gradient_calculator


# ═══════════════════════════════════════════════════════════════════════
# PARAMETERS — edit these before each run
# ═══════════════════════════════════════════════════════════════════════

# ── Run mode ────────────────────────────────────────────────────────────
TEST_MODE = True          # True = single TF diagnostic; False = full loop
TEST_TF   = "Cebpe"      # TF to run in test mode

# ── Paths ────────────────────────────────────────────────────────────────
DATA_DIR      = r"D:\GSE195887\outputs\CellOracle"
BASE_GRN_CSV  = r"D:\GSE195887\outputs\depth_analysis\CellOracle\baseGRN\base_GRN_atac.csv"
TF_LIST_CSV   = r"D:\GSE195887\outputs\depth_analysis\CellOracle\CellOracle_TF_input_depth.csv"
OUT_DIR       = r"D:\GSE195887\outputs\depth_analysis\CellOracle\results"
ORACLE_PKL    = os.path.join(OUT_DIR, "oracle_fitted_atac.pkl")
LINKS_PKL     = os.path.join(OUT_DIR, "links_atac.pkl")

os.makedirs(OUT_DIR, exist_ok=True)

# ── Simulation parameters (tune after inspecting test run) ───────────────
N_PROPAGATION   = 3       # GRN signal propagation steps
N_NEIGHBORS_TP  = 40      # n_neighbors for estimate_transition_prob
SAMPLED_FRAC    = 0.5     # sampled_fraction for estimate_transition_prob
SIGMA_CORR      = 0.05    # kernel bandwidth for calculate_embedding_shift

# ── Vector field / mass parameters (tune via suggest_mass_thresholds) ───
N_GRID          = 40      # grid resolution for p_mass calculation
SMOOTH          = 0.8     # smoothing for p_mass calculation
N_NEIGHBORS_PM  = 200     # n_neighbors for p_mass calculation
MIN_MASS        = 2400.0  # ← locked: scale=10, min_mass=2400

# ── Arrow scale for vector field panels ─────────────────────────────────
# Multiplicative factor on arrow length. 1.0 = auto-scaled; smaller = shorter.
# Oracle plot_simulation_flow_on_grid scale (higher = shorter arrows).
# Locked at 10 after visual comparison.
SCALE_SIMULATION = 10

# ── Grid arrow parameters ─────────────────────────────────────────────────
GRID_SMOOTH     = 0.5
GRID_STEPS      = (20, 20)
GRID_N_NBRS     = 50

# ── Markov chain parameters ───────────────────────────────────────────────
MARKOV_N_STEPS  = 200
MARKOV_N_DUP    = 5

# ── GRN fitting parameters ────────────────────────────────────────────────
GRN_ALPHA        = 10
FILTER_P         = 0.001
FILTER_THRESHOLD = 5000

# ── Rebuild flag — set True if base GRN or TF gene set changes ───────────
REBUILD_ORACLE   = False  # Cached oracle/links exist — reload them


# ═══════════════════════════════════════════════════════════════════════
# HELPERS
# ═══════════════════════════════════════════════════════════════════════

def _cell_mask(xy_cells, grid_pts, expand=0.03, min_count=3):
    try:
        hull = ConvexHull(xy_cells)
        cx, cy = xy_cells[:, 0].mean(), xy_cells[:, 1].mean()
        verts = xy_cells[hull.vertices]
        exp = verts + expand * (verts - np.array([cx, cy]))
        hull2 = ConvexHull(exp)
        pts_h = np.hstack([grid_pts, np.ones((len(grid_pts), 1))])
        hull_in = np.all(pts_h @ hull2.equations.T <= 0, axis=1)
    except Exception:
        hull_in = np.ones(len(grid_pts), dtype=bool)
    r = min(xy_cells[:, 0].ptp(), xy_cells[:, 1].ptp()) * 0.035
    ct = np.array([len(v) for v in
                   _NNB(radius=r, n_jobs=1).fit(xy_cells)
                   .radius_neighbors(grid_pts, return_distance=False)])
    return hull_in & (ct >= min_count)


def _expr_panel(ax, xy, expr, title):
    vmax = max(float(np.percentile(expr, 99)), 1e-6)
    ax.scatter(xy[:, 0], xy[:, 1], c="#e0e0e0", s=3, lw=0, zorder=1, rasterized=True)
    sc_ = ax.scatter(xy[:, 0], xy[:, 1], c=expr, s=4, cmap="Reds",
                     linewidths=0, rasterized=True, vmin=0, vmax=vmax, zorder=2,
                     alpha=np.clip(expr / max(vmax, 1e-9), 0.05, 1.0))
    plt.colorbar(sc_, ax=ax, shrink=0.7, label="log1p expr")
    ax.set_title(title, fontsize=9); ax.axis("off")


def _pseudotime_panel(ax, xy, pt, pt_grid_pts, pt_grad_unit, gmask, title,
                      scale_sim=1.0):
    """Show DPT pseudotime scatter + unperturbed gradient arrows.
    scale_sim: multiplicative factor on arrow length (0.1 = 10× shorter)."""
    sc_ = ax.scatter(xy[:, 0], xy[:, 1], c=pt, cmap="viridis",
                     s=4, lw=0, rasterized=True, zorder=1)
    plt.colorbar(sc_, ax=ax, shrink=0.7, label="DPT pseudotime")
    if pt_grid_pts is not None and pt_grad_unit is not None and gmask is not None:
        _gv = pt_grad_unit
        diag = np.linalg.norm(xy.max(0) - xy.min(0))
        nrm  = np.linalg.norm(_gv[gmask], axis=1)
        p90  = np.percentile(nrm[nrm > 1e-9], 90) if (nrm > 1e-9).any() else 1.0
        # Divide by scale_sim so that smaller scale_sim → longer arrows
        # (scale_sim=0.1 makes arrows 10× shorter by raising quiver scale 10×)
        sc_  = (p90 / (diag * 0.04)) / max(scale_sim, 1e-6) if p90 > 0 else 1.0
        ax.quiver(pt_grid_pts[gmask, 0], pt_grid_pts[gmask, 1],
                  _gv[gmask, 0], _gv[gmask, 1],
                  scale=sc_, scale_units="xy", width=0.006,
                  color="black", alpha=0.80, zorder=2)
    ax.set_title(title, fontsize=9); ax.axis("off")


def _score_panel(ax, xy, delta, pt_grad_unit, title):
    """Cosine similarity between δ-embedding and DPT gradient on 35×35 grid."""
    if pt_grad_unit is None or delta is None or delta.shape[1] < 2:
        ax.scatter(xy[:, 0], xy[:, 1], c="#cccccc", s=2, lw=0, rasterized=True)
        ax.set_title(title, fontsize=9); ax.axis("off"); return
    _d2 = delta[:, :2]
    _pg = pt_grad_unit[:, :2]
    _dn = _d2 / (np.linalg.norm(_d2, axis=1, keepdims=True) + 1e-10)
    _gn = _pg / (np.linalg.norm(_pg, axis=1, keepdims=True) + 1e-10)
    signed = (_dn * _gn).sum(1)
    x0, x1 = xy[:, 0].min(), xy[:, 0].max()
    y0, y1 = xy[:, 1].min(), xy[:, 1].max()
    gxx, gyy = np.meshgrid(np.linspace(x0, x1, 35), np.linspace(y0, y1, 35))
    gpts = np.column_stack([gxx.ravel(), gyy.ravel()])
    _, gi = _NNB(n_neighbors=15, n_jobs=1).fit(xy).kneighbors(gpts)
    gs   = np.array([signed[gi[k]].mean() for k in range(len(gpts))])
    gmsk = _cell_mask(xy, gpts)
    sc_ = ax.scatter(gpts[gmsk, 0], gpts[gmsk, 1], c=gs[gmsk],
                     s=52, cmap="PiYG", vmin=-1.0, vmax=1.0,
                     linewidths=0, zorder=2, rasterized=True)
    plt.colorbar(sc_, ax=ax, shrink=0.7, label="cosine sim (δ̂·∇̂τ)")
    ax.set_title(title, fontsize=9); ax.axis("off")


def _pert_vf_panel(ax, xy_all, flow_grid, flow, total_p_mass,
                   cluster_col_arr, title, scale_sim=1.0):
    """Panel 3: cluster-coloured scatter + post-KO simulation grid arrows."""
    ax.scatter(xy_all[:, 0], xy_all[:, 1], c=cluster_col_arr,
               s=3, lw=0, alpha=0.4, zorder=1, rasterized=True)
    fg2  = flow_grid[:, :2]
    fl2  = flow[:, :2]
    mag  = np.linalg.norm(fl2, axis=1)
    peak = total_p_mass.max() if total_p_mass.max() > 0 else 1.0
    kde_mask  = (total_p_mass / peak) > 0.10
    mass_mask = total_p_mass >= 10
    nz        = mag[mag > 1e-12]
    mag_thresh = float(np.percentile(nz, 5)) if len(nz) > 0 else 0.0
    mag_mask  = mag > mag_thresh
    hull_in   = _cell_mask(xy_all, fg2)
    mask = kde_mask & mass_mask & mag_mask & hull_in
    if mask.sum() < 4:
        mask = kde_mask & mass_mask & mag_mask
    if mask.sum() > 0:
        diag = np.linalg.norm(fg2.max(0) - fg2.min(0))
        p90  = np.percentile(mag[mask], 90)
        sc_  = (p90 / (diag * 0.04)) / max(scale_sim, 1e-6) if p90 > 0 else 1.0
        ax.quiver(fg2[mask, 0], fg2[mask, 1],
                  fl2[mask, 0], fl2[mask, 1],
                  scale=sc_, scale_units="xy", width=0.005,
                  color="black", alpha=0.85, zorder=2)
    ax.set_title(title, fontsize=9); ax.axis("off")


def _markov_density_grid(xy_all, final_ids):
    pert_xy = xy_all[final_ids]
    x0, x1 = xy_all[:, 0].min(), xy_all[:, 0].max()
    y0, y1 = xy_all[:, 1].min(), xy_all[:, 1].max()
    gxxm, gyym = np.meshgrid(np.linspace(x0, x1, 35), np.linspace(y0, y1, 35))
    gptsm = np.column_stack([gxxm.ravel(), gyym.ravel()])
    r_m   = min((x1 - x0) / 35, (y1 - y0) / 35) * 2
    ct    = np.array([len(v) for v in
                      _NNB(radius=r_m, n_jobs=1).fit(pert_xy)
                      .radius_neighbors(gptsm, return_distance=False)])
    mmsk  = _cell_mask(xy_all, gptsm)
    return gxxm, gyym, gptsm, mmsk, ct.astype(float)


def _d90(grid):
    _, _, _, mmsk, dens = grid
    nz = dens[mmsk & (dens > 0)]
    return max(float(np.percentile(nz, 90)) if len(nz) > 0 else 1.0, 1.0)


def _markov_panel(ax, xy_all, final_ids, title, _precomp=None, d_scale=None):
    if _precomp is None:
        _precomp = _markov_density_grid(xy_all, final_ids)
    _, _, gptsm, mmsk, dens = _precomp
    if d_scale is None:
        d_scale = _d90(_precomp)
    dn = np.clip(dens / d_scale, 0, 1)
    sc_ = ax.scatter(gptsm[mmsk, 0], gptsm[mmsk, 1], c=dn[mmsk],
                     s=52, cmap="Blues", vmin=0, vmax=1,
                     linewidths=0, zorder=2, rasterized=True)
    cb = plt.colorbar(sc_, ax=ax, shrink=0.7)
    cb.set_ticks([0, 1]); cb.set_ticklabels(["Low", "High"])
    ax.set_title(title, fontsize=9); ax.axis("off")


# ═══════════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════════

if __name__ == "__main__":

    print("=" * 65)
    print("CellOracle_depth.py — ATAC-derived base GRN pipeline")
    print(f"Mode    : {'TEST (single TF)' if TEST_MODE else 'FULL LOOP'}")
    if TEST_MODE:
        print(f"Test TF : {TEST_TF}")
    print("=" * 65)

    # ── Print all current parameters ────────────────────────────────────
    print("\n── Current parameter values ──────────────────────────────────")
    params = {
        "TEST_MODE":        TEST_MODE,
        "TEST_TF":          TEST_TF,
        "N_PROPAGATION":    N_PROPAGATION,
        "N_NEIGHBORS_TP":   N_NEIGHBORS_TP,
        "SAMPLED_FRAC":     SAMPLED_FRAC,
        "SIGMA_CORR":       SIGMA_CORR,
        "N_GRID":           N_GRID,
        "SMOOTH":           SMOOTH,
        "N_NEIGHBORS_PM":   N_NEIGHBORS_PM,
        "MIN_MASS":         MIN_MASS,
        "GRID_SMOOTH":      GRID_SMOOTH,
        "GRID_STEPS":       GRID_STEPS,
        "GRID_N_NBRS":      GRID_N_NBRS,
        "MARKOV_N_STEPS":   MARKOV_N_STEPS,
        "MARKOV_N_DUP":     MARKOV_N_DUP,
        "GRN_ALPHA":        GRN_ALPHA,
        "FILTER_P":         FILTER_P,
        "FILTER_THRESHOLD": FILTER_THRESHOLD,
        "SCALE_SIMULATION":  SCALE_SIMULATION,
        "REBUILD_ORACLE":    REBUILD_ORACLE,
    }
    col_w = max(len(k) for k in params) + 2
    for k, v in params.items():
        print(f"  {k:<{col_w}}: {v}")
    print()

    # ══════════════════════════════════════════════════════════════════
    # STEP 1 — Load data
    # ══════════════════════════════════════════════════════════════════
    print("── Step 1: Loading data ──────────────────────────────────────")

    counts   = mmread(os.path.join(DATA_DIR, "counts.mtx")).T.tocsr()
    genes    = pd.read_csv(os.path.join(DATA_DIR, "genes.csv"))["x"].values
    barcodes = pd.read_csv(os.path.join(DATA_DIR, "barcodes.csv"))["x"].values
    umap_coords    = pd.read_csv(os.path.join(DATA_DIR, "umap_coords.csv"), index_col=0)
    dc_coords      = pd.read_csv(os.path.join(DATA_DIR, "dc_coords.csv"),   index_col=0)
    cluster_labels = pd.read_csv(os.path.join(DATA_DIR, "cluster_labels.csv"), index_col=0)

    adata = ad.AnnData(
        X   = counts,
        obs = pd.DataFrame(index=barcodes),
        var = pd.DataFrame(index=genes)
    )
    adata.obsm["X_umap"] = umap_coords.loc[barcodes].values
    adata.obsm["X_dc"]   = dc_coords.loc[barcodes].values
    adata.obs["cluster"] = pd.Categorical(
        cluster_labels.loc[barcodes, "cluster"].astype(str).values
    )
    adata.obs["state"]   = cluster_labels.loc[barcodes, "state"].values

    print(f"  AnnData: {adata.shape[0]:,} cells × {adata.shape[1]:,} genes")
    print(f"  Clusters: {dict(adata.obs['cluster'].value_counts().sort_index())}")

    adata_raw = adata.copy()

    # ══════════════════════════════════════════════════════════════════
    # STEP 2 — Preprocessing
    # ══════════════════════════════════════════════════════════════════
    print("\n── Step 2: Preprocessing ────────────────────────────────────")

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=3000)
    print(f"  HVGs: {adata.var.highly_variable.sum()}")

    # Cluster colours
    _cats = adata.obs["cluster"].cat.categories
    _pal  = [_cm.tab10(i / max(len(_cats) - 1, 1)) for i in range(len(_cats))]
    adata.uns["cluster_colors"] = [
        "#{:02X}{:02X}{:02X}".format(int(r*255), int(g*255), int(b*255))
        for r, g, b, _ in _pal
    ]
    adata_raw.obs["cluster"]       = adata.obs["cluster"].copy()
    adata_raw.uns["cluster_colors"] = adata.uns["cluster_colors"]

    # Force-keep TF genes from the TF list
    tf_meta = pd.read_csv(TF_LIST_CSV)
    force_genes = set(tf_meta[tf_meta["tier"] <= 2]["gene"].tolist()) & set(adata.var_names)
    if TEST_MODE and TEST_TF in adata.var_names:
        force_genes.add(TEST_TF)
    hvg_genes = list(
        set(adata.var.index[adata.var.highly_variable].tolist()) | force_genes
    )
    print(f"  HVGs: {adata.var.highly_variable.sum()}  +  {len(force_genes)} forced = {len(hvg_genes)} total")

    adata_raw = adata_raw[:, hvg_genes].copy()
    adata_raw.obsm["X_umap"] = adata.obsm["X_umap"]
    adata_raw.obsm["X_dc"]   = adata.obsm["X_dc"]
    print(f"  adata_raw restricted to {adata_raw.shape[1]:,} genes")

    # ══════════════════════════════════════════════════════════════════
    # STEP 3 — Build TFdict from ATAC base GRN
    # ══════════════════════════════════════════════════════════════════
    print("\n── Step 3: Building TFdict from ATAC base GRN ───────────────")

    grn_df = pd.read_csv(BASE_GRN_CSV)
    print(f"  GRN edges loaded: {len(grn_df):,}")

    # Filter to genes present in adata_raw
    grn_df = grn_df[
        grn_df["source"].isin(adata_raw.var_names) &
        grn_df["target"].isin(adata_raw.var_names)
    ]
    print(f"  GRN edges after gene filter: {len(grn_df):,}")
    print(f"  Unique TFs : {grn_df['source'].nunique():,}")
    print(f"  Unique targets: {grn_df['target'].nunique():,}")

    TFdict = {}
    for _, row in grn_df.iterrows():
        TFdict.setdefault(row["target"], [])
        TFdict[row["target"]].append(row["source"])
    TFdict = {gene: np.unique(tfs) for gene, tfs in TFdict.items()}
    print(f"  TFdict entries (target genes): {len(TFdict):,}")

    # Check test TF is present
    if TEST_MODE:
        tgt_count = sum(1 for tfs in TFdict.values() if TEST_TF in tfs)
        print(f"  {TEST_TF} appears as regulator in {tgt_count} target genes")

    # ══════════════════════════════════════════════════════════════════
    # STEP 4–6 — Build Oracle and fit GRN (with caching)
    # ══════════════════════════════════════════════════════════════════
    print("\n── Steps 4-6: Oracle construction and GRN fitting ───────────")

    oracle = None
    if not REBUILD_ORACLE and os.path.exists(ORACLE_PKL):
        print(f"  Loading cached oracle: {ORACLE_PKL}")
        try:
            with open(ORACLE_PKL, "rb") as f:
                oracle = pickle.load(f)
            print(f"  Oracle loaded: {oracle.adata.shape}")
        except Exception as e:
            print(f"  Cache load failed ({e}) — rebuilding.")
            oracle = None

    if oracle is None:
        # Step 4: Construct oracle
        print("  Building Oracle object...")
        oracle = co.Oracle()
        oracle.import_anndata_as_raw_count(
            adata               = adata_raw,
            cluster_column_name = "cluster",
            embedding_name      = "X_umap"
        )
        oracle.import_TF_data(TFdict=TFdict)
        print("  Oracle constructed.")

        # Step 5: PCA + kNN imputation
        print("  PCA + kNN imputation...")
        oracle.perform_PCA()
        n_cells = adata_raw.shape[0]
        k = int(np.sqrt(n_cells))
        print(f"  k = {k} (sqrt of {n_cells} cells)")
        oracle.knn_imputation(n_pca_dims=15, k=k, balanced=True,
                              b_sight=k*8, b_maxl=k*4, n_jobs=1)
        print("  kNN imputation done.")

        # Step 6: Get links + fit GRN
        links = None
        if not REBUILD_ORACLE and os.path.exists(LINKS_PKL):
            print("  Loading cached links...")
            try:
                with open(LINKS_PKL, "rb") as f:
                    links = pickle.load(f)
            except Exception as e:
                print(f"  Links cache failed ({e}) — recomputing.")
                links = None

        if links is None:
            print("  Running get_links (20-40 min)...")
            links = oracle.get_links(
                cluster_name_for_GRN_unit = "cluster",
                alpha                     = GRN_ALPHA,
                verbose_level             = 1,
                test_mode                 = False
            )
            try:
                with open(LINKS_PKL, "wb") as f:
                    pickle.dump(links, f)
                print(f"  Links cached: {LINKS_PKL}")
            except Exception as e:
                print(f"  Warning: could not cache links ({e})")

        links.filter_links(p=FILTER_P, weight="coef_abs",
                           threshold_number=FILTER_THRESHOLD)
        oracle.get_cluster_specific_TFdict_from_Links(links_object=links)
        oracle.fit_GRN_for_simulation(alpha=GRN_ALPHA,
                                      use_cluster_specific_TFdict=True)
        print("  GRN models fitted.")

        # Restore DC embedding
        oracle.adata.obsm["X_dc"] = dc_coords.loc[barcodes].values

        try:
            with open(ORACLE_PKL, "wb") as f:
                pickle.dump(oracle, f)
            print(f"  Oracle cached: {ORACLE_PKL}")
        except Exception as e:
            print(f"  Warning: could not cache oracle ({e})")

    # ════════════════════════════════════════════════════════════════════
    # STEP 7 — DPT pseudotime (C3 root, DC space)
    # ════════════════════════════════════════════════════════════════════
    print("\n── Step 7: DPT pseudotime (root = medoid of cluster 3) ──────")

    # DC coords array
    dc_arr = dc_coords.loc[barcodes].values                 # (n_cells, 2)
    oracle.adata.obsm["X_dc"] = dc_arr

    # Compute neighbours on PCA FIRST (before setting X_diffmap, which would
    # trigger scanpy to look for diffmap_evals in uns).
    if "neighbors" not in oracle.adata.uns:
        print("  Computing PCA and neighbours for DPT...")
        # X_pca may not be in obsm after loading from pickle — recompute
        if "X_pca" not in oracle.adata.obsm:
            sc.pp.pca(oracle.adata, n_comps=50)
        # Ensure X_diffmap is absent before neighbors (avoids diffmap_evals check)
        _diffmap_bak = oracle.adata.obsm.pop("X_diffmap", None)
        sc.pp.neighbors(oracle.adata, use_rep="X_pca", n_neighbors=30)
        if _diffmap_bak is not None:
            oracle.adata.obsm["X_diffmap"] = _diffmap_bak

    # sc.tl.dpt needs diffmap_evals in uns — run scanpy diffmap once
    if "diffmap_evals" not in oracle.adata.uns:
        print("  Running sc.tl.diffmap to seed diffmap_evals for DPT...")
        sc.tl.diffmap(oracle.adata, n_comps=15)
    # Restore our R-derived DC coords as X_dc (for scatter plots; don't clobber)
    oracle.adata.obsm["X_dc"] = dc_arr

    # Root cell: medoid of cluster 3 in DC1/DC2 space
    cl_obs = oracle.adata.obs["cluster"].values
    c3_idx = np.where(cl_obs == "3")[0]
    dc_c3  = dc_arr[c3_idx]
    centroid = dc_c3.mean(axis=0)
    root_local = int(np.argmin(np.linalg.norm(dc_c3 - centroid, axis=1)))
    root_global = c3_idx[root_local]
    oracle.adata.uns["iroot"] = root_global
    print(f"  Cluster 3 cells: {len(c3_idx)}")
    print(f"  Root cell index : {root_global}  "
          f"(DC1={dc_arr[root_global, 0]:.3f}, DC2={dc_arr[root_global, 1]:.3f})")

    sc.tl.dpt(oracle.adata)
    pt = oracle.adata.obs["dpt_pseudotime"].values.copy()
    # Replace inf (cells disconnected from root) with max finite value
    finite_mask = np.isfinite(pt)
    if not finite_mask.all():
        print(f"  Warning: {(~finite_mask).sum()} cells have inf DPT — clamping to max.")
        pt[~finite_mask] = pt[finite_mask].max()
    oracle.adata.obs["dpt_pseudotime"] = pt

    print(f"  DPT range: [{pt.min():.3f}, {pt.max():.3f}]")
    for cl in sorted(oracle.adata.obs["cluster"].unique(), key=str):
        m = pt[cl_obs == cl].mean()
        print(f"    Cluster {cl}: mean DPT = {m:.3f}")

    # ── diffmap_trajectory.pdf — visual reference ─────────────────────
    try:
        _tab10_dm = _cm.get_cmap("tab10")
        _cl_cats  = sorted(oracle.adata.obs["cluster"].unique(), key=str)
        _cl_cmap  = {c: _tab10_dm(i / max(len(_cl_cats) - 1, 1))
                     for i, c in enumerate(_cl_cats)}
        _cell_colors = np.array([_cl_cmap[c]
                                  for c in oracle.adata.obs["cluster"]])

        # R-derived DC1/DC2 (used throughout the pipeline)
        _rdc2d = dc_arr[:, :2]

        # Scanpy diffusion map first two components
        _sdm   = oracle.adata.obsm["X_diffmap"][:, :2]

        fig_dm, axes_dm = plt.subplots(2, 2, figsize=(12, 10))
        fig_dm.suptitle(
            "Diffusion map trajectories — visual reference\n"
            "Top row: R-derived DC space (pipeline embedding)  "
            "Bottom row: Scanpy diffusion map (DPT embedding)",
            fontsize=11, fontweight="bold"
        )

        # Row 0: R-derived DC, coloured by cluster then by DPT
        axes_dm[0, 0].scatter(_rdc2d[:, 0], _rdc2d[:, 1],
                               c=_cell_colors, s=4, lw=0, rasterized=True)
        axes_dm[0, 0].set_title("R-derived DC1/DC2 — cluster", fontsize=9)
        axes_dm[0, 0].set_xlabel("DC1"); axes_dm[0, 0].set_ylabel("DC2")
        axes_dm[0, 0].axis("off")
        # legend for clusters
        from matplotlib.patches import Patch as _Patch
        _handles = [_Patch(color=_cl_cmap[c], label=f"C{c}") for c in _cl_cats]
        axes_dm[0, 0].legend(handles=_handles, fontsize=7,
                              framealpha=0.6, loc="best", ncol=2)

        sc_dm01 = axes_dm[0, 1].scatter(_rdc2d[:, 0], _rdc2d[:, 1],
                                         c=pt, cmap="viridis_r",
                                         s=4, lw=0, rasterized=True)
        plt.colorbar(sc_dm01, ax=axes_dm[0, 1], shrink=0.7, label="DPT")
        axes_dm[0, 1].set_title("R-derived DC1/DC2 — DPT pseudotime", fontsize=9)
        axes_dm[0, 1].set_xlabel("DC1"); axes_dm[0, 1].set_ylabel("DC2")
        axes_dm[0, 1].axis("off")

        # Row 1: Scanpy diffmap, coloured by cluster then by DPT
        axes_dm[1, 0].scatter(_sdm[:, 0], _sdm[:, 1],
                               c=_cell_colors, s=4, lw=0, rasterized=True)
        axes_dm[1, 0].set_title("Scanpy diffmap DC1/DC2 — cluster", fontsize=9)
        axes_dm[1, 0].set_xlabel("DM1"); axes_dm[1, 0].set_ylabel("DM2")
        axes_dm[1, 0].axis("off")
        axes_dm[1, 0].legend(handles=_handles, fontsize=7,
                              framealpha=0.6, loc="best", ncol=2)

        sc_dm11 = axes_dm[1, 1].scatter(_sdm[:, 0], _sdm[:, 1],
                                         c=pt, cmap="viridis_r",
                                         s=4, lw=0, rasterized=True)
        plt.colorbar(sc_dm11, ax=axes_dm[1, 1], shrink=0.7, label="DPT")
        axes_dm[1, 1].set_title("Scanpy diffmap DC1/DC2 — DPT pseudotime", fontsize=9)
        axes_dm[1, 1].set_xlabel("DM1"); axes_dm[1, 1].set_ylabel("DM2")
        axes_dm[1, 1].axis("off")

        fig_dm.tight_layout()
        _dm_path = os.path.join(OUT_DIR, "diffmap_trajectory.pdf")
        fig_dm.savefig(_dm_path, bbox_inches="tight", dpi=150)
        plt.close(fig_dm)
        print(f"  diffmap_trajectory.pdf saved: {_dm_path}")
    except Exception as _edm:
        import traceback as _tbdm
        print(f"  Warning: diffmap_trajectory.pdf failed: {_tbdm.format_exc()}")

    # ── Per-cell pseudotime gradient (KNN-based, DC space) ──────────────
    print("  Computing DPT gradient vectors for perturbation scoring...")
    dc2d = dc_arr[:, :2]
    nn_pt = _NNB(n_neighbors=30, n_jobs=1).fit(dc2d)
    _, pt_ixs = nn_pt.kneighbors(dc2d)
    vecs_pt = np.zeros_like(dc2d)
    for i in range(len(pt)):
        nbrs   = pt_ixs[i]
        dpt_d  = pt[nbrs] - pt[i]
        dirs   = dc2d[nbrs] - dc2d[i]
        nrm    = np.linalg.norm(dirs, axis=1, keepdims=True)
        nrm    = np.where(nrm < 1e-9, 1.0, nrm)
        w      = np.maximum(dpt_d, 0)
        vecs_pt[i] = (w[:, None] * (dirs / nrm)).sum(0)

    vp_nrm = np.linalg.norm(vecs_pt, axis=1, keepdims=True)
    vp_nrm = np.where(vp_nrm < 1e-9, 1.0, vp_nrm)
    PT_GRAD_DC_UNIT = vecs_pt / vp_nrm   # unit vectors toward increasing DPT (→ C0)

    # ── Gradient_calculator for Panel 2 reference flow (tutorial method) ─────
    print("  Building Gradient_calculator for Panel 2 reference flow...")
    gradient = Gradient_calculator(
        oracle_object  = oracle,
        obsm_key       = "X_dc",
        pseudotime_key = "dpt_pseudotime",
    )
    gradient.calculate_p_mass(
        smooth      = 0.8,
        n_grid      = N_GRID,
        n_neighbors = N_NEIGHBORS_PM,
    )
    gradient.calculate_mass_filter(min_mass=MIN_MASS, plot=False)
    gradient.transfer_data_into_grid(
        args = {"method": "polynomial", "n_poly": 3},
        plot = False,
    )
    gradient.calculate_gradient()
    print("  Gradient_calculator ready.")

    print("  DPT gradient computed.")

    # ══════════════════════════════════════════════════════════════════
    # STEP 8 — Markov starting cluster indices
    # ══════════════════════════════════════════════════════════════════
    MARKOV_START = {
        "3": np.where(cl_obs == "3")[0],
        "2": np.where(cl_obs == "2")[0],
        "1": np.where(cl_obs == "1")[0],
    }
    for cl, ix in MARKOV_START.items():
        print(f"  Markov start cluster {cl}: {len(ix):,} cells")

    # Cluster colour array
    cl_sorted  = sorted(oracle.adata.obs["cluster"].unique(), key=str)
    tab10      = _cm.get_cmap("tab10")
    clr_dict   = {c: tab10(i / max(len(cl_sorted) - 1, 1))
                  for i, c in enumerate(cl_sorted)}
    cluster_col_arr = np.array([clr_dict[c] for c in oracle.adata.obs["cluster"]])

    # ══════════════════════════════════════════════════════════════════
    # STEP 9 — TF perturbation (test TF or full loop)
    # ══════════════════════════════════════════════════════════════════
    print("\n── Step 9: In silico TF perturbation ────────────────────────")

    if TEST_MODE:
        tfs_to_run = [TEST_TF]
    else:
        tier12 = tf_meta[tf_meta["tier"] <= 2]["gene"].tolist()
        tfs_to_run = [tf for tf in tier12 if tf in oracle.adata.var_names]
        print(f"  Full loop: {len(tfs_to_run)} TFs (tier ≤ 2, present in oracle)")

    all_results = {}

    for tf_idx, tf in enumerate(tfs_to_run, 1):
        print(f"\n  [{tf_idx}/{len(tfs_to_run)}] Simulating KO: {tf}")

        # 9a. Simulate gene expression shift
        oracle.simulate_shift(
            perturb_condition = {tf: 0.0},
            n_propagation     = N_PROPAGATION
        )

        # 9b. Transition probabilities in DC space
        oracle.embedding_name = "X_dc"
        oracle.estimate_transition_prob(
            n_neighbors      = N_NEIGHBORS_TP,
            knn_random       = True,
            sampled_fraction = SAMPLED_FRAC
        )
        oracle.calculate_embedding_shift(sigma_corr=SIGMA_CORR)
        dc_delta = oracle.delta_embedding.copy()

        # 9c. Grid arrows
        oracle.calculate_grid_arrows(
            smooth       = GRID_SMOOTH,
            steps        = GRID_STEPS,
            n_neighbors  = GRID_N_NBRS
        )
        dc_fg = oracle.flow_grid.copy()
        dc_fl = oracle.flow.copy()
        dc_pm = oracle.total_p_mass.copy()

        # 9d. Markov chain simulation
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", DeprecationWarning)
            oracle.run_markov_chain_simulation(
                n_steps       = MARKOV_N_STEPS,
                n_duplication = MARKOV_N_DUP
            )
        mfin_df     = oracle.markvov_transition_id.copy()
        mk_cl3 = mfin_df.loc[mfin_df.index.isin(MARKOV_START["3"])].iloc[:, -1].values.copy()
        mk_cl2 = mfin_df.loc[mfin_df.index.isin(MARKOV_START["2"])].iloc[:, -1].values.copy()
        mk_cl1 = mfin_df.loc[mfin_df.index.isin(MARKOV_START["1"])].iloc[:, -1].values.copy()
        # Keep embedding_name=X_dc throughout — all plots use DC space

        all_results[tf] = dict(
            dc_delta   = dc_delta,
            dc_fg      = dc_fg,
            dc_fl      = dc_fl,
            dc_pm      = dc_pm,
            mk_cl3     = mk_cl3,
            mk_cl2     = mk_cl2,
            mk_cl1     = mk_cl1,
        )
        print(f"  Done. DC2 shift mean = {dc_delta[:, 1].mean():+.4f}")

    # ══════════════════════════════════════════════════════════════════
    # STEP 10 — suggest_mass_thresholds + mass filter
    # ══════════════════════════════════════════════════════════════════
    print("\n── Step 10: suggest_mass_thresholds ─────────────────────────")

    # Calculate p_mass on the last simulated TF (still in DC space from step 9)
    oracle.embedding_name = "X_dc"
    try:
        oracle.calculate_p_mass(
            smooth      = SMOOTH,
            n_grid      = N_GRID,
            n_neighbors = N_NEIGHBORS_PM
        )
        print(f"\n  p_mass calculated (n_grid={N_GRID}, smooth={SMOOTH})")

        # Print mass distribution so we can choose MIN_MASS without a display
        pm = oracle.total_p_mass
        print(f"\n  p_mass distribution:")
        for pct in [0, 5, 10, 25, 50, 75, 90, 95, 99, 100]:
            print(f"    {pct:3d}th percentile: {np.percentile(pm, pct):.4f}")
        print(f"  Cells with p_mass > 0    : {(pm>0).sum()} / {len(pm)}")

        # Save a mass threshold figure via suggest_mass_thresholds
        print(f"\n  Calling suggest_mass_thresholds(n_suggestion=12)...")
        oracle.suggest_mass_thresholds(n_suggestion=12)
        # Save whatever figure is currently active
        _fig_smt = plt.gcf()
        _fig_smt.savefig(os.path.join(OUT_DIR, "mass_threshold_suggestions.pdf"),
                         bbox_inches="tight", dpi=120)
        plt.close("all")
        print(f"  Mass threshold figure saved: {OUT_DIR}\\mass_threshold_suggestions.pdf")

        print(f"\n  ► Current MIN_MASS = {MIN_MASS}")
        print(f"  ► Suggested starting point: try values around the 20–40th percentile")
        oracle.calculate_mass_filter(min_mass=MIN_MASS, plot=False)
    except Exception as e:
        import traceback
        print(f"  Warning: mass threshold step error:\n{traceback.format_exc()}")
    # embedding_name remains X_dc — all diagnostic panels use DC space

    # ══════════════════════════════════════════════════════════════════
    # STEP 11 — Diagnostic 2×7 panel figure
    # Layout:
    #   Row 0 (4 panels): TF expr | unperturbed ref VF | KO perturbed VF | PS score
    #   Row 1 (3 panels): Markov C3 | Markov C2 | Markov C1
    # ══════════════════════════════════════════════════════════════════
    print("\n── Step 11: Generating diagnostic figures ────────────────────")

    from matplotlib.gridspec import GridSpec as _GS

    for tf, res in all_results.items():
        dc_delta = res["dc_delta"]
        dc_fg    = res["dc_fg"]
        dc_fl    = res["dc_fl"]
        dc_pm    = res["dc_pm"]
        mk_cl3   = res["mk_cl3"]
        mk_cl2   = res["mk_cl2"]
        mk_cl1   = res["mk_cl1"]

        # TF expression
        if tf in adata.var_names:
            _tx = adata[:, tf].X
            _tf_expr = (np.asarray(_tx.todense()).ravel()
                        if hasattr(_tx, "todense") else np.asarray(_tx).ravel())
        elif tf in oracle.adata.var_names:
            _il  = oracle.adata.layers.get("normalized_count", oracle.adata.X)
            _idx = oracle.adata.var_names.tolist().index(tf)
            _tf_expr = np.asarray(_il[:, _idx]).ravel()
        else:
            _tf_expr = np.zeros(dc2d.shape[0])

        # Precompute Markov grids
        g3 = _markov_density_grid(dc2d, mk_cl3)
        g2 = _markov_density_grid(dc2d, mk_cl2)
        g1 = _markov_density_grid(dc2d, mk_cl1)

        # TF metadata for title
        row_tf  = tf_meta[tf_meta["gene"] == tf]
        dc2_cor = float(row_tf["DC2_cor"].iloc[0]) if len(row_tf) else float("nan")
        tier_v  = int(row_tf["tier"].iloc[0])      if len(row_tf) else 0

        # ── Build 7-panel figure via GridSpec(2, 12) ──────────────────
        # Row 0: 4 equal panels (3 cols each)
        # Row 1: 3 equal panels (4 cols each)
        fig = plt.figure(figsize=(26, 12))
        gs  = _GS(2, 12, figure=fig, hspace=0.38, wspace=0.38)

        ax_expr    = fig.add_subplot(gs[0, 0:3])
        ax_ref_vf  = fig.add_subplot(gs[0, 3:6])
        ax_pert_vf = fig.add_subplot(gs[0, 6:9])
        ax_ps      = fig.add_subplot(gs[0, 9:12])
        ax_mk3     = fig.add_subplot(gs[1, 0:4])
        ax_mk2     = fig.add_subplot(gs[1, 4:8])
        ax_mk1     = fig.add_subplot(gs[1, 8:12])

        fig.suptitle(
            f"CellOracle KO diagnostic: {tf}  "
            f"(DC2_cor={dc2_cor:+.3f}, tier={tier_v})\n"
            f"Base GRN: ATAC-derived mm10  |  Pseudotime: DPT (C3 root)  "
            f"|  scale_simulation={SCALE_SIMULATION}",
            fontsize=11, fontweight="bold"
        )

        # Panel 1 — TF expression (log1p, Reds)
        _expr_panel(ax_expr, dc2d, _tf_expr,
                    f"Panel 1: {tf} expression (log1p)")

        # Panel 2 — Randomized simulation (tutorial cell [12] right panel — negative control)
        # oracle.embedding_name = "X_dc" throughout so background scatter is in DC space
        oracle.plot_simulation_flow_random_on_grid(
            ax             = ax_ref_vf,
            scale          = SCALE_SIMULATION,
            show_background = True,
        )
        ax_ref_vf.set_title(
            f"Panel 2: Randomized simulation (negative control)\n"
            f"scale={SCALE_SIMULATION}",
            fontsize=9
        )
        ax_ref_vf.axis("off")

        # Panel 3 — KO perturbed vector field (post-simulation shifted vectors)
        _pert_vf_panel(ax_pert_vf, dc2d, dc_fg, dc_fl, dc_pm,
                       cluster_col_arr,
                       f"Panel 3: {tf} KO — perturbed vector field",
                       scale_sim=SCALE_SIMULATION)

        # Panel 4 — Perturbation score (cosine δ̂·∇̂τ)
        _score_panel(ax_ps, dc2d, dc_delta[:, :2],
                     PT_GRAD_DC_UNIT,
                     f"Panel 4: Perturbation score (cosine δ̂·∇̂τ)\n"
                     f"Green=promotes C0 | Purple=blocks C0")

        # Panels 5-7 — Markov endpoint density from C3, C2, C1
        _markov_panel(ax_mk3, dc2d, mk_cl3,
                      f"Panel 5: Markov density | Start: C3 (n={len(mk_cl3):,})",
                      _precomp=g3, d_scale=_d90(g3))
        _markov_panel(ax_mk2, dc2d, mk_cl2,
                      f"Panel 6: Markov density | Start: C2 (n={len(mk_cl2):,})",
                      _precomp=g2, d_scale=_d90(g2))
        _markov_panel(ax_mk1, dc2d, mk_cl1,
                      f"Panel 7: Markov density | Start: C1 (n={len(mk_cl1):,})",
                      _precomp=g1, d_scale=_d90(g1))

        suffix  = "_TEST" if TEST_MODE else ""
        out_pdf = os.path.join(OUT_DIR, f"KO_{tf}_diagnostic{suffix}.pdf")
        fig.savefig(out_pdf, bbox_inches="tight", dpi=150)
        plt.close(fig)
        print(f"  Saved: {out_pdf}")

    # ══════════════════════════════════════════════════════════════════
    # Complete
    # ══════════════════════════════════════════════════════════════════
    print("\n" + "=" * 65)
    if TEST_MODE:
        print(f"TEST RUN COMPLETE — inspect outputs before running full loop")
        print(f"\nOutputs → {OUT_DIR}")
        print(f"  KO_{TEST_TF}_diagnostic_TEST.pdf  — 7-panel diagnostic (2-row GridSpec layout)")
        print(f"\nTuning checklist:")
        print(f"  1. MIN_MASS     = {MIN_MASS!r}  ← adjust per suggest_mass_thresholds above")
        print(f"  2. SIGMA_CORR   = {SIGMA_CORR!r}  ← increase if VF is noisy")
        print(f"  3. N_PROPAGATION = {N_PROPAGATION!r}  ← 3 is standard")
        print(f"  4. MARKOV_N_STEPS = {MARKOV_N_STEPS!r} ← increase if density patterns unclear")
        print(f"\nWhen satisfied: set TEST_MODE = False and REBUILD_ORACLE = False to run full loop.")
    else:
        print("FULL LOOP COMPLETE")
        print(f"Outputs → {OUT_DIR}")
    print("=" * 65)
