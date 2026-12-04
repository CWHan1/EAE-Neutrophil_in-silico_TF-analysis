"""
run_KO_figure.py
─────────────────────────────────────────────────────────────────────
Generates a 3-panel KO figure for a single TF:
  Panel 1 (left)   : TF expression on DC embedding  (imputed_count, Reds)
  Panel 2 (centre) : Perturbation score + simulation flow (RdBu_r, vm=VM)
  Panel 3 (right)  : Markov endpoint density from C3 start (Reds)

Also saves per-cluster mean perturbation score to a CSV for later
aggregation into the summary scatter plot.

Usage:
  python run_KO_figure.py                    # runs TF defined below
  Or imported as a module (see run_all_TFs.py)

Outputs:
  OUT_DIR / KO_{TF}_final.pdf
  OUT_DIR / ps_summary / KO_{TF}_ps_cluster.csv
"""

# ═══════════════════════════════════════════════════════════════════════
# ▶ CONFIGURE HERE
# ═══════════════════════════════════════════════════════════════════════
TF           = "Cebpe"
OUTPUT_NAME  = None    # None → auto-name as KO_{TF}_final.pdf
# ═══════════════════════════════════════════════════════════════════════

import os, sys, pickle, warnings
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.cm as _cmx
import matplotlib.colors as _mcolors
from sklearn.neighbors import NearestNeighbors as _NNB
from scipy.spatial import ConvexHull as _CH
import celloracle as co
from celloracle.applications import Gradient_calculator, Oracle_development_module

# ── Paths ────────────────────────────────────────────────────────────
DATA_DIR   = r"D:\GSE195887\outputs\CellOracle"
OUT_DIR    = r"D:\GSE195887\outputs\depth_analysis\CellOracle\results"
PS_DIR     = os.path.join(OUT_DIR, "ps_summary")
ORACLE_PKL = os.path.join(OUT_DIR, "oracle_fitted_atac.pkl")
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(PS_DIR,  exist_ok=True)

# ── Locked parameters ────────────────────────────────────────────────
N_PROPAGATION    = 3
N_NEIGHBORS_TP   = 40
SAMPLED_FRAC     = 0.5
SIGMA_CORR       = 0.05
N_GRID           = 40
SMOOTH           = 0.8
N_NEIGHBORS_PM   = 200
MIN_MASS         = 2400.0
SCALE_SIM        = 10
VM               = 0.5
MARKOV_N_STEPS   = 200
MARKOV_N_DUP     = 5
MARKOV_CLUSTER_ORDER = ["3", "2", "1", "0", "4", "5"]


def run_ko_figure(tf=TF, output_name=OUTPUT_NAME,
                  save_final=True, save_markov_clusters=True):
    """Run the full pipeline for one TF.

    save_final           : save the 3-panel expression|PS|Markov figure
    save_markov_clusters : save the 3-panel C1|C2|C3 endpoint density figure
    """

    out_pdf = os.path.join(OUT_DIR,
                           output_name if output_name else f"KO_{tf}_final.pdf")
    print("─" * 65)
    print(f"run_KO_figure.py  |  TF = {tf}")
    print(f"Output → {out_pdf}")
    print("─" * 65)

    # ── 1. Load oracle ───────────────────────────────────────────────
    print("[LOAD] Loading oracle from cache...")
    with open(ORACLE_PKL, "rb") as f:
        oracle = pickle.load(f)
    print(f"  Oracle loaded: {oracle.adata.shape}")

    barcodes = oracle.adata.obs_names.tolist()
    dc_coords      = pd.read_csv(os.path.join(DATA_DIR, "dc_coords.csv"),      index_col=0)
    umap_coords    = pd.read_csv(os.path.join(DATA_DIR, "umap_coords.csv"),    index_col=0)
    cluster_labels = pd.read_csv(os.path.join(DATA_DIR, "cluster_labels.csv"), index_col=0)

    dc_arr = dc_coords.loc[barcodes].values
    oracle.adata.obsm["X_dc"]   = dc_arr
    oracle.adata.obsm["X_umap"] = umap_coords.loc[barcodes].values

    if "cluster" not in oracle.adata.obs.columns:
        oracle.adata.obs["cluster"] = pd.Categorical(
            cluster_labels.loc[barcodes, "cluster"].astype(str).values
        )
    oracle.cluster_column_name = "cluster"
    oracle.embedding_name      = "X_dc"
    cl_obs = oracle.adata.obs["cluster"].values

    # ── 2. DPT pseudotime ───────────────────────────────────────────
    print("[DPT] Computing pseudotime...")
    if "X_pca" not in oracle.adata.obsm:
        sc.pp.pca(oracle.adata, n_comps=50)
    _dm_bak = oracle.adata.obsm.pop("X_diffmap", None)
    sc.pp.neighbors(oracle.adata, use_rep="X_pca", n_neighbors=30)
    if _dm_bak is not None:
        oracle.adata.obsm["X_diffmap"] = _dm_bak
    if "diffmap_evals" not in oracle.adata.uns:
        sc.tl.diffmap(oracle.adata, n_comps=15)
    oracle.adata.obsm["X_dc"] = dc_arr

    c3_idx   = np.where(cl_obs == "3")[0]
    centroid = dc_arr[c3_idx].mean(axis=0)
    root_g   = c3_idx[int(np.argmin(np.linalg.norm(dc_arr[c3_idx] - centroid, axis=1)))]
    oracle.adata.uns["iroot"] = root_g
    sc.tl.dpt(oracle.adata)
    pt = oracle.adata.obs["dpt_pseudotime"].values.copy()
    fin = np.isfinite(pt); pt[~fin] = pt[fin].max()
    oracle.adata.obs["dpt_pseudotime"] = pt

    # ── 3. simulate_shift + transition + mass ───────────────────────
    print(f"[SIM] simulate_shift  ({tf} KO)...")
    oracle.embedding_name = "X_dc"
    oracle.simulate_shift(perturb_condition={tf: 0.0}, n_propagation=N_PROPAGATION)
    oracle.estimate_transition_prob(n_neighbors=N_NEIGHBORS_TP,
                                    knn_random=True, sampled_fraction=SAMPLED_FRAC)
    oracle.calculate_embedding_shift(sigma_corr=SIGMA_CORR)
    oracle.calculate_p_mass(smooth=SMOOTH, n_grid=N_GRID, n_neighbors=N_NEIGHBORS_PM)
    oracle.calculate_mass_filter(min_mass=MIN_MASS, plot=False)
    oracle.adata.obsm["X_dc"] = dc_arr

    # ── 4. Gradient_calculator ──────────────────────────────────────
    print("[GRAD] Building Gradient_calculator...")
    gradient = Gradient_calculator(
        oracle_object  = oracle,
        obsm_key       = "X_dc",
        pseudotime_key = "dpt_pseudotime",
    )
    gradient.calculate_p_mass(smooth=SMOOTH, n_grid=N_GRID, n_neighbors=N_NEIGHBORS_PM)
    gradient.calculate_mass_filter(min_mass=MIN_MASS, plot=False)
    gradient.transfer_data_into_grid(args={"method": "polynomial", "n_poly": 3}, plot=False)
    gradient.calculate_gradient()

    # ── 5. Oracle_development_module ────────────────────────────────
    print("[DEV] Building Oracle_development_module...")
    dev = Oracle_development_module()
    dev.load_differentiation_reference_data(gradient_object=gradient)
    dev.load_perturb_simulation_data(oracle_object=oracle)
    dev.calculate_inner_product()
    dev.calculate_digitized_ip(n_bins=10)

    # ── 5. Markov simulation ─────────────────────────────────────────
    print("[MARKOV] Running Markov simulation...")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        oracle.prepare_markov_simulation()
        oracle.run_markov_chain_simulation(
            n_steps=MARKOV_N_STEPS, n_duplication=MARKOV_N_DUP, seed=42
        )

    # ── 6. Markov density grid (shared setup) ───────────────────────
    _ixs_mc = oracle.ixs_markvov_simulation
    _mk_df  = oracle.markvov_transition_id

    # 35×35 grid over dc_arr bounding box (matches neutrophil.py)
    _x0, _x1 = dc_arr[:, 0].min(), dc_arr[:, 0].max()
    _y0, _y1 = dc_arr[:, 1].min(), dc_arr[:, 1].max()
    _gxx, _gyy = np.meshgrid(np.linspace(_x0, _x1, 35),
                              np.linspace(_y0, _y1, 35))
    _gpts   = np.column_stack([_gxx.ravel(), _gyy.ravel()])
    _r      = min((_x1 - _x0) / 35, (_y1 - _y0) / 35) * 2.0
    _in_hull = _cell_mask(dc_arr, _gpts)

    def _mk_density(start_cl):
        """Return normalised density array (len=_gpts) for a given starting cluster."""
        _cl_in_mc = _ixs_mc[cl_obs[_ixs_mc] == str(start_cl)]
        if len(_cl_in_mc) == 0:
            return np.zeros(len(_gpts))
        _final = _mk_df.loc[_mk_df.index.isin(_cl_in_mc)].iloc[:, -1].values
        _fxy   = dc_arr[_final]
        _ct    = np.array([
            len(v) for v in
            _NNB(radius=_r, n_jobs=1).fit(_fxy)
            .radius_neighbors(_gpts, return_distance=False)
        ]).astype(float)
        _nz   = _ct[_in_hull & (_ct > 0)]
        _vmax = max(float(np.percentile(_nz, 90)) if len(_nz) > 0 else 1.0, 1.0)
        return np.clip(_ct / _vmax, 0, 1)

    # Densities for the three starting clusters used in figures
    _dn_c3 = _mk_density("3")
    _dn_c1 = _mk_density("1")
    _dn_c2 = _mk_density("2")

    # Alias for the main 3-panel figure (C3, matching prior naming)
    _dn = _dn_c3

    # ── 7. PS summary per cluster ────────────────────────────────────
    # dev.inner_product is per-grid-point; map each valid grid point
    # to its nearest cell to get a cluster label.
    try:
        _gflow  = oracle.flow_grid           # (N_grid, 2)
        _gmask  = oracle.mass_filter         # True = exclude (below min_mass)
        _valid_pts = _gflow[~_gmask]
        _valid_ip  = dev.inner_product[~_gmask]
        _nn_g = _NNB(n_neighbors=1, n_jobs=1).fit(dc_arr)
        _, _g_idx = _nn_g.kneighbors(_valid_pts)
        _g_cl = cl_obs[_g_idx.ravel()]
        ps_df   = pd.DataFrame({"cluster": _g_cl, "ps": _valid_ip})
        ps_mean = ps_df.groupby("cluster")["ps"].mean().reset_index()
        ps_mean.columns = ["cluster", "mean_ps"]
    except Exception as _e:
        print(f"  Warning: PS per cluster failed ({_e}); saving NaN row")
        ps_mean = pd.DataFrame({"cluster": ["error"], "mean_ps": [np.nan]})
    ps_mean["TF"] = tf
    ps_csv = os.path.join(PS_DIR, f"KO_{tf}_ps_cluster.csv")
    ps_mean.to_csv(ps_csv, index=False)
    print(f"  PS summary saved: {ps_csv}")

    # ── 8. Draw 3-panel figure ───────────────────────────────────────
    print("[PLOT] Drawing 3-panel figure...")
    if save_final:
     fig, (ax_expr, ax_ps, ax_mk) = plt.subplots(1, 3, figsize=(18, 5.5))
     fig.suptitle(
        f"{tf} KO  —  expression | perturbation score + flow | Markov density (start: C3)",
        fontsize=11, fontweight="bold"
     )
    if not save_final:
     fig = None

    if save_final:
        # Panel 1: TF expression — log1p(imputed_count) on DC embedding
        try:
            _gene_idx = list(oracle.adata.var_names).index(tf)
            _expr_raw = np.asarray(oracle.adata.layers["imputed_count"][:, _gene_idx]).ravel()
            _expr     = np.log1p(_expr_raw)
            _sc_expr  = ax_expr.scatter(
                dc_arr[:, 0], dc_arr[:, 1],
                c=_expr, cmap="Reds", s=4, linewidths=0,
                vmin=0, vmax=np.percentile(_expr, 99) if _expr.max() > 0 else 1,
                rasterized=True
            )
            plt.colorbar(_sc_expr, ax=ax_expr, shrink=0.65, pad=0.02,
                         label="log1p imputed count")
            ax_expr.set_title(f"{tf} expression (log1p imputed)", fontsize=9)
        except Exception as e:
            ax_expr.text(0.5, 0.5, f"Expression N/A\n{e}",
                         ha="center", va="center", transform=ax_expr.transAxes, fontsize=8)
            ax_expr.set_title(f"{tf} expression (log1p imputed)")
        ax_expr.axis("off")

        # Panel 2: Perturbation score + flow
        dev.plot_inner_product_on_grid(vm=VM, s=50, ax=ax_ps, cmap="RdBu_r")
        dev.plot_simulation_flow_on_grid(scale=SCALE_SIM, show_background=False, ax=ax_ps)
        _sm = _cmx.ScalarMappable(cmap="RdBu_r",
                                   norm=_mcolors.Normalize(vmin=-VM, vmax=VM))
        _sm.set_array([])
        _vm_str = f"{VM:.2g}"
        _cbl = plt.colorbar(_sm, ax=ax_ps, shrink=0.55, pad=0.02, ticks=[-VM, 0, VM])
        _cbl.ax.set_yticklabels([f"$-{_vm_str}$", "0", f"${_vm_str}$"], fontsize=7)
        _cbl.set_label("Perturbation score", fontsize=8)
        ax_ps.set_title(f"Perturbation score + flow  (vm={VM})", fontsize=9)
        ax_ps.axis("off")

        # Panel 3: Markov density
        _sc = ax_mk.scatter(
            _gpts[_in_hull, 0], _gpts[_in_hull, 1],
            c=np.clip(_dn[_in_hull], 0, 1), cmap="Reds",
            s=80, linewidths=0, vmin=0, vmax=1,
            zorder=1, rasterized=True
        )
        _cb2 = plt.colorbar(_sc, ax=ax_mk, shrink=0.65, pad=0.02, ticks=[0, 1])
        _cb2.set_label("Cell density", fontsize=9)
        _cb2.ax.set_yticklabels(["Low", "High"])
        ax_mk.set_title(f"Markov simulation  (start: C3, n_steps={MARKOV_N_STEPS})", fontsize=9)
        ax_mk.axis("off")

        fig.savefig(out_pdf, bbox_inches="tight", dpi=150)
        plt.close("all")
        print(f"  Saved: {out_pdf}")

    # ── 9. Markov density by starting cluster (C1 | C2 | C3) ────────
    if not save_markov_clusters:
        print("─" * 65)
        return ps_mean
    print("[PLOT] Drawing Markov cluster comparison figure...")
    _mk_out = os.path.join(OUT_DIR, f"KO_{tf}_markov_by_cluster.pdf")
    fig_mk, axes_mk = plt.subplots(1, 3, figsize=(18, 5.5))
    fig_mk.suptitle(
        f"{tf} KO  —  Markov endpoint density by starting cluster  "
        f"(n_steps={MARKOV_N_STEPS}, n_dup={MARKOV_N_DUP})",
        fontsize=11, fontweight="bold"
    )
    for _ax_mk, (_dn_cl, _cl_label) in zip(
        axes_mk,
        [(_dn_c1, "C1"), (_dn_c2, "C2"), (_dn_c3, "C3")]
    ):
        _sc_mk = _ax_mk.scatter(
            _gpts[_in_hull, 0], _gpts[_in_hull, 1],
            c=np.clip(_dn_cl[_in_hull], 0, 1), cmap="Reds",
            s=80, linewidths=0, vmin=0, vmax=1,
            zorder=1, rasterized=True
        )
        _cb_mk = plt.colorbar(_sc_mk, ax=_ax_mk, shrink=0.65, pad=0.02, ticks=[0, 1])
        _cb_mk.set_label("Cell density", fontsize=9)
        _cb_mk.ax.set_yticklabels(["Low", "High"])
        _ax_mk.set_title(f"Markov endpoint density  (start: {_cl_label})", fontsize=9)
        _ax_mk.axis("off")
    fig_mk.savefig(_mk_out, bbox_inches="tight", dpi=150)
    plt.close("all")
    print(f"  Saved: {_mk_out}")
    print("─" * 65)
    return ps_mean


# ── _cell_mask: ported from Celloracle neutrophil.py ─────────────────
def _cell_mask(xy_cells, grid_pts, expand=0.03, min_count=3):
    try:
        hull   = _CH(xy_cells)
        cx, cy = xy_cells[:, 0].mean(), xy_cells[:, 1].mean()
        verts  = xy_cells[hull.vertices]
        exp    = verts + expand * (verts - np.array([cx, cy]))
        hull2  = _CH(exp)
        pts_h  = np.hstack([grid_pts, np.ones((len(grid_pts), 1))])
        hull_in = np.all(pts_h @ hull2.equations.T <= 0, axis=1)
    except Exception:
        hull_in = np.ones(len(grid_pts), dtype=bool)
    r  = min(xy_cells[:, 0].ptp(), xy_cells[:, 1].ptp()) * 0.035
    ct = np.array([len(v) for v in
                   _NNB(radius=r, n_jobs=1).fit(xy_cells)
                   .radius_neighbors(grid_pts, return_distance=False)])
    return hull_in & (ct >= min_count)


if __name__ == "__main__":
    run_ko_figure(TF, OUTPUT_NAME)
    print("DONE.")
