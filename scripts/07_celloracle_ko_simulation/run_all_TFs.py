"""
run_all_TFs.py
─────────────────────────────────────────────────────────────────────
Runs the full 3-panel KO figure pipeline for every Tier 1 & 2 TF.

TF source  : TF_list_full_summary.csv  (cols: gene, tier, cluster_assignment,
                                               max_assays, DC2_cor)
Filter     : tier in [1, 2]
Per TF     : calls run_ko_figure.run_ko_figure(tf)
             → KO_{tf}_final.pdf  +  ps_summary/KO_{tf}_ps_cluster.csv

After loop : generates summary_perturbation_scatter.pdf
             X  = mean PS in C0  (inflammatory, terminal)
             Y  = mean PS in C3  (proliferative root)
             colour by tier (Tier 1 = dark, Tier 2 = light)
             labeled by TF name, dashed lines at 0

Run:
    D:\\GSE195887\\celloracle_env\\Scripts\\activate
    python run_all_TFs.py
"""

import os, sys, traceback, time
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ── Paths ────────────────────────────────────────────────────────────
TF_LIST_CSV = r"D:\GSE195887\outputs\depth_analysis\CellOracle\export\TF_list_full_summary.csv"
OUT_DIR     = r"D:\GSE195887\outputs\depth_analysis\CellOracle\results"
PS_DIR      = os.path.join(OUT_DIR, "ps_summary")
LOG_FILE    = os.path.join(OUT_DIR, "run_all_TFs_log.txt")
SCATTER_PDF = os.path.join(OUT_DIR, "summary_perturbation_scatter.pdf")

os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(PS_DIR,  exist_ok=True)

# ── Load TF list, filter tier 1 & 2 ─────────────────────────────────
tf_df = pd.read_csv(TF_LIST_CSV)
tf_df = tf_df[tf_df["tier"].isin([1, 2])].reset_index(drop=True)
print(f"TF list: {TF_LIST_CSV}")
print(f"  Total TFs (tier 1+2): {len(tf_df)}")
print(f"  Tier 1: {(tf_df['tier']==1).sum()}   Tier 2: {(tf_df['tier']==2).sum()}")
print()

# ── Import run_ko_figure (same directory) ────────────────────────────
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run_KO_figure as _ko

# ── Loop ─────────────────────────────────────────────────────────────
results   = []   # list of (tf, tier, cluster_assignment, DC2_cor, ps_csv_path, status)
failed    = []

log_lines = []
def _log(msg):
    print(msg)
    log_lines.append(msg)

_log("=" * 65)
_log(f"run_all_TFs.py  started")
_log("=" * 65)

for i, row in tf_df.iterrows():
    tf   = row["gene"]
    tier = row["tier"]
    ca   = row["cluster_assignment"]
    dc2  = row["DC2_cor"]

    out_pdf = os.path.join(OUT_DIR, f"KO_{tf}_final.pdf")
    ps_csv  = os.path.join(PS_DIR,  f"KO_{tf}_ps_cluster.csv")

    mk_pdf  = os.path.join(OUT_DIR, f"KO_{tf}_markov_by_cluster.pdf")

    # Skip if all outputs already exist (resumable)
    if os.path.isfile(out_pdf) and os.path.isfile(ps_csv) and os.path.isfile(mk_pdf):
        _log(f"[{i+1:02d}/{len(tf_df)}]  {tf:12s}  SKIP (already done)")
        results.append((tf, tier, ca, dc2, ps_csv, "skipped"))
        continue

    _log(f"[{i+1:02d}/{len(tf_df)}]  {tf:12s}  tier={tier}  cluster={ca}  DC2={dc2:.3f}")
    t0 = time.time()
    try:
        _ko.run_ko_figure(tf=tf, output_name=None)   # saves KO_{tf}_final.pdf
        elapsed = time.time() - t0
        _log(f"  OK  ({elapsed/60:.1f} min)")
        results.append((tf, tier, ca, dc2, ps_csv, "ok"))
    except Exception as ex:
        elapsed = time.time() - t0
        tb = traceback.format_exc()
        _log(f"  FAILED ({elapsed/60:.1f} min): {ex}")
        _log(tb)
        failed.append(tf)
        results.append((tf, tier, ca, dc2, ps_csv, f"FAILED: {ex}"))

# ── Write log ────────────────────────────────────────────────────────
with open(LOG_FILE, "w", encoding="utf-8") as _f:
    _f.write("\n".join(log_lines))
print(f"\nLog saved: {LOG_FILE}")

# ── Summary table ────────────────────────────────────────────────────
res_df = pd.DataFrame(results, columns=["TF", "tier", "cluster_assignment",
                                         "DC2_cor", "ps_csv", "status"])
print(f"\nResults summary:")
print(res_df[["TF", "tier", "cluster_assignment", "status"]].to_string(index=False))
if failed:
    print(f"\nFailed TFs ({len(failed)}): {failed}")

# ── Summary scatter plot ──────────────────────────────────────────────
print(f"\n[SCATTER] Building summary_perturbation_scatter.pdf ...")

# Collect per-cluster PS from each CSV
scatter_rows = []
for _, row in res_df.iterrows():
    if not os.path.isfile(row["ps_csv"]):
        continue
    try:
        ps = pd.read_csv(row["ps_csv"])
        # cluster column may be int or str — normalise to str for comparison
        ps["cluster"] = ps["cluster"].astype(str)
        ps_c0 = ps.loc[ps["cluster"] == "0", "mean_ps"].values
        ps_c3 = ps.loc[ps["cluster"] == "3", "mean_ps"].values
        scatter_rows.append({
            "TF":                row["TF"],
            "tier":              row["tier"],
            "cluster_assignment": row["cluster_assignment"],
            "DC2_cor":           row["DC2_cor"],
            "ps_C0":             float(ps_c0[0]) if len(ps_c0) else np.nan,
            "ps_C3":             float(ps_c3[0]) if len(ps_c3) else np.nan,
        })
    except Exception as ex:
        print(f"  Warning: could not read PS for {row['TF']}: {ex}")

sdf = pd.DataFrame(scatter_rows).dropna(subset=["ps_C0", "ps_C3"])

# Save scatter data CSV
scatter_csv = os.path.join(OUT_DIR, "summary_perturbation_scatter_data.csv")
sdf.to_csv(scatter_csv, index=False)
print(f"  Scatter data saved: {scatter_csv}")

# Colours: Tier 1 = dark slate, Tier 2 = steel blue
_tier_color = {1: "#1f3a5f", 2: "#6fa8d4"}

fig, ax = plt.subplots(figsize=(10, 8))

for tier_val, group in sdf.groupby("tier"):
    col = _tier_color.get(tier_val, "gray")
    ax.scatter(group["ps_C0"], group["ps_C3"],
               c=col, s=60, zorder=3,
               label=f"Tier {tier_val}")
    for _, r in group.iterrows():
        ax.annotate(r["TF"],
                    xy=(r["ps_C0"], r["ps_C3"]),
                    xytext=(4, 3), textcoords="offset points",
                    fontsize=6.5, color=col, zorder=4)

# Dashed reference lines
ax.axvline(0, color="black", linestyle="--", linewidth=0.8, zorder=2)
ax.axhline(0, color="black", linestyle="--", linewidth=0.8, zorder=2)

ax.set_xlabel("Mean perturbation score — C0 (inflammatory)", fontsize=11)
ax.set_ylabel("Mean perturbation score — C3 (root)", fontsize=11)
ax.set_title("TF KO perturbation score: C0 vs C3\n"
             "(negative = KO pushes cells away from that cluster)",
             fontsize=11)
ax.legend(title="Tier", fontsize=9, title_fontsize=9)
fig.tight_layout()
fig.savefig(SCATTER_PDF, bbox_inches="tight", dpi=150)
plt.close("all")
print(f"  Saved: {SCATTER_PDF}")

print("\n" + "=" * 65)
print("run_all_TFs.py — COMPLETE")
print(f"  Processed : {len(results)} TFs")
print(f"  Failed    : {len(failed)}")
print(f"  Outputs   → {OUT_DIR}")
print("=" * 65)
