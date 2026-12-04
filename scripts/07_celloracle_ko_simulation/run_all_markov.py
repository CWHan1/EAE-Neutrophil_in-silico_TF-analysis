"""
run_all_markov.py
─────────────────────────────────────────────────────────────────────
Generates ONLY the Markov endpoint density by starting cluster figure
(C1 | C2 | C3) for every Tier 1 & 2 TF.

Does NOT re-generate KO_{TF}_final.pdf.
Skip check : skips a TF if KO_{TF}_markov_by_cluster.pdf already exists.

Run:
    D:\\GSE195887\\celloracle_env\\Scripts\\activate
    python run_all_markov.py
"""

import os, sys, traceback, time
import pandas as pd

TF_LIST_CSV = r"D:\GSE195887\outputs\depth_analysis\CellOracle\export\TF_list_full_summary.csv"
OUT_DIR     = r"D:\GSE195887\outputs\depth_analysis\CellOracle\results"
LOG_FILE    = os.path.join(OUT_DIR, "run_all_markov_stdout.txt")

os.makedirs(OUT_DIR, exist_ok=True)

tf_df = pd.read_csv(TF_LIST_CSV)
tf_df = tf_df[tf_df["tier"].isin([1, 2])].reset_index(drop=True)
print(f"TF list  : {TF_LIST_CSV}")
print(f"TFs      : {len(tf_df)}  (Tier1={( tf_df['tier']==1).sum()}, Tier2={(tf_df['tier']==2).sum()})")
print()

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run_KO_figure as _ko

log_lines = []
def _log(msg):
    print(msg)
    log_lines.append(msg)

_log("=" * 65)
_log("run_all_markov.py  started")
_log("=" * 65)

failed = []

for i, row in tf_df.iterrows():
    tf  = row["gene"]
    mk_pdf = os.path.join(OUT_DIR, f"KO_{tf}_markov_by_cluster.pdf")

    if os.path.isfile(mk_pdf):
        _log(f"[{i+1:02d}/{len(tf_df)}]  {tf:12s}  SKIP (already done)")
        continue

    _log(f"[{i+1:02d}/{len(tf_df)}]  {tf:12s}  tier={row['tier']}  cluster={row['cluster_assignment']}")
    t0 = time.time()
    try:
        _ko.run_ko_figure(tf=tf, output_name=None,
                          save_final=False,
                          save_markov_clusters=True)
        _log(f"  OK  ({(time.time()-t0)/60:.1f} min)")
    except Exception as ex:
        _log(f"  FAILED ({(time.time()-t0)/60:.1f} min): {ex}")
        _log(traceback.format_exc())
        failed.append(tf)

with open(LOG_FILE, "w", encoding="utf-8") as _f:
    _f.write("\n".join(log_lines))

print()
print("=" * 65)
print("run_all_markov.py — COMPLETE")
print(f"  Processed : {len(tf_df)} TFs")
print(f"  Failed    : {len(failed)}{('  ' + str(failed)) if failed else ''}")
print(f"  Outputs   → {OUT_DIR}")
print("=" * 65)
