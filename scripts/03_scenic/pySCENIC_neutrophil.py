"""
pySCENIC – Neutrophil TF Regulon Analysis
GSE195887 EAE Mouse Spleen

Steps:
    1. Load count matrix
    2. GENIE3 – co-expression network
    3. RcisTarget – regulon pruning
    4. AUCell – regulon activity scoring
    5. Export results for R integration

Run from command prompt:
    python pySCENIC_neutrophil.py
"""

import os
import ast
import numpy as np
import pandas as pd
import scanpy as sc
import loompy
from arboreto.algo import grnboost2
from ctxcore.rnkdb import FeatherRankingDatabase as RankingDatabase
from pyscenic.utils import modules_from_adjacencies
from pyscenic.prune import prune2df, df2regulons
from pyscenic.aucell import aucell

# ── Paths ────────────────────────────────────────────────────
COUNT_MATRIX  = r"D:\GSE195887\outputs\scATAC\SCENIC\neutro_counts.csv"
DB_DIR             = r"D:\GSE195887\scATACseq\filtered_peak_bc_matrix\SCENIC_databases"
TF_LIST            = os.path.join(DB_DIR, "allTFs_mgi.txt")
MOTIF_ANNOTATIONS  = os.path.join(DB_DIR, "motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl")
OUT_DIR            = r"D:\GSE195887\outputs\scATAC\SCENIC"

DB_FILES = [
    os.path.join(DB_DIR, "mm10_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"),
    os.path.join(DB_DIR, "mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather")
]

os.makedirs(OUT_DIR, exist_ok=True)

ADJACENCIES_OUT = os.path.join(OUT_DIR, "adjacencies.csv")
REGULONS_OUT    = os.path.join(OUT_DIR, "regulons.csv")
REGULONS_PKL    = os.path.join(OUT_DIR, "regulons.pkl")
AUC_OUT         = os.path.join(OUT_DIR, "auc_scores.csv")
REGULON_BIN_OUT = os.path.join(OUT_DIR, "regulons_binary.csv")


if __name__ == '__main__':

    # ── Step 1: Load count matrix ─────────────────────────────────
    print("\n-- Step 1: Loading count matrix --")

    counts = pd.read_csv(COUNT_MATRIX, index_col=0)
    # counts is genes x cells — transpose to cells x genes for scanpy
    counts = counts.T

    print(f"Matrix loaded: {counts.shape[0]} cells x {counts.shape[1]} genes")

    # Create AnnData object
    adata = sc.AnnData(X=counts.values,
                       obs=pd.DataFrame(index=counts.index),
                       var=pd.DataFrame(index=counts.columns))

    print(f"AnnData created: {adata.shape}")


    # ── Step 2: Load TF list ─────────────────────────────────────
    print("\n-- Step 2: Loading TF list --")

    with open(TF_LIST) as f:
        tfs = [line.strip() for line in f if line.strip()]

    # Keep only TFs present in the dataset
    tfs_present = [tf for tf in tfs if tf in adata.var_names]
    print(f"TFs in dataset: {len(tfs_present)} / {len(tfs)}")


    # ── Step 3: GENIE3/GRNBoost2 co-expression network ───────────
    # GRNBoost2 is faster than GENIE3 and produces equivalent results
    print("\n-- Step 3: GRNBoost2 co-expression network --")
    print("This may take 20-60 minutes depending on cell number...")

    if os.path.exists(ADJACENCIES_OUT):
        print("  Loading cached adjacencies.")
        adjacencies = pd.read_csv(ADJACENCIES_OUT)
    else:
        adjacencies = grnboost2(
            expression_data = counts,
            tf_names        = tfs_present,
            verbose         = True
        )
        adjacencies.to_csv(ADJACENCIES_OUT, index=False)
        print(f"  Adjacencies saved: {len(adjacencies)} TF-target links")

    print(f"Adjacencies: {len(adjacencies)} TF-target pairs")
    print(adjacencies.head())


    # ── Step 4: Build modules from adjacencies ────────────────────
    print("\n-- Step 4: Building co-expression modules --")

    modules = list(modules_from_adjacencies(adjacencies, counts))
    print(f"Modules built: {len(modules)}")


    # ── Step 5: RcisTarget – prune to regulons ───────────────────
    print("\n-- Step 5: RcisTarget regulon pruning --")
    print("Loading ranking databases...")

    dbs = [RankingDatabase(fname=db, name=os.path.basename(db))
           for db in DB_FILES]

    for db in dbs:
        print(f"  Loaded: {db.name}")

    print("Pruning modules to regulons (checking motif enrichment)...")
    if os.path.exists(REGULONS_PKL):
        import pickle
        print("  Loading cached regulons from pickle.")
        with open(REGULONS_PKL, 'rb') as f:
            regulons = pickle.load(f)
        print(f"  Loaded {len(regulons)} regulons from cache.")
    else:
        print("  Processing database 1/2 (synchronous, single-process)...")
        df_regulons_1 = prune2df([dbs[0]], modules, MOTIF_ANNOTATIONS,
                                  num_workers=1,
                                  module_chunksize=50,
                                  client_or_address="synchronous")
        print(f"  DB1 done: {len(df_regulons_1)} rows")

        print("  Processing database 2/2 (synchronous, single-process)...")
        df_regulons_2 = prune2df([dbs[1]], modules, MOTIF_ANNOTATIONS,
                                  num_workers=1,
                                  module_chunksize=50,
                                  client_or_address="synchronous")
        print(f"  DB2 done: {len(df_regulons_2)} rows")

        df_regulons = pd.concat([df_regulons_1, df_regulons_2])
        # Use index-based dedup — drop_duplicates() would stringify list columns
        df_regulons = df_regulons[~df_regulons.index.duplicated(keep='first')]
        df_regulons.to_csv(REGULONS_OUT)
        print(f"Regulons saved: {len(df_regulons)} rows")

        regulons = df2regulons(df_regulons)
        print(f"Regulons converted: {len(regulons)}")

        import pickle
        with open(REGULONS_PKL, 'wb') as f:
            pickle.dump(regulons, f)
        print(f"  Regulons pickled for caching.")


    # ── Step 6: AUCell – score cells ─────────────────────────────
    print("\n-- Step 6: AUCell regulon activity scoring --")

    auc_mtx = aucell(counts, regulons, num_workers=1)
    auc_mtx.to_csv(AUC_OUT)
    print(f"AUCell scores saved: {auc_mtx.shape}")
    print(auc_mtx.head())


    # ── Step 7: Summary ──────────────────────────────────────────
    print("\n-- Summary --")
    print(f"Cells scored   : {auc_mtx.shape[0]}")
    print(f"Regulons found : {auc_mtx.shape[1]}")
    print(f"\nOutput files saved to: {OUT_DIR}")
    print(f"  adjacencies.csv    – TF-target co-expression links")
    print(f"  regulons.csv       – pruned regulons with motif evidence")
    print(f"  auc_scores.csv     – per-cell regulon activity scores")
    print("\nNext: load auc_scores.csv back into R for integration with chromVAR")