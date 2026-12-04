"""
Motif_scan.py — Stage 3 of CellOracle ATAC-derived base GRN pipeline
GSE195887 EAE Mouse Spleen Neutrophils

Pipeline order:
    1. Cicero_baseGRN.R        → all_peaks.csv + cicero_connections.csv
    2. TSS_annotation.py       → cicero_peak_gene_links.csv
    3. Motif_scan.py  [HERE]   → base_GRN_atac.csv
    4. CellOracle_depth.py     → TF perturbation analysis

Strategy:
    gimmemotifs and pybedtools are unavailable on Windows.
    CellOracle provides a pre-built mm10 promoter base GRN
    (motif-scanned at fpr=0.02 with gimme.vertebrate.v5.0).
    We load that GRN and restrict it to the genes that have
    accessible chromatin in our neutrophil scATAC data, as
    identified by the Cicero peak-gene links from Stage 2.

    This follows CellOracle Option 3 (promoter database) combined
    with the ATAC accessibility filter from Option 1.

Input:
    D:/GSE195887/outputs/depth_analysis/CellOracle/baseGRN/
        cicero_peak_gene_links.csv  — columns: peak_id, gene_short_name, coaccess

Output:
    D:/GSE195887/outputs/depth_analysis/CellOracle/baseGRN/
        base_GRN_atac.csv           — columns: source (TF), target (gene), weight
        motif_scan_qc.csv           — QC summary
        top_TF_barplot.pdf          — bar chart of top TFs by target gene count

Run in celloracle_env:
    D:\\GSE195887\\celloracle_env\\Scripts\\activate
    python Motif_scan.py
"""

import os
import sys
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import celloracle as co


# ── Paths ─────────────────────────────────────────────────────────────────────
BASE_GRN_DIR    = r"D:\GSE195887\outputs\depth_analysis\CellOracle\baseGRN"
LINKS_CSV       = os.path.join(BASE_GRN_DIR, "cicero_peak_gene_links.csv")
OUT_GRN_CSV     = os.path.join(BASE_GRN_DIR, "base_GRN_atac.csv")
OUT_QC_CSV      = os.path.join(BASE_GRN_DIR, "motif_scan_qc.csv")
OUT_PLOT_PDF    = os.path.join(BASE_GRN_DIR, "top_TF_barplot.pdf")

# ── Parameters ─────────────────────────────────────────────────────────────────
GRN_VERSION     = "mm10_gimmemotifsv5_fpr2"   # CellOracle pre-built version
TOP_N_TFS_PLOT  = 40                           # number of TFs to show in barplot


# ── Main ──────────────────────────────────────────────────────────────────────
if __name__ == "__main__":

    print("=" * 60)
    print("Motif_scan.py — CellOracle ATAC base GRN pipeline")
    print(f"Strategy : CellOracle pre-built promoter GRN ({GRN_VERSION})")
    print(f"           filtered to ATAC-accessible genes (Cicero Stage 2)")
    print("=" * 60)

    # ── Validate input ─────────────────────────────────────────
    if not os.path.isfile(LINKS_CSV):
        print(f"\nERROR: Input file not found: {LINKS_CSV}")
        print("       Run TSS_annotation.py first.")
        sys.exit(1)

    # ── Step 1: Load CellOracle pre-built mm10 promoter base GRN ──
    print(f"\n-- Step 1: Loading CellOracle pre-built promoter base GRN --")
    print(f"  Version: {GRN_VERSION}")

    try:
        grn_raw = co.data.load_mouse_promoter_base_GRN(version=GRN_VERSION)
    except Exception as e:
        print(f"\nERROR loading pre-built GRN: {e}")
        sys.exit(1)

    print(f"  Raw GRN shape        : {grn_raw.shape[0]:,} rows × {grn_raw.shape[1]:,} columns")

    # Identify metadata vs TF columns
    meta_cols = ["peak_id", "gene_short_name"]
    tf_cols   = [c for c in grn_raw.columns if c not in meta_cols]
    print(f"  TF columns           : {len(tf_cols):,}")
    print(f"  Unique genes (raw)   : {grn_raw['gene_short_name'].nunique():,}")
    print(f"  Unique peaks (raw)   : {grn_raw['peak_id'].nunique():,}")

    n_before = len(grn_raw)
    n_tfs_before = len(tf_cols)
    n_genes_before = grn_raw["gene_short_name"].nunique()

    # ── Step 2: Load Cicero peak-gene links (ATAC accessibility filter) ──
    print(f"\n-- Step 2: Loading Cicero peak-gene links (ATAC accessibility) --")
    links_df = pd.read_csv(LINKS_CSV)
    print(f"  Peak-gene links      : {len(links_df):,}")
    print(f"  Columns              : {list(links_df.columns)}")

    # Confirm expected columns
    if "gene_short_name" not in links_df.columns:
        print(f"\nERROR: 'gene_short_name' column not found in {LINKS_CSV}")
        print(f"  Found columns: {list(links_df.columns)}")
        sys.exit(1)

    atac_genes = set(links_df["gene_short_name"].dropna().astype(str))
    print(f"  Unique ATAC genes    : {len(atac_genes):,}")

    # ── Step 3: Filter pre-built GRN to ATAC-accessible genes ──
    print(f"\n-- Step 3: Filtering pre-built GRN to ATAC-accessible genes --")

    grn_filtered = grn_raw[grn_raw["gene_short_name"].isin(atac_genes)].copy()
    n_after  = len(grn_filtered)
    n_genes_after = grn_filtered["gene_short_name"].nunique()
    print(f"  Rows before filter   : {n_before:,}")
    print(f"  Rows after filter    : {n_after:,}  ({n_after/n_before:.1%} retained)")
    print(f"  Genes before filter  : {n_genes_before:,}")
    print(f"  Genes after filter   : {n_genes_after:,}")
    genes_not_in_grn = atac_genes - set(grn_raw["gene_short_name"])
    print(f"  ATAC genes absent from promoter GRN: {len(genes_not_in_grn):,}")

    if grn_filtered.empty:
        print("\nERROR: No rows remained after filtering. "
              "Check that gene names match between sources.")
        sys.exit(1)

    # ── Step 4: Convert from wide matrix to long edge list ─────
    print(f"\n-- Step 4: Converting to long-format edge list --")
    print(f"  Melting {n_after:,} rows × {len(tf_cols):,} TF columns...")

    # Keep only TF columns + target gene; melt to (source, target, weight)
    grn_wide = grn_filtered[["gene_short_name"] + tf_cols].copy()

    # Group by gene first — take max weight if multiple peaks map to same gene
    # (handles cases where a gene has >1 promoter peak in the GRN)
    grn_wide = grn_wide.groupby("gene_short_name")[tf_cols].max().reset_index()
    print(f"  Unique gene rows after max-groupby: {len(grn_wide):,}")

    # Melt to long format
    grn_long = grn_wide.melt(
        id_vars    = "gene_short_name",
        value_vars = tf_cols,
        var_name   = "source",
        value_name = "weight"
    )

    # Rename and filter zero weights
    grn_long = grn_long.rename(columns={"gene_short_name": "target"})
    grn_long = grn_long[grn_long["weight"] > 0][["source", "target", "weight"]].copy()
    grn_long = grn_long.reset_index(drop=True)

    n_edges = len(grn_long)
    n_tfs_final    = grn_long["source"].nunique()
    n_genes_final  = grn_long["target"].nunique()
    print(f"  TF-gene edges        : {n_edges:,}")
    print(f"  Unique TFs           : {n_tfs_final:,}")
    print(f"  Unique target genes  : {n_genes_final:,}")

    # ── Step 5: Save base_GRN_atac.csv ─────────────────────────
    print(f"\n-- Step 5: Saving outputs --")
    grn_long.to_csv(OUT_GRN_CSV, index=False)
    sz_kb = os.path.getsize(OUT_GRN_CSV) / 1024
    print(f"  base_GRN_atac.csv    : {n_edges:,} rows, {sz_kb:.0f} KB  →  {OUT_GRN_CSV}")
    print(f"  Columns              : {list(grn_long.columns)}")
    print(f"  Sample:\n{grn_long.head(6).to_string(index=False)}")

    # ── Step 6: QC summary ─────────────────────────────────────
    # Distribution of targets per TF
    targets_per_tf  = grn_long.groupby("source")["target"].nunique()
    tfs_per_target  = grn_long.groupby("target")["source"].nunique()

    qc = pd.DataFrame({
        "metric": [
            "Pre-built GRN rows (mm10 promoter)",
            "Pre-built GRN unique genes",
            "Pre-built GRN unique TF columns",
            "ATAC-accessible genes (Cicero)",
            "ATAC genes matched in promoter GRN",
            "ATAC genes absent from promoter GRN",
            "Rows after ATAC filter",
            "Gene retention rate (%)",
            "Final TF-gene edges",
            "Unique TFs in final GRN",
            "Unique target genes in final GRN",
            "Median targets per TF",
            "Max targets per TF",
            "Median TFs per target gene",
            "Max TFs per target gene",
        ],
        "value": [
            n_before,
            n_genes_before,
            n_tfs_before,
            len(atac_genes),
            n_genes_after,
            len(genes_not_in_grn),
            n_after,
            round(n_genes_after / n_genes_before * 100, 2),
            n_edges,
            n_tfs_final,
            n_genes_final,
            round(targets_per_tf.median(), 1),
            int(targets_per_tf.max()),
            round(tfs_per_target.median(), 1),
            int(tfs_per_target.max()),
        ]
    })
    qc.to_csv(OUT_QC_CSV, index=False)
    print(f"\n  motif_scan_qc.csv    →  {OUT_QC_CSV}")
    print(qc.to_string(index=False))

    # ── Step 7: Top-TF barplot ──────────────────────────────────
    print(f"\n-- Step 6: Saving top-TF barplot --")

    top_tfs = (targets_per_tf
               .sort_values(ascending=False)
               .head(TOP_N_TFS_PLOT))

    fig, ax = plt.subplots(figsize=(10, TOP_N_TFS_PLOT * 0.28 + 2))
    ypos = np.arange(len(top_tfs))
    ax.barh(ypos, top_tfs.values, color="steelblue", edgecolor="white",
            linewidth=0.3)
    ax.set_yticks(ypos)
    ax.set_yticklabels(top_tfs.index.tolist(), fontsize=8)
    ax.invert_yaxis()
    ax.set_xlabel("Number of target genes")
    ax.set_title(
        f"Top {TOP_N_TFS_PLOT} TFs by target gene count\n"
        f"(mm10 promoter GRN × ATAC-accessible genes, n_edges={n_edges:,})",
        fontsize=10
    )
    fig.tight_layout()
    fig.savefig(OUT_PLOT_PDF, bbox_inches="tight", dpi=150)
    plt.close(fig)
    print(f"  top_TF_barplot.pdf   →  {OUT_PLOT_PDF}")

    # ── Final confirmation ──────────────────────────────────────
    print("\n" + "=" * 60)
    if os.path.isfile(OUT_GRN_CSV):
        print(f"✓ OUTPUT CONFIRMED: {OUT_GRN_CSV}")
        final_df = pd.read_csv(OUT_GRN_CSV, nrows=2)
        print(f"  Columns: {list(final_df.columns)}")
        assert list(final_df.columns) == ["source", "target", "weight"], \
            "Column name mismatch — check output format"
        print(f"  Rows   : {n_edges:,}")
        print(f"  TFs    : {n_tfs_final:,}")
        print(f"  Genes  : {n_genes_final:,}")
    else:
        print(f"✗ ERROR: Output file not created: {OUT_GRN_CSV}")
        sys.exit(1)

    print("\nNext step: CellOracle_depth.py")
    print("  Input: base_GRN_atac.csv (source, target, weight)")
    print("=" * 60)
