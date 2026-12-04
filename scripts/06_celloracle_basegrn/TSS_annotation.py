"""
TSS_annotation.py — Stage 2 of CellOracle ATAC-derived base GRN pipeline
GSE195887 EAE Mouse Spleen Neutrophils

Pipeline order:
    1. Cicero_baseGRN.R        → all_peaks.csv + cicero_connections.csv
    2. TSS_annotation.py [HERE] → cicero_peak_gene_links.csv
    3. Motif_scan.py            → base_GRN_atac.csv

Purpose:
    Annotate Cicero ATAC peaks against CellOracle's bundled mm10 TSS reference
    (pure pandas — no pybedtools required), then integrate with Cicero
    co-accessibility data to produce peak→gene links.

Inputs (from Cicero_baseGRN.R):
    D:/GSE195887/outputs/depth_analysis/CellOracle/baseGRN/all_peaks.csv
    D:/GSE195887/outputs/depth_analysis/CellOracle/baseGRN/cicero_connections.csv

Output:
    D:/GSE195887/outputs/depth_analysis/CellOracle/baseGRN/cicero_peak_gene_links.csv
        columns: peak_id, gene_short_name, coaccess

Run in celloracle_env:
    D:\\GSE195887\\celloracle_env\\Scripts\\activate
    python TSS_annotation.py
"""

import os
import sys
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# ── Paths ────────────────────────────────────────────────────────────────────
BASE_GRN_DIR = r"D:\GSE195887\outputs\depth_analysis\CellOracle\baseGRN"

ALL_PEAKS_CSV      = os.path.join(BASE_GRN_DIR, "all_peaks.csv")
CICERO_CONNS_CSV   = os.path.join(BASE_GRN_DIR, "cicero_connections.csv")
OUT_LINKS_CSV      = os.path.join(BASE_GRN_DIR, "cicero_peak_gene_links.csv")
OUT_QC_CSV         = os.path.join(BASE_GRN_DIR, "tss_annotation_qc.csv")
OUT_DIST_PDF       = os.path.join(BASE_GRN_DIR, "cicero_coaccess_distribution.pdf")

# ── Parameters ───────────────────────────────────────────────────────────────
REF_GENOME        = "mm10"
COACCESS_THRESH   = 0.8    # minimum co-accessibility to retain a connection


# ── Locate bundled CellOracle TSS reference BED ──────────────────────────────
def _find_tss_bed(ref_genome):
    """
    Locate the bundled TSS BED file inside the installed celloracle package.
    Returns the file path as a string.
    Raises FileNotFoundError if not found.
    """
    try:
        from celloracle.motif_analysis import __path__ as _ma_path
        candidate = os.path.join(_ma_path[0], "tss_ref_data",
                                 f"{ref_genome}_tss_info.bed")
        if os.path.isfile(candidate):
            return candidate
    except Exception:
        pass

    # Fallback: search sys.path
    for sp in sys.path:
        candidate = os.path.join(sp, "celloracle", "motif_analysis",
                                 "tss_ref_data", f"{ref_genome}_tss_info.bed")
        if os.path.isfile(candidate):
            return candidate

    raise FileNotFoundError(
        f"Cannot locate bundled CellOracle TSS BED for {ref_genome}. "
        "Check that celloracle is installed in the active environment."
    )


# ── Peak string parser ────────────────────────────────────────────────────────
def _peaks_to_df(peak_list):
    """
    Convert a list of peak strings in chr_start_end or chr:start-end format
    to a DataFrame with columns: chrom, start, end, peak_id.
    Both '_'-separated and ':'/'-'-separated formats are handled.
    """
    rows = []
    for p in peak_list:
        p = str(p).strip()
        # Normalise to underscore format
        normed = p.replace(":", "_").replace("-", "_")
        parts = normed.split("_")
        if len(parts) < 3:
            continue
        # Handle cases like chr1_1234_5678 (3 parts) or
        # chrUn_gl456354_1234_5678 (4 parts — chr name contains underscore)
        if len(parts) == 3:
            chrom, start, end = parts[0], parts[1], parts[2]
        else:
            # Last two parts are start/end; everything before is chrom
            end   = parts[-1]
            start = parts[-2]
            chrom = "_".join(parts[:-2])
        try:
            rows.append({
                "peak_id": p,
                "chrom":   chrom,
                "start":   int(start),
                "end":     int(end)
            })
        except ValueError:
            continue
    return pd.DataFrame(rows)


# ── Pure-pandas TSS overlap ───────────────────────────────────────────────────
def _annotate_tss_pandas(peak_df, tss_bed_path, verbose=True):
    """
    Annotate peaks with TSS gene names using pure pandas interval overlap.
    No pybedtools required.

    TSS BED format (CellOracle bundled): chrom, start, end, name, score, strand
    Peak format: peak_id, chrom, start, end

    Returns DataFrame with columns: peak_id, gene_short_name
    (one row per peak-gene overlap; a peak can overlap multiple TSS entries)
    """
    # Load TSS reference
    tss = pd.read_csv(tss_bed_path, sep="\t", header=None,
                      names=["chrom", "start", "end", "gene_short_name",
                             "score", "strand"],
                      low_memory=False)
    tss["start"] = tss["start"].astype(int)
    tss["end"]   = tss["end"].astype(int)

    if verbose:
        print(f"  TSS reference entries: {len(tss):,}")
        print(f"  TSS chromosomes      : {tss['chrom'].nunique()}")
        print(f"  Peaks to annotate    : {len(peak_df):,}")

    # Chromosome-by-chromosome overlap (memory-efficient, no pybedtools)
    # Condition: peak.start < tss.end  AND  peak.end > tss.start (half-open)
    hits = []
    chroms_in_peaks = peak_df["chrom"].unique()
    for chrom in chroms_in_peaks:
        p_chr  = peak_df[peak_df["chrom"] == chrom][["peak_id", "start", "end"]]
        t_chr  = tss[tss["chrom"] == chrom][["gene_short_name", "start", "end"]]
        if p_chr.empty or t_chr.empty:
            continue
        # Cross-join then filter — feasible because per-chromosome counts are small
        merged = p_chr.assign(key=1).merge(t_chr.assign(key=1), on="key").drop("key", axis=1)
        overlapping = merged[
            (merged["start_x"] < merged["end_y"]) &
            (merged["end_x"]   > merged["start_y"])
        ][["peak_id", "gene_short_name"]]
        hits.append(overlapping)

    if not hits:
        return pd.DataFrame(columns=["peak_id", "gene_short_name"])

    result = pd.concat(hits, ignore_index=True).drop_duplicates()
    if verbose:
        print(f"  Peaks overlapping TSS: {result['peak_id'].nunique():,}")
        print(f"  Unique genes annotated: {result['gene_short_name'].nunique():,}")
    return result


# ── Integrate TSS + Cicero connections (mirrors CellOracle tutorial) ──────────
def _integrate_tss_cicero(tss_peak_df, cicero_df, coaccess_thresh, verbose=True):
    """
    Pure-pandas reimplementation of CellOracle's integrate_tss_peak_with_cicero().

    Logic (mirrors process_cicero_data.py exactly):
        1. TSS-overlapping peaks get coaccess = 1.0 (direct promoter contact)
        2. Any other peak that is co-accessible with a TSS-overlapping peak
           (coaccess >= coaccess_thresh) is linked to that gene
        3. Both are merged; per (peak, gene) the max coaccess is kept

    Args:
        tss_peak_df:     DataFrame with columns peak_id, gene_short_name
        cicero_df:       DataFrame with columns Peak1, Peak2, coaccess
        coaccess_thresh: Minimum co-accessibility score to retain

    Returns:
        DataFrame with columns: peak_id, gene_short_name, coaccess
    """
    tss = tss_peak_df.copy()
    tss["coaccess"] = 1.0  # direct TSS overlap → set to 1

    # Filter Cicero connections to threshold
    conns = cicero_df[cicero_df["coaccess"] >= coaccess_thresh].copy()

    if verbose:
        print(f"  Cicero connections total       : {len(cicero_df):,}")
        print(f"  After coaccess >= {coaccess_thresh} filter: {len(conns):,}")

    # Join: cicero Peak1 must overlap TSS → propagate gene to Peak2
    cicero_tss = pd.merge(
        conns,
        tss.rename(columns={"peak_id": "Peak1"})[["Peak1", "gene_short_name"]],
        on="Peak1",
        how="inner"
    )
    cicero_tss = cicero_tss.rename(columns={"Peak2": "peak_id"})[
        ["peak_id", "gene_short_name", "coaccess"]
    ]
    cicero_tss = cicero_tss[cicero_tss["coaccess"] > 0]

    # Also try Peak2 as TSS → propagate gene to Peak1 (bidirectional)
    cicero_tss2 = pd.merge(
        conns,
        tss.rename(columns={"peak_id": "Peak2"})[["Peak2", "gene_short_name"]],
        on="Peak2",
        how="inner"
    )
    cicero_tss2 = cicero_tss2.rename(columns={"Peak1": "peak_id"})[
        ["peak_id", "gene_short_name", "coaccess"]
    ]
    cicero_tss2 = cicero_tss2[cicero_tss2["coaccess"] > 0]

    # Merge all three sources and take max coaccess per (peak, gene)
    combined = pd.concat([cicero_tss, cicero_tss2, tss], ignore_index=True)
    combined = (combined
                .groupby(["peak_id", "gene_short_name"], as_index=False)["coaccess"]
                .max())

    if verbose:
        print(f"  Peak-gene links (combined)     : {len(combined):,}")
        print(f"  Unique peaks with gene link    : {combined['peak_id'].nunique():,}")
        print(f"  Unique genes linked            : {combined['gene_short_name'].nunique():,}")

    return combined


# ── QC plot ───────────────────────────────────────────────────────────────────
def _qc_plot(cicero_df, coaccess_thresh, out_path):
    """Save co-accessibility score distribution PDF with threshold line."""
    scores = cicero_df["coaccess"].dropna().values
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.hist(scores, bins=60, color="steelblue", edgecolor="white", linewidth=0.3)
    ax.axvline(coaccess_thresh, color="firebrick", linestyle="--", linewidth=1.5,
               label=f"Threshold = {coaccess_thresh}")
    n_pass = (scores >= coaccess_thresh).sum()
    ax.set_xlabel("Co-accessibility score")
    ax.set_ylabel("Number of connections")
    ax.set_title(f"Cicero co-accessibility score distribution\n"
                 f"Total: {len(scores):,}  |  Pass threshold: {n_pass:,}")
    ax.legend()
    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight", dpi=150)
    plt.close(fig)
    print(f"  Distribution plot saved: {out_path}")


# ── Main ──────────────────────────────────────────────────────────────────────
if __name__ == "__main__":

    print("=" * 60)
    print("TSS_annotation.py — CellOracle ATAC base GRN pipeline")
    print(f"Reference genome : {REF_GENOME}")
    print(f"Co-access threshold: {COACCESS_THRESH}")
    print("=" * 60)

    # ── Validate inputs ───────────────────────────────────────
    for path, label in [(ALL_PEAKS_CSV, "all_peaks.csv"),
                        (CICERO_CONNS_CSV, "cicero_connections.csv")]:
        if not os.path.isfile(path):
            print(f"\nERROR: Input file not found: {path}")
            print("       Run Cicero_baseGRN.R first to generate this file.")
            sys.exit(1)

    # ── Step 1: Load peaks ────────────────────────────────────
    print("\n-- Step 1: Loading peaks --")
    raw_peaks = pd.read_csv(ALL_PEAKS_CSV)
    # Handle both 'x' column (R write.csv default) and plain first column
    peak_col = "x" if "x" in raw_peaks.columns else raw_peaks.columns[0]
    peak_list = raw_peaks[peak_col].dropna().tolist()
    print(f"  Peaks loaded: {len(peak_list):,}")

    peak_df = _peaks_to_df(peak_list)
    n_parse_fail = len(peak_list) - len(peak_df)
    if n_parse_fail > 0:
        print(f"  WARNING: {n_parse_fail} peaks could not be parsed and were skipped.")
    print(f"  Peaks parsed: {len(peak_df):,}")
    print(f"  Example: {peak_df['peak_id'].iloc[0]}")

    # ── Step 2: Locate TSS BED ────────────────────────────────
    print(f"\n-- Step 2: Locating CellOracle bundled TSS BED ({REF_GENOME}) --")
    try:
        tss_bed_path = _find_tss_bed(REF_GENOME)
        print(f"  TSS BED found: {tss_bed_path}")
    except FileNotFoundError as e:
        print(f"\nERROR: {e}")
        sys.exit(1)

    # ── Step 3: TSS annotation ────────────────────────────────
    print("\n-- Step 3: Annotating peaks against mm10 TSS --")
    tss_peak_df = _annotate_tss_pandas(peak_df, tss_bed_path, verbose=True)

    if tss_peak_df.empty:
        print("\nERROR: No peaks overlapped any TSS. Check peak format.")
        print("  Expected: chr_start_end (e.g. chr1_3094484_3095488)")
        print(f"  Got     : {peak_list[:3]}")
        sys.exit(1)

    tss_fraction = tss_peak_df["peak_id"].nunique() / len(peak_df)
    print(f"  TSS overlap fraction: {tss_fraction:.1%} of all peaks")

    # ── Step 4: Load Cicero connections ───────────────────────
    print("\n-- Step 4: Loading Cicero connections --")
    cicero_df = pd.read_csv(CICERO_CONNS_CSV)
    print(f"  Connections loaded: {len(cicero_df):,}")

    # Validate required columns
    required_cols = {"Peak1", "Peak2", "coaccess"}
    missing_cols = required_cols - set(cicero_df.columns)
    if missing_cols:
        print(f"\nERROR: cicero_connections.csv missing columns: {missing_cols}")
        print(f"  Columns found: {list(cicero_df.columns)}")
        sys.exit(1)

    cicero_df = cicero_df.dropna(subset=["coaccess"])
    print(f"  Non-null coaccess entries: {len(cicero_df):,}")

    # ── Step 5: Co-accessibility distribution plot ────────────
    print("\n-- Step 5: Saving distribution plot --")
    _qc_plot(cicero_df, COACCESS_THRESH, OUT_DIST_PDF)

    # ── Step 6: Integrate TSS + Cicero ───────────────────────
    print("\n-- Step 6: Integrating TSS peaks with Cicero connections --")
    print(f"  (Following CellOracle tutorial Option 1 — Cicero path)")

    # Try CellOracle built-in function first (pure pandas, no pybedtools needed)
    links_df = None
    try:
        from celloracle.motif_analysis.process_cicero_data import integrate_tss_peak_with_cicero
        # CellOracle's function expects tss_peak with chr/start/end/gene_short_name
        # OR peak_id/gene_short_name — we have peak_id/gene_short_name → use directly
        links_df = integrate_tss_peak_with_cicero(
            tss_peak=tss_peak_df,
            cicero_connections=cicero_df
        )
        # Apply threshold after integration (CellOracle keeps coaccess > 0 internally)
        links_df = links_df[links_df["coaccess"] >= COACCESS_THRESH].copy()
        # TSS-direct peaks have coaccess=1 and should always be kept
        direct_tss = tss_peak_df.copy()
        direct_tss["coaccess"] = 1.0
        links_df = pd.concat([links_df, direct_tss], ignore_index=True)
        links_df = (links_df
                    .groupby(["peak_id", "gene_short_name"], as_index=False)["coaccess"]
                    .max())
        print("  Used CellOracle built-in integrate_tss_peak_with_cicero.")
    except Exception as e:
        print(f"  Built-in function unavailable ({e}) — using local reimplementation.")
        links_df = _integrate_tss_cicero(
            tss_peak_df=tss_peak_df,
            cicero_df=cicero_df,
            coaccess_thresh=COACCESS_THRESH,
            verbose=True
        )

    print(f"\n  Final peak-gene links: {len(links_df):,}")
    print(f"  Unique peaks          : {links_df['peak_id'].nunique():,}")
    print(f"  Unique genes          : {links_df['gene_short_name'].nunique():,}")

    # ── Step 7: Save output ───────────────────────────────────
    print("\n-- Step 7: Saving outputs --")

    # Primary output for Motif_scan.py
    links_df.to_csv(OUT_LINKS_CSV, index=False)
    print(f"  cicero_peak_gene_links.csv: {len(links_df):,} rows  →  {OUT_LINKS_CSV}")
    print(f"  Columns: {list(links_df.columns)}")
    print(f"  Sample:\n{links_df.head(5).to_string(index=False)}")

    # QC summary
    qc = pd.DataFrame({
        "metric": [
            "Peaks input (all_peaks.csv)",
            "Peaks parsed successfully",
            "Peaks overlapping mm10 TSS",
            "TSS overlap fraction (%)",
            "Cicero connections total",
            "Cicero connections (non-null coaccess)",
            f"Connections after threshold ({COACCESS_THRESH})",
            "Final peak-gene links",
            "Unique peaks with gene link",
            "Unique genes linked"
        ],
        "value": [
            len(peak_list),
            len(peak_df),
            tss_peak_df["peak_id"].nunique(),
            round(tss_fraction * 100, 2),
            len(pd.read_csv(CICERO_CONNS_CSV)),
            len(cicero_df),
            int((cicero_df["coaccess"] >= COACCESS_THRESH).sum()),
            len(links_df),
            links_df["peak_id"].nunique(),
            links_df["gene_short_name"].nunique()
        ]
    })
    qc.to_csv(OUT_QC_CSV, index=False)
    print(f"  tss_annotation_qc.csv saved: {OUT_QC_CSV}")

    # ── Final confirmation ────────────────────────────────────
    print("\n" + "=" * 60)
    if os.path.isfile(OUT_LINKS_CSV):
        sz = os.path.getsize(OUT_LINKS_CSV) / 1024
        print(f"✓ OUTPUT CONFIRMED: {OUT_LINKS_CSV}")
        print(f"  Size: {sz:.1f} KB  |  Rows: {len(links_df):,}")
    else:
        print(f"✗ ERROR: Output file not created: {OUT_LINKS_CSV}")
        sys.exit(1)

    print("\nNext step: Motif_scan.py")
    print("  Input: cicero_peak_gene_links.csv")
    print("=" * 60)
