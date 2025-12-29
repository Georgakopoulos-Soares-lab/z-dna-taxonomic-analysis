#!/usr/bin/env python3
"""
Compute Z-DNA enrichment around transcription start (TSS) and end sites (TES).

Expected input:
    --parquet   Annotation file produced by annotate_zdna.py
    --out       Output TSV file
    --wup       Upstream window (default 150)
    --wdown     Downstream window (default 150)

Output:
    A table with one row per assembly containing:
        TSS_-150 .. TSS_+150
        TES_-150  .. TES_+150
    Where each entry is the fraction of genes with ≥1 Z-DNA overlap
    at that relative position.
"""

import argparse
import pandas as pd
import numpy as np
import pyranges as pr
import re


# ----------------------------------------------------------------------
# Load gene features and Z-DNA coordinates
# ----------------------------------------------------------------------
def load_genes_and_z(parquet_path, end_is_inclusive=True):
    """Load gene rows and Z-DNA rows from a single annotation parquet file."""
    df = pd.read_parquet(parquet_path)

    base = parquet_path.split("/")[-1]
    m = re.match(r"^(GC[FA]_\d+\.\d+)", base)
    assembly = m.group(1) if m else base.replace("_ann.parquet", "")

    genes = df.loc[df["feature_type"] == "gene", :]
    genes = genes[["chromosome", "feature_ID", "feature_start", "feature_end", "feature_strand"]].copy()

    zdna = df.loc[df["zdna_start"].notna() & df["zdna_end"].notna(),
                  ["chromosome", "zdna_start", "zdna_end"]].copy()

    if genes.empty:
        return assembly, pd.DataFrame(), pd.DataFrame()

    genes["Assembly"] = assembly
    genes["Chromosome"] = genes["chromosome"].astype("string")
    genes["Start"] = genes["feature_start"].astype(np.int64)
    genes["End"] = genes["feature_end"].astype(np.int64)
    genes["Strand"] = genes["feature_strand"].astype(str)
    genes["GeneID"] = genes["feature_ID"].astype(str)
    genes["KeyChrom"] = genes["Assembly"] + "||" + genes["Chromosome"]

    if zdna.empty:
        return assembly, genes, pd.DataFrame()

    zdna["Assembly"] = assembly
    zdna["Chromosome"] = zdna["chromosome"].astype("string")
    zdna["Start"] = zdna["zdna_start"].astype(np.int64)
    zdna["End"] = zdna["zdna_end"].astype(np.int64)
    if end_is_inclusive:
        zdna["End"] += 1  # convert to end-exclusive
    zdna["KeyChrom"] = zdna["Assembly"] + "||" + zdna["Chromosome"]

    return assembly, genes[["KeyChrom", "GeneID", "Start", "End", "Strand"]], \
           zdna[["KeyChrom", "Start", "End"]]


# ----------------------------------------------------------------------
# TSS/TES window construction
# ----------------------------------------------------------------------
def build_anchor_windows(genes_df, w_up, w_down):
    """Construct genomic windows around TSS and TES."""
    g = genes_df.copy()
    plus = (g["Strand"].values == "+")

    tss_anchor = np.where(plus, g["Start"].values, g["End"].values)
    tes_anchor = np.where(plus, g["End"].values, g["Start"].values)

    def make(anchor, label, up, down):
        start = (anchor - up).astype(np.int64)
        end   = (anchor + down + 1).astype(np.int64)
        start = np.maximum(start, 0)
        return pd.DataFrame({
            "KeyChrom": g["KeyChrom"].values,
            "GeneID": g["GeneID"].values,
            "Strand": g["Strand"].values,
            "AnchorPos": anchor.astype(np.int64),
            "Anchor": label,
            "Start": start,
            "End": end
        })

    tss_df = make(tss_anchor, "TSS", w_up, w_down)
    tes_df = make(tes_anchor, "TES", w_down, w_up)

    return pd.concat([tss_df, tes_df], ignore_index=True)


# ----------------------------------------------------------------------
# Overlaps → relative position ranges
# ----------------------------------------------------------------------
def overlaps_to_rel_ranges(ov_df, window):
    """Convert raw overlaps to ranges in window-relative coordinates."""
    if ov_df.empty:
        return pd.DataFrame(columns=["GeneID", "Anchor", "a", "b"])

    s_win = ov_df["Start"].to_numpy(np.int64)
    e_win = ov_df["End"].to_numpy(np.int64)
    s_z   = ov_df["Start_z"].to_numpy(np.int64)
    e_z   = ov_df["End_z"].to_numpy(np.int64)

    o_start = np.maximum(s_win, s_z)
    o_end   = np.minimum(e_win, e_z)

    anchor = ov_df["AnchorPos"].to_numpy(np.int64)
    strand = ov_df["Strand"].to_numpy(str)

    rel_a = o_start - anchor
    rel_b = o_end   - anchor

    neg = (strand == "-")
    rel_a[neg], rel_b[neg] = -rel_b[neg], -rel_a[neg]

    W = int(window)
    rel_a = np.maximum(rel_a, -W)
    rel_b = np.minimum(rel_b,  W + 1)

    keep = rel_b > rel_a
    if not np.any(keep):
        return pd.DataFrame(columns=["GeneID", "Anchor", "a", "b"])

    return pd.DataFrame({
        "GeneID": ov_df.loc[keep, "GeneID"].values,
        "Anchor": ov_df.loc[keep, "Anchor"].values,
        "a": (rel_a[keep] + W).astype(np.int32),
        "b": (rel_b[keep] + W).astype(np.int32),
    })


# ----------------------------------------------------------------------
# Coverage accumulation
# ----------------------------------------------------------------------
def counts_per_position_unique_gene(base_ranges_df, window):
    """
    For each gene, merge its relative-intervals and count whether ≥1
    Z-DNA interval hits each position.
    """
    L = 2 * window + 1
    if base_ranges_df.empty:
        return np.zeros(L), np.zeros(L)

    out = {"TSS": np.zeros(L, dtype=np.int64),
           "TES": np.zeros(L, dtype=np.int64)}

    for anchor in ("TSS", "TES"):
        sub = base_ranges_df[base_ranges_df["Anchor"] == anchor]
        if sub.empty:
            continue

        for gene, g in sub.groupby("GeneID", sort=False):
            a = g["a"].to_numpy(np.int32)
            b = g["b"].to_numpy(np.int32)

            # merge intervals
            order = np.argsort(a, kind="mergesort")
            a, b = a[order], b[order]

            merged = []
            cur_a = cur_b = None

            for ai, bi in zip(a, b):
                if cur_a is None:
                    cur_a, cur_b = int(ai), int(bi)
                elif ai <= cur_b:
                    cur_b = max(cur_b, int(bi))
                else:
                    merged.append((cur_a, cur_b))
                    cur_a, cur_b = int(ai), int(bi)
            if cur_a is not None:
                merged.append((cur_a, cur_b))

            diff = np.zeros(L + 1, dtype=np.int32)
            for ai, bi in merged:
                ai = max(0, min(ai, L - 1))
                bi = max(0, min(bi, L))
                diff[ai] += 1
                diff[bi] -= 1

            out[anchor] += (np.cumsum(diff[:-1]) > 0).astype(np.int64)

    return out["TSS"], out["TES"]


# ----------------------------------------------------------------------
# Main per-assembly computation
# ----------------------------------------------------------------------
def compute_tss_tes(parquet_path, w_up, w_down):
    assembly, genes, zdna = load_genes_and_z(parquet_path)

    if genes.empty:
        return assembly, {}

    win_df = build_anchor_windows(genes, w_up, w_down)

    pr_win  = pr.PyRanges(
        win_df.rename(columns={"KeyChrom": "Chromosome"})
              [["Chromosome", "Start", "End", "Strand", "GeneID", "AnchorPos", "Anchor"]]
    )
    pr_zdna = pr.PyRanges(
        zdna.rename(columns={"KeyChrom": "Chromosome"})
            [["Chromosome", "Start", "End"]]
    ) if not zdna.empty else pr.PyRanges()

    ov = pr_win.join(pr_zdna, suffix="_z").df if len(pr_zdna) else pd.DataFrame()
    rel = overlaps_to_rel_ranges(ov, max(w_up, w_down))

    n_tss = win_df[win_df["Anchor"] == "TSS"]["GeneID"].nunique()
    n_tes = win_df[win_df["Anchor"] == "TES"]["GeneID"].nunique()
    W = max(w_up, w_down)

    counts_tss, counts_tes = counts_per_position_unique_gene(rel, W)
    frac_tss = counts_tss / max(n_tss, 1)
    frac_tes = counts_tes / max(n_tes, 1)

    # slice asymmetric ranges
    i0_tss, i1_tss = W - w_up,  W + w_down
    i0_tes, i1_tes = W - w_down, W + w_up

    tss_slice = frac_tss[i0_tss : i1_tss + 1]
    tes_slice = frac_tes[i0_tes : i1_tes + 1]

    tss_cols = [f"TSS_{p:+d}" for p in range(-w_up,  w_down + 1)]
    tes_cols = [f"TES_{p:+d}" for p in range(-w_down, w_up + 1)]

    result = {"assembly": assembly}
    result.update({c: float(v) for c, v in zip(tss_cols, tss_slice)})
    result.update({c: float(v) for c, v in zip(tes_cols, tes_slice)})
    return assembly, result


# ----------------------------------------------------------------------
# Main CLI
# ----------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="Z-DNA enrichment around TSS/TES.")
    ap.add_argument("--parquet", required=True, help="Annotation parquet file")
    ap.add_argument("--out", required=True, help="Output TSV")
    ap.add_argument("--wup", type=int, default=150, help="Upstream window")
    ap.add_argument("--wdown", type=int, default=50, help="Downstream window")
    args = ap.parse_args()

    assembly, result = compute_tss_tes(args.parquet, args.wup, args.wdown)
    if not result:
        pd.DataFrame([{"assembly": assembly}]).to_csv(args.out, sep="\t", index=False)
        return

    pd.DataFrame([result]).to_csv(args.out, sep="\t", index=False)


if __name__ == "__main__":
    main()
