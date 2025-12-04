#!/usr/bin/env python3
"""
Annotate Z-DNA predictions from ZSeeker against gene features
(gene, CDS, exon) extracted from a GFF3 file using PyRanges.

Expected inputs:
    --gff    Path to a .gff or .gff.gz annotation file
    --zfile  Path to a ZSeeker CSV file
    --out    Output Parquet file (annotation result)

This script performs:
    1. Feature extraction from GFF (gene/CDS/exon)
    2. Reading ZSeeker intervals
    3. Interval overlaps via PyRanges
    4. Construction of feature-only, Z-only and feature+Z overlap rows
    5. Final unified annotation table
"""

import argparse
import pandas as pd
import numpy as np
import pyranges as pr


# ----------------------------------------------------------------------
# Helpers for GFF
# ----------------------------------------------------------------------
def read_gff_features(gff_path: str) -> pr.PyRanges:
    """Read GFF3 and keep only gene/CDS/exon entries."""
    gr = pr.read_gff3(gff_path)
    df = gr.df.copy()

    # Normalize feature names
    features = df["Feature"].astype(str).str.lower()
    keep = features.isin({"gene", "cds", "exon"})
    df = df.loc[keep, ["Chromosome", "Start", "End", "Strand", "Feature"]].copy()

    df["Start"] = df["Start"].astype(int)
    df["End"] = df["End"].astype(int)
    df["Strand"] = df["Strand"].fillna(".").astype(str)

    # Simple feature identifier
    df["feature_ID"] = (
        df["Chromosome"].astype(str) + ":" +
        df["Start"].astype(str) + "-" +
        df["End"].astype(str) + ":" +
        df["Feature"].astype(str)
    )

    return pr.PyRanges(df)


# ----------------------------------------------------------------------
# Helpers for ZSeeker CSV
# ----------------------------------------------------------------------
def read_zseeker(z_path: str) -> pr.PyRanges:
    """Read ZSeeker CSV and convert to PyRanges."""
    df = pd.read_csv(z_path)

    # Expected minimal columns (case-insensitive)
    lc = {c.lower(): c for c in df.columns}

    def pick(*opts):
        for o in opts:
            if o in lc:
                return lc[o]
        return None

    c_chr = pick("chromosome", "chr")
    c_sta = pick("start", "begin", "from")
    c_end = pick("end", "stop", "to")
    c_sc  = pick("z-dna score", "zdna score", "score")
    c_seq = pick("sequence", "seq")

    z = pd.DataFrame({
        "Chromosome": df[c_chr].astype(str),
        "Start": pd.to_numeric(df[c_sta], errors="coerce"),
        "End":   pd.to_numeric(df[c_end], errors="coerce"),
        "ZScore": pd.to_numeric(df[c_sc], errors="coerce"),
        "Sequence": df[c_seq].astype(str)
    })

    z = z.dropna(subset=["Start", "End"]).copy()
    z["Start"] = z["Start"].astype(int)
    z["End"]   = z["End"].astype(int)
    z["Strand"] = "."

    return pr.PyRanges(z)


# ----------------------------------------------------------------------
# Overlaps
# ----------------------------------------------------------------------
def compute_overlaps(features: pr.PyRanges, z: pr.PyRanges) -> pd.DataFrame:
    """Return one row per feature–Z overlap."""
    if len(z) == 0:
        return pd.DataFrame()

    joined = features.join(z, strandedness=False).df
    if joined.empty:
        return pd.DataFrame()

    return pd.DataFrame({
        "chromosome": joined["Chromosome"],
        "feature_type": joined["Feature"],
        "feature_start": joined["Start"],
        "feature_end": joined["End"],
        "feature_strand": joined["Strand"],
        "feature_ID": joined["feature_ID"],
        "zdna_start": joined["Start_b"],
        "zdna_end": joined["End_b"],
        "zdna_score": joined["ZScore"],
        "zdna_sequence": joined["Sequence"],
    })


def add_feature_only(features_df: pd.DataFrame, ov: pd.DataFrame) -> pd.DataFrame:
    """Rows for features without Z overlap."""
    if ov.empty:
        ov_keys = pd.DataFrame(columns=["Chromosome", "Feature", "Start", "End", "Strand", "feature_ID"])
    else:
        ov_keys = pd.DataFrame({
            "Chromosome": ov["chromosome"],
            "Feature": ov["feature_type"],
            "Start": ov["feature_start"],
            "End": ov["feature_end"],
            "Strand": ov["feature_strand"],
            "feature_ID": ov["feature_ID"],
        }).drop_duplicates()

    merged = features_df.merge(
        ov_keys,
        on=["Chromosome", "Feature", "Start", "End", "Strand", "feature_ID"],
        how="left",
        indicator=True
    )

    m = merged[merged["_merge"] == "left_only"].drop(columns=["_merge"])
    if m.empty:
        return pd.DataFrame()

    return pd.DataFrame({
        "chromosome": m["Chromosome"],
        "feature_type": m["Feature"],
        "feature_start": m["Start"],
        "feature_end": m["End"],
        "feature_strand": m["Strand"],
        "feature_ID": m["feature_ID"],
        "zdna_start": np.nan,
        "zdna_end": np.nan,
        "zdna_score": np.nan,
        "zdna_sequence": np.nan,
    })


def add_z_only(z_df: pd.DataFrame, ov: pd.DataFrame) -> pd.DataFrame:
    """Rows for Z intervals with no feature overlap."""
    if z_df.empty:
        return pd.DataFrame()

    if ov.empty:
        ov_keys = pd.DataFrame(columns=["Chromosome", "Start", "End"])
    else:
        ov_keys = pd.DataFrame({
            "Chromosome": ov["chromosome"],
            "Start": ov["zdna_start"],
            "End": ov["zdna_end"],
        }).drop_duplicates()

    merged = z_df.merge(
        ov_keys,
        on=["Chromosome", "Start", "End"],
        how="left",
        indicator=True
    )

    m = merged[merged["_merge"] == "left_only"].drop(columns=["_merge"])
    if m.empty:
        return pd.DataFrame()

    return pd.DataFrame({
        "chromosome": m["Chromosome"],
        "feature_type": np.nan,
        "feature_start": np.nan,
        "feature_end": np.nan,
        "feature_strand": np.nan,
        "feature_ID": np.nan,
        "zdna_start": m["Start"],
        "zdna_end": m["End"],
        "zdna_score": m["ZScore"],
        "zdna_sequence": m["Sequence"],
    })


# ----------------------------------------------------------------------
# Finalization
# ----------------------------------------------------------------------
def finalize(df: pd.DataFrame) -> pd.DataFrame:
    """Add lengths and unify schema."""
    df["feature_length"] = (df["feature_end"] - df["feature_start"] + 1).where(df["feature_start"].notna())
    df["zdna_length"]    = (df["zdna_end"]    - df["zdna_start"]    + 1).where(df["zdna_start"].notna())

    out_cols = [
        "chromosome", "feature_type", "feature_start", "feature_length",
        "feature_end", "feature_strand", "feature_ID",
        "zdna_start", "zdna_end", "zdna_length",
        "zdna_score", "zdna_sequence",
    ]

    df = df[out_cols].copy()

    # Cast numeric columns to nullable pandas integer
    for c in ["feature_start","feature_end","feature_length",
              "zdna_start","zdna_end","zdna_length"]:
        df[c] = df[c].astype("Int64")

    # Strings
    for c in ["chromosome","feature_type","feature_strand","feature_ID","zdna_sequence"]:
        df[c] = df[c].astype("string")

    df["zdna_score"] = df["zdna_score"].astype("float64")

    return df


# ----------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description="Annotate Z-DNA predictions using GFF3 features.")
    parser.add_argument("--gff", required=True, help="Annotation file (.gff or .gff.gz)")
    parser.add_argument("--zfile", required=True, help="ZSeeker CSV file")
    parser.add_argument("--out", required=True, help="Output Parquet file")

    args = parser.parse_args()

    # --- Read inputs
    features = read_gff_features(args.gff)
    features_df = features.df.copy()

    z_pr = read_zseeker(args.zfile)
    z_df = z_pr.df.copy()

    # --- Compute relationships
    ov = compute_overlaps(features, z_pr)
    feat_only = add_feature_only(features_df, ov)
    z_only = add_z_only(z_df, ov)

    # --- Combine
    pieces = [x for x in (ov, feat_only, z_only) if not x.empty]
    combined = pd.concat(pieces, ignore_index=True) if pieces else pd.DataFrame()

    # --- Finalize
    final_df = finalize(combined)
    final_df.to_parquet(args.out, index=False, engine="pyarrow")

    print(f"[OK] Wrote {len(final_df):,} rows → {args.out}")


if __name__ == "__main__":
    main()
