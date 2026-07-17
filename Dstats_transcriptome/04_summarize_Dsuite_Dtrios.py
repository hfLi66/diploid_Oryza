#!/usr/bin/env python3

import sys
import pandas as pd

files = [
    "02.Dsuite_old_topology/old_fixed_topology_tree.txt",
    "03.Dsuite_orthofinder_topology/orthofinder_topology_tree.txt",
    "02.Dsuite_old_topology/old_fixed_topology_Dmin.txt",
    "03.Dsuite_orthofinder_topology/orthofinder_topology_Dmin.txt",
]

for f in files:
    print("\n==============================")
    print(f)
    print("==============================")

    df = pd.read_csv(f, sep="\t")

    print("Columns:")
    print(list(df.columns))

    z_col = None
    for c in df.columns:
        if c.lower() in ["z-score", "zscore", "z"]:
            z_col = c
            break

    d_col = None
    for c in df.columns:
        if c.lower() in ["dstatistic", "d-statistic", "d"]:
            d_col = c
            break

    if z_col is None:
        print("No Z-score column detected. Please check header.")
        continue

    df[z_col] = pd.to_numeric(df[z_col], errors="coerce")

    total = len(df)
    sig = df[df[z_col].abs() > 3].copy()

    print("Total trios:", total)
    print("Significant trios, abs(Z) > 3:", len(sig))
    print("Proportion:", len(sig) / total if total else "NA")

    if d_col is not None:
        df[d_col] = pd.to_numeric(df[d_col], errors="coerce")
        sig[d_col] = pd.to_numeric(sig[d_col], errors="coerce")
        print("Mean D, all:", df[d_col].mean())
        print("Mean absolute D, all:", df[d_col].abs().mean())
        print("Mean D, significant:", sig[d_col].mean())
        print("Mean absolute D, significant:", sig[d_col].abs().mean())

    print("\nTop 20 by abs(Z):")
    top = df.reindex(df[z_col].abs().sort_values(ascending=False).index).head(20)
    print(top.to_string(index=False))
