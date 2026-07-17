#!/usr/bin/env python3

import csv
import statistics

keep = {
    "barthii",
    "glaberrima",
    "sativa",
    "rufipogon",
    "nivara",
    "glumaepatula_A3",
    "longistaminata_w11",
    "meridionalis",
    "punctata",
    "officinalis",
    "brachyantha",
    "granulata",
}

files = [
    "02.Dsuite_old_topology/old_fixed_topology_Dmin.txt",
    "03.Dsuite_orthofinder_topology/orthofinder_topology_Dmin.txt",
]

for infile in files:
    with open(infile) as f:
        reader = csv.DictReader(f, delimiter="\t")
        rows = list(reader)

    sub = []
    for r in rows:
        if r["P1"] in keep and r["P2"] in keep and r["P3"] in keep:
            sub.append(r)

    sig = [r for r in sub if abs(float(r["Z-score"])) > 3]

    print()
    print("File:", infile)
    print("Filtered 12-taxon trios:", len(sub))
    print("Significant |Z| > 3:", len(sig))
    print("Percentage:", len(sig) / len(sub) * 100 if sub else "NA")
    print("Mean D all:", statistics.mean(float(r["Dstatistic"]) for r in sub))
    print("Mean D significant:", statistics.mean(float(r["Dstatistic"]) for r in sig) if sig else "NA")
    print("Mean f4-ratio all:", statistics.mean(float(r["f4-ratio"]) for r in sub))
    print("Mean f4-ratio significant:", statistics.mean(float(r["f4-ratio"]) for r in sig) if sig else "NA")
