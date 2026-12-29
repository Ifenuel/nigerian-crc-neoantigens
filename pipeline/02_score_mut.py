#!/usr/bin/env python3
"""Step 2: MHCflurry class I affinity for mutant peptides.

Usage: python3 02_score_mut.py <start> <end>
Scores alleles [start:end] of the union panel against every unique mutant peptide.
Writes data/scores/mut_<start>_<end>.csv.gz
"""
import json
import os
import sys
import time
import pandas as pd
from mhcflurry import Class1PresentationPredictor

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PEP = os.path.join(BASE, "data", "peptides_missense.csv.gz")
PANEL = os.path.join(BASE, "pipeline", "panel.json")
OUTDIR = os.path.join(BASE, "data", "scores")
os.makedirs(OUTDIR, exist_ok=True)


def union_alleles():
    p = json.load(open(PANEL))
    alleles = list(p["nigeria"].keys())
    for a in p["germany"]:
        if a not in alleles:
            alleles.append(a)
    return alleles


def main():
    start, end = int(sys.argv[1]), int(sys.argv[2])
    alleles = union_alleles()[start:end]
    pepps = pd.read_csv(PEP)
    peptides = sorted(pepps["peptide"].unique())
    print(f"alleles {start}:{end} = {len(alleles)}, peptides {len(peptides)}", flush=True)

    predictor = Class1PresentationPredictor.load()
    t0 = time.time()
    frames = []
    batch = 2000
    for i in range(0, len(peptides), batch):
        chunk = peptides[i:i + batch]
        df = predictor.predict_affinity(
            peptides=chunk,
            alleles={a: [a] for a in alleles},
            verbose=0,
        )
        frames.append(df[["peptide", "sample_name", "affinity", "affinity_percentile"]])
        print(f"  batch {i // batch + 1}: {len(df)} rows, {time.time() - t0:.0f}s", flush=True)

    out = pd.concat(frames, ignore_index=True)
    out.columns = ["peptide", "allele", "affinity", "affinity_percentile"]
    path = os.path.join(OUTDIR, f"mut_{start}_{end}.csv.gz")
    out.to_csv(path, index=False, compression="gzip")
    print("wrote", path, len(out), "rows", f"{time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
