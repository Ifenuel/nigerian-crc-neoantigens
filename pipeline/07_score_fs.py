#!/usr/bin/env python3
"""Step 7: MHCflurry affinity for frameshift peptides. Usage: 07_score_fs.py <start> <end>."""
import json, os, sys, time, pandas as pd
from mhcflurry import Class1PresentationPredictor
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PANEL = os.path.join(BASE, "pipeline", "panel.json")
OUTDIR = os.path.join(BASE, "data", "scores"); os.makedirs(OUTDIR, exist_ok=True)
def union_alleles():
    p = json.load(open(PANEL)); a = list(p["nigeria"].keys())
    for x in p["germany"]:
        if x not in a: a.append(x)
    return a
start, end = int(sys.argv[1]), int(sys.argv[2])
alleles = union_alleles()[start:end]
df = pd.read_csv(os.path.join(BASE, "data", "frameshift_peptides.csv.gz"))
peps = sorted(df["peptide"].unique())
print("alleles", len(alleles), "peptides", len(peps), flush=True)
p = Class1PresentationPredictor.load(); frames = []; t0 = time.time()
for i in range(0, len(peps), 2000):
    c = peps[i:i+2000]
    out = p.predict_affinity(peptides=c, alleles={a: [a] for a in alleles}, verbose=0)
    frames.append(out[["peptide", "sample_name", "affinity", "affinity_percentile"]])
out = pd.concat(frames, ignore_index=True); out.columns = ["peptide", "allele", "affinity", "affinity_percentile"]
path = os.path.join(OUTDIR, f"fs_{start}_{end}.csv.gz")
out.to_csv(path, index=False, compression="gzip")
print("wrote", path, len(out), f"{time.time()-t0:.0f}s", flush=True)
