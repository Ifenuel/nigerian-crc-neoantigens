#!/usr/bin/env python3
"""Step 3: score wild-type counterparts for the mutant pairs that passed.

Reads all mutant score parts, keeps pairs with affinity < 500 nM and
percentile < 2, maps each mutant peptide to its wild-type peptide and
scores that exact (wt_peptide, allele) pair.

Writes data/scores/wt_pairs.csv.gz
"""
import glob
import os
import time
import pandas as pd
from mhcflurry import Class1PresentationPredictor

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCORES = os.path.join(BASE, "data", "scores")


def main():
    peps = pd.read_csv(os.path.join(BASE, "data", "peptides_missense.csv.gz"))
    sc = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(SCORES, "mut_*.csv.gz")))],
                   ignore_index=True)
    strong = sc[(sc.affinity < 500) & (sc.affinity_percentile < 2)]
    m = peps.drop_duplicates("peptide")[["peptide", "wt_peptide"]]
    pairs = strong.merge(m, on="peptide")[["peptide", "wt_peptide", "allele", "affinity", "affinity_percentile"]]
    pairs.columns = ["mut_peptide", "wt_peptide", "allele", "mut_affinity", "mut_percentile"]

    uniq = pairs.drop_duplicates(["wt_peptide", "allele"]).reset_index(drop=True)
    print("pairs to score:", len(uniq), flush=True)

    predictor = Class1PresentationPredictor.load()
    alleles = {a: [a] for a in uniq["allele"].unique()}
    t0 = time.time()
    out = predictor.predict_affinity(
        peptides=uniq["wt_peptide"].tolist(),
        alleles=alleles,
        sample_names=uniq["allele"].tolist(),
        verbose=1,
    )
    print("scored rows", len(out), f"{time.time() - t0:.0f}s", flush=True)
    out = out[["peptide", "sample_name", "affinity", "affinity_percentile"]]
    out.columns = ["wt_peptide", "allele", "wt_affinity", "wt_percentile"]
    res = pairs.merge(out, on=["wt_peptide", "allele"], how="left")
    path = os.path.join(SCORES, "wt_pairs.csv.gz")
    res.to_csv(path, index=False, compression="gzip")
    print("wrote", path, len(res))


if __name__ == "__main__":
    main()
