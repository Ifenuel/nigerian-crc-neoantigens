#!/usr/bin/env python3
"""Step 4: population coverage of predicted neoantigens per tumour.

Filter: mutant peptide affinity < 500 nM and wild-type affinity > 500 nM.
Coverage of a tumour in a population = 1 - prod_a (1 - p_a) over the panel
alleles that present at least one of the tumour's neoantigen peptides.
p_a = phenotype frequency of the allele (Nigeria: AFND pheno frequency of the
group; Germany: 1 - (1 - f)^2 from AFND gene frequency).

Writes results/coverage_per_tumour.csv and summary.txt
"""
import json
import os
import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(BASE, "results")
os.makedirs(RES, exist_ok=True)


def main():
    panel = json.load(open(os.path.join(BASE, "pipeline", "panel.json")))
    wt = pd.read_csv(os.path.join(BASE, "data", "scores", "wt_pairs.csv.gz"))
    peps = pd.read_csv(os.path.join(BASE, "data", "peptides_missense.csv.gz"))

    sel = wt[(wt.mut_affinity < 500) & (wt.wt_affinity > 500)].copy()
    sel = sel.merge(
        peps[["peptide", "sampleId", "gene", "proteinChange", "length"]]
        .rename(columns={"peptide": "mut_peptide"}),
        on="mut_peptide",
    )
    sel.to_csv(os.path.join(RES, "neoantigen_pairs.csv.gz"), index=False, compression="gzip")

    ng_global = {a: v for a, v in panel["nigeria"].items()}
    afnd = json.load(open(os.path.join(BASE, "data", "afnd_nigeria_all.json")))
    group_pheno = {}
    for x in afnd:
        if x["populationId"] == "3112" and x.get("phenoFrequency") is not None:
            group_pheno[x["allele"]] = x["phenoFrequency"] / 100.0
    ng_p = {}
    for a, v in ng_global.items():
        g = v["group"]
        p = group_pheno.get(g)
        if p is None:
            p = 1 - (1 - v["freq"]) ** 2
        ng_p[a] = p
    de_p = {a: 1 - (1 - f) ** 2 for a, f in panel["germany"].items()}

    tumours = sorted(sel["sampleId"].unique())
    rows = []
    for t in tumours:
        alleles = set(sel.loc[sel["sampleId"] == t, "allele"])
        cov_ng = 1 - np.prod([1 - ng_p[a] for a in alleles if a in ng_p])
        cov_de = 1 - np.prod([1 - de_p[a] for a in alleles if a in de_p])
        a2 = "A*02:01"
        rows.append({
            "sampleId": t,
            "n_alleles_presenting": len(alleles),
            "coverage_nigeria": cov_ng,
            "coverage_germany": cov_de,
            "has_A0201": a2 in alleles,
        })
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(RES, "coverage_per_tumour.csv"), index=False)

    lines = []
    lines.append(f"tumours with >=1 neoantigen: {len(df)}")
    lines.append(f"Nigeria mean coverage: {df.coverage_nigeria.mean():.3f} median {df.coverage_nigeria.median():.3f}")
    lines.append(f"Germany mean coverage: {df.coverage_germany.mean():.3f} median {df.coverage_germany.median():.3f}")
    lines.append(f"tumours covered >=50% in Nigeria: {(df.coverage_nigeria>=0.5).mean():.3f}")
    lines.append(f"tumours covered >=50% in Germany: {(df.coverage_germany>=0.5).mean():.3f}")
    lines.append(f"tumours covered >=80% in Nigeria: {(df.coverage_nigeria>=0.8).mean():.3f}")
    lines.append(f"tumours covered >=80% in Germany: {(df.coverage_germany>=0.8).mean():.3f}")
    lines.append(f"A*02:01 phenotype: Nigeria group A*02 {group_pheno.get('A*02',0):.3f} vs Germany {de_p['A*02:01']:.3f}")

    contrib = sel.groupby("allele")["sampleId"].nunique().rename("tumours").reset_index()
    contrib["ng_pheno"] = contrib["allele"].map(ng_p)
    contrib["de_pheno"] = contrib["allele"].map(de_p)
    contrib = contrib.sort_values("tumours", ascending=False)
    contrib.to_csv(os.path.join(RES, "allele_contribution.csv"), index=False)

    lines.append("\nTop 15 alleles by tumours covered:")
    lines.append(contrib.head(15).to_string(index=False))

    ng_top = contrib[contrib["allele"].isin(ng_p)].sort_values("ng_pheno", ascending=False).head(15)
    lines.append("\nTop Nigerian-frequency alleles and tumours covered:")
    lines.append(ng_top.to_string(index=False))

    txt = "\n".join(lines)
    open(os.path.join(RES, "summary.txt"), "w").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
