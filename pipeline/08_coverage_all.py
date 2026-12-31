#!/usr/bin/env python3
"""Step 8: coverage with missense + frameshift neoantigens."""
import glob
import json
import os
import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(BASE, "results")


def main():
    panel = json.load(open(os.path.join(BASE, "pipeline", "panel.json")))
    afnd = json.load(open(os.path.join(BASE, "data", "afnd_nigeria_all.json")))
    group_pheno = {x["allele"]: x["phenoFrequency"] / 100.0 for x in afnd
                   if x["populationId"] == "3112" and x.get("phenoFrequency") is not None}
    ng_p = {}
    for a, v in panel["nigeria"].items():
        p = group_pheno.get(v["group"])
        ng_p[a] = p if p is not None else 1 - (1 - v["freq"]) ** 2
    de_p = {a: 1 - (1 - f) ** 2 for a, f in panel["germany"].items()}

    ms = pd.read_csv(os.path.join(RES, "neoantigen_pairs.csv.gz"))
    ms = ms.rename(columns={"mut_peptide": "peptide"})[
        ["sampleId", "gene", "proteinChange", "peptide", "allele", "mut_affinity", "mut_percentile"]
    ]
    ms["source"] = "missense"

    fs_pep = pd.read_csv(os.path.join(BASE, "data", "frameshift_peptides.csv.gz"))
    fs_sc = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(BASE, "data", "scores", "fs_*.csv.gz")))],
                      ignore_index=True)
    fs_strong = fs_sc[(fs_sc.affinity < 500) & (fs_sc.affinity_percentile < 2)]
    fs = fs_strong.merge(fs_pep, on="peptide")
    fs = fs.rename(columns={"affinity": "mut_affinity", "affinity_percentile": "mut_percentile"})[
        ["sampleId", "gene", "proteinChange", "peptide", "allele", "mut_affinity", "mut_percentile"]
    ]
    fs["source"] = "frameshift"

    allp = pd.concat([ms, fs], ignore_index=True).drop_duplicates(
        ["sampleId", "gene", "proteinChange", "peptide", "allele"])
    allp.to_csv(os.path.join(RES, "neoantigen_pairs_all.csv.gz"), index=False, compression="gzip")

    tumours = sorted(allp["sampleId"].unique())
    rows = []
    for t in tumours:
        sub = allp[allp["sampleId"] == t]
        A = set(sub["allele"])
        row = {
            "sampleId": t,
            "peptides": sub["peptide"].nunique(),
            "mutations": sub[["gene", "proteinChange"]].drop_duplicates().shape[0],
            "frameshift_mutations": sub[sub.source == "frameshift"][["gene", "proteinChange"]].drop_duplicates().shape[0],
            "alleles": len(A),
            "coverage_nigeria": 1 - np.prod([1 - ng_p[a] for a in A if a in ng_p]),
            "coverage_euro_alleles_ng_weights": 1 - np.prod([1 - ng_p[a] for a in A if a in de_p and a in ng_p]),
            "coverage_germany": 1 - np.prod([1 - de_p[a] for a in A if a in de_p]),
            "A0201_only": (1 - (1 - ng_p["A*02:01"])) if "A*02:01" in A else 0.0,
        }
        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(RES, "coverage_all.csv"), index=False)

    L = []
    L.append("=== ALL (missense + frameshift) ===")
    L.append(f"tumours: {len(df)}")
    L.append(f"mean peptides/tumour: {df.peptides.mean():.1f}; mean mutations/tumour: {df.mutations.mean():.1f}")
    L.append(f"mean Nigeria coverage: {df.coverage_nigeria.mean():.3f} (median {df.coverage_nigeria.median():.3f})")
    L.append(f"mean coverage, alleles common in Europe only, Nigeria weights: {df.coverage_euro_alleles_ng_weights.mean():.3f}")
    L.append(f"mean German-weights coverage: {df.coverage_germany.mean():.3f}")
    L.append(f"mean A*02:01-only (63 tumours, AFND A*02 group carriage 31.4%): {df.A0201_only.mean():.3f}")
    L.append(f"mean A*02:01-only (64 tumours, AFND A*02 group carriage 31.4%): {df.A0201_only.sum() / 64:.3f}")
    rosario_a0201_carrier = 1 - (1 - 0.104) ** 2
    n_a0201 = (df.A0201_only > 0).sum()
    L.append(f"mean A*02:01-only (63 tumours, Rosario et al. 2026 A*02:01 carriage {rosario_a0201_carrier:.3f}): {n_a0201 * rosario_a0201_carrier / len(df):.3f}")
    L.append(f"mean A*02:01-only (64 tumours, Rosario et al. 2026 A*02:01 carriage {rosario_a0201_carrier:.3f}): {n_a0201 * rosario_a0201_carrier / 64:.3f}")
    L.append(f"tumours >=80% covered (Nigeria): {(df.coverage_nigeria>=0.8).mean():.3f}")
    L.append(f"tumours >=50% covered (Nigeria): {(df.coverage_nigeria>=0.5).mean():.3f}")
    L.append(f"tumours with >=1 frameshift neoantigen: {(df.frameshift_mutations>0).sum()} of {len(df)}")

    for src in ["missense", "frameshift"]:
        s = allp[allp.source == src]
        L.append(f"{src}: {len(s)} pairs, {s.peptide.nunique()} peptides, "
                 f"{s[['sampleId','gene','proteinChange']].drop_duplicates().shape[0]} mutations, "
                 f"{s.sampleId.nunique()} tumours")

    for src in ["missense", "frameshift"]:
        s = allp[allp.source == src]
        top = s.groupby("allele").sampleId.nunique().sort_values(ascending=False).head(12)
        L.append(f"\nTop alleles ({src}) by tumours covered:")
        L.append(top.to_string())

    txt = "\n".join(L)
    open(os.path.join(RES, "summary_all.txt"), "w").write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
