"""09. Shared neoantigen panel for Nigerian patients.

Picks one lead peptide per shared mutation (present in >=2 tumours), then a
greedy panel of 12 targets that maximises the expected share of Nigerian
patients covered (tumour carries the mutation and the patient's HLA presents
the lead peptide). Outputs panel_design.csv and panel_curve.csv.
"""
import json
import os
import numpy as np
import pandas as pd

os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

pairs = pd.read_csv("results/neoantigen_pairs_all.csv.gz")
panel = json.load(open("pipeline/panel.json"))
afnd = json.load(open("data/afnd_nigeria_all.json"))
pheno = {x["allele"]: x["phenoFrequency"] / 100 for x in afnd
         if x["populationId"] == "3112" and x.get("phenoFrequency")}
ng = list(panel["nigeria"].keys())
p_ng = {a: pheno[panel["nigeria"][a]["group"]] for a in ng}
de = {a: 1 - (1 - f) ** 2 for a, f in panel["germany"].items()}

sub = pairs[pairs.allele.isin(ng)]
tumours = pd.read_csv("results/coverage_all.csv").sampleId.tolist()
n_t = len(tumours)

tsize = sub.groupby(["gene", "proteinChange"]).sampleId.nunique()
shared = [k for k in tsize.index if tsize[k] >= 2]
pep_alleles = sub.groupby(["gene", "proteinChange", "peptide"]).allele.apply(set)
pep_rank = sub.groupby(["gene", "proteinChange", "peptide"]).mut_percentile.median()

lead, alleles = {}, {}
for k in shared:
    pa = pep_alleles.loc[k]
    best = max(pa.index, key=lambda x: (len(pa[x]), -pep_rank.loc[k + (x,)]))
    lead[k] = best
    alleles[k] = pa[best]
cov_ng = {k: 1 - np.prod([1 - p_ng[a] for a in A]) for k, A in alleles.items()}
cov_de = {k: 1 - np.prod([1 - de[a] for a in alleles[k] if a in de]) for k in shared}

tm = sub.groupby("sampleId").apply(lambda d: set(zip(d.gene, d.proteinChange)))
tm = {s: tm.get(s, set()) for s in tumours}


def score(sel):
    tot = 0.0
    for s in tumours:
        A = set()
        for k in sel:
            if k in tm[s]:
                A |= alleles[k]
        tot += 1 - np.prod([1 - p_ng[a] for a in A]) if A else 0.0
    return tot / n_t


sel, curve = [], [{"n_targets": 0, "patient_coverage": 0.0}]
while len(sel) < 12:
    base = score(sel)
    gain, pick = 0.0, None
    for k in shared:
        if k in sel:
            continue
        g = score(sel + [k]) - base
        if g > gain + 1e-12:
            gain, pick = g, k
    sel.append(pick)
    curve.append({"n_targets": len(sel), "patient_coverage": score(sel),
                  "target_added": f"{pick[0]} {pick[1]}", "gain": gain})

rows = []
for i, k in enumerate(sel, 1):
    g, pc = k
    rows.append({
        "rank": i, "gene": g, "proteinChange": pc,
        "source": "frameshift" if "fs" in pc else "missense",
        "tumours": int(tsize[k]), "lead_peptide": lead[k],
        "n_ng_alleles": len(alleles[k]),
        "ng_alleles": ",".join(sorted(alleles[k], key=lambda a: -p_ng[a])),
        "coverage_ng": round(cov_ng[k], 3), "coverage_de": round(cov_de[k], 3),
        "adds_patient_coverage": round(curve[i]["gain"], 3),
        "cumulative_patient_coverage": round(curve[i]["patient_coverage"], 3),
    })
panel_df = pd.DataFrame(rows)
panel_df.to_csv("results/panel_design.csv", index=False)
pd.DataFrame(curve).to_csv("results/panel_curve.csv", index=False)
print(panel_df.to_string(index=False))
print("shared candidates:", len(shared))
cov_df = pd.read_csv("results/coverage_all.csv")
n_all = 64
rosario_carrier = 1 - (1 - 0.104) ** 2
n_a0201 = int((cov_df.A0201_only > 0).sum())
print(f"final panel coverage ({n_t} neoantigen-bearing tumours):", round(curve[-1]["patient_coverage"], 3))
print(f"final panel coverage (all {n_all} sequenced tumours):", round(curve[-1]["patient_coverage"] * n_t / n_all, 3))
print(f"A*02:01-only mean coverage ({n_t} tumours, A*02 group carriage 31.4%):", round(cov_df.A0201_only.sum() / n_t, 3))
print(f"A*02:01-only mean coverage ({n_all} tumours, A*02 group carriage 31.4%):", round(cov_df.A0201_only.sum() / n_all, 3))
print(f"A*02:01-only mean coverage ({n_t} tumours, Rosario et al. 2026 A*02:01 carriage 19.7%):", round(n_a0201 * rosario_carrier / n_t, 3))
print(f"A*02:01-only mean coverage ({n_all} tumours, Rosario et al. 2026 A*02:01 carriage 19.7%):", round(n_a0201 * rosario_carrier / n_all, 3))
