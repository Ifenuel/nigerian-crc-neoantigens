"""10. Figure 1 for the Nigerian colorectal neoantigen preprint.

a) per-tumour coverage: European-common alleles vs Nigerian allele panel
b) Nigerian HLA alleles by number of tumours with a predicted neoantigen
c) shared targets: coverage in Nigerians vs Germans
d) greedy shared-target panel: expected share of Nigerian patients covered
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(BASE)
os.makedirs("figures", exist_ok=True)
ink, green, amber, grey, soft = "#1b1b1b", "#0f6b52", "#d97706", "#8a8f98", "#e9e5dc"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": ink,
    "axes.labelcolor": ink, "xtick.color": ink, "ytick.color": ink,
    "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 300,
})

cov = pd.read_csv("results/coverage_all.csv")
pairs = pd.read_csv("results/neoantigen_pairs_all.csv.gz")
shared = pd.read_csv("results/shared_candidates.csv")
curve = pd.read_csv("results/panel_curve.csv")
panel = pd.read_csv("results/panel_design.csv")

fig, ax = plt.subplots(2, 2, figsize=(11.5, 9.2))
fig.subplots_adjust(hspace=0.36, wspace=0.32, left=0.08, right=0.97, top=0.92, bottom=0.07)

a = ax[0, 0]
y = np.arange(len(cov))
eu, ng = cov.coverage_euro_alleles_ng_weights.values, cov.coverage_nigeria.values
a.hlines(y, np.minimum(eu, ng), np.maximum(eu, ng), color=soft, lw=0.8, zorder=1)
a.scatter(eu, y, s=11, color=grey, zorder=2, label="European-common alleles")
a.scatter(ng, y, s=11, color=green, zorder=3, label="Nigerian allele panel")
a.axvline(eu.mean(), color=grey, ls="--", lw=0.9)
a.axvline(ng.mean(), color=green, ls="--", lw=0.9)
a.set_yticks([])
a.set_xlim(0, 1.02)
a.set_xlabel("Model-based coverage of a tumour")
a.set_title("a   Coverage of each of 63 tumours", loc="left", fontweight="bold", fontsize=10)
a.legend(frameon=False, loc="upper left", bbox_to_anchor=(0.0, 0.93), fontsize=7.5)
a.text(eu.mean() - 0.02, len(cov) + 4, f"{eu.mean():.1%}", ha="right", color=grey, fontsize=8)
a.text(ng.mean() + 0.02, len(cov) + 4, f"{ng.mean():.1%}", ha="left", color=green, fontsize=8)
a.set_ylim(-2, len(cov) + 9)
for s in ["top", "right", "left"]:
    a.spines[s].set_visible(False)
a.tick_params(axis="y", left=False)

b = ax[0, 1]
tum = pairs.sampleId.nunique()
rank = pairs.groupby("allele").sampleId.nunique().sort_values(ascending=False)
topx = rank.head(11)
if "A*02:01" not in topx.index:
    topx = pd.concat([topx, rank[["A*02:01"]]])
alleles = topx[::-1]
cols = [amber if x == "A*02:01" else green for x in alleles.index]
b.barh(range(len(alleles)), alleles.values, color=cols, height=0.68)
b.set_yticks(range(len(alleles)))
b.set_yticklabels(alleles.index, fontsize=8)
for i, v in enumerate(alleles.values):
    b.text(v + 0.6, i, str(v), va="center", fontsize=7.5, color=ink)
b.set_xlim(0, tum + 9)
b.set_xlabel(f"Tumours with at least one predicted neoantigen (of {tum})")
b.set_title("b   Top Nigerian HLA class I alleles", loc="left", fontweight="bold", fontsize=10)
b.text(tum + 8, 1.0, "amber: A*02:01\n31.4% of Nigerians\ncarry any A*02", ha="right", fontsize=7.2, color=amber)

c = ax[1, 0]
top = shared.sort_values("tumours", ascending=False).head(12).iloc[::-1].reset_index(drop=True)
yy = np.arange(len(top))
c.hlines(yy, top.de_coverage, top.ng_coverage, color=soft, lw=2.2, zorder=1)
c.scatter(top.de_coverage, yy, s=26, color=grey, zorder=2, label="German frequencies")
c.scatter(top.ng_coverage, yy, s=30, color=green, zorder=3, label="Nigerian frequencies")
labels = [f"{g} {p}" + (" fs" if "fs" in p else "") for g, p in zip(top.gene, top.proteinChange)]
c.set_yticks(yy)
c.set_yticklabels(labels, fontsize=7.6)
c.set_xlim(0, 1.08)
c.set_xlabel("Population coverage of the target's predicted peptides")
c.set_title("c   Shared targets (top 12 by tumour count)", loc="left", fontweight="bold", fontsize=10)
c.legend(frameon=False, loc="lower left", fontsize=7.2)
c.text(1.06, 0.2, "fs = frameshift", ha="right", fontsize=7, color=grey)

d = ax[1, 1]
x, yv = curve.n_targets.values, curve.patient_coverage.values * 100
d.plot(x, yv, color=green, lw=2, marker="o", ms=4.5)
d.axhline(21.4, color=amber, ls="--", lw=1.2)
d.text(0.2, 23.2, "A*02:01-only design: 21.4%", color=amber, fontsize=7.8)
d.annotate(f"{yv[-1]:.1f}% with 12 targets", xy=(12, yv[-1]), xytext=(6.4, yv[-1] + 6),
           fontsize=8, color=green,
           arrowprops=dict(arrowstyle="-", color=green, lw=0.8))
d.set_xlim(0, 12.6)
d.set_ylim(0, 58)
d.set_xticks(range(0, 13, 2))
d.set_xlabel("Number of shared targets in the panel")
d.set_ylabel("Expected Nigerian patients covered (%)")
d.set_title("d   Greedy panel design", loc="left", fontweight="bold", fontsize=10)

fig.text(0.08, 0.975,
         "Predicted neoantigen landscape and HLA coverage of Nigerian colorectal cancers",
         fontsize=12.5, fontweight="bold", color=ink)
fig.text(0.08, 0.945,
         "64 tumours, cBioPortal crc_nigerian_2020; MHCflurry 2.5.45; 73 HLA class I alleles. Panel d: model-based, one peptide per target.",
         fontsize=7.6, color=grey)
fig.savefig("figures/figure1.png", dpi=300,
            facecolor="white", bbox_inches="tight", pad_inches=0.18)
print("saved", os.path.getsize("figures/figure1.png") // 1024, "kB")
