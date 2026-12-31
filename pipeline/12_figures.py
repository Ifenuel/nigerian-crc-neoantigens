"""12. Single-panel figures for the preprint (one chart per file)."""
import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(BASE)
os.makedirs("figures", exist_ok=True)
ink, green, amber, grey, soft = "#1b1b1b", "#0f6b52", "#d97706", "#8a8f98", "#e9e5dc"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": ink,
    "axes.labelcolor": ink, "xtick.color": ink, "ytick.color": ink,
    "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 300,
})

cov = pd.read_csv("results/coverage_all.csv")
pairs = pd.read_csv("results/neoantigen_pairs_all.csv.gz")
shared = pd.read_csv("results/shared_candidates.csv")
curve = pd.read_csv("results/panel_curve.csv")
panel = pd.read_csv("results/panel_design.csv")
panel_meta = json.load(open("pipeline/panel.json"))
ng_alleles = set(panel_meta["nigeria"].keys())

def title(fig, t, sub):
    fig.text(0.085, 0.965, t, fontsize=13.5, fontweight="bold", color=ink, va="top")
    fig.text(0.085, 0.918, sub, fontsize=8.8, color=grey, va="top")

def save(fig, name):
    fig.savefig(f"figures/{name}", dpi=300, facecolor="white", bbox_inches="tight", pad_inches=0.16)
    plt.close(fig)
    print("saved", name)

# fig 1: predicted neoantigens per tumour
fig, ax = plt.subplots(figsize=(7.4, 4.9))
rng = np.random.default_rng(7)
x = cov.peptides.values
y = rng.uniform(-0.22, 0.22, size=len(x))
has_fs = cov.frameshift_mutations.fillna(0).values > 0
ax.scatter(x[~has_fs], y[~has_fs], s=30, color=grey, edgecolor="white", lw=0.5, label="Missense only", zorder=2)
ax.scatter(x[has_fs], y[has_fs], s=34, color=green, edgecolor="white", lw=0.5, label="Includes frameshift targets", zorder=3)
med = np.median(x)
ax.axvline(med, color=ink, ls="--", lw=1.1, zorder=1)
ax.text(med * 1.12, 0.33, f"median {med:.0f}", fontsize=9.2, color=ink)
ax.set_xscale("log")
ax.set_xlim(0.7, 1100)
ax.set_ylim(-0.45, 0.48)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xlabel("Predicted neoantigen peptides per tumour (log scale)")
imax = int(np.argmax(x))
ax.annotate("hypermutated tumour:\n742 peptides", xy=(x[imax], y[imax]), xytext=(105, -0.33),
            fontsize=8.2, color=grey, arrowprops=dict(arrowstyle="-", color=grey, lw=0.7))
for v in [1, 10, 100, 1000]:
    ax.axvline(v, color=soft, lw=0.6, zorder=0)
title(fig, "Each Nigerian tumour carries predicted neoantigens",
      "63 of 64 tumours, cBioPortal crc_nigerian_2020; green dots include frameshift targets, grey dots are missense only")
fig.subplots_adjust(top=0.855)
save(fig, "fig1_neoantigens_per_tumour.png")

# fig 2: paired coverage per tumour
fig, ax = plt.subplots(figsize=(7.4, 5.6))
d = cov.sort_values("coverage_nigeria").reset_index(drop=True)
yy = np.arange(len(d))
eu, ng = d.coverage_euro_alleles_ng_weights.values, d.coverage_nigeria.values
ax.hlines(yy, np.minimum(eu, ng), np.maximum(eu, ng), color=soft, lw=1.1, zorder=1)
ax.scatter(eu, yy, s=16, color=grey, zorder=2, label="Alleles common in Europe")
ax.scatter(ng, yy, s=18, color=green, zorder=3, label="Nigerian allele panel")
ax.axvline(eu.mean(), color=grey, ls="--", lw=1.0)
ax.axvline(ng.mean(), color=green, ls="--", lw=1.0)
ax.text(eu.mean() - 0.012, len(d) + 1.4, f"mean {eu.mean():.1%}", ha="right", color=grey, fontsize=9)
ax.text(ng.mean() + 0.012, len(d) + 1.4, f"mean {ng.mean():.1%}", ha="left", color=green, fontsize=9)
ax.set_yticks([])
ax.set_ylim(-1.5, len(d) + 3.5)
ax.set_xlim(0, 1.01)
ax.spines["left"].set_visible(False)
ax.set_xlabel("Model-based predicted coverage of a tumour")
ax.legend(frameon=False, loc="upper left", fontsize=8.8, bbox_to_anchor=(0.0, 0.995))
title(fig, "Nigerian HLA types see far more of each tumour",
      "Same predicted peptides scored with Nigerian carrier frequencies; one row per tumour, sorted by Nigerian coverage")
fig.subplots_adjust(top=0.86)
save(fig, "fig2_coverage_per_tumour.png")

# fig 3: top alleles
fig, ax = plt.subplots(figsize=(7.4, 5.2))
tum = pairs.sampleId.nunique()
ng_pairs = pairs[pairs.allele.isin(ng_alleles)]
rank = ng_pairs.groupby("allele").sampleId.nunique().sort_values(ascending=False)
topx = rank.head(11)
if "A*02:01" not in topx.index:
    topx = pd.concat([topx, rank[["A*02:01"]]])
a = topx[::-1]
cols = [amber if v == "A*02:01" else green for v in a.index]
ax.barh(range(len(a)), a.values, color=cols, height=0.68)
ax.set_yticks(range(len(a)))
ax.set_yticklabels(a.index, fontsize=9)
for i, v in enumerate(a.values):
    ax.text(v + 0.7, i, str(v), va="center", fontsize=8.6, color=ink)
ax.set_xlim(0, tum + 10)
ax.set_xlabel(f"Tumours with a predicted neoantigen presented by the allele (of {tum})")
ax.text(tum + 9, 0.15, "A*02:01 in amber\n31.4% carry any A*02\n~19.7% carry A*02:01", ha="right", va="bottom", fontsize=8.2, color=amber)
title(fig, "Nigerian alleles present neoantigens in most tumours",
      "HLA class I alleles ranked by number of tumours with at least one predicted binder")
fig.subplots_adjust(top=0.86)
save(fig, "fig3_top_alleles.png")

# fig 4: shared targets Nigerian vs German coverage
fig, ax = plt.subplots(figsize=(7.6, 5.6))
top = shared.sort_values("tumours", ascending=False).head(12).iloc[::-1].reset_index(drop=True)
yy = np.arange(len(top))
ax.hlines(yy, top.de_coverage, top.ng_coverage, color=soft, lw=2.4, zorder=1)
ax.scatter(top.de_coverage, yy, s=40, color=grey, zorder=2, label="German frequencies")
ax.scatter(top.ng_coverage, yy, s=44, color=green, zorder=3, label="Nigerian frequencies")
labels = [f"{g} {p}" + (" fs" if "fs" in p else "") for g, p in zip(top.gene, top.proteinChange)]
ax.set_yticks(yy)
ax.set_yticklabels(labels, fontsize=8.6)
ax.set_xlim(0, 1.06)
ax.set_xlabel("Predicted population coverage of the target's peptides")
ax.legend(frameon=False, loc="upper left", fontsize=8.6)
title(fig, "Shared targets reach more Nigerians than Germans",
      "Twelve most recurrent targets; fs = frameshift. A dot is the share of people whose HLA type presents at least one predicted peptide")
fig.subplots_adjust(top=0.86)
save(fig, "fig4_shared_targets.png")

# fig 5: greedy panel curve
fig, ax = plt.subplots(figsize=(7.4, 4.9))
x, yv = curve.n_targets.values, curve.patient_coverage.values * 100
ax.plot(x, yv, color=green, lw=2.2, marker="o", ms=5.5, zorder=3)
ax.fill_between(x, 0, yv, color=green, alpha=0.07)
ax.axhline(21.4, color=amber, ls="--", lw=1.3, zorder=2)
ax.text(3.4, 22.6, "A*02:01-only mean coverage (A*02 group carriage 31.4%): 21.4%", color=amber, fontsize=8.0)
ax.axhline(13.5, color=grey, ls=":", lw=1.2, zorder=2)
ax.text(2.1, 10.4, "A*02:01-only mean coverage (A*02:01 carriage 19.7%, Rosario et al. 2026): 13.5%", color=grey, fontsize=7.8)
ax.annotate(f"{yv[-1]:.1f}% of 63 tumours\n(46.4% of all 64)", xy=(12, yv[-1]), xytext=(6.6, yv[-1] + 6.5),
            fontsize=9.0, color=green, arrowprops=dict(arrowstyle="-", color=green, lw=0.9))
ax.set_xlim(0, 12.6)
ax.set_ylim(0, 60)
ax.set_xticks(range(0, 13, 2))
ax.set_xlabel("Number of shared targets in the panel")
ax.set_ylabel("Expected Nigerian patients covered (%)")
title(fig, "Twelve targets: 47.2% expected coverage (63 neoantigen-bearing tumours)",
      "Greedy panel chosen and scored on the same 63 neoantigen-bearing tumours (46.4% across all 64); internal estimate")
fig.subplots_adjust(top=0.855)
save(fig, "fig5_panel_curve.png")

# fig 6: construct map
fig, ax = plt.subplots(figsize=(9.6, 3.5))
order = list(panel.itertuples())
x0 = 0
ax.add_patch(FancyBboxPatch((x0, 0.35), 13, 0.5, boxstyle="round,pad=0,rounding_size=0.6",
                            facecolor=amber, edgecolor="none"))
ax.text(x0 + 6.5, 0.6, "PADRE", ha="center", va="center", fontsize=7.5, color="white", fontweight="bold")
x0 += 13
ax.add_patch(Rectangle((x0, 0.38), 5, 0.44, facecolor=soft, edgecolor="none"))
x0 += 5
for i, r in enumerate(order):
    L = len(r.lead_peptide)
    col = green if r.source == "frameshift" else "#2f7d68"
    ax.add_patch(Rectangle((x0, 0.3), L, 0.6, facecolor=col, edgecolor="white", lw=0.8))
    ax.text(x0 + L / 2, 0.6, str(int(r.rank)), ha="center", va="center", fontsize=7.2, color="white", fontweight="bold")
    ax.text(x0 + L / 2, -0.12, r.lead_peptide, ha="right", va="top", rotation=55, fontsize=6.6, color=ink)
    ax.text(x0 + L / 2, 1.0, f"{r.gene}", ha="left", va="bottom", rotation=55, fontsize=6.3, color=grey)
    x0 += L
    if i < len(order) - 1:
        ax.plot([x0, x0 + 3], [0.6, 0.6], color=amber, lw=1.4)
        x0 += 3
ax.set_xlim(-1, x0 + 1)
ax.set_ylim(-1.65, 2.05)
ax.axis("off")
ax.text(-0.5, 1.75, "NCS-12 construct: 161 amino acids, twelve shared neoepitopes in one mRNA",
        fontsize=11.5, fontweight="bold", color=ink)
ax.text(-0.5, -1.5, "PADRE (CD4 helper) - GPGPG - epitope - AAY - epitope ...  Green blocks are the twelve lead peptides; amber lines are linkers. Numbers match Table 2.",
        fontsize=7.8, color=grey)
save(fig, "fig6_construct_map.png")
