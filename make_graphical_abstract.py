"""Graphical abstract for the Nigerian CRC neoantigen preprint."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle
from matplotlib import font_manager as fm

FONT_DIR = "fonts"
for f in ["Tinos-Regular.ttf", "Tinos-Bold.ttf", "Tinos-Italic.ttf"]:
    fm.fontManager.addfont(f"{FONT_DIR}/{f}")
plt.rcParams["font.family"] = "Tinos"

IVORY = "#fcfbf7"
GREEN = "#1d4736"
MID = "#3f6b57"
SAND = "#c2b6a4"
AMBER = "#c98a2b"
CARD = "#ffffff"

fig, ax = plt.subplots(figsize=(18, 8), dpi=130)
fig.patch.set_facecolor(IVORY)
ax.set_facecolor(IVORY)
ax.set_xlim(0, 180)
ax.set_ylim(0, 80)
ax.axis("off")

ax.text(90, 72.5, "From Nigerian colorectal tumours to a testable mRNA vaccine",
        ha="center", va="center", fontsize=27, fontweight="bold", color=GREEN)
ax.text(90, 66.2, "Awoyo & Ogunjemilua, 2026  |  nigerian-crc-neoantigens",
        ha="center", va="center", fontsize=13, color=MID)

steps = [
    ("1", "DATA", ["64 Nigerian", "colorectal tumours", "cBioPortal", "crc_nigerian_2020"]),
    ("2", "PREDICTION", ["MHCflurry 2.5.45", "9- and 10-mers", "73 HLA class I", "alleles, frameshifts"]),
    ("3", "HLA COVERAGE", ["92.7% Nigerian", "vs 78.4% European-", "common alleles", "A*02:01-only: 21.4%"]),
    ("4", "SHARED PANEL", ["12 recurrent targets", "one lead peptide", "each, matched to", "Nigerian HLA"]),
    ("5", "CONSTRUCT", ["NCS-12", "161 aa", "PADRE + AAY linkers", "12 neoepitopes"]),
    ("6", "mRNA", ["766 nt", "HBB UTRs", "120-A tail", "CAI 0.903"]),
    ("7", "LAB TEST", ["6-step protocol", "binding, T cells,", "immunopeptidomics", "mice, patients"]),
]

n = len(steps)
margin = 4.0
gap = 3.2
w = (180 - 2 * margin - (n - 1) * gap) / n
h = 43.0
y0 = 15.0
xs = [margin + i * (w + gap) for i in range(n)]

for i, (num, head, lines) in enumerate(steps):
    x = xs[i]
    cx = x + w / 2
    accent = AMBER if head == "HLA COVERAGE" else GREEN
    box = FancyBboxPatch((x, y0), w, h, boxstyle="round,pad=0,rounding_size=1.6",
                         linewidth=1.4, edgecolor=SAND, facecolor=CARD, zorder=2)
    ax.add_patch(box)
    ax.add_patch(FancyBboxPatch((x, y0 + h - 8.2), w, 8.2,
                                boxstyle="round,pad=0,rounding_size=1.6",
                                linewidth=0, facecolor=accent, zorder=3))
    ax.add_patch(plt.Rectangle((x, y0 + h - 8.2), w, 4.0, linewidth=0, facecolor=accent, zorder=3))
    ax.add_patch(Circle((x + 3.4, y0 + h - 4.1), 2.15, facecolor=IVORY, edgecolor="none", zorder=4))
    ax.text(x + 3.4, y0 + h - 4.15, num, ha="center", va="center",
            fontsize=12.5, fontweight="bold", color=accent, zorder=5)
    ax.text(x + w / 2 + 1.6, y0 + h - 4.1, head, ha="center", va="center",
            fontsize=13.5, fontweight="bold", color=IVORY, zorder=5)
    # body text
    ty = y0 + h - 13.0
    for j, line in enumerate(lines):
        wt = "bold" if (i in (2, 4) and j == 0) or (i == 5 and j == 0) else "normal"
        fs = 15.5 if (i in (2, 4, 5) and j == 0) else 11.8
        col = accent if wt == "bold" else "#222222"
        ax.text(cx, ty - j * 6.4 - (1.0 if wt == "bold" else 0), line,
                ha="center", va="center", fontsize=fs, fontweight=wt, color=col)
    if i < n - 1:
        ax.add_patch(FancyArrowPatch((x + w + 0.35, y0 + h / 2), (x + w + gap - 0.35, y0 + h / 2),
                                     arrowstyle="-|>", mutation_scale=16, linewidth=2.0,
                                     color=GREEN, zorder=6))

ax.text(90, 7.2, "Predicted coverage of this cohort: 47.2% with the 12-target panel, more than twice an A*02:01-only design (21.4%).",
        ha="center", va="center", fontsize=13.2, color=GREEN)
ax.text(90, 3.0, "All results are computational; the six-step laboratory protocol in section 5 has not been run.",
        ha="center", va="center", fontsize=11.5, style="italic", color=MID)

fig.subplots_adjust(left=0, right=1, top=1, bottom=0)
fig.savefig("cancer-vax/figures/graphical_abstract.png", dpi=130, facecolor=IVORY)
print("saved")
