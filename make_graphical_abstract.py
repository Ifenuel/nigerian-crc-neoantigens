"""Graphical abstract for the Nigerian CRC neoantigen preprint."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Circle, Rectangle
from matplotlib import font_manager as fm
from matplotlib.lines import Line2D

FONT_DIR = "/usr/share/fonts/truetype/sand-box/google/Tinos"
for f in ["Tinos-Regular.ttf", "Tinos-Bold.ttf", "Tinos-Italic.ttf"]:
    fm.fontManager.addfont(f"{FONT_DIR}/{f}")
plt.rcParams["font.family"] = "Tinos"

IVORY = "#fcfbf7"
GREEN = "#1d4736"
GREEN2 = "#356150"
MID = "#4d6f60"
SAND = "#c2b6a4"
SANDL = "#e6dfd2"
AMBER = "#c07b22"
INK = "#1f1f1f"

fig, ax = plt.subplots(figsize=(24, 12), dpi=110)
fig.patch.set_facecolor(IVORY)
ax.set_facecolor(IVORY)
ax.set_xlim(0, 240)
ax.set_ylim(0, 120)
ax.axis("off")

def head(x, y, txt):
    ax.text(x, y, txt, fontsize=14.5, fontweight="bold", color=GREEN, va="center")

# ---------------------------------------------------------------- header
ax.text(10, 112.5, "Predicted neoantigens in Nigerian colorectal tumours, and an mRNA vaccine built to reach them",
        fontsize=26, fontweight="bold", color=GREEN, va="center")
ax.text(10, 106.2, "Emmanuel Ifeoluwa Awoyo and Ogunjemilua Adedoyin Bankole  |  31 December 2026  |  code, sequences and figures: github.com/Ifenuel/nigerian-crc-neoantigens",
        fontsize=11.5, color=MID, va="center")
ax.add_line(Line2D([10, 230], [102.8, 102.8], color=SAND, lw=0.9))

# ---------------------------------------------------------------- A: tumours
head(10, 98.2, "A  |  64 Nigerian colorectal tumours")
x0, y0, step, r = 14.5, 64.5, 4.0, 1.28
for i in range(64):
    row, col = divmod(i, 8)
    cx, cy = x0 + col * step, y0 + row * step
    if i == 63:
        ax.add_patch(Circle((cx, cy), r, facecolor=IVORY, edgecolor=AMBER, lw=1.6, zorder=3))
    else:
        ax.add_patch(Circle((cx, cy), r, facecolor=GREEN, edgecolor="none", zorder=3))
ax.text(14.5, 61.6, "one dot = one tumour; 63 of 64 carry at least one predicted neoantigen",
        fontsize=9.6, color=INK, va="center")
ax.text(52.5, 92.0, "63 of 64 tumours", fontsize=15, fontweight="bold", color=GREEN, va="center")
ax.text(52.5, 87.2, "have predicted neoantigens", fontsize=12.3, color=INK, va="center")
ax.text(52.5, 80.6, "median 24 peptides and 5 mutated", fontsize=11.2, color=INK, va="center")
ax.text(52.5, 76.8, "genes per tumour", fontsize=11.2, color=INK, va="center")
ax.text(52.5, 71.4, "frameshift mutations add targets", fontsize=11.2, color=INK, va="center")
ax.text(52.5, 67.6, "in 38 tumours", fontsize=11.2, color=INK, va="center")

# ---------------------------------------------------------------- B: alleles
head(84, 98.2, "B  |  HLA alleles that present the most")
alleles = [("C*16:01", 57), ("C*02:02", 53), ("C*12:03", 53), ("C*03:04", 51),
           ("B*15:03", 49), ("A*33:03", 45), ("A*02:01", 43)]
bx0, bscale = 97.5, 0.70
ax.plot([bx0, bx0 + 63 * bscale], [90.6, 90.6], color=SAND, lw=0.8, zorder=1)
for k in range(0, 61, 20):
    ax.text(bx0 + k * bscale, 92.4, str(k), fontsize=8.4, color=MID, ha="center")
    ax.plot([bx0 + k * bscale], [90.6], marker="|", color=SAND, ms=4)
y = 87.6
for name, n in alleles:
    col = AMBER if name == "A*02:01" else GREEN
    ax.plot([bx0, bx0 + n * bscale], [y, y], color=col, lw=1.6, solid_capstyle="butt", zorder=2)
    ax.add_patch(Circle((bx0 + n * bscale, y), 0.95, facecolor=col, edgecolor="none", zorder=3))
    ax.text(bx0 - 1.4, y, name, fontsize=11.2, color=INK, ha="right", va="center")
    ax.text(bx0 + n * bscale + 2.0, y, str(n), fontsize=10.4, color=col, va="center")
    y -= 4.35
ax.text(84, 56.6, "A*02:01 presents a neoantigen in 43 of 63 tumours,",
        fontsize=9.8, color=AMBER, style="italic", va="center")
ax.text(84, 52.9, "yet only 31.4% of Nigerians carry any A*02 allele.",
        fontsize=9.8, color=AMBER, style="italic", va="center")

# ---------------------------------------------------------------- C: reach
head(158, 98.2, "C  |  Who a vaccine would reach")
cx0, cw = 160.0, 62.0
rows = [("A*02:01-only mean coverage (A*02 group 31.4%)", 21.4, AMBER), ("12-target panel (63 tumours, internal)", 47.2, GREEN)]
yy = 89.0
for label, pct, col in rows:
    ax.text(cx0, yy + 4.2, label, fontsize=11.6, color=INK, va="center")
    ax.add_patch(Rectangle((cx0, yy - 1.6), cw, 2.6, facecolor=SANDL, edgecolor="none", zorder=1))
    ax.add_patch(Rectangle((cx0, yy - 1.6), cw * pct / 100.0, 2.6, facecolor=col, edgecolor="none", zorder=2))
    ax.text(cx0 + cw * pct / 100.0 + 1.3, yy - 0.3, f"{pct:.1f}%", fontsize=12.5, fontweight="bold",
            color=col, va="center")
    yy -= 10.5
ax.text(cx0, 68.6, "A*02:01 carriage ~19.7% (Rosario et al., 2026) -> 13.5% mean", fontsize=9.8, fontweight="bold", color=AMBER, va="center")
ax.text(cx0, 63.4, "Tumour-level predicted coverage: 92.7% with Nigerian HLA frequencies,", fontsize=9.6, color=INK, va="center")
ax.text(cx0, 59.8, "78.4% with alleles common in Europe.", fontsize=9.6, color=INK, va="center")

ax.add_line(Line2D([10, 230], [56.6 - 0.6, 56.6 - 0.6], color=IVORY, lw=1))

# arrows between top panels
for (ax0, ay, ax1) in [(78.5, 78, 83.2), (150.5, 78, 157.2)]:
    ax.add_patch(FancyArrowPatch((ax0, ay), (ax1, ay), arrowstyle="-|>", mutation_scale=13,
                                 lw=1.4, color=SAND, connectionstyle="arc3,rad=0"))

# horizontal rule between rows
ax.add_line(Line2D([10, 230], [49.4, 49.4], color=SAND, lw=0.9))

# ---------------------------------------------------------------- D: construct
head(10, 44.6, "D  |  NCS-12 protein: PADRE, GPGPG, twelve neoepitopes with AAY linkers")
dx0, dx1 = 12.0, 110.0
aa = (dx1 - dx0) / 161.0
ty, th = 30.6, 4.4
segs = [("PADRE", 1, 13, AMBER), ("GPGPG", 14, 18, SAND)]
epi = [("KRAS G12D", 19, 28), ("RNF43 G659Vfs*41", 32, 40), ("KRAS G13D", 44, 52),
       ("WDR87 K2720Rfs*57", 56, 64), ("KRAS G12V", 68, 76), ("ARID1A G276Efs*87", 80, 88),
       ("NF1 I679Dfs*21", 92, 100), ("WDR87 R1588Tfs*40", 104, 112), ("APC T1556Nfs*3", 116, 124),
       ("ATP8B2 A49V", 128, 136), ("TP53 R282W", 140, 149), ("TP53 R248Q", 153, 161)]
for i, (nm, s, e) in enumerate(epi):
    col = GREEN if i % 2 == 0 else GREEN2
    segs.append((nm, s, e, col))
for nm, s, e, col in segs:
    ax.add_patch(Rectangle((dx0 + (s - 1) * aa, ty), (e - s + 1) * aa, th, facecolor=col, edgecolor="none"))
# linker gaps as thin rules under track
for k in range(11):
    s = 29 + k * 12
    ax.plot([dx0 + (s - 1) * aa, dx0 + (s + 2) * aa], [ty - 0.55, ty - 0.55], color=SAND, lw=1.0)
ax.plot([dx0, dx1], [ty + th + 0.5, ty + th + 0.5], color=SAND, lw=0.7)
# labels with leader lines
def callout(pos, txt, tx, dy, ha="center"):
    px = dx0 + (pos - 0.5) * aa
    ax.plot([px, tx], [ty + th + 0.8, ty + th + 3.4 + dy], color=MID, lw=0.7)
    ax.text(tx, ty + th + 4.0 + dy, txt, fontsize=9.4, color=INK, ha=ha, va="bottom")
ax.text(dx0 + 6.5 * aa, ty + th / 2, "PADRE", fontsize=8.4, color=IVORY, ha="center", va="center", fontweight="bold")
callout(23.5, "KRAS G12D", dx0 + 13.0, 0.0, ha="left")
callout(48, "KRAS G13D", dx0 + 32.5, 0.0, ha="left")
callout(144.5, "TP53 R282W", dx0 + 83.0, 0.0, ha="left")
callout(157, "TP53 R248Q", dx1, 0.0, ha="right")
ax.text(dx0, ty - 4.0, "161 amino acids  ·  16.7 kDa  ·  net charge +4 at pH 7.4  ·  eleven AAY cleavage sites",
        fontsize=10.6, color=INK, va="center")
ax.text(dx0, ty - 7.8, "each epitope appears once, in panel order, with no stop codon at any junction",
        fontsize=9.6, color=MID, va="center")

# ---------------------------------------------------------------- E: mRNA
head(126, 44.6, "E  |  NCS-12 mRNA, 766 nt before the cap")
ex0, ex1 = 128.0, 196.0
def nx(n):
    return ex0 + (n - 1) * (ex1 - ex0) / 766.0
ey, eh = 30.6, 4.4
regions = [(1, 50, SAND, "5' UTR"), (51, 53, AMBER, ""), (54, 536, GREEN, "coding sequence"),
           (537, 539, AMBER, ""), (540, 646, SAND, "3' UTR"), (647, 766, GREEN2, "poly(A)")]
for s, e, col, nm in regions:
    ax.add_patch(Rectangle((nx(s), ey), nx(e) - nx(s) + (ex1 - ex0) / 766.0, eh, facecolor=col, edgecolor="none"))
# poly(A) dots
for n in range(652, 766, 9):
    ax.add_patch(Circle((nx(n), ey + eh / 2), 0.55, facecolor=IVORY, edgecolor="none", zorder=3))
# cap
ax.text(ex0 - 1.6, ey + eh + 2.4, "cap", fontsize=9.6, color=INK, ha="right", va="center")
ax.plot([ex0 - 1.2, ex0], [ey + eh / 2 + 1.0, ey + eh / 2], color=MID, lw=0.7)
labels = [(1, 50, "5' UTR", "50 nt"), (54, 536, "coding sequence", "489 nt"), (540, 646, "3' UTR", "107 nt"), (647, 766, "poly(A) tail", "120 A")]
for s, e, nm, ln in labels:
    mid = (nx(s) + nx(e)) / 2
    ax.text(mid, ey - 3.1, nm, fontsize=9.8, color=INK, ha="center", va="center")
    ax.text(mid, ey - 6.4, ln, fontsize=9.2, color=MID, ha="center", va="center")
ax.text(ex0, ey + eh + 2.6, "ATG", fontsize=8.6, color=AMBER, ha="center")
ax.text(nx(538), ey + eh + 2.6, "TGA", fontsize=8.6, color=AMBER, ha="left")
ax.text(ex0, ey - 10.4, "CAI 0.903  ·  ORF GC 57.7%  ·  Kozak GACACCATGG  ·  HBB UTRs", fontsize=9.6, color=INK, va="center")

# ---------------------------------------------------------------- F: limitations
head(203, 44.6, "F  |  Key uncertainties")
notes = ["in silico binding only", "no RNA or MSI labels", "group-level AFND HLA", "needs T-cell testing"]
yy = 39.2
for i, t in enumerate(notes):
    ax.add_patch(Circle((206.0, yy), 1.25, facecolor=IVORY, edgecolor=AMBER, lw=1.2, zorder=3))
    ax.text(206.0, yy - 0.1, str(i + 1), fontsize=8.6, fontweight="bold", color=AMBER, ha="center", va="center", zorder=4)
    ax.text(209.2, yy, t, fontsize=10.0, color=INK, va="center")
    yy -= 6.5

# ---------------------------------------------------------------- footer
ax.add_line(Line2D([10, 230], [9.6, 9.6], color=SAND, lw=0.9))
ax.text(10, 5.6, "All results are computational predictions from public data; experimental binding, processing and T-cell validation are required.",
        fontsize=10.2, color=MID, style="italic", va="center")

fig.subplots_adjust(left=0, right=1, top=1, bottom=0)
fig.savefig("figures/graphical_abstract.png", dpi=110, facecolor=IVORY)
print("saved")
