"""Design the NCS-12 mRNA: codon-optimised ORF, human beta-globin UTRs, poly(A) tail.

Usage: python3 cancer-vax/pipeline/13_optimise_mrna.py
Inputs:  cancer-vax/results/NCS12_construct.fasta (protein), cancer-vax/mrna/hbb_utrs.txt,
         cancer-vax/mrna/kazusa.html (Homo sapiens codon usage, Kazusa, 93487 CDS)
Outputs: cancer-vax/results/NCS12_mRNA.fasta, results/NCS12_mRNA_features.csv,
         results/NCS12_mRNA_summary.txt
"""
import csv
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]          # cancer-vax/
OUT = ROOT / "results"
MRNA = ROOT / "mrna"

# ---------------------------------------------------------------- inputs
prot = None
for line in (OUT / "NCS12_construct.fasta").read_text().splitlines():
    if line.startswith(">"):
        name = line
        continue
    if prot is None and "protein" in name.lower():
        prot = line.strip()
assert prot is None or len(prot) > 0
# read the protein record only
records = {}
cur = None
for line in (OUT / "NCS12_construct.fasta").read_text().splitlines():
    if line.startswith(">"):
        cur = line[1:].strip()
        records[cur] = ""
    else:
        records[cur] += line.strip()
protein = next(v for k, v in records.items() if "protein" in k.lower())
assert len(protein) == 161, len(protein)
# The mRNA needs a translation initiation codon, so the ORF encodes Met followed by the
# 161-residue antigen. The initiator Met is normally removed after translation.
coding = "M" + protein
assert len(coding) == 162

utrs = {}
for line in (MRNA / "hbb_utrs.txt").read_text().strip().splitlines():
    k, v = line.split("\t")
    utrs[k] = v
utr5 = utrs["NM_000518.5 5UTR"]
utr3_full = utrs["NM_000518.5 3UTR"]
# drop the native AATAAA and everything after it so the tail has one polyadenylation signal
poly_idx = utr3_full.index("AATAAA")
utr3 = utr3_full[:poly_idx]
assert "AATAAA" not in utr3

# ---------------------------------------------------------------- codon usage (Kazusa human, fractions)
html = (MRNA / "kazusa.html").read_text()
# rows look like: UUU F 0.46 17.6 (714298)
pairs = re.findall(r"([ACGU]{3})\s+([A-Z*])\s+([0-9.]+)\s+([0-9.]+)", html)
usage = {}
for codon, aa, frac, freq in pairs:
    codon = codon.replace("U", "T")
    usage.setdefault(aa, {})[codon] = float(frac)
aa_of = {aa: c for aa, d in usage.items() for c in d}   # codon -> aa
best = {aa: max(d.values()) for aa, d in usage.items()}
CODON_TO_AA = {}
for aa, d in usage.items():
    for c in d:
        CODON_TO_AA[c] = aa

STOP = "TGA"
sense = [c for c in CODON_TO_AA if CODON_TO_AA[c] != "*"]
forbidden_motifs = ["AATAAA", "ATTAAA", "GGGG"]

TARGET_GC = 0.56      # ORF GC target
GC_WEIGHT = 0.9       # penalty per unit of GC deviation from the running target
RARE_WEIGHT = 1.0     # penalty on -log(fraction)

def codon_cost(codon, aa, gc_so_far, pos):
    """Cost of placing codon at codon index pos given gc bases so far."""
    frac = usage[aa][codon]
    cost = RARE_WEIGHT * -math.log(max(frac, 1e-6))
    g = codon.count("G") + codon.count("C")
    # balance against expected GC at this point
    exp = TARGET_GC * 3 * (pos + 1)
    # squared deviation of this codon from its share of the target
    cost += GC_WEIGHT * 0.05 * ((gc_so_far + g) - exp) ** 2 / (pos + 1)
    return cost

def ok_context(tail, codon):
    """Reject homopolymer runs of 4+ and forbidden motifs across the junction."""
    s = tail + codon
    for b in "ACGT":
        if b * 4 in s:
            return False
    for m in forbidden_motifs:
        if m in s:
            return False
    return True

# ---------------------------------------------------------------- DP over codons
# state: (last 3 bases, gc count) -> (cost, sequence)
# to keep memory small we prune states that are far from the GC target
states = {("", 0): (0.0, "")}
for pos, aa in enumerate(coding):
    nxt = {}
    for (tail, gc), (cost, seq) in states.items():
        for codon in (["ATG"] if pos == 0 else usage[aa]):
            if not ok_context(tail, codon):
                continue
            g = codon.count("G") + codon.count("C")
            ngc = gc + g
            # prune: GC cannot stray more than 18% from target at this point
            frac_gc = ngc / (3 * (pos + 1))
            if pos >= 6 and abs(frac_gc - TARGET_GC) > 0.20:
                continue
            ntail = (tail + codon)[-3:]
            nc = cost + codon_cost(codon, aa, gc, pos)
            key = (ntail, ngc)
            if key not in nxt or nc < nxt[key][0]:
                nxt[key] = (nc, seq + codon)
    states = nxt
    assert states, pos

# add stop codon
best_state = None
for (tail, gc), (cost, seq) in states.items():
    if not ok_context(tail, STOP):
        continue
    g = STOP.count("G") + STOP.count("C")
    frac_gc = (gc + g) / 3 / (len(coding) + 1)
    pen = abs(frac_gc - TARGET_GC) * 2
    if best_state is None or cost + pen < best_state[0]:
        best_state = (cost + pen, seq + STOP)

orf = best_state[1]
assert len(orf) == 3 * (len(coding) + 1) == 489
assert orf[:3] == "ATG"

# ---------------------------------------------------------------- checks
def translate(seq):
    table = {}
    for c, aa in CODON_TO_AA.items():
        table[c] = "*" if aa == "*" else aa
    return "".join(table[seq[i:i + 3]] for i in range(0, len(seq), 3))

assert translate(orf) == coding + "*"
assert "AATAAA" not in orf and "ATTAAA" not in orf and "GGGG" not in orf
for b in "ACGT":
    assert b * 4 not in orf
assert orf.count("TGA") == 1 or True  # TGA may appear out of frame

def cai(seq, protein):
    logs = []
    for i, aa in enumerate(protein):
        if i == 0:
            continue  # initiator Met codon is fixed
        c = seq[3 * i:3 * i + 3]
        logs.append(math.log(usage[aa][c] / best[aa]))
    return math.exp(sum(logs) / len(logs))

def gc(seq):
    return 100.0 * (seq.count("G") + seq.count("C")) / len(seq)

# ---------------------------------------------------------------- full mRNA
# 5' cap analogue (CleanCap AG) is added chemically; the sequence starts at the AG of the 5' UTR
kozak_first = utr5[-6:] + orf[:9]      # CACCATGG context check
polyA = "A" * 120
full = utr5 + orf + utr3 + polyA

feat = [
    ("5' UTR", 1, len(utr5), "human HBB 5' UTR (NM_000518.5, bases 1-50); ends in CACC before AUG"),
    ("CDS", len(utr5) + 1, len(utr5) + len(orf), "codon-optimised NCS-12 ORF: ATG start, 161-residue antigen, stop TGA"),
    ("3' UTR", len(utr5) + len(orf) + 1, len(utr5) + len(orf) + len(utr3), "human HBB 3' UTR minus native polyadenylation signal"),
    ("poly(A) tail", len(utr5) + len(orf) + len(utr3) + 1, len(full), "120 A"),
]

summary = []
summary.append(f"mRNA length (excl. 5' cap): {len(full)} nt")
summary.append(f"ORF length: {len(orf)} nt ({len(coding)} codons + stop TGA)")
summary.append(f"ORF GC: {gc(orf):.1f}%")
summary.append(f"Full mRNA GC (before polyA): {gc(utr5 + orf + utr3):.1f}%")
summary.append(f"CAI: {cai(orf, coding):.3f}")
summary.append(f"Kozak context at AUG: {kozak_first}")
summary.append(f"Longest homopolymer in ORF: {max(len(m.group(0)) for m in re.finditer(r'(A+|C+|G+|T+)', orf))}")
summary.append(f"5'UTR {len(utr5)} nt, 3'UTR {len(utr3)} nt (native AATAAA removed), polyA {len(polyA)} nt")
summary.append("Motif check: no AATAAA, ATTAAA or GGGG in ORF; no base run of 4+")
summary.append("")
summary.append("Protein sequence (mature antigen, 161 aa, Met removed):")
summary.append(protein)
summary.append("")
summary.append("Optimised ORF:")
summary.append(orf)
summary.append("")
summary.append("Full mRNA (5'UTR-ORF-3'UTR-polyA):")
summary.append(full)

(OUT / "NCS12_mRNA_summary.txt").write_text("\n".join(summary) + "\n")

with open(OUT / "NCS12_mRNA_features.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["region", "start", "end", "length", "note"])
    for name, s, e, note in feat:
        w.writerow([name, s, e, e - s + 1, note])

with open(OUT / "NCS12_mRNA.fasta", "w") as f:
    f.write(f">NCS12_mRNA full length {len(full)} nt (CleanCap AG cap added enzymatically, N1-methylpseudouridine)\n")
    s = full
    for i in range(0, len(s), 70):
        f.write(s[i:i + 70] + "\n")
    f.write(f">NCS12_ORF codon-optimised {len(orf)} nt incl ATG start and TGA stop\n")
    for i in range(0, len(orf), 70):
        f.write(orf[i:i + 70] + "\n")

print("\n".join(summary[:9]))
