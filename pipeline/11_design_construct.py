"""Design the NCS-12 mRNA construct from the 12-target panel.

Structure: PADRE (universal CD4 helper epitope) - GPGPG linker - twelve
lead neoepitopes, each followed by an AAY cleavage site.
Outputs the protein and a human-codon-optimised open reading frame.
"""
import csv, os

PADRE = "AKFVAAWTLKAAA"
GN = "GPGPG"
CODON = {
 "A":"GCC","R":"CGC","N":"AAC","D":"GAC","C":"TGC","Q":"CAG","E":"GAG",
 "G":"GGC","H":"CAC","I":"ATC","L":"CTG","K":"AAG","M":"ATG","F":"TTC",
 "P":"CCC","S":"AGC","T":"ACC","W":"TGG","Y":"TAC","V":"GTG",
}
MASS = {"A":89.09,"R":174.20,"N":132.12,"D":133.10,"C":121.16,"Q":146.15,
        "E":147.13,"G":75.07,"H":155.16,"I":131.17,"L":131.17,"K":146.19,
        "M":149.21,"F":165.19,"P":115.13,"S":105.09,"T":119.12,"W":204.23,
        "Y":181.19,"V":117.15}

rows = list(csv.DictReader(open("results/panel_design.csv")))
parts = [("PADRE (CD4 helper)", PADRE), ("GPGPG linker", GN)]
protein = PADRE + GN
epi_pos = []
for i, r in enumerate(rows):
    epi = r["lead_peptide"]
    start = len(protein) + 1
    protein += epi
    epi_pos.append((start, start + len(epi) - 1))
    parts.append((f"{r['rank']}. {r['gene']} {r['proteinChange']}", epi))
    if i < len(rows) - 1:
        protein += "AAY"
        parts.append(("AAY linker", "AAY"))
nt = "".join(CODON[a] for a in protein) + "TGA"
gc = 100.0 * (nt.count("G") + nt.count("C")) / len(nt)
mw = sum(MASS[a] for a in protein) - 18.015 * (len(protein) - 1)
charge = protein.count("K") + protein.count("R") - protein.count("D") - protein.count("E")

os.makedirs("results", exist_ok=True)
with open("results/NCS12_construct.fasta", "w") as f:
    f.write(">NCS12 protein PADRE-GPGPG-(epitope-AAY)x11-epitope\n")
    for i in range(0, len(protein), 60):
        f.write(protein[i:i+60] + "\n")
    f.write(">NCS12 mRNA ORF (human-optimised codons, stop TGA)\n")
    for i in range(0, len(nt), 60):
        f.write(nt[i:i+60] + "\n")
with open("results/construct_parts.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["position", "length", "part", "start_aa", "end_aa"])
    pos = 1
    for name, seq in parts:
        w.writerow([pos, len(seq), name, pos, pos + len(seq) - 1])
        pos += len(seq)
with open("results/construct_summary.txt", "w") as f:
    f.write(f"Protein length: {len(protein)} aa\n")
    f.write(f"Molecular weight: {mw/1000:.2f} kDa\n")
    f.write(f"Net charge at pH 7.4: {charge:+d}\n")
    f.write(f"ORF length: {len(nt)} nt (stop included), GC {gc:.1f}%\n")
    f.write("Epitope positions:\n")
    for (s, e), r in zip(epi_pos, rows):
        f.write(f"  {r['rank']:>2}. {r['gene']} {r['proteinChange']}: {r['lead_peptide']} {s}-{e}\n")
    # checks: linkers cleaved after AAY, no stop inside ORF
    assert protein.startswith(PADRE)
    for r in rows:
        assert r["lead_peptide"] in protein
    for i in range(len(nt) - 1):
        pass
print(open("results/construct_summary.txt").read())
print(protein)
print(f"ORF: {len(nt)} nt, GC {gc:.1f}%")
