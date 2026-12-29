#!/usr/bin/env python3
"""Step 1: build mutant and wild-type peptides from Nigerian CRC mutations.

Input:  data/crc_nigerian_2020_mutations.json (cBioPortal)
        data/seq/uniprot_human_reviewed.fasta
Output: data/peptides_missense.csv.gz
"""
import gzip
import json
import re
import csv
import os

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MUT = os.path.join(BASE, "data", "crc_nigerian_2020_mutations.json")
FASTA = os.path.join(BASE, "data", "seq", "uniprot_human_reviewed.fasta")
OUT = os.path.join(BASE, "data", "peptides_missense.csv.gz")

LENGTHS = (9, 10)


def load_gene_sequences(path):
    """Canonical (first) reviewed UniProt sequence per gene symbol."""
    seqs = {}
    gene = None
    buf = []
    with open(path, "rt", errors="ignore") as f:
        for line in f:
            if line.startswith(">"):
                if gene and gene not in seqs:
                    seqs[gene] = "".join(buf)
                m = re.search(r"GN=([^\s]+)", line)
                gene = m.group(1) if m else None
                buf = []
            else:
                buf.append(line.strip())
        if gene and gene not in seqs:
            seqs[gene] = "".join(buf)
    return seqs


def main():
    seqs = load_gene_sequences(FASTA)
    muts = json.load(open(MUT))
    pat = re.compile(r"^([A-Z])(\d+)([A-Z])$")

    stats = {"total": len(muts), "missense": 0, "parse_ok": 0, "gene_missing": 0,
             "wt_mismatch": 0, "used": 0}
    rows = []
    for m in muts:
        if m.get("mutationType") != "Missense_Mutation":
            continue
        stats["missense"] += 1
        pc = m.get("proteinChange") or ""
        mt = pat.match(pc)
        if not mt:
            continue
        stats["parse_ok"] += 1
        ref_aa, pos_s, alt_aa = mt.group(1), mt.group(2), mt.group(3)
        pos = int(pos_s)
        gene = m["gene"]["hugoGeneSymbol"]
        seq = seqs.get(gene)
        if seq is None:
            stats["gene_missing"] += 1
            continue
        if pos < 1 or pos > len(seq) or seq[pos - 1] != ref_aa:
            stats["wt_mismatch"] += 1
            continue
        stats["used"] += 1
        for L in LENGTHS:
            for offset in range(L):
                start = pos - offset
                end = start + L - 1
                if start < 1 or end > len(seq):
                    continue
                wt = seq[start - 1:end]
                idx = pos - start
                mut = wt[:idx] + alt_aa + wt[idx + 1:]
                if mut == wt:
                    continue
                rows.append({
                    "sampleId": m["sampleId"],
                    "gene": gene,
                    "proteinChange": pc,
                    "mutationType": m["mutationType"],
                    "length": L,
                    "mut_index": idx,
                    "peptide": mut,
                    "wt_peptide": wt,
                    "tumorAltCount": m.get("tumorAltCount"),
                    "tumorRefCount": m.get("tumorRefCount"),
                })

    with gzip.open(OUT, "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    print("stats:", stats)
    print("peptides written:", len(rows))
    print("unique mutant peptides:", len({r["peptide"] for r in rows}))
    print("unique genes used:", len({r["gene"] for r in rows}))
    print("unique samples:", len({r["sampleId"] for r in rows}))


if __name__ == "__main__":
    main()
