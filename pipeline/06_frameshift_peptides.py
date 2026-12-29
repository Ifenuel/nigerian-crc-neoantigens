#!/usr/bin/env python3
"""Step 6: rebuild frameshift mutant proteins and cut junction peptides.

Uses VEP consequences (GRCh37) + Ensembl transcript CDS and protein sequences.
Writes data/frameshift_peptides.csv.gz and a QC summary.
"""
import json
import os
import re
import time
import urllib.request
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MUT = os.path.join(BASE, "data", "crc_nigerian_2020_mutations.json")
VEP = os.path.join(BASE, "data", "vep_frameshift.json")
CACHE = os.path.join(BASE, "data", "ensembl_cache.json")
OUT = os.path.join(BASE, "data", "frameshift_peptides.csv.gz")

BASES = "TCAG"
AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE = {}
_i = 0
for _a in BASES:
    for _b in BASES:
        for _c in BASES:
            CODE[_a + _b + _c] = AAS[_i]
            _i += 1


def translate(seq):
    return "".join(CODE.get(seq[i:i + 3], "X") for i in range(0, len(seq) - 2, 3))


def fetch(path, cache, key):
    if key in cache:
        return cache[key]
    url = "https://grch37.rest.ensembl.org" + path
    req = urllib.request.Request(url, headers={"Content-Type": "application/json"})
    for a in range(3):
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                val = json.load(r)["seq"]
                cache[key] = val
                return val
        except Exception as e:
            print("  fetch retry", key, e, flush=True)
            time.sleep(3)
    return None


def vep_key(m):
    if m["mutationType"] == "Frame_Shift_Ins":
        return None
    return "%s %s %s %s/%s 1" % (m["chr"], m["startPosition"], m["endPosition"],
                                 m["referenceAllele"], m["variantAllele"])


def main():
    muts = json.load(open(MUT))
    vep = json.load(open(VEP))
    cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}

    ins_index = {}
    for k, r in vep.items():
        parts = k.split()
        if len(parts) == 5 and "/" in parts[3]:
            ref, alt = parts[3].split("/")
            if ref != "-" and alt.startswith(ref) and len(alt) > len(ref):
                ins_index[(parts[0], int(parts[1]), alt[len(ref):])] = r

    rows = []
    qc = {"fs_mutations": 0, "matched": 0, "rebuilt": 0, "hgvsp_ok": 0, "hgvsp_bad": 0,
          "no_cds": 0, "no_stop": 0}
    bad_examples = []

    for m in muts:
        if m["mutationType"] not in ("Frame_Shift_Del", "Frame_Shift_Ins"):
            continue
        qc["fs_mutations"] += 1
        rec = vep.get(vep_key(m))
        if rec is None and m["mutationType"] == "Frame_Shift_Ins":
            rec = ins_index.get((str(m["chr"]), int(m["endPosition"]), m["variantAllele"]))
        if rec is None:
            continue
        gene = m["gene"]["hugoGeneSymbol"]
        cands = [t for t in rec.get("transcript_consequences", [])
                 if "frameshift_variant" in t.get("consequence_terms", [])
                 and t.get("gene_symbol") == gene
                 and "cds_start" in t and "protein_start" in t]
        if not cands:
            continue
        qc["matched"] += 1
        cands.sort(key=lambda t: abs(t.get("protein_start", 0) - m.get("proteinPosStart", 0)))
        t = cands[0]
        tid = t["transcript_id"]
        cds = fetch(f"/sequence/id/{tid}?type=cds", cache, tid + "_cds")
        prot_wt = fetch(f"/sequence/id/{tid}?type=protein", cache, tid + "_prot")
        if not cds or not prot_wt:
            qc["no_cds"] += 1
            continue
        cs, ce = t["cds_start"], t["cds_end"]

        pm = re.match(r"^([A-Z])(\d+)([A-Z])?fs\*?(\d+)?$", m.get("proteinChange") or "")
        pred_pos = int(pm.group(2)) if pm else None
        pred_alt = pm.group(3) if pm and pm.group(3) else None
        pred_ter = int(pm.group(4)) if pm and pm.group(4) else None

        def rebuild(kind, cut):
            if kind == "del":
                return cds[:cut - 1] + cds[ce:]
            ins = m["variantAllele"]
            return cds[:cut] + ins + cds[cut:]

        cands_cds = []
        if m["mutationType"] == "Frame_Shift_Del":
            cands_cds.append(rebuild("del", cs))
        else:
            for cut in (cs, ce, cs - 1, ce - 1):
                if 0 < cut <= len(cds):
                    cands_cds.append(cds[:cut] + m["variantAllele"] + cds[cut:])

        chosen = None
        stop = None
        for mc in cands_cds:
            pr = translate(mc)
            st = pr.find("*")
            if st == -1:
                continue
            pr = pr[:st]
            ok = False
            if pred_pos is not None and len(pr) >= pred_pos:
                ok = (pr == prot_wt[:pred_pos - 1] + pr[pred_pos - 1:])
                ok = ok and (pred_alt is None or pr[pred_pos - 1] == pred_alt)
                if pred_ter is not None:
                    ok = ok and (st == pred_pos + pred_ter - 2)
            if ok:
                chosen = pr
                stop = st
                break
            if chosen is None:
                chosen = pr
                stop = st

        if chosen is None:
            qc["no_stop"] += 1
            continue
        prot_mut = chosen
        qc["rebuilt"] += 1

        hgvsp = t.get("hgvsp", "")
        ok = None
        if pred_pos is not None and len(prot_mut) >= pred_pos:
            ok = bool(pred_alt is None or prot_mut[pred_pos - 1] == pred_alt)
            if pred_ter is not None:
                ok = ok and (stop == pred_pos + pred_ter - 2)
        if ok is True:
            qc["hgvsp_ok"] += 1
        elif ok is False:
            qc["hgvsp_bad"] += 1
            if len(bad_examples) < 10:
                bad_examples.append((gene, m["proteinChange"], t.get("hgvsp"), cs, ce, stop, t["protein_start"], t["amino_acids"]))

        if ok is not True:
            continue

        p = t["protein_start"]
        junction = p - 1
        end_limit = min(len(prot_mut), junction + 30)
        for L in (9, 10):
            for s in range(max(0, junction - L + 1), end_limit - L + 1):
                pep = prot_mut[s:s + L]
                if "*" in pep or "X" in pep:
                    continue
                if pep in prot_wt:
                    continue
                rows.append({
                    "sampleId": m["sampleId"], "gene": gene, "proteinChange": m["proteinChange"],
                    "mutationType": m["mutationType"], "length": L,
                    "peptide": pep, "junction_pos_in_peptide": junction - s,
                    "hgvsp": hgvsp, "transcript": tid,
                })

    json.dump(cache, open(CACHE, "w"))
    df = pd.DataFrame(rows).drop_duplicates()
    df.to_csv(OUT, index=False, compression="gzip")
    print("QC:", qc)
    print("bad examples:", bad_examples[:5])
    print("peptides:", len(df), "unique:", df.peptide.nunique(), "mutations:", df[['sampleId','gene','proteinChange']].drop_duplicates().shape[0])
    print("samples:", df.sampleId.nunique())


if __name__ == "__main__":
    main()
