#!/usr/bin/env python3
"""Step 5a: run Ensembl VEP (GRCh37) on the frameshift mutations.

Writes data/vep_frameshift.json with one record per unique variant.
"""
import json
import os
import time
import urllib.request

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MUT = os.path.join(BASE, "data", "crc_nigerian_2020_mutations.json")
OUT = os.path.join(BASE, "data", "vep_frameshift.json")


def post(variants):
    body = json.dumps({"variants": variants}).encode()
    req = urllib.request.Request(
        "https://grch37.rest.ensembl.org/vep/human/region",
        data=body,
        headers={"Content-Type": "application/json", "Accept": "application/json"},
    )
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.load(r)
        except Exception as e:
            print("  retry", attempt, e, flush=True)
            time.sleep(5)
    return []


def main():
    muts = json.load(open(MUT))
    fe = [m for m in muts if m["mutationType"] in ("Frame_Shift_Del", "Frame_Shift_Ins")]
    variants = []
    for m in fe:
        ref = m["referenceAllele"]
        alt = m["variantAllele"]
        if ref == "-" and alt == "-":
            continue
        v = f"{m['chr']} {m['startPosition']} {m['endPosition']} {ref}/{alt} 1"
        variants.append(v)
    variants = sorted(set(variants))
    print("unique frameshift variants:", len(variants), flush=True)

    out = {}
    B = 100
    for i in range(0, len(variants), B):
        batch = variants[i:i + B]
        res = post(batch)
        for r in res:
            if "transcript_consequences" in r:
                out[r["input"]] = r
        print(f"  batch {i // B + 1}: sent {len(batch)} got {len(res)}", flush=True)
        time.sleep(1)

    json.dump(out, open(OUT, "w"))
    print("saved", len(out), "records to", OUT)

    from collections import Counter
    c = Counter()
    for r in out.values():
        terms = []
        for t in r["transcript_consequences"]:
            terms += t.get("consequence_terms", [])
        if "frameshift_variant" in terms:
            c["has_frameshift"] += 1
        else:
            c["no_frameshift"] += 1
    print(c)


if __name__ == "__main__":
    main()
