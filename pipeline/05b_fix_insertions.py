#!/usr/bin/env python3
"""Step 5b: re-run VEP for the insertions that the first pass skipped.

For MAF insertions the anchor base is the base at endPosition:
"chr end end BASE/BASE+INSERTED".
Appends to data/vep_frameshift.json.
"""
import json
import os
import time
import urllib.request

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MUT = os.path.join(BASE, "data", "crc_nigerian_2020_mutations.json")
VEP = os.path.join(BASE, "data", "vep_frameshift.json")


def getbase(chrom, pos):
    u = f"https://grch37.rest.ensembl.org/sequence/region/human/{chrom}:{pos}..{pos}:1"
    req = urllib.request.Request(u, headers={"Content-Type": "application/json"})
    for a in range(3):
        try:
            with urllib.request.urlopen(req, timeout=40) as r:
                return json.load(r)["seq"]
        except Exception as e:
            print("  getbase fail", chrom, pos, e, flush=True)
            time.sleep(2)
    return None


def post(variants):
    body = json.dumps({"variants": variants}).encode()
    req = urllib.request.Request(
        "https://grch37.rest.ensembl.org/vep/human/region", data=body,
        headers={"Content-Type": "application/json", "Accept": "application/json"})
    for a in range(3):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.load(r)
        except Exception as e:
            print(" retry", a, e, flush=True)
            time.sleep(4)
    return []


def main():
    muts = json.load(open(MUT))
    out = json.load(open(VEP))
    have = set(out.keys())
    fe = [m for m in muts if m["mutationType"] == "Frame_Shift_Ins"]
    todo = []
    base_cache = {}
    for m in fe:
        if not m["variantAllele"] or m["variantAllele"] == "-":
            continue
        key = ("%s %s %s %s %s 1" % (m["chr"], m["startPosition"], m["endPosition"],
                                      m["referenceAllele"], m["variantAllele"]))
        if key in have:
            continue
        pos = int(m["endPosition"])
        ck = (m["chr"], pos)
        if ck not in base_cache:
            base_cache[ck] = getbase(m["chr"], pos)
        b = base_cache[ck]
        if not b or len(b) != 1:
            print("  skip no base", m["chr"], pos, m["variantAllele"], flush=True)
            continue
        v = f"{m['chr']} {pos} {pos} {b}/{b}{m['variantAllele']} 1"
        todo.append(v)
    todo = sorted(set(todo))
    print("insertions to run:", len(todo), flush=True)

    B = 100
    for i in range(0, len(todo), B):
        batch = todo[i:i + B]
        res = post(batch)
        n = 0
        for r in res:
            if "transcript_consequences" in r:
                out[r["input"]] = r
                n += 1
        print(f"  batch {i // B + 1}: sent {len(batch)} got {len(res)} used {n}", flush=True)
        time.sleep(1)

    json.dump(out, open(VEP, "w"))
    print("total VEP records now:", len(out))


if __name__ == "__main__":
    main()
