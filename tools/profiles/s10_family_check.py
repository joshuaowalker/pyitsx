"""Step 8: helix check of the shipped profiles on amplicon-length pieces of every family.

Cuts up to 8 long reads per genus to ITS1F/ITS4-like ends, delimits them with the shipped
profiles and lists families where the helix is missing at the called boundaries.
"""
import csv
import random
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
from common import WORK, eukaryome_taxonomy, read_fasta, revcomp, write_fasta
from s08_helix_scan import pairs

SSU_KEEP, LSU_KEEP = 44, 45


def main():
    rng = random.Random(4)
    with open(WORK / "win/lf.hits.tsv") as fh:
        hits = {r["id"].split(";")[0]: r for r in csv.DictReader(fh, delimiter="\t") if r["SSU_last"] and r["LSU_first"]}
    by = defaultdict(list)
    for h, s in read_fasta(WORK / "euk_long_fungi.fasta"):
        i, t = eukaryome_taxonomy(h)
        if i in hits and t["c"] != "Microsporidea":
            by[tuple(t.get(k, "") for k in "pcofg")].append((h.replace(" ", "_"), s.upper()))
    out = []
    for v in by.values():
        for h, s in rng.sample(v, min(8, len(v))):
            r = hits[h.split(";")[0]]
            s = revcomp(s) if r["strand"] == "-" else s
            a, lsu = int(r["SSU_last"]), int(r["LSU_first"]) - 3
            if lsu > a:
                out.append((h, s[max(0, a - SSU_KEEP):lsu - 1 + LSU_KEEP]))
    fa = WORK / "all_amplicons.fasta"
    print("amplicons", write_fasta(fa, out))
    subprocess.run([sys.executable, Path(__file__).with_name("s08_helix_scan.py"), fa, "bundled"], check=True)
    seqs = dict(out)
    n, low, fix, ex = Counter(), Counter(), defaultdict(Counter), {}
    with open(WORK / "helix_bundled.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            fam = "/".join(x[3:] for x in r["id"].split(";")[2:6])
            n[fam] += 1
            if r["pairs"] == "" or int(r["pairs"]) <= 7:
                low[fam] += 1
                if r["pairs"] == "":
                    fix[fam]["not called"] += 1
                    continue
                s = seqs[r["id"]]
                e, lsu = int(r["S58_e"]), int(r["LSU_s"])
                b = max((pairs(s, e + x, lsu + y), -abs(x) - abs(y), x, y) for x in range(-40, 41) for y in range(-15, 16))
                fix[fam][f"5.8S {b[2]:+d} LSU {b[3]:+d}" if b[0] >= max(9, int(r["pairs"]) + 3) else "pair loss"] += 1
                ex.setdefault(fam, s[e - 50:e] + "|" + s[e:e + 30])
    tot = sum(n.values())
    print(f"families {len(n)}, reads {tot}, helix below 8 of 10 or not called: {sum(low.values())} ({100*sum(low.values())/tot:.2f}%)")
    for fam, c in low.most_common(24):
        print(f"{c:4d} of {n[fam]:4d} {fam}  {fix[fam].most_common(3)}\n        {ex.get(fam, '')}")


if __name__ == "__main__":
    main()
