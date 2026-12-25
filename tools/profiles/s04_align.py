"""Step 2b: grow a structural alignment outward from yeast.

A covariance model is built from yeast alone, used to align a small diverse set, rebuilt
from that alignment, and so on. Model columns stay yeast positions throughout (--hand),
so the junctions are always at known columns.

usage: s04_align.py {SSU|S58L} [CPUS]
"""
import json
import random
import subprocess
import sys
from collections import defaultdict
from common import (ENV_BIN, GROUP, GWORK, WIN, WORK, eukaryome_taxonomy, in_group, read_fasta,
                    read_stockholm, write_fasta)

FLANK = 12            # spacer bases kept beside each junction; must equal the model's FLANK,
                      # or the surplus is inserted next to the LSU start and shifts it
ROUNDS = (150, 700, None)
PER_GENUS = 4


def load(model):
    """-> {id: (taxonomy, sequence)} of construct sequences."""
    out = {}
    if model == "SSU":
        for h, w in read_fasta(WIN + ".SSU.fasta"):
            i, t = eukaryome_taxonomy(h)
            if len(w) >= 185 and in_group(t):                       # 150 inside + 40 outside, untruncated
                out[i] = (t, w[45:-(40 - FLANK)])   # ~105 inside + FLANK
        return out
    lsu = {}
    for h, w in read_fasta(WIN + ".LSU.fasta"):
        if len(w) >= 235:
            lsu[eukaryome_taxonomy(h)[0]] = w
    for h, w in read_fasta(WIN + ".S58.fasta"):
        i, t = eukaryome_taxonomy(h)
        if i in lsu and in_group(t):
            # Rfam 5.8S covers nt 2-155 and Rfam LSU starts at nt 4 of the yeast genes
            five = w[39 - FLANK:len(w) - 37 + FLANK]
            three = lsu[i][37 - FLANK:37 + 100]
            out[i] = (t, five + three)
    return out


def pick(cands, n, rng):
    """Up to PER_GENUS distinct sequences per genus; if n is given, one per family first."""
    by = defaultdict(list)
    seen = set()
    for i, (t, s) in cands.items():
        if set(s) <= set("ACGT") and s not in seen:
            seen.add(s)
            by[(t["p"], t["c"], t["o"], t["f"], t["g"])].append(i)
    if n is None:
        return [i for k in sorted(by) for i in rng.sample(by[k], min(PER_GENUS, len(by[k])))]
    fams = defaultdict(list)
    for k in sorted(by):
        # fungi start from classes; the other groups are single phyla or have few classes
        fams[k[:2] if n <= 200 and GROUP == "F" else k[:4]].append(k)
    order = sorted(fams)
    rng.shuffle(order)
    return [rng.choice(by[rng.choice(fams[f])]) for f in order[:n]]


def build(cm, stk):
    subprocess.run([ENV_BIN / "cmbuild", "-F", "--hand", cm, stk], check=True, stdout=subprocess.DEVNULL)


def align(cm, fa, stk, cpus):
    subprocess.run([ENV_BIN / "cmalign", "--cpu", str(cpus), "--mxsize", "4000", "--outformat", "Pfam",
                    "--dnaout", "-o", stk, cm, fa], check=True, stdout=open(str(stk) + ".scores", "w"))


def main():
    model, cpus = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 8
    d = GWORK / "align"
    d.mkdir(exist_ok=True)
    ref = json.loads((WORK / "structure.json").read_text())["ref"]
    rng = random.Random(20261224)
    stk = d / f"{model}.r0.stk"
    stk.write_text(f"# STOCKHOLM 1.0\nyeast {ref[model]}\n#=GC SS_cons {ref[model + '_ss']}\n"
                   f"#=GC RF {'x' * len(ref[model])}\n//\n")
    cands = load(model)
    print(model, "constructs", len(cands))
    for r, n in enumerate(ROUNDS, 1):
        cm = d / f"{model}.r{r}.cm"
        build(cm, stk)
        ids = pick(cands, n, rng)
        fa = d / f"{model}.r{r}.fa"
        write_fasta(fa, [("yeast", ref[model])] + [(i, cands[i][1]) for i in ids])
        stk = d / f"{model}.r{r}.stk"
        align(cm, fa, stk, cpus)
        aln, gc = read_stockholm(stk)
        cols = [k for k, c in enumerate(gc["RF"]) if c.isalpha()]
        occ = [sum(s[k].isalpha() for s in aln.values()) / len(aln) for k in cols]
        print(f"round {r}: {len(aln)} seqs, model columns {len(cols)}, mean occupancy {sum(occ)/len(occ):.3f}, min {min(occ):.2f} at {occ.index(min(occ))+1}")
    build(d / f"{model}.final.cm", stk)
    with open(d / f"{model}.tax.tsv", "w") as fh:
        for i in ids:
            t = cands[i][0]
            fh.write("\t".join([i] + [t.get(k, "") for k in "pcofgs"]) + "\n")


if __name__ == "__main__":
    main()
