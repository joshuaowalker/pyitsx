"""Step 3: truth coordinates, family-level holdout, and candidate profile HMMs.

usage: s05_build.py truth          write work/truth.tsv (junctions in read coordinates)
       s05_build.py cand           candidates of several lengths from the training families
"""
import csv
import hashlib
import json
import random
import subprocess
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import s04_align
from common import ENV_BIN, GROUP, GWORK, WIN, WORK, read_stockholm, write_fasta

FLANK = 12
# anchor -> (pyitsx number, alignment, junction, side the gene lies on)
ANCHORS = {"SSU_END": (1, "SSU", "SSU_end", "left"), "S58_START": (2, "S58L", "S58_start", "right"),
           "S58_END": (3, "S58L", "S58_end", "left"), "LSU_START": (4, "S58L", "LSU_start", "right")}


def held_out(tax):
    """Stable 1-in-5 split by family (unclassified: by the deepest named rank)."""
    key = ";".join(tax[:4])
    return int(hashlib.md5(key.encode()).hexdigest(), 16) % 5 == 0


def taxa(model):
    with open(GWORK / f"align/{model}.tax.tsv") as fh:
        return {r[0]: r[1:] for r in csv.reader(fh, delimiter="\t")}


def load(model):
    aln, gc = read_stockholm(GWORK / f"align/{model}.r3.stk")
    cols = [k for k, c in enumerate(gc["RF"]) if c.isalpha()]
    return aln, cols


def truth():
    J = json.loads((WORK / "structure.json").read_text())["junction"]
    hits = {}
    with open(WIN + ".hits.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            hits[r["id"].split(";")[0]] = r
    pos = defaultdict(dict)

    def residue_at(s, col):
        """1-based index of the residue in column col, or None if that column is a gap."""
        return sum(c.isalpha() for c in s[:col + 1]) if s[col].isalpha() else None

    aln, cols = load("SSU")
    if GROUP != "F":
        # SSU ends are so conserved that few reads chosen for the S58L alignment are also in
        # the SSU one, which has distinct sequences only; align the rest here
        cands = s04_align.load("SSU")
        fa, stk = GWORK / "align/SSU.truth.fa", GWORK / "align/SSU.truth.stk"
        write_fasta(fa, [(i, cands[i][1]) for i in taxa("S58L") if i in cands])
        s04_align.align(GWORK / "align/SSU.final.cm", fa, stk, 8)
        aln, gc = read_stockholm(stk)
        cols = [k for k, c in enumerate(gc["RF"]) if c.isalpha()]
    for i, s in aln.items():
        if i in hits:
            k = residue_at(s, cols[J["SSU_end"] - 1])
            if k:
                pos[i]["SSU_end"] = int(hits[i]["SSU_last"]) - 150 + 45 + k - 1
    aln, cols = load("S58L")
    for i, s in aln.items():
        if i not in hits:
            continue
        r = hits[i]
        n5 = int(r["S58_last"]) + 3 + FLANK - (int(r["S58_first"]) - 1 - FLANK) + 1   # residues before the LSU part
        for j in ("S58_start", "S58_end", "LSU_start"):
            k = residue_at(s, cols[J[j] - 1])
            if k is None:
                continue
            if j == "LSU_start":
                pos[i][j] = int(r["LSU_first"]) - 3 - FLANK + (k - n5) - 1
            else:
                pos[i][j] = int(r["S58_first"]) - 1 - FLANK + k - 1
    tax = {**taxa("SSU"), **taxa("S58L")}
    n = 0
    with open(GWORK / "truth.tsv", "w") as fh:
        print("id\tSSU_end\tS58_start\tS58_end\tLSU_start\theld_out\tp\tc\to\tf\tg\ts", file=fh)
        for i, p in pos.items():
            if len(p) == 4:
                n += 1
                print(i, *(p[j] for j in ("SSU_end", "S58_start", "S58_end", "LSU_start")),
                      int(held_out(tax[i])), *tax[i], sep="\t", file=fh)
    print("truth rows", n)


def add_errors(row, rate, rng):
    """Simulated sequencing errors: returns [residue-or-gap per column], [insert after column]."""
    cols, ins = [], []
    for ch in row:
        u = rng.random()
        cols.append(rng.choice("ACGT") if u < 0.4 * rate else "-" if u < 0.7 * rate else ch)
        ins.append(rng.choice("acgt") if rng.random() < 0.3 * rate else ".")
    return cols, ins


def build(anchor, length, keep, out, name=None, extra=(), errors=0.0):
    """hmmbuild on the `length` gene columns next to a junction.

    errors: rate of simulated sequencing errors added to the training rows, so that the
    profile's emissions and gap costs expect reads rather than finished sequences.
    """
    num, model, junction, side = ANCHORS[anchor]
    J = json.loads((WORK / "structure.json").read_text())["junction"][junction]
    aln, cols = load(model)
    c = cols[J - length:J] if side == "left" else cols[J - 1:J - 1 + length]
    seqs = {i: "".join(s[k] for k in c) for i, s in aln.items() if keep(i)}
    seqs = {i: s for i, s in seqs.items() if sum(x.isalpha() for x in s) >= 0.7 * length}
    name = name or f"{num}_{anchor}_{length}"
    rf = "x" * length
    if errors:
        rng = random.Random(name)
        rows = {i: add_errors(s.replace(".", "-"), errors, rng) for i, s in seqs.items()}
        # insert columns only between match columns, never outside the gene edge
        seqs = {i: "".join(c + (x if k < length - 1 else "") for k, (c, x) in enumerate(zip(*r)))
                for i, r in rows.items()}
        rf = "x." * (length - 1) + "x"
    stk = out / f"{name}.stk"
    with open(stk, "w") as fh:
        fh.write("# STOCKHOLM 1.0\n")
        for i, s in seqs.items():
            fh.write(f"{i} {s if errors else s.replace('.', '-')}\n")
        fh.write(f"#=GC RF {rf}\n//\n")
    subprocess.run([ENV_BIN / "hmmbuild", "--dna", "--hand", *extra, "-n", name, out / f"{name}.hmm", stk],
                   check=True, stdout=subprocess.DEVNULL)
    return name, len(seqs)


def main():
    if sys.argv[1] == "truth":
        return truth()
    out = GWORK / "cand"
    out.mkdir(exist_ok=True)
    tax = {**taxa("SSU"), **taxa("S58L")}
    keep = lambda i: i in tax and not held_out(tax[i])
    jobs = [("SSU_END", n) for n in (45, 70, 100)] + [("S58_START", n) for n in (45, 60, 75)] \
        + [("S58_END", n) for n in (45, 60, 75)] + [("LSU_START", n) for n in (45, 70, 100)]
    with ThreadPoolExecutor(6) as ex:
        for name, n in ex.map(lambda j: build(*j, keep, out), jobs):
            print(name, "from", n, "sequences")


if __name__ == "__main__":
    main()
