"""Step 4: per-anchor detection and boundary error on held-out families.

usage: s06_eval.py FLANKS HMM [HMM ...]     FLANKS e.g. 44,37 (SSU bases, LSU bases kept)
Every profile in every HMM file is scored separately; a file with many profiles per anchor
(such as ITSx's F.hmm) is also scored as a set, taking the best-scoring hit per anchor.
"""
import csv
import os
import random
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import pyhmmer
from pyhmmer.easel import Alphabet, DigitalSequenceBlock, TextSequence
from common import WORK, read_fasta, revcomp

JUNCTION = {1: "SSU_end", 2: "S58_start", 3: "S58_end", 4: "LSU_start"}
DIKARYA = {"Ascomycota", "Basidiomycota"}


def _s(x):
    return x.decode() if isinstance(x, bytes) else x


def amplicons(ssu, lsu, held_only=True, noise=0.0, seed=1):
    """[(id, sequence, {junction: position}, group)] cut from long reads with known junctions."""
    rng = random.Random(seed)
    with open(WORK / "truth.tsv") as fh:
        T = {r["id"]: r for r in csv.DictReader(fh, delimiter="\t") if r["held_out"] == "1" or not held_only}
    with open(WORK / "win/lf.hits.tsv") as fh:
        strand = {r["id"].split(";")[0]: r["strand"] for r in csv.DictReader(fh, delimiter="\t")}
    out = []
    for h, s in read_fasta(WORK / "euk_long_fungi.fasta"):
        i = h.split(";")[0]
        if i not in T:
            continue
        r, s = T[i], s.upper()
        if r["c"] == "Microsporidea":        # no separate 5.8S; not an ITS problem
            continue
        s = revcomp(s) if strand[i] == "-" else s
        a, b, c, d = (int(r[k]) for k in JUNCTION.values())
        lo = max(0, a - ssu)
        seq = s[lo:d - 1 + lsu]
        pos = {k: int(r[k]) - lo for k in JUNCTION.values()}
        if noise:                            # ONT-like substitutions, insertions, deletions
            buf, new = [], {}
            back = {v: k for k, v in pos.items()}
            for p, ch in enumerate(seq, 1):
                u = rng.random()
                if u < noise * 0.4:
                    buf.append(rng.choice("ACGT"))
                elif u < noise * 0.7 and p not in back:
                    pass
                else:
                    buf.append(ch)
                if p in back:
                    new[back[p]] = len(buf)
                if rng.random() < noise * 0.3:
                    buf.append(rng.choice("ACGT"))
            seq, pos = "".join(buf), new
        out.append((i, seq, pos, "Dikarya" if r["p"] in DIKARYA else "early"))
    return out


def _search(args):
    path, chunk = args
    abc = Alphabet.dna()
    block = DigitalSequenceBlock(abc, [TextSequence(name=str(k).encode(), sequence=s).digitize(abc)
                                       for k, (_, s, _, _) in enumerate(chunk)])
    best = {}
    with pyhmmer.plan7.HMMFile(str(path)) as fh:
        for hmm in fh:
            anchor = int(_s(hmm.name).split("_")[0])
            for hits in pyhmmer.nhmmer([hmm], block, cpus=1, Z=0.001, window_length=200):
                for hit in hits:
                    if not hit.included:
                        continue
                    for d in hit.domains:
                        a, st = d.alignment, _s(d.strand)
                        left = anchor in (2, 4)
                        env = d.env_from if left else d.env_to
                        ext = a.target_from - (a.hmm_from - 1) if left else a.target_to + (hmm.M - a.hmm_to)
                        key = (int(_s(hit.name)), anchor)
                        if key not in best or d.score > best[key][0]:
                            best[key] = (d.score, st, env, ext)
    out = defaultdict(list)
    for k, (_, _, pos, group) in enumerate(chunk):
        for anchor, j in JUNCTION.items():
            hit = best.get((k, anchor))
            out[(anchor, group)].append(None if hit is None or hit[1] != "+" else
                                        (hit[0], hit[2] - pos[j], hit[3] - pos[j]))
    return out


def evaluate(path, amps, ex, n=28):
    res = defaultdict(list)
    for part in ex.map(_search, [(path, amps[k::n]) for k in range(n)]):
        for key, v in part.items():
            res[key] += v
    return res


def report(label, res, keys):
    for key in keys:
        v = res[key]
        got = [x for x in v if x]
        if not got:
            continue
        sc = sorted(x[0] for x in got)
        f = lambda col, tol: 100 * sum(abs(x[col]) <= tol for x in got) / len(v)
        strong = 100 * sum(x[0] >= 20 for x in got) / len(v)
        print(f"{label:22s} {JUNCTION[key[0]]:10s} {key[1]:8s} n={len(v):5d} found {100*len(got)/len(v):6.2f}% "
              f">=20 bits {strong:6.2f}%  bits 5%/50% {sc[len(sc)//20]:5.1f}/{sc[len(sc)//2]:5.1f}  "
              f"env exact {f(1,0):5.1f} +-3 {f(1,3):5.1f} | ext exact {f(2,0):5.1f} +-3 {f(2,3):5.1f}")


def main():
    ssu, lsu = map(int, sys.argv[1].split(","))
    amps = amplicons(ssu, lsu, noise=float(os.environ.get("NOISE", 0)))
    print("held-out amplicons", len(amps), "flanks", ssu, lsu)
    rows = {}
    with ProcessPoolExecutor(14) as ex:
        for p in map(Path, sys.argv[2:]):
            rows[p.stem] = evaluate(p, amps, ex)
    for anchor in JUNCTION:
        for group in ("Dikarya", "early"):
            for label, res in rows.items():
                if (anchor, group) in res:
                    report(label, res, [(anchor, group)])


if __name__ == "__main__":
    main()
