"""Step 7: held-out-family test of candidate sets for the group in PYITSX_PROFILE_GROUP.

usage: [KEEP=44,45] [NOISE=0] s11_groups.py [DESIGN ...]
Builds each design from the training families only and runs it, like a bundled set, on
amplicon-length pieces of the held-out families, next to ITSx's profiles for that group.
A design is "one" (one profile per junction), "split" (one per entry of common.SUBSETS) or
"mixed" (split for the 5.8S end and the LSU start, which vary more, one for the rest).
"DESIGN+ins" is a set extended by s12_insertions.py and "shipped" the packaged file.
NOISE=0.05 in the environment adds that rate of ONT-like errors to the reads.
Scores: junctions equal to the structural alignment, and the 5.8S/LSU helix (8 of 10 pairs).
Reads without a call count as failures.
"""
import csv
import os
import random
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path
import pyitsx
from pyitsx.constants import SearchMode
from common import GROUP, GWORK, READS, SUBSETS, WIN, WORK, read_fasta, revcomp, subset
from s05_build import ANCHORS, build, held_out, taxa
from s07_final import ERE, ERRORS, LENGTHS
from s08_helix_scan import pairs

ITSX = Path(__file__).parents[2] / "ITSx_1.1.3/ITSx_db/HMMs"
SHIPPED = Path(__file__).parents[2] / f"src/pyitsx/data/{GROUP}.hmm"
# SSU and LSU bases left on the read, as with common ITS primers. A negative first number
# starts the read that many bases into 5.8S, as for ITS2 amplicons.
KEEP = tuple(map(int, os.environ.get("KEEP", "44,45").split(",")))
NOISE = float(os.environ.get("NOISE", 0))
J = ("SSU_end", "S58_start", "S58_end", "LSU_start")


def make(design, keep=None, name=None):
    """Build one design, from the training families unless told otherwise; returns its HMM file."""
    out = GWORK / "sets" / (name or design)
    out.mkdir(parents=True, exist_ok=True)
    tax = {**taxa("SSU"), **taxa("S58L")}
    one = {"all": None}
    rules = {a: SUBSETS[GROUP] if design == "split" or design == "mixed" and a in ("S58_END", "LSU_START") else one
             for a in LENGTHS}
    keep = keep or (lambda i: not held_out(tax[i]))
    jobs = [(a, n, lambda i, a=a, g=g: i in tax and keep(i) and subset(tax[i], rules[a]) == g, out,
             f"{ANCHORS[a][0]}_{a}_{g}", ("--ere", ERE), ERRORS) for a, n in LENGTHS.items() for g in rules[a]]
    with ThreadPoolExecutor(8) as ex:
        n = dict(ex.map(lambda j: build(*j), jobs))
    path = GWORK / "sets" / f"{name or design}.hmm"
    path.write_text("".join((out / f"{name}.hmm").read_text() for name in n))
    return path, n


def amplicons(held=True, source="truth.tsv"):
    """[(id, taxonomy row, sequence, {junction: position})] from reads with known junctions."""
    with open(GWORK / source) as fh:
        T = {r["id"]: r for r in csv.DictReader(fh, delimiter="\t") if (r["held_out"] == "1") == held}
    with open(WIN + ".hits.tsv") as fh:
        strand = {i: r["strand"] for r in csv.DictReader(fh, delimiter="\t") if (i := r["id"].split(";")[0]) in T}
    out = []
    for h, s in read_fasta(READS):
        i = h.split(";")[0]
        if i in T:
            s = revcomp(s.upper()) if strand[i] == "-" else s.upper()
            p = {j: int(T[i][j]) for j in J}
            lo = max(0, p["SSU_end"] - KEEP[0] if KEEP[0] >= 0 else p["S58_start"] - 1 - KEEP[0])
            if p["SSU_end"] < p["S58_start"] < p["S58_end"] < p["LSU_start"]:
                out.append((i, [T[i][k] for k in "pcofgs"], s[lo:p["LSU_start"] - 1 + KEEP[1]],
                            {j: v - lo for j, v in p.items()}))
    return out


def add_noise(seq, pos, rate, rng):
    """Substitutions, deletions and insertions (4:3:3); returns the read and moved junctions."""
    at, new, buf = defaultdict(list), {}, []
    for j, p in pos.items():
        at[p].append(j)
    for p, ch in enumerate(seq, 1):
        u = rng.random()
        if u < 0.4 * rate:
            buf.append(rng.choice("ACGT"))
        elif not 0.4 * rate <= u < 0.7 * rate or p in at:
            buf.append(ch)
        for j in at.get(p, ()):
            new[j] = len(buf)
        if rng.random() < 0.3 * rate:
            buf.append(rng.choice("ACGT"))
    return "".join(buf), new


def _run(args):
    which, recs = args
    if which.startswith("ITSx"):
        db, mode = pyitsx.ProfileDB(ITSX, GROUP), SearchMode.BEST if which.endswith("BEST") else SearchMode.FAST
    else:
        db, mode = pyitsx.ProfileDB.from_hmm_file(Path(which)), SearchMode.FAST
        db._bundled = True
    t = time.process_time()
    res = pyitsx.delimit([(i, s) for i, _, s, _ in recs], db, mode=mode, batch_size=1 if mode == SearchMode.FAST else 64)
    t = time.process_time() - t
    out = []
    for r, (i, _, s, p) in zip(res, recs):
        b = {x.region.value: (x.start, x.end) for x in r.bounds} if r.strand and r.strand.value == "+" else {}
        got = {"SSU_end": b.get("SSU", (0, None))[1], "S58_start": b.get("5.8S", (None,))[0],
               "S58_end": b.get("5.8S", (0, None))[1], "LSU_start": b.get("LSU", (None,))[0]}
        both = got["S58_end"] and got["LSU_start"] and got["LSU_start"] > got["S58_end"]
        out.append((i, {j: got[j] - p[j] if got[j] else None for j in J},
                    pairs(s, got["S58_end"], got["LSU_start"]) if both else None,
                    pairs(s, p["S58_end"], p["LSU_start"]), r.chimeric))
    return out, t


def score(which, amps, ex, n=24):
    out, cpu = {}, 0.0
    for part, t in ex.map(_run, [(str(which), amps[k::n]) for k in range(n)]):
        out.update({x[0]: x[1:] for x in part}); cpu += t
    return out, len(amps) / max(cpu, 1e-9)


def main():
    designs = sys.argv[1:] or (["one", "split"] if len(SUBSETS[GROUP]) > 1 else ["one"])
    sets = {}
    for d in designs:
        if "+" in d or d == "shipped":      # already built: s12_insertions.py, or the packaged set
            sets[f"bundled {d}"] = SHIPPED if d == "shipped" else GWORK / "sets" / f"{d}.hmm"
            continue
        path, n = make(d)
        sets[f"bundled {d}"] = path
        print(GROUP, d, "training rows", dict(Counter({k.split("_", 1)[1]: v for k, v in n.items()})))
    amps = amplicons()
    group = {i: subset(t) for i, t, _, _ in amps}
    names = [*SUBSETS[GROUP]]
    if (GWORK / "truth_rest.tsv").exists():
        extra = amplicons(source="truth_rest.tsv")
        amps += extra
        group.update({i: "5.8S insertions" for i, *_ in extra})
        names.append("5.8S insertions")
    rng = random.Random(3)
    rng.shuffle(amps)
    if NOISE:
        amps = [(i, t, *add_noise(s, p, NOISE, rng)) for i, t, s, p in amps]
    res = {}
    with ProcessPoolExecutor(8) as ex:
        for name, w in [*sets.items(), ("ITSx FAST", "ITSx FAST"), ("ITSx BEST", "ITSx BEST")]:
            res[name] = score(w, amps, ex)
    fams = {tuple(t[:4]) for _, t, _, _ in amps}
    # junctions with enough gene left beside them to be found
    seen = [j for j, ok in zip(J, (KEEP[0] >= 20, KEEP[0] >= 0, True, KEEP[1] >= 20)) if ok]
    print(f"{GROUP}: {len(amps)} held-out reads, {len(fams)} families; bases kept {KEEP}; % of reads")
    for g in [*names, None] if len(names) > 1 else [None]:
        ids = [i for i in group if g in (None, group[i])]
        if not ids:
            continue
        ref = sum(res["ITSx FAST"][0][i][2] >= 8 for i in ids)
        print(f"  {g or 'total'} (n={len(ids)}; alignment itself has the helix in {100*ref/len(ids):.1f}%)")
        for name, (r, speed) in res.items():
            f = lambda test: f"{100*sum(test(r[i]) for i in ids)/len(ids):5.1f}"
            print(f"    {name:18s} exact " + " ".join(f"{j} {f(lambda x: x[0][j] == 0)}" for j in seen)
                  + (f" | helix {f(lambda x: (x[1] or 0) >= 8)}" if "LSU_start" in seen else "") + f" | chimeric {f(lambda x: x[3])}" + (f" | {speed:.0f}/s" if g is None else ""))


if __name__ == "__main__":
    main()
