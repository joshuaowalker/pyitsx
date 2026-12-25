"""Step 6: judge boundaries by the 5.8S/LSU helix, which no profile knows about.

usage: s08_helix_scan.py FASTA {bundled|itsx|itsx_fast|FILE.hmm} [N]     FILE.hmm: bundled-style profiles
Counts Watson-Crick/GU pairs among the ten closest to the junctions, placed by the
called 5.8S end and LSU start. Misplaced boundaries break the helix. Writes
work/helix_<mode>.tsv for lineage lookup.
"""
import random
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from common import GROUP, GWORK, read_fasta, revcomp
from s03_structure import HELIX, WC

ROOT = Path(__file__).parents[2]
sys.path.insert(0, str(ROOT / "src"))
import pyitsx  # noqa: E402
from pyitsx.constants import SearchMode  # noqa: E402


def pairs(seq, s58_end, lsu_start):
    n = 0
    for a, b in HELIX[:10]:
        i, j = s58_end - (158 - a) - 1, lsu_start + b - 2
        if 0 <= i < len(seq) and 0 <= j < len(seq):
            n += seq[i] + seq[j] in WC
    return n


def run(args):
    which, recs = args
    if which == "bundled":
        db, mode = pyitsx.ProfileDB.bundled(GROUP), SearchMode.FAST
    elif which.endswith(".hmm"):
        db, mode = pyitsx.ProfileDB.from_hmm_file(Path(which)), SearchMode.FAST
        db._bundled = True
    else:
        db = pyitsx.ProfileDB(ROOT / "ITSx_1.1.3/ITSx_db/HMMs", GROUP)
        mode = SearchMode.BEST if which == "itsx" else SearchMode.FAST
    seqs = dict(recs)
    out = []
    # 1 is the library default for FAST; with ITSx profiles larger batches change the results
    size = 1 if which == "itsx_fast" else 64
    for r in pyitsx.delimit(recs, db, batch_size=size, mode=mode):
        b = {x.region.value: x for x in r.bounds}
        s = seqs[r.seq_id]
        h = ""
        if {"5.8S", "ITS2", "LSU"} <= set(b):
            t = revcomp(s) if r.strand.value == "-" else s
            h = pairs(t, b["5.8S"].end, b["LSU"].start)
        out.append((r.seq_id, r.strand.value if r.strand else "", r.confidence.value, int(r.chimeric), len(s),
                    *(x for g in ("SSU", "ITS1", "5.8S", "ITS2", "LSU")
                      for x in ((b[g].start, b[g].end) if g in b else ("", ""))), h))
    return out


def main():
    src, which = Path(sys.argv[1]), sys.argv[2]
    recs = [(n.split()[0], s.upper().replace("U", "T")) for n, s in read_fasta(src)]
    if len(sys.argv) > 3 and int(sys.argv[3]) < len(recs):
        recs = random.Random(7).sample(recs, int(sys.argv[3]))
    J = 16
    with ProcessPoolExecutor(J) as ex, open(GWORK / f"helix_{Path(which).stem}.tsv", "w") as fh:
        print("id strand confidence chimeric length SSU_s SSU_e ITS1_s ITS1_e S58_s S58_e ITS2_s ITS2_e LSU_s LSU_e pairs".replace(" ", "\t"), file=fh)
        hist, conf = Counter(), Counter()
        for part in ex.map(run, [(which, recs[k::J * 4]) for k in range(J * 4)]):
            for row in part:
                print(*row, sep="\t", file=fh)
                conf[row[2]] += 1
                if row[-1] != "":
                    hist[row[-1]] += 1
    n = sum(hist.values())
    print(which, dict(conf), "| pairs of 10:", {k: f"{100*hist[k]/n:.2f}%" for k in sorted(hist, reverse=True)}, "n", n)


if __name__ == "__main__":
    main()
