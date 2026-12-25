"""Step 1b: locate the junctions in long reads and cut windows around them.

usage: s02_windows.py IN.fasta OUT_PREFIX MODELS.hmm [JOBS] [LIMIT]
Writes OUT_PREFIX.{SSU,S58,LSU}.fasta plus OUT_PREFIX.hits.tsv. A window is written only
if the alignment gets within 12 columns of the junction it is meant to contain.
"""
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import pyhmmer
from pyhmmer.easel import Alphabet, DigitalSequenceBlock, TextSequence
from common import read_fasta, revcomp

MODELS = None
# model -> (bases kept inside the gene, bases kept in the spacer)
MARGIN = {"SSU": (150, 40), "S58": (0, 40), "LSU": (200, 40)}


def _init(path):
    global MODELS
    with pyhmmer.plan7.HMMFile(path) as fh:
        MODELS = list(fh)


def _s(x):
    return x.decode() if isinstance(x, bytes) else x


def _locate(chunk):
    abc = Alphabet.dna()
    block = DigitalSequenceBlock(abc, [TextSequence(name=str(i).encode(), sequence=s).digitize(abc)
                                       for i, (_, s) in enumerate(chunk)])
    best = {}
    for hits in pyhmmer.nhmmer(MODELS, block, cpus=1, Z=0.001, window_length=700):
        model, M = _s(hits.query.name), hits.query.M
        for hit in hits:
            if not hit.included:
                continue
            d = hit.best_domain
            a = d.alignment
            key = (int(_s(hit.name)), model)
            if key not in best or hit.score > best[key][0]:
                best[key] = (hit.score, d.strand, a.hmm_from, a.hmm_to, a.target_from, a.target_to, M)
    out = []
    for i, (name, seq) in enumerate(chunk):
        got = {m: best[(i, m)] for m in MARGIN if (i, m) in best}
        if not got:
            continue
        strand = Counter(v[1] for v in got.values()).most_common(1)[0][0]
        L, s = len(seq), seq
        if strand == "-":
            s = revcomp(seq)
        rec = {}
        for m, (score, st, hf, ht, tf, tt, M) in got.items():
            if st != strand:
                continue
            if strand == "-":
                tf, tt = L - tf + 1, L - tt + 1
            # extrapolate, gap free, to the first and last model column (1-based)
            rec[m] = (tf - (hf - 1), tt + (M - ht), hf, ht, M, score)
        out.append((name, s, strand, rec))
    return out


def main():
    src, prefix, models = sys.argv[1:4]
    jobs = int(sys.argv[4]) if len(sys.argv) > 4 else 12
    limit = int(sys.argv[5]) if len(sys.argv) > 5 else None
    fhs = {m: open(f"{prefix}.{m}.fasta", "w") for m in MARGIN}
    tsv = open(f"{prefix}.hits.tsv", "w")
    print("id\tlen\tstrand\t" + "\t".join(f"{m}_{c}" for m in MARGIN for c in ("first", "last", "hf", "ht", "score")), file=tsv)
    stats = Counter()

    def chunks():
        buf, size = [], 0
        for k, (n, s) in enumerate(read_fasta(src)):
            if limit and k >= limit:
                break
            buf.append((n, s.upper().replace("U", "T"))); size += len(s)
            if size > 1_000_000:
                yield buf
                buf, size = [], 0
        if buf:
            yield buf

    with ProcessPoolExecutor(jobs, initializer=_init, initargs=(models,)) as ex:
        for res in ex.map(_locate, chunks()):
            for name, s, strand, rec in res:
                stats["reads"] += 1
                stats["+".join(m for m in MARGIN if m in rec)] += 1
                row = [name, str(len(s)), strand]
                for m in MARGIN:
                    row += [str(x) for x in rec[m][:4]] + [f"{rec[m][5]:.1f}"] if m in rec else [""] * 5
                print("\t".join(row), file=tsv)
                for m, (first, last, hf, ht, M, _) in rec.items():
                    inside, outside = MARGIN[m]
                    if m == "SSU":
                        lo, hi, ok = last - inside, last + outside, M - ht <= 12
                    elif m == "LSU":
                        lo, hi, ok = first - outside, first + inside, hf <= 13
                    else:
                        lo, hi, ok = first - outside, last + outside, hf <= 13 and M - ht <= 12
                    if ok:
                        w = s[max(0, lo - 1):hi]
                        fhs[m].write(f">{name}\n{w}\n"); stats[m + "_window"] += 1
    for f in fhs.values():
        f.close()
    tsv.close()
    print(dict(stats))


if __name__ == "__main__":
    main()
