"""Step 7: extra 5.8S-end profiles for lineages with insertions near the 5.8S 3' end.

Takes corpus reads whose helix is broken at the called boundary but restored by moving
the 5.8S end 15-40 nt downstream to a place that looks more like a 5.8S 3' end (an
insertion the general profiles stop at), clusters
the regions ending at the restored boundary, and builds one profile per cluster.
Only sequences in the CC BY 4.0 MycoMap download are used.

usage: s09_lineage.py [--holdout]   --holdout trains on half of the 97% clusters, tests on the rest
"""
import csv
import hashlib
import subprocess
import sys
from collections import defaultdict
from pathlib import Path
from common import ENV_BIN, RAW, WORK, read_fasta, revcomp, write_fasta
from s08_helix_scan import pairs

SPAN = 105            # 75 gene columns of the general profile plus the insertion
MIN_UNIQUE = 5
TAIL = 12
DOWNLOAD = Path("~/mm/data/general/mycomap_2026-12-17/mycomap_blast_2026-12-17.fasta").expanduser()
CORPUS = RAW / "mycomap" / "sequences.fasta"


END58 = "TGTTTGAGCGTCATTT"                # last 16 bases of yeast 5.8S


def like_end(s, end):
    """Bases shared with the yeast 5.8S 3' end when 5.8S is taken to end at `end`."""
    return sum(a == b for a, b in zip(s[max(0, end - len(END58)):end], END58))


def digest(s):
    return hashlib.sha256(s.encode()).digest()[:12]


def candidates(scan):
    with open(scan) as fh:
        low = {r["id"]: r for r in csv.DictReader(fh, delimiter="\t") if r["pairs"] != "" and int(r["pairs"]) <= 7}
    recs = {n.split()[0]: s.upper() for n, s in read_fasta(CORPUS) if n.split()[0] in low}
    want = {digest(s) for s in recs.values()} | {digest(revcomp(s)) for s in recs.values()}
    free = {digest(s.upper()) for _, s in read_fasta(DOWNLOAD)} & want
    out, skipped, mimic = {}, 0, 0
    for i, s in recs.items():
        r = low[i]
        lic = digest(s) in free or digest(revcomp(s)) in free
        s = revcomp(s) if r["strand"] == "-" else s
        e, lsu = int(r["S58_e"]), int(r["LSU_s"])
        best = max((pairs(s, e + a, lsu), -a, a) for a in range(15, 41))
        if best[0] >= 8 and best[0] >= int(r["pairs"]) + 3:
            if not lic:
                skipped += 1
                continue
            end = e + best[2]
            # ITS2 hairpins can mimic the helix: the new end must also look more like 5.8S
            if like_end(s, end) <= like_end(s, e):
                mimic += 1
                continue
            if end >= SPAN and set(s[end - SPAN:end]) <= set("ACGT"):
                out[i] = s[end - SPAN:end]
    print("insertion reads", len(out), "| left out, not in the CC BY download:", skipped, "| helix mimics rejected:", mimic)
    return out


def cluster(recs, ident, tag):
    d = WORK / "lineage_tmp"
    d.mkdir(exist_ok=True)
    fa, uc = d / f"{tag}.fa", d / f"{tag}.uc"
    write_fasta(fa, recs)
    subprocess.run([ENV_BIN / "vsearch", "--cluster_fast", fa, "--id", str(ident), "--uc", uc, "--strand", "plus",
                    "--minseqlength", "20", "--quiet"], check=True)
    out = {}
    with open(uc) as fh:
        for r in csv.reader(fh, delimiter="\t"):
            if r[0] in "SH":
                out[r[8]] = int(r[1])
    return out


def main():
    hold = "--holdout" in sys.argv
    cand = candidates(WORK / "helix_bundled_nolineage.tsv")
    uniq = {}
    for i, s in cand.items():
        uniq.setdefault(s, i)
    recs = [(i, s) for s, i in uniq.items()]
    fam = cluster(recs, 0.75, "family")
    fine = cluster(recs, 0.97, "fine")
    out = WORK / ("lineage_holdout" if hold else "lineage")
    out.mkdir(exist_ok=True)
    for old in out.glob("3_S58_END_ins*"):
        old.unlink()
    groups = defaultdict(list)
    for i, s in recs:
        groups[fam[i]].append((i, s))
    k = 0
    for members in sorted(groups.values(), key=len, reverse=True):
        train = [m for m in members if not hold or fine[m[0]] % 2 == 0]
        if len(train) < MIN_UNIQUE:
            print("cluster of", len(members), "skipped")
            continue
        k += 1
        name = f"3_S58_END_ins{k}"
        # the bases beside the junction are kept out of the alignment and appended ungapped,
        # so the junction is always the last column
        tail = {i: s[-TAIL:] for i, s in train}
        fa = WORK / "lineage_tmp" / f"{name}.fa"
        write_fasta(fa, [(i, s[:-TAIL]) for i, s in train])
        aln = subprocess.run([ENV_BIN / "mafft", "--auto", "--quiet", fa], check=True, capture_output=True, text=True).stdout
        tmp = WORK / "lineage_tmp" / f"{name}.afa"
        tmp.write_text(aln)
        rows = [(n, s.upper() + tail[n]) for n, s in read_fasta(tmp)]
        L = len(rows[0][1])
        occ = [sum(s[c] != "-" for _, s in rows) / len(rows) for c in range(L)]
        stk = out / f"{name}.stk"
        with open(stk, "w") as fh:
            fh.write("# STOCKHOLM 1.0\n" + "".join(f"{n} {s}\n" for n, s in rows))
            fh.write(f"#=GC RF {''.join('x' if o >= 0.5 else '.' for o in occ)}\n//\n")
        subprocess.run([ENV_BIN / "hmmbuild", "--dna", "--hand", "--ere", "1.0", "-n", name, out / f"{name}.hmm", stk],
                       check=True, stdout=subprocess.DEVNULL)
        print(name, "unique", len(train), "of", len(members), "ends", rows[0][1].replace("-", "")[-24:])
    if hold:
        test = {i for i, _ in recs if fine[i] % 2}
        write_fasta(WORK / "lineage_tmp" / "test_ids.fa", [(i, s) for i, s in recs if i in test])
        print("held-out unique windows", len(test), "in", len({fine[i] for i in test}), "97% clusters; training clusters",
              len({fine[i] for i, _ in recs} - {fine[i] for i in test}))


if __name__ == "__main__":
    main()
