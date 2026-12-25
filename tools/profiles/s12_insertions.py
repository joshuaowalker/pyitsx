"""Step 8: extra 5.8S-end profiles for lineages with insertions near the 5.8S 3' end.

The version of s09_lineage.py for the other groups: it finds the lineages in EUKARYOME
itself. Candidates are reads whose 5.8S end the general profiles misplace, and reads that
s02_windows.py dropped because their 5.8S matches Rfam's only in part (flies, whose 5.8S is
split by a spacer, are the main case). They are clustered and each cluster gets a profile.

usage: s12_insertions.py rest             write truth_rest.tsv for the dropped reads
       s12_insertions.py train DESIGN     build from training families, add to sets/DESIGN.hmm
       s12_insertions.py final DESIGN     build the shipped set from all families (not for fungi)
"""
import csv
import random
import subprocess
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from statistics import median
from common import (ENV_BIN, GROUP, GWORK, READS, WIN, eukaryome_taxonomy, in_group, read_fasta,
                    revcomp, write_fasta)
from s05_build import held_out
from s07_final import LENGTHS
from s08_helix_scan import pairs
from s09_lineage import MIN_UNIQUE, SPAN, TAIL, like_end
from s11_groups import J, SHIPPED, amplicons, make, score

PER_GENUS = 4
MIN_PAIRS, MIN_LIKE = 9, 8       # helix pairs of 10, and bases of 16 shared with the yeast 5.8S end


def rest():
    """Junctions for reads that s02 dropped: the 5.8S end is where the helix forms AND the
    bases look like a 5.8S 3' end. Reads without such a place are left out."""
    by = defaultdict(list)
    with open(WIN + ".hits.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            i, t = eukaryome_taxonomy(r["id"])
            if (in_group(t) and r["SSU_last"] and r["S58_first"] and r["LSU_first"] and int(r["SSU_ht"]) >= 138
                    and int(r["S58_hf"]) <= 13 and int(r["S58_ht"]) < 142 and int(r["LSU_hf"]) <= 13):
                by[tuple(t.get(k, "") for k in "pcofg")].append((i, r, [t.get(k, "") for k in "pcofgs"]))
    rng = random.Random(12)
    want = {i: (r, t) for k in sorted(by) for i, r, t in rng.sample(by[k], min(PER_GENUS, len(by[k])))}
    n = Counter()
    with open(GWORK / "truth_rest.tsv", "w") as fh:
        print("id", *J, "held_out", *"pcofgs", sep="\t", file=fh)
        for h, s in read_fasta(READS):
            i = h.split(";")[0]
            if i not in want:
                continue
            r, t = want[i]
            s = revcomp(s.upper()) if r["strand"] == "-" else s.upper()
            # Rfam's 5.8S covers yeast nt 2-155 and its LSU starts at nt 4
            start, lsu = int(r["S58_first"]) - 1, int(r["LSU_first"]) - 3
            ends = [(pairs(s, e, lsu) + like_end(s, e), -e) for e in range(start + 130, min(lsu - 20, start + 330))
                    if pairs(s, e, lsu) >= MIN_PAIRS and like_end(s, e) >= MIN_LIKE]
            n["resolved" if ends else "unresolved", t[1], t[2]] += 1
            if ends:
                print(i, r["SSU_last"], start, -max(ends)[1], lsu, int(held_out(t)), *t, sep="\t", file=fh)
    for state in ("resolved", "unresolved"):
        v = {k[1:]: c for k, c in n.items() if k[0] == state}
        print(state, sum(v.values()), sorted(v.items(), key=lambda x: -x[1])[:8])


def build_profiles(recs, extra, out, label):
    """recs: [(id, window ending at the 5.8S end)], extra: {id: 5.8S length beyond yeast's}
    -> [(HMM path, member ids)]"""
    out.mkdir(parents=True, exist_ok=True)
    for old in out.glob("*"):
        old.unlink()
    uniq = {}
    for i, w in recs:
        uniq.setdefault(w, i)
    fa, uc = out / "all.fa", out / "all.uc"
    write_fasta(fa, [(i, w) for w, i in uniq.items()])
    subprocess.run([ENV_BIN / "vsearch", "--cluster_fast", fa, "--id", "0.75", "--uc", uc, "--strand", "plus",
                    "--minseqlength", "20", "--quiet"], check=True)
    window = {i: w for w, i in uniq.items()}
    groups = defaultdict(list)
    with open(uc) as fh:
        for r in csv.reader(fh, delimiter="\t"):
            if r[0] in "SH":
                groups[r[1]].append(r[8])
    made = []
    for ids in sorted(groups.values(), key=len, reverse=True):
        if len(ids) < MIN_UNIQUE:
            continue
        name = f"3_S58_END_ins{len(made) + 1}"
        # as many gene columns as the general profiles: a wider profile starts too close to
        # the 5.8S start anchor, and pyitsx then rejects the pair
        width = LENGTHS["S58_END"] + max(0, round(median(extra[i] for i in ids)))
        # the bases beside the junction are appended ungapped, so it stays the last column
        fa = out / f"{name}.fa"
        write_fasta(fa, [(i, window[i][-width:-TAIL]) for i in ids])
        aln = subprocess.run([ENV_BIN / "mafft", "--auto", "--quiet", fa], check=True, capture_output=True, text=True).stdout
        (out / f"{name}.afa").write_text(aln)
        rows = [(n, s.upper() + window[n][-TAIL:]) for n, s in read_fasta(out / f"{name}.afa")]
        occ = [sum(s[c] != "-" for _, s in rows) / len(rows) for c in range(len(rows[0][1]))]
        with open(out / f"{name}.stk", "w") as fh:
            fh.write("# STOCKHOLM 1.0\n" + "".join(f"{n} {s}\n" for n, s in rows))
            fh.write(f"#=GC RF {''.join('x' if o >= 0.5 else '.' for o in occ)}\n//\n")
        subprocess.run([ENV_BIN / "hmmbuild", "--dna", "--hand", "--ere", "1.0", "-n", name, out / f"{name}.hmm",
                        out / f"{name}.stk"], check=True, stdout=subprocess.DEVNULL)
        made.append((out / f"{name}.hmm", ids))
    print(f"{label}: {len(uniq)} distinct windows, {len(groups)} clusters, {len(made)} profiles")
    return made


def add_lineages(base, reads, out, label):
    """Add profiles for the reads the set `base` misplaces; keep those that help more than they hurt."""
    T = {i: (t, s, p) for i, t, s, p in reads}
    with ProcessPoolExecutor(8) as ex:
        before, _ = score(base, reads, ex)
        bad = [i for i, x in before.items() if x[0]["S58_end"] != 0 and x[2] >= 8]
        recs = [(i, T[i][1][T[i][2]["S58_end"] - SPAN:T[i][2]["S58_end"]]) for i in bad if T[i][2]["S58_end"] >= SPAN]
        recs = [(i, w) for i, w in recs if set(w) <= set("ACGT")]
        kept, text = [], base.read_text()
        extra = {i: T[i][2]["S58_end"] - T[i][2]["S58_start"] + 1 - 158 for i, _ in recs}
        for hmm, ids in build_profiles(recs, extra, out, label):
            trial = out / "trial.hmm"
            trial.write_text(text + hmm.read_text())
            after, _ = score(trial, reads, ex)
            exact = lambda x: x[0]["S58_end"] == 0
            fixed = sum(exact(after[i]) and not exact(before[i]) for i in before)
            broken = sum(exact(before[i]) and not exact(after[i]) for i in before)
            top = Counter((T[i][0][1], T[i][0][2]) for i in ids).most_common(2)
            use = fixed >= MIN_UNIQUE and fixed >= 10 * broken
            print(f"  {hmm.stem} from {len(ids)} reads {top}: fixes {fixed}, breaks {broken}{'' if use else '  NOT USED'}")
            if use:
                kept.append(hmm)
                text, before = trial.read_text(), after
    return text, kept


def main():
    if sys.argv[1] == "rest":
        return rest()
    design = sys.argv[2]
    rest_file = (GWORK / "truth_rest.tsv").exists()
    if sys.argv[1] == "final":
        assert GROUP != "F", "the fungal set is built by s07_final.py and s09_lineage.py"
        base, n = make(design, keep=lambda i: True, name="final")
        print(GROUP, design, n)
        reads = [a for held in (False, True) for f in ("truth.tsv", "truth_rest.tsv")[:1 + rest_file]
                 for a in amplicons(held=held, source=f)]
        text, kept = add_lineages(base, reads, GWORK / "sets" / "final_ins", "final")
        SHIPPED.write_text(text)
        return print("wrote", SHIPPED, len(n), "+", len(kept), "profiles")
    reads = amplicons(held=False) + (amplicons(held=False, source="truth_rest.tsv") if rest_file else [])
    text, kept = add_lineages(GWORK / "sets" / f"{design}.hmm", reads, GWORK / "sets" / f"{design}_ins", design)
    (GWORK / "sets" / f"{design}+ins.hmm").write_text(text)
    print("kept", len(kept))


if __name__ == "__main__":
    main()
