"""Step 1a: bootstrap HMMs cut from Rfam seed alignments (CC0), eukaryote-wide.

Only used to find the junctions roughly; the final models never see these parameters.
"""
import subprocess
from common import ENV_BIN, RAW, WORK, read_stockholm

OUT = WORK / "bootstrap"
CUTS = {"SSU": ("RF01960", -150, None), "S58": ("RF00002", None, None), "LSU": ("RF02543", None, 150)}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for name, (fam, lo, hi) in CUTS.items():
        seqs, gc = read_stockholm(RAW / "rfam" / f"{fam}.seed.stk")
        cols = [i for i, c in enumerate(gc["RF"]) if c not in ".-~"][lo:hi]
        a, b = cols[0], cols[-1] + 1
        keep = {n: s[a:b] for n, s in seqs.items()
                if sum(c.isalpha() for c in s[a:b]) >= 0.8 * len(cols)}
        stk = OUT / f"{name}.stk"
        with open(stk, "w") as fh:
            fh.write("# STOCKHOLM 1.0\n")
            for n, s in keep.items():
                fh.write(f"{n.replace('/', '_'):60s} {s}\n")
            fh.write(f"{'#=GC RF':60s} {gc['RF'][a:b]}\n//\n")
        subprocess.run([ENV_BIN / "hmmbuild", "--rna", "--hand", "-n", name, OUT / f"{name}.hmm", stk],
                       check=True, stdout=subprocess.DEVNULL)
        print(name, "seqs", len(keep), "match columns", len(cols))
    with open(OUT / "bootstrap.hmm", "w") as fh:
        for name in CUTS:
            # nhmmer/pyhmmer: write as DNA so it can be searched against DNA reads
            fh.write((OUT / f"{name}.hmm").read_text().replace("ALPH  RNA", "ALPH  DNA"))


if __name__ == "__main__":
    main()
