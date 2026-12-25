"""Step 5: build the shipped profile set from all families.

usage: s07_final.py [OUT.hmm]     default: src/pyitsx/data/F.hmm
Three taxon groups per anchor plus any lineage-specific profiles in EXTRA.
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from common import WORK
from s05_build import ANCHORS, build, taxa

LENGTHS = {"SSU_END": 45, "S58_START": 60, "S58_END": 75, "LSU_START": 45}
ERRORS, ERE = 0.04, "1.0"
DIKARYA = ("Basidiomycota", "Ascomycota")
EXTRA = []      # filled by lineage scripts: paths of additional single-profile HMM files


def main():
    dest = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parents[2] / "src/pyitsx/data/F.hmm"
    out = WORK / "final"
    out.mkdir(exist_ok=True)
    tax = {**taxa("SSU"), **taxa("S58L")}
    # Microsporidia have no separate 5.8S; their junctions are not comparable
    ok = lambda i: i in tax and tax[i][1] != "Microsporidea"
    groups = {"basi": lambda i: ok(i) and tax[i][0] == DIKARYA[0],
              "asco": lambda i: ok(i) and tax[i][0] == DIKARYA[1],
              "early": lambda i: ok(i) and tax[i][0] not in DIKARYA}
    jobs = [(a, n, keep, out, f"{ANCHORS[a][0]}_{a}_{g}", ("--ere", ERE), ERRORS)
            for a, n in LENGTHS.items() for g, keep in groups.items()]
    with ThreadPoolExecutor(12) as ex:
        for name, n in ex.map(lambda j: build(*j), jobs):
            print(name, n)
    extra = sorted((WORK / "lineage").glob("*.hmm")) if (WORK / "lineage").exists() else []
    dest.parent.mkdir(exist_ok=True)
    dest.write_text("".join((out / f"{j[4]}.hmm").read_text() for j in jobs) + "".join(p.read_text() for p in extra))
    print("wrote", dest, len(jobs), "+", len(extra), "profiles")


if __name__ == "__main__":
    main()
