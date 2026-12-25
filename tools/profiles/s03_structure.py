"""Step 2a: consensus structures in yeast coordinates.

Projects the Rfam (CC0) consensus structures onto the yeast rRNAs and adds the
5.8S 3' end / LSU 5' start helix, which spans two Rfam families and so is in neither.
Writes work/structure.json with pairs as [i, j] in 1-based model columns.

Spacer bases next to each junction are model columns too (FLANK of them), so that every
junction lies inside the model. With the junction at a model edge, aligners are indifferent
between matching the terminal base and calling it spacer.

    SSU  : [SSU_LEN bases of 18S][FLANK of ITS1]
    S58L : [FLANK of ITS1][5.8S][FLANK of ITS2] ~ [FLANK of ITS2][LSU_LEN bases of LSU]
"""
import json
import subprocess
from common import ENV_BIN, RAW, WORK, read_fasta, read_stockholm, write_fasta, yeast

SSU_LEN, S58_LEN, LSU_LEN, FLANK = 100, 158, 100, 12
S58_OFF = FLANK                                   # model column of 5.8S nt n is n + S58_OFF
LSU_OFF = FLANK + S58_LEN + 2 * FLANK             # model column of LSU nt n is n + LSU_OFF
OPEN, CLOSE = "<([{", ">)]}"
# 5.8S position : LSU position. Two stacks (6 bp, 4+... bp) around single-base bulges.
HELIX = ([(155 - k, 4 + k) for k in range(4)]            # 155:4 154:5 153:6 152:7, then C151 bulges
         + [(150 - k, 8 + k) for k in range(6)]          # 150:8 ... 145:13, then U14 of LSU bulges
         + [(144 - k, 15 + k) for k in range(6)])        # 144:15 ... 139:20
WC = {"AT", "TA", "GC", "CG", "GT", "TG"}


def project(fam, seq):
    """Pairs of an Rfam family in the coordinates of seq (1-based)."""
    fa, stk = WORK / f"_{fam}.fa", WORK / f"_{fam}.stk"
    write_fasta(fa, [("y", seq)])
    subprocess.run([ENV_BIN / "cmalign", "--cpu", "8", "--mxsize", "8000", "--outformat", "Pfam", "-o", stk,
                    RAW / "rfam" / f"{fam}.cm", fa], check=True, stdout=subprocess.DEVNULL)
    aln, gc = read_stockholm(stk)
    s, ss = aln["y"], gc["SS_cons"]
    stack, pairs, pos = {c: [] for c in OPEN}, [], 0
    for ch, st in zip(s, ss):
        res = ch.isalpha()
        pos += res
        if st in OPEN:
            stack[st].append(pos if res else None)
        elif st in CLOSE:
            i = stack[OPEN[CLOSE.index(st)]].pop()
            if i and res:
                pairs.append((i, pos))
    return [(i, j) for i, j in pairs if seq[i - 1] + seq[j - 1] in WC]


def main():
    y = yeast()
    off = 1800 - SSU_LEN
    ssu = [(i - off, j - off) for i, j in project("RF01960", y["SSU"]) if i > off]
    s58 = [(i + S58_OFF, j + S58_OFF) for i, j in project("RF00002", y["S58"])]
    lsu = [(i + LSU_OFF, j + LSU_OFF) for i, j in project("RF02543", y["LSU"]) if j <= LSU_LEN]
    helix = [(i + S58_OFF, j + LSU_OFF) for i, j in HELIX]
    ok = [y["S58"][i - 1] + y["LSU"][j - 1] in WC for i, j in HELIX]
    assert all(ok), list(zip(helix, ok))
    used = {x for p in helix for x in p}
    joint = helix + [p for p in s58 + lsu if not used & set(p)]
    locus = next(read_fasta(RAW / "refseq" / "yeast_rDNA_locus.fasta"))[1]
    e, a, ls = (locus.index(y[k]) for k in ("SSU", "S58", "LSU"))
    e, b = e + 1800, a + S58_LEN
    s58l = (locus[a - FLANK:a] + y["S58"] + locus[b:b + FLANK]
            + locus[ls - FLANK:ls] + y["LSU"][:LSU_LEN])
    out = {"SSU": sorted(ssu), "S58L": sorted(joint), "helix": helix,
           "ref": {"SSU": y["SSU"][-SSU_LEN:] + locus[e:e + FLANK], "S58L": s58l},
           # last/first gene columns, 1-based
           "junction": {"SSU_end": SSU_LEN, "S58_start": S58_OFF + 1, "S58_end": S58_OFF + S58_LEN,
                        "LSU_start": LSU_OFF + 1}}
    for k in ("SSU", "S58L"):
        db = ["."] * len(out["ref"][k])
        for i, j in out[k]:
            db[i - 1], db[j - 1] = "<", ">"
        out["ref"][k + "_ss"] = "".join(db)
        # nested check
        st = []
        for i, c in enumerate(db, 1):
            if c == "<":
                st.append(i)
            elif c == ">":
                assert (st.pop(), i) in set(map(tuple, out[k])), (k, i, "pseudoknot")
        print(k, len(out[k]), "pairs"); print(out["ref"][k]); print(out["ref"][k + "_ss"])
    (WORK / "structure.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
