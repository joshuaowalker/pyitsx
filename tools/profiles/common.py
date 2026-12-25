"""Shared helpers for deriving the bundled pyitsx profiles.

Boundary convention (all coordinates are 1-based yeast mature rRNA positions):
    SSU ends at 18S nt 1800, 5.8S is nt 1-158 (major short form), LSU starts at
    25S nt 1. Source: NCBI RefSeq NR_132213, NR_132211, NR_132209 (from SGD).
"""
import os
import re
from pathlib import Path

DATA = Path(os.environ.get("PYITSX_PROFILE_DATA", "~/mm/data/rrna-models")).expanduser()
RAW, WORK = DATA / "raw", DATA / "work"
ENV_BIN = Path(os.environ.get(
    "PYITSX_PROFILE_BIN", "/opt/homebrew/Caskroom/miniforge/base/envs/rrna-models/bin"))

_COMP = str.maketrans("ACGTURYSWKMBDHVN", "TGCAAYRSWMKVHDBN")


def revcomp(seq):
    return seq.translate(_COMP)[::-1]


def read_fasta(path):
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].rstrip("\n"), []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def write_fasta(path, records):
    n = 0
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n{seq}\n")
            n += 1
    return n


def yeast():
    out = {}
    for name, seq in read_fasta(RAW / "refseq" / "yeast_mature_rRNA.fasta"):
        key = {"18S": "SSU", "5.8S": "S58", "25S": "LSU"}[re.search(r"18S|5\.8S|25S", name).group()]
        out[key] = seq.upper().replace("U", "T")
    assert (len(out["SSU"]), len(out["S58"]), len(out["LSU"])) == (1800, 158, 3396)
    return out


def read_stockholm(path):
    """Return (ordered {name: aligned}, {GC tag: string}) for a one-alignment file."""
    seqs, gc = {}, {}
    with open(path, errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("#=GC"):
                _, tag, val = line.split(None, 2)
                gc[tag] = gc.get(tag, "") + val
            elif line and line[0] not in "#/":
                name, val = line.split()
                seqs[name] = seqs.get(name, "") + val
    return seqs, gc


def eukaryome_taxonomy(header):
    """'EUK123;k__Fungi;p__...;...' -> (id, {rank letter: name})."""
    parts = header.split(";")
    return parts[0], {p[0]: p[3:] for p in parts[1:] if p[1:3] == "__"}
