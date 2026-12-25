# pyitsx

Fast ITS region detection and extraction using in-process HMM search.

pyitsx is a Python replacement for [ITSx](https://microbiology.se/software/itsx/) that runs HMMER searches in-process via [pyhmmer](https://pyhmmer.readthedocs.io/), eliminating file I/O overhead and subprocess coordination. By default it uses the HMM profiles from an ITSx installation. It also ships its own profiles for fungi, animals, vascular plants and four other groups, which need no ITSx (see [Bundled profiles](#bundled-profiles)).

## Installation

```bash
pip install pyitsx
```

For BioPython SeqRecord support:

```bash
pip install pyitsx[bio]
```

### Requirements

- Python 3.10+
- For the default profiles: [ITSx](https://microbiology.se/software/itsx/) installed and on PATH, or `PYITSX_HMM_DIR` set to its `HMMs/` directory
- For the bundled profiles: nothing else

## Bundled profiles

```bash
pyitsx extract -i reads.fasta --region ITS2 --profiles bundled                 # fungi
pyitsx extract -i reads.fasta --region ITS2 --profiles bundled --organism M    # animals
```

```python
db = pyitsx.ProfileDB.bundled()       # fungi
db = pyitsx.ProfileDB.bundled("M")    # animals
```

These profiles were built for pyitsx from public data. Each group has 4 to 14, where ITSx has up to several hundred. They use the same boundary convention as ITSx (the ends of the mature yeast rRNAs, carried over to other species by alignment). Results are not always the same as with ITSx's profiles, so do not mix the two in one dataset.

The 5.8S 3' end pairs with the LSU 5' end, so a correct pair of boundaries can be checked by counting base pairs. The tables give the share of reads with at least 8 of the 10 pairs nearest the junctions. The reads are amplicon-length pieces of EUKARYOME long reads from families left out of training; the shipped profiles were then built from all families. Reads without both boundaries count as failures.

### Fungi

In a corpus of 296,295 full ITS sequences, 99.3% are the same as with the default. The test uses 368 held-out families.

| Profiles | Ascomycota and Basidiomycota | Other fungi |
|---|---|---|
| Bundled design | 99.3% | 92.6% |
| ITSx's profiles, FAST mode (default) | 99.2% | 89.4% |
| ITSx's profiles, BEST mode | 99.1% | 88.5% |
| ITSx 1.1.3 itself | 92.9% | 49.0% |

### Other groups

| Group | `--organism` | Held-out reads (families) | Bundled design | ITSx's profiles, FAST | ITSx's profiles, BEST | Speed, bundled / ITSx FAST (seq/s) |
|---|---|---|---|---|---|---|
| Animals | M | 1,352 (302) | 97.9% | 94.5% | 94.7% | 2,071 / 213 |
| Vascular plants | T | 198 (34) | 93.9% | 93.9% | 93.9% | 2,594 / 1,502 |
| Alveolates | A | 544 (73) | 95.2% | 80.1% | 81.8% | 1,803 / 366 |
| Green algae | G | 319 (25) | 100% | 99.7% | 100% | 2,753 / 1,638 |
| Diatoms | C | 62 (13) | 98.4% | 79.0% | 88.7% | 1,807 / 957 |
| Oomycetes | O | 35 (9) | 100% | 97.1% | 100% | 1,895 / 1,451 |

The diatom and oomycete tests are small. Some species pair weakly in nature, so 100% is not always possible: with the boundaries from the structural alignment itself, vascular plants reach 93.4%.

### Limits

- Other organism groups need ITSx's profiles, and so does `score`.
- Microsporidia are not covered, because they have no separate 5.8S.
- Very short LSU ends are missed more often than with ITSx's profiles. With 20 LSU bases on the read, the LSU start is found and correct in 81% of animal reads (ITSx's profiles: 88%) and 88% of plant reads (96%). From about 26 bases the two are within 2 points of each other.
- In many decapod crustaceans the 5.8S end is placed about 6 bases early. Too few were available for training.

[How the bundled profiles were built](https://github.com/joshuaowalker/pyitsx/blob/main/docs/bundled-profiles.md) describes the method, data and tests. Sources and licences are listed in [`src/pyitsx/data/README.md`](https://github.com/joshuaowalker/pyitsx/blob/main/src/pyitsx/data/README.md).

## Python API

```python
import pyitsx

db = pyitsx.ProfileDB(organism="F")

# Orient sequences (determine 5'->3' strand)
results = pyitsx.orient("reads.fasta", db)

# Classify ITS region presence
results = pyitsx.classify("reads.fasta", db)

# Delimit all regions with coordinates
results = pyitsx.delimit("reads.fasta", db)

# Extract region sequences
results = pyitsx.extract("reads.fasta", db, regions=[pyitsx.Region.ITS2])

# Extract full ITS (ITS1 + 5.8S + ITS2)
results = pyitsx.extract("reads.fasta", db, regions=[pyitsx.Region.FULL_ITS])

# Score against multiple organism groups
results = pyitsx.score_organisms("reads.fasta")
```

All pipeline functions accept flexible input: file paths, `(name, sequence)` tuples, bare sequence strings, BioPython SeqRecords, or pyhmmer DigitalSequenceBlocks.

### Parallelism

The library API is single-process by design. For parallel workloads, split your input into chunks and process each in a separate process with its own `ProfileDB`. pyhmmer releases the GIL during HMM search, but the short-circuit bookkeeping is Python-level, so `multiprocessing` scales better than threading:

```python
from multiprocessing import Pool
from pyitsx import ProfileDB, delimit

def worker(chunk_path):
    db = ProfileDB(organism="F")
    seqs = db.load_sequences(chunk_path)
    return delimit(seqs, db)

with Pool(4) as pool:
    results = pool.map(worker, chunk_paths)
```

## CLI

```bash
pyitsx orient   -i reads.fasta
pyitsx classify -i reads.fasta
pyitsx delimit  -i reads.fasta
pyitsx extract  -i reads.fasta --region ITS2
pyitsx score    -i reads.fasta --organisms F T M
```

Use `--format jsonl` for machine-readable output, `--mode best` for exhaustive (non-short-circuit) search.

## Performance

Benchmarked on 803 fungal ITS sequences (Oxford Nanopore, organism group F) on an Apple M-series Mac. All tools use the same ITSx v1.1.3 HMM profiles.

| Tool | cpus | batch | Speed | Detected | vs ITSx |
|------|------|-------|-------|----------|---------|
| pyitsx FAST | 1 | 1 | 1,543 seq/s | 803/803 | 302x |
| pyitsx BEST | 1 | 64 | 23.7 seq/s | 803/803 | 5x |
| ITSxRust v0.2.2 | 1 | — | 27.1 seq/s | 801/803 | 5x |
| ITSx v1.1.3 | 1 | — | 5.1 seq/s | 803/803 | 1x |

FAST mode achieves its speedup by short-circuiting the profile search — once a confident anchor hit is found, remaining profiles are skipped. BEST mode searches all profiles exhaustively. Both modes detect the same sequences, and on this dataset they agree on at least 99.5% of each boundary.

In both modes a junction is read from the edge of the profile, even when the bases next to it do not match. ITSx does the same where 5.8S and LSU start, but uses HMMER's envelope where SSU and 5.8S end. On this dataset the LSU starts match ITSx 1.1.3 in at least 99.9% of sequences and the 5.8S ends in 98.4%; in fungi far from ITSx's profiles more 5.8S ends differ.

With the bundled fungal profiles (one core, FAST mode, sequences per second on an Apple M5 Max):

| Dataset | ITSx profiles | Bundled profiles |
|---|---|---|
| 803 fungal ITS sequences, as above | 3,117 | 3,915 |
| Raw nanopore ITS reads | 1,774 | 3,241 |
| Mixed fungal ITS corpus | 821 | 4,036 |
| EUKARYOME ITS, all fungal phyla | 203 | 4,469 |

### Batch size

The `--batch-size` flag controls how many sequences are searched per pyhmmer call. FAST mode defaults to 1 (required for per-sequence short-circuiting). BEST mode defaults to 64, which amortizes pyhmmer's per-call overhead since all profiles are searched regardless. Larger values (up to 256) give marginal further improvement in BEST mode.

## How it works

pyitsx uses the same biological model as ITSx — profile-HMM search against conserved ribosomal flanks — but differs in implementation in a few ways that may be useful to users and other implementers.

**Short-circuit search with adaptive profile ordering.** ITSx organism groups contain many HMM profiles per anchor type (e.g., 538 for fungi). ITSx and ITSxRust search all of them. pyitsx searches profiles one at a time in frequency-ranked order and stops as soon as a confident hit is found (score >= 20, E-value <= 1e-4). An empirical ordering for fungi is built in; the ordering also adapts at runtime as hits accumulate, so even cold-start runs on unfamiliar datasets converge quickly. This is the primary source of the ~300x speedup over ITSx in FAST mode. BEST mode (`--mode best`) disables short-circuit and searches all profiles exhaustively, matching ITSx behavior.

**In-process HMM search.** ITSx invokes `hmmscan` as a subprocess and parses text output files. ITSxRust invokes `nhmmer` as a subprocess and streams its tblout. pyitsx calls HMMER's C library directly via pyhmmer, eliminating process startup, file I/O, and text parsing overhead. This also enables the per-profile short-circuit strategy above, which would be difficult to implement over subprocess boundaries.

**Fixed E-value normalization.** pyitsx passes a fixed database size (`Z=0.001` Mb) to nhmmer so that E-values reflect per-sequence significance and are stable regardless of how many sequences are in the input batch. Without this, E-values shift with total input size, which can cause detection to depend on batch composition.

**Single-anchor chain fallback.** ITSxRust introduced partial chains from two-anchor pairs when a full four-anchor chain cannot be formed. pyitsx extends this to single-anchor fallback: a sequence with one confident anchor (any of the four types) produces a PARTIAL chain with inferred region boundaries, recovering fragments that would otherwise be discarded.

**Use-case oriented API.** The Python API exposes `orient`, `classify`, `delimit`, and `extract` as separate functions with typed result objects, rather than a single monolithic entry point. Pipeline functions accept file paths, bare strings, `(name, sequence)` tuples, BioPython SeqRecords, or pyhmmer DigitalSequenceBlocks.

**Chain-based chimera detection.** pyitsx flags three types of chimeric sequences: out-of-order anchors on the dominant strand (e.g., LSU before SSU), a repeated 5.8S on the dominant strand (two amplicons joined end to end), and cross-strand chimeras where significant hits on the minor strand fall outside the dominant strand's chain span. The cross-strand check uses structural evidence — a reverse-oriented fragment ligated to one end of an otherwise well-formed chain — rather than simple score thresholds. Minor-strand hits that fall *inside* the dominant chain span are ignored as background reverse-complement similarity. This eliminates false positives from the ~40% baseline sequence identity between rRNA regions and their reverse complements. On a 103K fungal reference dataset, the cross-strand and out-of-order checks produce zero false positives while detecting 97 true chimeras validated by same-taxon alignment. The repeated-5.8S check looks for the same 5.8S anchor (start or end) twice, at least 155 bp apart. That is about the length of 5.8S, so one noisy copy split into two hits is not flagged. It flags 30 more sequences in the same dataset, and BLAST confirms a repeated segment in all 30. Some are no longer than a normal ITS sequence, because two joined ITS2 amplicons are about as long as one full ITS.

**Process-level parallelism.** The CLI splits input sequences into chunks and processes them in independent worker processes (`--cpus`). Each worker loads its own HMM profiles and runs single-threaded short-circuit search. This avoids GIL contention and scales near-linearly to 4+ cores. The library API is intentionally single-process — parallelization is left to user code, where workload and resource constraints are understood.

## Caveats

- **Tested mostly on fungi.** pyitsx supports all ITSx organism groups via `--organism`. Groups M, T, A, G, C and O have been tested as described under [Bundled profiles](#bundled-profiles), but not on raw sequencing reads. The remaining groups should work — the underlying search and chain logic is organism-agnostic — but have not been validated.
- **No Microsporidia profiles.** The profile file for group `N` in ITSx 1.1.3 is empty, so `--organism N` stops with an error and `is_available("N")` returns False.
- **FAST mode profile ordering is tuned for fungi.** The short-circuit optimization in FAST mode searches the most frequently matched profiles first. The built-in profile ordering is derived from empirical fungal datasets. For other organism groups, the first search run will be slower as profiles are tried in an unoptimized order; subsequent searches within the same process benefit from learned ordering.
- **ITSx's HMM profiles are not bundled.** To use them, an ITSx installation (or a copy of its `HMMs/` directory) is required. Set `--hmm-dir` or `PYITSX_HMM_DIR` to the profile directory if ITSx is not on PATH.

## Acknowledgments

pyitsx builds on the work of several projects:

**ITSx** established the HMM profile-based approach to ITS boundary detection that pyitsx (and all tools in this space) depends on. pyitsx uses the ITSx HMM profiles directly and would not exist without this foundational work.

> Bengtsson-Palme, J., Ryberg, M., Hartmann, M., Branco, S., Wang, Z., Godhe, A., De Wit, P., Sánchez-García, M., Ebersberger, I., de Sousa, F., Amend, A., Jumpponen, A., Unterseher, M., Kristiansson, E., Abarenkov, K., & Nilsson, R. H. (2013). Improved software detection and extraction of ITS1 and ITS2 from ribosomal ITS sequences of fungi and other eukaryotes for analysis of environmental sequencing data. *Methods in Ecology and Evolution*, 4(10), 914–919. https://doi.org/10.1111/2041-210X.12073

**ITSxRust** introduced the four-anchor chain model with partial-chain fallback and confidence labels that pyitsx's chain-building and region inference logic is based on.

> O'Brien, A., Lagos, C., Fernández, K., Ojeda, B., & Parada, P. (2026). ITSxRust: ITS region extraction with partial-chain recovery and structured diagnostics for long-read amplicon sequencing. *bioRxiv*. https://doi.org/10.64898/2026.02.25.707950

**PyHMMER** provides the in-process Cython bindings to HMMER3 that make pyitsx's performance possible — replacing subprocess calls and file I/O with direct C-level HMM search.

> Larralde, M. & Zeller, G. (2023). PyHMMER: a Python library binding to HMMER for efficient sequence analysis. *Bioinformatics*, 39(5), btad214. https://doi.org/10.1093/bioinformatics/btad214

**EUKARYOME** is the source of almost all the training sequences for the bundled profiles (data under CC BY 4.0, https://eukaryome.org).

> Tedersoo, L., Hosseyni Moghaddam, M. S., Mikryukov, V., et al. (2024). EUKARYOME: the rRNA gene reference database for identification of all eukaryotes. *Database*, 2024, baae043. https://doi.org/10.1093/database/baae043

The bundled profiles also draw on MycoMap, Rfam, NCBI RefSeq, Infernal, HMMER, MAFFT, VSEARCH and LSUx. The [profile whitepaper](https://github.com/joshuaowalker/pyitsx/blob/main/docs/bundled-profiles.md#references) gives the full references.

## License

BSD-3-Clause
