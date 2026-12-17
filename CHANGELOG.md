# Changelog

## 0.1.1 (2026-12-17)

- `detect_chimera` now flags a repeated 5.8S on the dominant strand (two amplicons joined end to end), which previously passed as full ITS. More reads are reported as chimeric: about 0.9% more on a 100K raw nanopore dataset, and 30 more of 103K curated references. A repeat of either 5.8S anchor counts, so joined ITS2-only amplicons are caught too. The minimum distance between copies is set by `min_repeat_spacing` (default 155 bp).
- An empty HMM profile file, such as the Microsporidia (`N`) file in ITSx 1.1.3, now raises a clear `FileNotFoundError` instead of pyhmmer's `EOFError`, and `is_available()` returns False for it. The command line reports missing or empty profiles as a one-line error.
- Region extraction now infers the 5.8S boundaries when only one of its two anchors is found. Previously 5.8S was missed and ITS1/ITS2 had no boundary there.
- Partial chains now pick up neighbouring anchors that fit their position, so more sequences get complete regions.

## 0.1.0 (2026-06-09)

Initial release.

- Orient, classify, delimit, and extract pipeline functions with typed result objects
- FAST mode with short-circuit search and adaptive profile ordering (~300x faster than ITSx)
- BEST mode for exhaustive search matching ITSx behavior
- Four-anchor chain model with partial-chain (2-anchor and single-anchor) fallback
- Chimera detection (cross-strand and out-of-order anchors)
- Full ITS extraction (ITS1 + 5.8S + ITS2 as a single region)
- Multi-organism scoring via `score_organisms()`
- Flexible input: file paths, strings, tuples, BioPython SeqRecords, pyhmmer blocks
- CLI with TSV and JSONL output formats
- Multiprocessing parallelism in CLI (`--cpus`)
- Fixed E-value normalization independent of input batch size
- Empirical profile ordering for fungi (organism group F)
