# Building the bundled profiles

Not needed to use pyitsx. Needs Infernal, HMMER, MAFFT, vsearch and pyhmmer. Set
`PYITSX_PROFILE_DATA` (data folder) and `PYITSX_PROFILE_BIN` (tool folder); see `common.py`.

| Step | Script | What it does |
|---|---|---|
| 1 | `s01_bootstrap.py`, `s02_windows.py` | Find the junctions roughly in EUKARYOME long reads with models cut from Rfam |
| 2 | `s03_structure.py`, `s04_align.py` | Start a covariance model from yeast alone and widen it in three rounds to about 11,000 sequences, at most four per genus. Columns stay yeast positions, so each junction is a known column |
| 3 | `s05_build.py`, `s06_eval.py` | Hold out one family in five; compare candidate designs on the held-out families |
| 4 | `s07_final.py` | Build the shipped set from all families |
| 5 | `s08_helix_scan.py`, `s10_family_check.py` | Check called boundaries with the 5.8S/LSU helix |
| 6 | `s09_lineage.py` | Add profiles for lineages the helix check shows are misplaced (reads the step 5 scan of the MycoMap corpus, saved as `helix_bundled_nolineage.tsv` before any lineage profile exists); run `s07_final.py` again |

Design choices that mattered:

- **The flank length in the constructs must equal the model's.** Extra spacer bases were
  inserted next to the LSU start and shifted it.
- **4% simulated sequencing errors in the training rows.** Without them the profiles
  penalise indels so heavily that noisy reads lose the LSU anchor.
- **Junction read from the profile edge, not the envelope.** This improved ITSx's own
  profiles too.
- **A restored helix is not enough to accept a new lineage.** ITS2 hairpins can mimic it, so
  the new 5.8S end must also look more like a 5.8S end than the old one.

The helix check is not fully independent of the profiles: the training alignment was built
with the same structure. The profiles themselves do not model pairing.
