# Building the bundled profiles

For the reasoning and results, see [`docs/bundled-profiles.md`](../../docs/bundled-profiles.md).

Not needed to use pyitsx. Needs Infernal, HMMER, MAFFT, vsearch and pyhmmer. Set
`PYITSX_PROFILE_DATA` (data folder) and `PYITSX_PROFILE_BIN` (tool folder); see `common.py`.

| Step | Script | What it does |
|---|---|---|
| 1 | `s01_bootstrap.py`, `s02_windows.py` | Find the junctions roughly in EUKARYOME long reads with models cut from Rfam |
| 2 | `s03_structure.py`, `s04_align.py` | Start a covariance model from yeast alone and widen it in three rounds to about 11,000 sequences, at most four per genus. Columns stay yeast positions, so each junction is a known column |
| 3 | `s05_build.py`, `s06_eval.py` | Hold out one family in five; compare candidate designs on the held-out families |
| 4 | `s07_final.py` | Build the shipped set from all families |
| 5 | `s08_helix_scan.py`, `s10_family_check.py` | Check called boundaries with the 5.8S/LSU helix |
| 6 | `s09_lineage.py` | Fungi: add profiles for lineages the helix check shows are misplaced (reads the step 5 scan of the MycoMap corpus, saved as `helix_bundled_nolineage.tsv` before any lineage profile exists); run `s07_final.py` again |

## Other groups

`PYITSX_PROFILE_GROUP=M` (or T, A, G, C, O; default F) selects the group. Step 1 and
`s03_structure.py` are shared; the long reads that are not fungi go in
`work/euk_long_other.fasta`, with windows written to `work/win/lo`. Then, for each group:

| Step | Script | What it does |
|---|---|---|
| 2, 3 | `s04_align.py`, `s05_build.py truth` | As above, within the group |
| 7 | `s11_groups.py DESIGN` | Build a design from the training families and test it on the held-out ones, next to ITSx's profiles |
| 8 | `s12_insertions.py rest`, then `train DESIGN` | Recover reads whose 5.8S matches Rfam only in part, and add 5.8S-end profiles for lineages with insertions |
| 9 | `s11_groups.py DESIGN+ins`, with `KEEP` and `NOISE` | Test the extended set, also on shorter and noisier reads |
| 10 | `s12_insertions.py final DESIGN` | Build the shipped set from all families |

Shipped designs: `mixed` for M and A, `one` for T, G, C and O. Only M gained insertion
profiles; one is kept if it corrects at least 5 reads and at least 10 times as many as it
breaks.

## Design choices that mattered

- **The flank length in the constructs must equal the model's.** Extra spacer bases were
  inserted next to the LSU start and shifted it.
- **4% simulated sequencing errors in the training rows.** Without them the profiles
  penalise indels so heavily that noisy reads lose the LSU anchor.
- **Junction read from the profile edge, not the envelope.** This improved ITSx's own
  profiles too.
- **A restored helix is not enough to accept a new lineage.** ITS2 hairpins can mimic it, so
  the new 5.8S end must also look more like a 5.8S end than the old one.

- **An insertion profile no wider than needed.** With 105 columns, the mite profile began so
  close to the 5.8S start anchor that pyitsx rejected the pair and used a worse hit.
- **Joining split hits.** An insertion near a junction can split a match in two. The larger
  piece scores best but does not reach the junction, so the junction comes from the other one.
- **What did not help:** a second LSU profile tuned for short LSU ends. It gained a few points
  at best with 17 to 23 LSU bases.

The helix check is not fully independent of the profiles: the training alignment was built
with the same structure. The profiles themselves do not model pairing.
