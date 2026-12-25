# Bundled profiles

Profile HMMs for the four rRNA/spacer junctions of the ITS region, one file per organism
group. They were built for pyitsx from public data and share nothing with ITSx's profiles.
ITSx was used only for comparison.

| File | Group | Profiles |
|---|---|---|
| `F.hmm` | Fungi, except Microsporidia, which have no separate 5.8S | 14 |
| `M.hmm` | Metazoa (animals) | 14 |
| `T.hmm` | Tracheophyta (vascular plants) | 4 |
| `A.hmm` | Alveolata | 10 |
| `G.hmm` | Chlorophyta (green algae) | 4 |
| `C.hmm` | Bacillariophyta (diatoms) | 4 |
| `O.hmm` | Oomycota | 4 |

Names give the junction and the taxa a profile was trained on, for example `3_S58_END_arth`.

| Junction | Columns | F | M | A | T, G, C, O |
|---|---|---|---|---|---|
| `1_SSU_END` | 45 | basi, asco, early | all | all | all |
| `2_S58_START` | 60 | basi, asco, early | all | all | all |
| `3_S58_END` | 75 | basi, asco, early | arth, nema, chor, other | dino, cili, apic, other | all |
| `3_S58_END`, lineages with an insertion | 78-105 | ins1, ins2 | ins1, ins2, ins4, ins7 | | |
| `4_LSU_START` | 45 | basi, asco, early | arth, nema, chor, other | dino, cili, apic, other | all |

- **F:** `basi` Basidiomycota, `asco` Ascomycota, `early` all other fungi; `ins1` and `ins2`
  *Cantharellus* and some *Craterellus*.
- **M:** `arth` Arthropoda, `nema` Nematoda, `chor` Chordata, `other` all other animals; `ins1`
  flies (Diptera), whose 5.8S is split by a spacer (the 5.8S end is then the end of the 2S
  rRNA), `ins2` and `ins4` mites (Mesostigmata, Trombidiformes), `ins7` Amphipoda.
- **A:** `dino` Dinophyceae, `cili` Ciliophora, `apic` Apicomplexa, `other` all other alveolates.

**Boundary convention.** The junction edge of every profile sits on the end of the mature
yeast rRNA (18S nt 1800, 5.8S nt 1 and 158, 25S nt 1; NCBI RefSeq NR_132213, NR_132211,
NR_132209), or on the position that aligns with it in other species. ITSx uses the same
convention. The annotated ends of a species' own rRNAs can differ by a few bases: the LSU
start is 1 base earlier than annotated in human and 2 in *Arabidopsis*, and the 5.8S start 4
later in *Arabidopsis*.

**Sources**

- EUKARYOME v2.1 long reads (https://eukaryome.org), CC BY 4.0: training sequences for all
  profiles except `ins1` and `ins2` in `F.hmm`.
- MycoMap sequence download of 2026-12-17 (https://mycomap.com), CC BY 4.0: training
  sequences for `ins1` and `ins2` in `F.hmm`.
- Rfam 15.2 families RF00002, RF01960 and RF02543 (https://rfam.org), CC0: starting models
  and secondary structure.
- NCBI RefSeq yeast rRNAs and NC_001144.5: reference ends.

The build scripts are in `tools/profiles`.
