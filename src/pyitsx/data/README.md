# Bundled fungal profiles (F.hmm)

Fourteen profile HMMs for the four rRNA/spacer junctions of the fungal ITS region. They
were built for pyitsx from public data and share nothing with ITSx's profiles. ITSx was
used only for comparison.

| Junction | Profiles | Columns |
|---|---|---|
| SSU end | basi, asco, early | 45 |
| 5.8S start | basi, asco, early | 60 |
| 5.8S end | basi, asco, early | 75 |
| 5.8S end, lineages with an insertion (*Cantharellus*, some *Craterellus*) | ins1, ins2 | 105 |
| LSU start | basi, asco, early | 45 |

`basi` is Basidiomycota, `asco` is Ascomycota, `early` is all other fungi except
Microsporidia, which have no separate 5.8S.

**Boundary convention.** The junction edge of every profile sits on the end of the mature
yeast rRNA (18S nt 1800, 5.8S nt 1 and 158, 25S nt 1; NCBI RefSeq NR_132213, NR_132211,
NR_132209). ITSx uses the same convention.

**Sources**

- EUKARYOME v2.1 long reads (https://eukaryome.org), CC BY 4.0: training sequences for the
  twelve general profiles.
- MycoMap sequence download of 2026-12-17 (https://mycomap.com), CC BY 4.0: training
  sequences for ins1 and ins2.
- Rfam 15.2 families RF00002, RF01960 and RF02543 (https://rfam.org), CC0: starting models
  and secondary structure.
- NCBI RefSeq yeast rRNAs and NC_001144.5: reference ends.

The build scripts are in `tools/profiles`.
