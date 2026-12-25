# How the bundled pyitsx profiles were built

pyitsx 0.2.0, December 2026

## Summary

pyitsx finds the ITS region by searching for the ends of the ribosomal RNA genes around it with
profile hidden Markov models (HMMs). Until now it needed the profiles that come with ITSx [1].
Version 0.2.0 also ships its own, built from public data, for seven groups: fungi, animals,
vascular plants, alveolates, green algae, diatoms and oomycetes.

Each group has 4 to 14 profiles, where ITSx has 20 to 538. On families left out of training, the
new profiles place the 5.8S and LSU boundaries correctly more often than ITSx's profiles for
animals, alveolates, diatoms and the early-diverging fungi, and about as often for the other
groups. They are also faster to search. They are optional: ITSx's profiles remain the default.

## Where the boundaries are

Most rRNA ends cannot be read from the DNA sequence alone, because the mature ends are made by
processing the transcript. A boundary is therefore a convention, and ours is the same as ITSx's:
the ends of the mature rRNAs of *Saccharomyces cerevisiae*, carried over to other species by
alignment.

| Junction | Yeast position | Reference |
|---|---|---|
| SSU end | 18S nt 1800 | RefSeq NR_132213 |
| 5.8S start and end | nt 1 and nt 158 | RefSeq NR_132211 [2, 3] |
| LSU start | 25S nt 1 | RefSeq NR_132209 |

The mature ends measured in another species can differ from these by a few bases.

One feature gives an independent handle. The 3' end of 5.8S pairs with the 5' end of LSU. Keller
et al. [4] used this structure to verify HMM-based ITS2 annotations, and we use it in the same
way: a correct pair of boundaries brings the pairing bases together, and a boundary that is off by
one base usually breaks the helix. The pairs we count follow the yeast sequences and the structure
published with LSUx [5].

## Data

| Source | Used for | Licence |
|---|---|---|
| EUKARYOME v2.1 long reads [6] | Training and testing | CC BY 4.0 |
| Rfam 15.2, families RF00002, RF01960 and RF02543 [7] | Finding the genes roughly; secondary structure | CC0 |
| NCBI RefSeq [3] | Yeast reference ends | Public |
| MycoMap sequence download, 2026-12-17 [8] | Two profiles for *Cantharellus* and relatives; a check on fungal sequences | CC BY 4.0 |

EUKARYOME's long reads suit this task because one read covers all four junctions and carries a
curated taxonomy. ITSx's profiles were used only for comparison. Nothing was derived from them.

## Method

**1. Find the genes.** Models cut from the Rfam seed alignments locate SSU, 5.8S and LSU in each
of the 400,217 long reads. This step is only approximate, and its models are not used again.

**2. Align by structure, starting from yeast.** A covariance model, which scores base pairing as
well as sequence, is built with Infernal [9] from yeast alone. It aligns about 150 diverse
sequences, is rebuilt from that alignment, and repeats with about 700 and then all selected
sequences (at most four per genus). Model columns stay tied to yeast positions throughout, so each
junction is always a known column. There is one model for the SSU end and one that joins 5.8S to
the start of LSU, including the helix between them. Each group outside the fungi gets its own
alignment, also grown from yeast.

**3. Cut and train the profiles.** The columns next to each junction become one HMM, built with
HMMER [10]: 45 columns for the SSU end, 60 for the 5.8S start, 75 for the 5.8S end and 45 for the
LSU start. Three choices mattered:

- *Simulated errors.* The training rows carry 4% random substitutions, insertions and deletions.
  Without them the profiles penalise gaps so heavily that noisy reads lose the LSU anchor.
- *Information content.* `hmmbuild` was given a relative entropy target of 1.0 bit per position.
- *Few taxon groups.* Fungi have three profiles per junction (Basidiomycota, Ascomycota, all
  others). Animals and alveolates have four at the two junctions that vary most, the 5.8S end and
  the LSU start, and one at the others. The remaining groups have one per junction.

**4. Add profiles for insertions.** Some lineages have extra bases near the 3' end of 5.8S. In
flies, a spacer even splits off that end as a separate 2S rRNA [11]. Reads that the general
profiles misplace were clustered with VSEARCH [12] and aligned with MAFFT [13], and each large
enough cluster gave one more 5.8S-end profile. To accept a new position, we required both the helix
and a sequence that looks like a 5.8S end, because hairpins in ITS2 can imitate the helix. Outside
the fungi, a profile was kept only if it corrected at least 5 reads and at least 10 times as many
as it broke. This gave two profiles for fungi and four for animals (flies, two groups of mites, and
amphipods).

**5. Test, then rebuild.** One family in five was left out of profile training. After testing, the
shipped profiles were built the same way from all families.

| Group | Long reads | Aligned: SSU end / 5.8S–LSU | Profiles | Test reads (families) |
|---|---|---|---|---|
| Fungi | 107,197 | 10,453 / 11,875 | 14 | 4,726 (368) |
| Animals | 29,987 | 5,559 / 6,032 | 14 | 1,352 (302) |
| Vascular plants | 2,964 | 962 / 1,497 | 4 | 198 (34) |
| Alveolates | 85,588 | 3,011 / 2,942 | 10 | 544 (73) |
| Green algae | 10,168 | 1,007 / 1,251 | 4 | 319 (25) |
| Diatoms | 10,041 | 657 / 797 | 4 | 62 (13) |
| Oomycetes | 3,881 | 362 / 402 | 4 | 35 (9) |

Microsporidia are left out of the fungal set. They have no separate 5.8S rRNA [14].

## Changes to the search

pyitsx searches through PyHMMER [15]. Two changes to how it reads a match came out of this work.

- **Boundaries come from the edge of the profile.** An alignment often stops a few bases short of
  the junction when those bases do not match. pyitsx used to report where the match stopped. It now
  extends to the profile's edge, which is the junction by design. This applies to ITSx's profiles
  too. In BEST mode on 5,000 fungal sequences, it raised the share with an intact helix from 88.8%
  to 99.3%.
- **Split matches are joined.** An insertion near a junction can split a match in two. With the
  bundled profiles, the boundary now comes from the piece that reaches the junction.

## Results

Test reads were cut to amplicon length, with about 45 bases of SSU and LSU left on. The tables give
the share with at least 8 of the 10 base pairs nearest the junctions. Reads without both boundaries
count as failures.

**Fungi**

| Profiles | Ascomycota and Basidiomycota | Other fungi |
|---|---|---|
| Bundled design | 99.3% | 92.6% |
| ITSx's profiles in pyitsx, FAST mode | 99.2% | 89.4% |
| ITSx's profiles in pyitsx, BEST mode | 99.1% | 88.5% |
| ITSx 1.1.3 itself | 92.9% | 49.0% |

**Other groups.** Speed is for one core of an Apple M5 Max.

| Group | Bundled design | ITSx's profiles, FAST | ITSx's profiles, BEST | Reads per second, bundled / ITSx's FAST |
|---|---|---|---|---|
| Animals | 97.9% | 94.5% | 94.7% | 2,071 / 213 |
| Vascular plants | 93.9% | 93.9% | 93.9% | 2,594 / 1,502 |
| Alveolates | 95.2% | 80.1% | 81.8% | 1,803 / 366 |
| Green algae | 100% | 99.7% | 100% | 2,753 / 1,638 |
| Diatoms | 98.4% | 79.0% | 88.7% | 1,807 / 957 |
| Oomycetes | 100% | 97.1% | 100% | 1,895 / 1,451 |

- **Noisy reads.** With 5% simulated errors, the bundled profiles stay ahead of ITSx's in FAST mode
  in all six groups. For example, animals score 73.2% against 67.7%, and alveolates 69.5% against
  52.4%.
- **Insertions.** On the 37 animal test reads with a 5.8S insertion, the 5.8S end is right in 86.5%
  with the extra profiles and 16.2% without them. ITSx's profiles score 83.8%.
- **False hits.** None of the seven sets matched any of 4,000 reads of protein-coding genes (RPB2
  and TEF1). For the six groups other than fungi, 3 of 18,000 pieces from inside the rRNA genes gave
  a hit, the same number as with ITSx's profiles.
- **Annotated genes.** On the rDNA of human, fruit fly, *Caenorhabditis elegans* and *Arabidopsis*,
  the bundled boundaries equal those from ITSx's profiles, and both lie within 4 bases of the
  annotated ends.
- **Agreement on fungi.** In 296,295 full ITS sequences, 99.3% have the same boundaries with either
  set of profiles.

## Limits

- **The helix check is not fully independent.** The training alignment used the same structure,
  although the profiles themselves do not model pairing. The check also says nothing about the SSU
  end or the 5.8S start.
- **The scores are probably slightly optimistic.** The held-out families were left out of profile
  training, but not out of the structural alignment, and designs were compared on the same families.
- **Reads that step 1 could not place are not in the test.** Among alveolates these are mostly
  gregarines.
- **The tests for diatoms and oomycetes are small,** and no group other than fungi has been tested
  on raw sequencing reads.
- **Very short LSU ends are missed more often than with ITSx's profiles.** With 20 LSU bases on the
  read, the LSU start is right in 81% of animal reads (ITSx's profiles: 88%) and 88% of plant reads
  (96%). From about 26 bases the two are nearly equal.
- **In many decapod crustaceans the 5.8S end is about 6 bases early.** Too few were available for
  training.

## Reproducing this

The scripts are in [`tools/profiles`](../tools/profiles/README.md), with the order to run them. The
profiles were built with Infernal 1.1.5, HMMER 3.4, MAFFT 7.526, VSEARCH 2.33.0 and PyHMMER 0.12.1.
The [data README](../src/pyitsx/data/README.md) lists every profile.

## Acknowledgments

This work rests on data and software that others have made freely available. We thank:

- the EUKARYOME team and the many researchers whose sequences and taxonomic curation it brings
  together, for the data behind almost all of these profiles;
- the MycoMap community, for the fungal sequences that revealed and covered the *Cantharellus*
  insertion;
- the authors of ITSx, who established the approach that pyitsx follows and whose profiles are the
  standard we compared against;
- the authors of LSUx, whose published covariance model guided our treatment of the 5.8S/LSU helix;
- the Rfam and NCBI RefSeq teams;
- the developers of Infernal, HMMER, PyHMMER, MAFFT and VSEARCH.

The profiles, scripts and this document were produced with Claude Code (Anthropic), under the
direction of the pyitsx maintainer.

None of these groups has reviewed or endorsed this work, and any errors are ours.

## References

1. Bengtsson-Palme J, Ryberg M, Hartmann M, et al. (2013). Improved software detection and
   extraction of ITS1 and ITS2 from ribosomal ITS sequences of fungi and other eukaryotes for
   analysis of environmental sequencing data. *Methods in Ecology and Evolution* 4(10):914–919.
   https://doi.org/10.1111/2041-210X.12073
2. Rubin GM (1973). The nucleotide sequence of *Saccharomyces cerevisiae* 5.8 S ribosomal
   ribonucleic acid. *Journal of Biological Chemistry* 248(11):3860–3875. PMID 4575197.
3. Goldfarb T, Kodali VK, Pujar S, et al. (2025). NCBI RefSeq: reference sequence standards through
   25 years of curation and annotation. *Nucleic Acids Research* 53(D1):D243–D257.
   https://doi.org/10.1093/nar/gkae1038
4. Keller A, Schleicher T, Schultz J, Müller T, Dandekar T, Wolf M (2009). 5.8S-28S rRNA
   interaction and HMM-based ITS2 annotation. *Gene* 430(1–2):50–57.
   https://doi.org/10.1016/j.gene.2008.10.012
5. Furneaux B, Bahram M, Rosling A, Yorou NS, Ryberg M (2021). Long- and short-read metabarcoding
   technologies reveal similar spatiotemporal structures in fungal communities. *Molecular Ecology
   Resources* 21(6):1833–1849. https://doi.org/10.1111/1755-0998.13387. LSUx software:
   https://github.com/brendanf/LSUx
6. Tedersoo L, Hosseyni Moghaddam MS, Mikryukov V, et al. (2024). EUKARYOME: the rRNA gene reference
   database for identification of all eukaryotes. *Database* 2024:baae043.
   https://doi.org/10.1093/database/baae043. Data: https://eukaryome.org
7. Ontiveros-Palacios N, Cooke E, Nawrocki EP, et al. (2025). Rfam 15: RNA families database in 2025.
   *Nucleic Acids Research* 53(D1):D258–D267. https://doi.org/10.1093/nar/gkae1023
8. MycoMap. Sequence download of 2026-12-17. https://mycomap.com
9. Nawrocki EP, Eddy SR (2013). Infernal 1.1: 100-fold faster RNA homology searches.
   *Bioinformatics* 29(22):2933–2935. https://doi.org/10.1093/bioinformatics/btt509
10. Wheeler TJ, Eddy SR (2013). nhmmer: DNA homology search with profile HMMs. *Bioinformatics*
    29(19):2487–2489. https://doi.org/10.1093/bioinformatics/btt403
11. Pavlakis GN, Jordan BR, Wurst RM, Vournakis JN (1979). Sequence and secondary structure of
    *Drosophila melanogaster* 5.8S and 2S rRNAs and of the processing site between them. *Nucleic
    Acids Research* 7(8):2213–2238. https://doi.org/10.1093/nar/7.8.2213
12. Rognes T, Flouri T, Nichols B, Quince C, Mahé F (2016). VSEARCH: a versatile open source tool for
    metagenomics. *PeerJ* 4:e2584. https://doi.org/10.7717/peerj.2584
13. Katoh K, Standley DM (2013). MAFFT multiple sequence alignment software version 7: improvements
    in performance and usability. *Molecular Biology and Evolution* 30(4):772–780.
    https://doi.org/10.1093/molbev/mst010
14. Vossbrinck CR, Woese CR (1986). Eukaryotic ribosomes that lack a 5.8S RNA. *Nature*
    320:287–288. https://doi.org/10.1038/320287a0
15. Larralde M, Zeller G (2023). PyHMMER: a Python library binding to HMMER for efficient sequence
    analysis. *Bioinformatics* 39(5):btad214. https://doi.org/10.1093/bioinformatics/btad214
