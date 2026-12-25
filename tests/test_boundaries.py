"""Junctions must be placed at the profile's edge, not where the alignment stops.

When the bases next to a junction do not match a profile, the alignment stops short of the
junction, and the envelope often does too.
"""

import pytest

import pyitsx
from pyitsx import ProfileDB, SearchMode, Strand
from pyitsx.constants import AnchorType
from pyitsx.models import AnchorHit
from pyitsx.pipeline import _COMPLEMENT
from pyitsx.profiles import _trim_overlaps

from .conftest import ITSX_DB, requires_hmm_db

# Saccharomyces cerevisiae S288C rDNA (NC_001144.5): last 60 nt of 18S, ITS1, 5.8S,
# ITS2, first 60 nt of 25S. The ends of the yeast rRNAs are known from the RNA itself,
# so the expected coordinates below do not come from any profile.
YEAST = (
    "TTTAGAGGAACTAAAAGTCGTAACAAGGTTTCCGTAGGTGAACCTGCGGAAGGATCATTAAAGAAATTTAATAATTTTGA"
    "AAATGGATTTTTTTGTTTTGGCAAGAGCATGAGAGCTTTTACTGGGCAAGAAGACAAGAGATGGAGAGTCCAGCCGGGCC"
    "TGCGCTTAAGTGCGCGGTCTTGCTAGGCTTGTAAGTTTCTTTCTTGCTATTCCAAACGGTGAGAGATTTCTGTGCTTTTG"
    "TTATAGGACAATTAAAACCGTTTCAATACAACACACTGTGGAGTTTTCATATCTTTGCAACTTTTTCTTTGGGCATTCGA"
    "GCAATCGGGGCCCAGAGGTAACAAACACAAACAATTTTATCTATTCATTAAATTTTTGTCAAAAACAAGAATTTTCGTAA"
    "CTGGAAATTTTAAAATATTAAAAACTTTCAACAACGGATCTCTTGGTTCTCGCATCGATGAAGAACGCAGCGAAATGCGA"
    "TACGTAATGTGAATTGCAGAATTCCGTGAATCATCGAATCTTTGAACGCACATTGCGCCCCTTGGTATTCCAGGGGGCAT"
    "GCCTGTTTGAGCGTCATTTCCTTCTCAAACATTCTGTTTGGTAGTGAGTGATACTCTTTGGAGTTAACTTGAAATTGCTG"
    "GCCTTTTCATTGGATGTTTTTTTTCCAAAGAGAGGTTTCTCTGCGTGCTTGAGGTATAATGCAAGTACGGTCGTTTTAGG"
    "TTTTACCAACTGCGGCTAATCTTTTTTTATACTGAGCGTATTGGAACGTTATCGATAAGAAGAGAGCGTCTAGGCGAACA"
    "ATGTTCTTAAAGTTTGACCTCAAATCAGGTAGGAGTACCCGCTGAACTTAAGCATATCAATAAGCGGAGGA"
)
TRUTH = {"SSU": (1, 60), "ITS1": (61, 421), "5.8S": (422, 579), "ITS2": (580, 811), "LSU": (812, 871)}

# Yeast with the six rRNA bases beside a junction complemented, so that alignments stop
# short of it. The junctions themselves have not moved.
_SWAP = str.maketrans("ACGT", "TGCA")
LSU_EDGE = YEAST[:811] + YEAST[811:817].translate(_SWAP) + YEAST[817:]
S58_EDGE = YEAST[:573] + YEAST[573:579].translate(_SWAP) + YEAST[579:]
EDGE_READS = {"yeast": YEAST, "lsu_edge": LSU_EDGE, "s58_edge": S58_EDGE}


def revcomp(seq):
    return seq.translate(_COMPLEMENT)[::-1]


def bounds(result):
    return {b.region.value: (b.start, b.end) for b in result.bounds}


@requires_hmm_db
@pytest.mark.parametrize("mode", list(SearchMode))
def test_itsx_profiles_find_the_yeast_ends(mode):
    db = ProfileDB(ITSX_DB)
    reads = [(name, seq) for name, seq in EDGE_READS.items()]
    reads += [(f"{name}_rc", revcomp(seq)) for name, seq in EDGE_READS.items()]
    results = pyitsx.delimit(reads, db, mode=mode, batch_size=64 if mode == SearchMode.BEST else 1)
    assert {r.seq_id: bounds(r) for r in results} == {name: TRUTH for name, _ in reads}
    assert not any(r.chimeric for r in results)


class TestTrimOverlaps:
    """Anchors in order but overlapping (a deletion in 5.8S) are shortened, never moved."""

    def hit(self, anchor, start, end, strand=Strand.PLUS):
        if strand == Strand.MINUS:
            start, end = 1000 - start, 1000 - end
        return AnchorHit(anchor, strand, start, end, 50.0, 1e-10, "p")

    @pytest.mark.parametrize("strand", list(Strand))
    def test_58s_end_gives_way_to_58s_start(self, strand):
        first = self.hit(AnchorType.S58_START, 100, 144, strand)
        second = self.hit(AnchorType.S58_END, 130, 174, strand)
        assert _trim_overlaps([first, second]) == [
            first, self.hit(AnchorType.S58_END, 145, 174, strand),
        ]

    @pytest.mark.parametrize("strand", list(Strand))
    def test_58s_start_gives_way_to_lsu(self, strand):
        first = self.hit(AnchorType.S58_START, 100, 144, strand)
        second = self.hit(AnchorType.LSU_START, 130, 174, strand)
        assert _trim_overlaps([first, second]) == [
            self.hit(AnchorType.S58_START, 100, 129, strand), second,
        ]

    def test_anchors_out_of_order_are_left_alone(self):
        hits = [self.hit(AnchorType.S58_END, 100, 144), self.hit(AnchorType.S58_START, 130, 174)]
        assert _trim_overlaps(hits) == hits

    def test_no_anchor_is_trimmed_to_a_stub(self):
        hits = [self.hit(AnchorType.S58_START, 100, 170), self.hit(AnchorType.S58_END, 130, 174)]
        assert _trim_overlaps(hits) == hits

    def test_other_strand_is_ignored(self):
        hits = [self.hit(AnchorType.S58_START, 100, 144, Strand.MINUS), self.hit(AnchorType.S58_END, 880, 910)]
        assert _trim_overlaps(hits) == hits
