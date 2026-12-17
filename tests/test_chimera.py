"""Unit tests for chimera detection — synthetic AnchorHit objects, no HMMs."""

import pytest

from pyitsx.chains import MIN_REPEAT_SPACING, detect_chimera
from pyitsx.constants import AnchorType, Strand
from pyitsx.models import AnchorHit


def _hit(
    anchor: AnchorType,
    env_from: int,
    env_to: int,
    score: float = 50.0,
    strand: Strand = Strand.PLUS,
) -> AnchorHit:
    return AnchorHit(
        anchor_type=anchor,
        strand=strand,
        env_from=env_from,
        env_to=env_to,
        score=score,
        evalue=1e-10,
        profile_name="test",
    )


class TestDetectChimera:

    def test_empty_hits(self):
        assert detect_chimera([]) is False

    def test_single_anchor(self):
        hits = [_hit(AnchorType.SSU_END, 10, 50)]
        assert detect_chimera(hits) is False

    def test_normal_chain_not_chimeric(self):
        hits = [
            _hit(AnchorType.SSU_END, 10, 50),
            _hit(AnchorType.S58_START, 200, 240),
            _hit(AnchorType.S58_END, 300, 340),
            _hit(AnchorType.LSU_START, 500, 550),
        ]
        assert detect_chimera(hits) is False

    def test_cross_strand_chimera(self):
        hits = [
            _hit(AnchorType.SSU_END, 10, 50, strand=Strand.PLUS),
            _hit(AnchorType.S58_START, 200, 240, strand=Strand.PLUS),
            _hit(AnchorType.S58_END, 300, 340, strand=Strand.MINUS),
            _hit(AnchorType.LSU_START, 500, 550, strand=Strand.MINUS),
        ]
        assert detect_chimera(hits) is True

    def test_out_of_order_chimera(self):
        hits = [
            _hit(AnchorType.SSU_END, 400, 450),
            _hit(AnchorType.S58_START, 100, 140),
            _hit(AnchorType.S58_END, 200, 240),
            _hit(AnchorType.LSU_START, 500, 550),
        ]
        assert detect_chimera(hits) is True

    def test_weak_cross_strand_not_chimeric(self):
        hits = [
            _hit(AnchorType.SSU_END, 10, 50, score=50.0, strand=Strand.PLUS),
            _hit(AnchorType.S58_START, 200, 240, score=50.0, strand=Strand.PLUS),
            _hit(AnchorType.S58_END, 300, 340, score=5.0, strand=Strand.MINUS),
        ]
        assert detect_chimera(hits) is False

    def test_normal_minus_strand_not_chimeric(self):
        hits = [
            _hit(AnchorType.SSU_END, 788, 744, strand=Strand.MINUS),
            _hit(AnchorType.S58_START, 486, 443, strand=Strand.MINUS),
            _hit(AnchorType.S58_END, 373, 329, strand=Strand.MINUS),
            _hit(AnchorType.LSU_START, 109, 65, strand=Strand.MINUS),
        ]
        assert detect_chimera(hits) is False

    def test_out_of_order_minus_strand_chimera(self):
        hits = [
            _hit(AnchorType.SSU_END, 200, 150, strand=Strand.MINUS),
            _hit(AnchorType.S58_START, 600, 550, strand=Strand.MINUS),
            _hit(AnchorType.S58_END, 373, 329, strand=Strand.MINUS),
            _hit(AnchorType.LSU_START, 109, 65, strand=Strand.MINUS),
        ]
        assert detect_chimera(hits) is True

    def test_single_minor_hit_outside_is_chimeric(self):
        """One strong minor-strand hit outside dominant span — chimeric."""
        hits = [
            _hit(AnchorType.SSU_END, 10, 50, strand=Strand.PLUS),
            _hit(AnchorType.S58_START, 200, 240, strand=Strand.PLUS),
            _hit(AnchorType.S58_END, 300, 340, strand=Strand.PLUS),
            _hit(AnchorType.LSU_START, 500, 550, strand=Strand.PLUS),
            _hit(AnchorType.SSU_END, 600, 640, strand=Strand.MINUS),
        ]
        assert detect_chimera(hits) is True

    def test_single_minor_hit_inside_not_chimeric(self):
        """One strong minor-strand hit inside dominant span — background complementarity."""
        hits = [
            _hit(AnchorType.SSU_END, 10, 50, strand=Strand.PLUS),
            _hit(AnchorType.S58_START, 200, 240, strand=Strand.PLUS),
            _hit(AnchorType.S58_END, 300, 340, strand=Strand.PLUS),
            _hit(AnchorType.LSU_START, 500, 550, strand=Strand.PLUS),
            _hit(AnchorType.S58_START, 250, 290, strand=Strand.MINUS),
        ]
        assert detect_chimera(hits) is False

    def test_two_minor_hits_inside_not_chimeric(self):
        """Two minor-strand hits inside dominant span — not disjoint chimera."""
        hits = [
            _hit(AnchorType.SSU_END, 10, 50, strand=Strand.PLUS),
            _hit(AnchorType.S58_START, 200, 240, strand=Strand.PLUS),
            _hit(AnchorType.S58_END, 300, 340, strand=Strand.PLUS),
            _hit(AnchorType.LSU_START, 500, 550, strand=Strand.PLUS),
            _hit(AnchorType.S58_START, 100, 140, strand=Strand.MINUS),
            _hit(AnchorType.S58_END, 400, 440, strand=Strand.MINUS),
        ]
        assert detect_chimera(hits) is False

    def test_minus_dominant_cross_strand_chimera(self):
        """Symmetry: minus dominant with two plus hits outside its span."""
        hits = [
            _hit(AnchorType.SSU_END, 788, 744, strand=Strand.MINUS),
            _hit(AnchorType.S58_START, 486, 443, strand=Strand.MINUS),
            _hit(AnchorType.S58_END, 373, 329, strand=Strand.MINUS),
            _hit(AnchorType.LSU_START, 109, 65, strand=Strand.MINUS),
            _hit(AnchorType.SSU_END, 10, 50, strand=Strand.PLUS),
            _hit(AnchorType.S58_START, 850, 890, strand=Strand.PLUS),
        ]
        assert detect_chimera(hits) is True

    def test_all_below_threshold_not_chimeric(self):
        hits = [
            _hit(AnchorType.SSU_END, 10, 50, score=5.0),
            _hit(AnchorType.S58_START, 200, 240, score=5.0),
        ]
        assert detect_chimera(hits) is False


def _amplicon(offset: int = 0, score: float = 50.0) -> list[AnchorHit]:
    return [
        _hit(AnchorType.SSU_END, offset + 10, offset + 50, score),
        _hit(AnchorType.S58_START, offset + 200, offset + 240, score),
        _hit(AnchorType.S58_END, offset + 300, offset + 340, score),
        _hit(AnchorType.LSU_START, offset + 500, offset + 550, score),
    ]


def _flip(hits: list[AnchorHit], length: int) -> list[AnchorHit]:
    return [
        _hit(h.anchor_type, length - h.env_from + 1, length - h.env_to + 1,
             h.score, Strand.MINUS)
        for h in hits
    ]


class TestRepeatedS58:
    """Same-strand concatenation: best hits are in order, 5.8S is repeated."""

    def test_concatenated_amplicons(self):
        # Best hits all fall in the first copy, so they are in order.
        hits = _amplicon() + _amplicon(600, score=45.0)
        assert detect_chimera(hits) is True

    def test_concatenated_amplicons_minus_strand(self):
        hits = _flip(_amplicon() + _amplicon(600, score=45.0), 1200)
        assert detect_chimera(hits) is True

    @pytest.mark.parametrize("anchor", [AnchorType.S58_START, AnchorType.S58_END])
    def test_spacing_boundary(self, anchor):
        def with_second_copy(spacing):
            return [
                _hit(anchor, 200, 240),
                _hit(anchor, 200 + spacing, 240 + spacing, 45.0),
            ]
        assert detect_chimera(with_second_copy(MIN_REPEAT_SPACING)) is True
        assert detect_chimera(with_second_copy(MIN_REPEAT_SPACING - 1)) is False

    def test_custom_spacing(self):
        hits = [
            _hit(AnchorType.S58_START, 200, 240),
            _hit(AnchorType.S58_START, 290, 330, 45.0),
        ]
        assert detect_chimera(hits) is False
        assert detect_chimera(hits, min_repeat_spacing=80) is True

    def test_overlapping_profile_hits_not_chimeric(self):
        """Several profiles hitting the same 5.8S copy are one copy."""
        hits = _amplicon() + [
            _hit(AnchorType.S58_START, 198, 241, 48.0),
            _hit(AnchorType.S58_START, 204, 239, 40.0),
        ]
        assert detect_chimera(hits) is False

    def test_weak_second_copy_not_chimeric(self):
        hits = _amplicon() + [_hit(AnchorType.S58_START, 800, 840, 15.0)]
        assert detect_chimera(hits) is False

    def test_join_inside_s58_start(self):
        """The second copy is cut inside S58_START, so only S58_END repeats."""
        hits = _amplicon() + [
            _hit(AnchorType.S58_START, 620, 640, 11.0),
            _hit(AnchorType.S58_END, 700, 740, 45.0),
            _hit(AnchorType.LSU_START, 900, 950, 45.0),
        ]
        assert detect_chimera(hits) is True

    def test_concatenated_its2_amplicons(self):
        """Two ITS2-only amplicons, together about as long as one full ITS."""
        hits = [
            _hit(AnchorType.S58_END, 11, 55, 50.0),
            _hit(AnchorType.LSU_START, 270, 314, 50.0),
            _hit(AnchorType.S58_END, 385, 429, 42.0),
            _hit(AnchorType.LSU_START, 642, 681, 42.0),
        ]
        assert detect_chimera(hits) is True

    def test_overlapping_s58_end_profile_hits_not_chimeric(self):
        hits = _amplicon() + [
            _hit(AnchorType.S58_END, 270, 345, 45.0),
            _hit(AnchorType.S58_END, 303, 338, 40.0),
        ]
        assert detect_chimera(hits) is False

    def test_two_anchor_types_once_each_not_a_repeat(self):
        """Spacing is measured within one anchor type, not across the two."""
        hits = [
            _hit(AnchorType.S58_START, 200, 240),
            _hit(AnchorType.S58_END, 400, 440),
        ]
        assert detect_chimera(hits) is False

    def test_second_copy_inside_on_minor_strand_not_chimeric(self):
        hits = _amplicon() + [
            _hit(AnchorType.S58_START, 440, 400, 45.0, Strand.MINUS),
        ]
        assert detect_chimera(hits) is False
