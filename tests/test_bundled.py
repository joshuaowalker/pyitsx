"""Tests for the profiles that ship with pyitsx (no ITSx installation needed)."""

import random

import pytest

import pyitsx
from pyitsx import ProfileDB, SearchMode, Strand
from pyitsx.cli import main, parse_args
from pyitsx.constants import AnchorType, Organism
from pyitsx.models import AnchorHit
from pyitsx.profiles import _join_split_hits, bundled_hmm_path

from .test_boundaries import EDGE_READS, TRUTH, YEAST, bounds, revcomp

S58 = YEAST[421:579]

# Last 60 bases of 18S, whole 5.8S and first 60 bases of 28S/25S as annotated in GenBank, and
# how far pyitsx's 5.8S and LSU starts lie from them. pyitsx, like ITSx, uses the positions
# that match the ends of the yeast rRNAs, which differ by a few bases in some species.
PUBLISHED = {
    # Homo sapiens, NR_046235
    "M": ("TCTAGAGGAAGTAAAAGTCGTAACAAGGTTTCCGTAGGTGAACCTGCGGAAGGATCATTA",
          "CGACTCTTAGCGGTGGATCACTCGGCTCGTGCGTCGATGAAGAACGCAGCTAGCTGCGAGAATTAATGTGAATTGCAGG"
          "ACACATTGATCATCGACACTTCGAACGCACTTGCGGCCCCGGGTTCCTCCCGGGGCTACGCCTGTCTGAGCGTCGCTT",
          "CGCGACCTCAGATCAGACGTGGCGACCCGCTGAATTTAAGCATATTAGTCAGCGGAGGAG", (0, -1)),
    # Arabidopsis thaliana, X52320
    "T": ("TTTAGAGGAAGGAGAAGTCGTAACAAGGTTTCCGTAGGTGAACCTGCGGAAGGATCATTG",
          "AAAACGACTCTCGGCAACGGATATCTCGGCTCTCGCATCGATGAAGAACGTAGCGAAATGCGATACTTGGTGTGAATTGC"
          "AGAATCCCGTGAACCATCGAGTCTTTGAACGCAAGTTGCGCCCCAAGCCTTCTGGCCGAGGGCACGTCTGCCTGGGTGTC"
          "ACAA",
          "GCGACCCCAGGTCAGGCGGGATTACCCGCTGAGTTTAAGCATATCAATAAGCGGAGGAAA", (4, -2)),
}


@pytest.fixture(scope="module")
def db():
    return ProfileDB.bundled()


@pytest.mark.parametrize("mode", list(SearchMode))
@pytest.mark.parametrize("load", [ProfileDB.bundled, lambda: ProfileDB.from_hmm_file(bundled_hmm_path())],
                         ids=["bundled", "from_file"])
@pytest.mark.parametrize("read", EDGE_READS)
@pytest.mark.parametrize("flip", [False, True])
def test_junctions_do_not_depend_on_the_last_bases(load, mode, read, flip):
    """from_file handles the profiles the way ITSx's are, so this covers that path without ITSx."""
    seq = revcomp(EDGE_READS[read]) if flip else EDGE_READS[read]
    (r,) = pyitsx.delimit([("r", seq)], load(), mode=mode)
    assert bounds(r) == TRUTH
    assert not r.chimeric


class TestLoading:
    def test_needs_no_itsx(self, monkeypatch):
        monkeypatch.delenv("PYITSX_HMM_DIR", raising=False)
        monkeypatch.setattr("pyitsx.profiles.shutil.which", lambda _: None)
        assert ProfileDB.bundled("F").n_profiles > 0

    def test_covers_all_anchors(self, db):
        assert set(db._profiles_by_anchor) == set(AnchorType)

    def test_uncovered_organisms_are_refused(self):
        with pytest.raises(FileNotFoundError, match="only for A, C, F, G, M, O, T;"):
            ProfileDB.bundled("H")

    def test_itsx_error_mentions_bundled(self, monkeypatch):
        monkeypatch.delenv("PYITSX_HMM_DIR", raising=False)
        monkeypatch.setattr("pyitsx.profiles.shutil.which", lambda _: None)
        with pytest.raises(FileNotFoundError, match="bundled"):
            ProfileDB()


class TestYeastBoundaries:
    @pytest.mark.parametrize("mode", list(SearchMode))
    @pytest.mark.parametrize("batch_size", [1, 64])
    def test_exact_on_both_strands(self, db, mode, batch_size):
        reads = [("plus", YEAST), ("minus", revcomp(YEAST))]
        plus, minus = pyitsx.delimit(reads, db, mode=mode, batch_size=batch_size)
        assert (plus.strand, minus.strand) == (Strand.PLUS, Strand.MINUS)
        assert bounds(plus) == TRUTH
        assert bounds(minus) == TRUTH
        assert not plus.chimeric and not minus.chimeric

    def test_short_flanks(self, db):
        """ITS1F/ITS4-trimmed reads keep about 40 nt on each side."""
        (r,) = pyitsx.delimit([("r", YEAST[20:851])], db)
        assert bounds(r)["ITS1"] == (41, 401)
        assert bounds(r)["ITS2"] == (560, 791)

    def test_junction_past_the_read_end_is_clamped(self, db):
        """5.8S cut 3 nt before its end: the region stops at the read's last base."""
        (r,) = pyitsx.delimit([("r", YEAST[:576])], db)
        assert bounds(r)["5.8S"] == (422, 576)

    def test_read_starting_inside_58s_has_no_its1(self, db):
        """ITS2 amplicons start inside 5.8S; the bases before the anchor are not ITS1."""
        (r,) = pyitsx.delimit([("r", YEAST[421 + 87:])], db)
        assert "ITS1" not in bounds(r)
        assert bounds(r)["5.8S"] == (1, 71)
        assert bounds(r)["ITS2"] == (72, 303)


    @pytest.mark.parametrize("strand", ["+", "-"])
    def test_every_truncation_gives_coordinates_inside_the_read(self, db, strand):
        """Junctions are extrapolated, so cut reads must not yield positions off the read."""
        reads = [(f"start{i}", YEAST[i:]) for i in range(0, 860, 7)]
        reads += [(f"end{i}", YEAST[:i]) for i in range(20, 871, 7)]
        if strand == "-":
            reads = [(n, revcomp(s)) for n, s in reads]
        hits = db.search(db.prepare(reads), mode=SearchMode.BEST)
        length = {n: len(s) for n, s in reads}
        assert hits
        for name, found in hits.items():
            for h in found:
                assert 1 <= min(h.env_from, h.env_to) <= max(h.env_from, h.env_to) <= length[name]
                assert (h.env_from <= h.env_to) == (h.strand == Strand.PLUS)
        for r in pyitsx.delimit(reads, db):
            for b in r.bounds:
                assert 1 <= b.start <= b.end <= r.seq_length


class TestInsertionLineage:
    @pytest.mark.parametrize("mode", list(SearchMode))
    @pytest.mark.parametrize("name", ["3_S58_END_ins1", "3_S58_END_ins2"])
    def test_insertion_near_58s_end(self, db, name, mode):
        """Some Cantharellales have about 26 extra bases before the 5.8S 3' end."""
        profile = next(h for h in db._hmms if h.name == name)
        tail = profile.consensus.upper().replace("X", "A").replace("N", "A")
        read = YEAST[:421] + S58[:83] + tail + YEAST[579:]
        (r,) = pyitsx.delimit([("r", read)], db, mode=mode)
        assert bounds(r)["5.8S"] == (422, 421 + 83 + len(tail))


def build_read(ssu, s58, lsu, seed=1):
    """A read with random spacers of 200 bases, and the regions it should give."""
    rng = random.Random(seed)
    parts = [ssu, "".join(rng.choices("ACGT", k=200)), s58, "".join(rng.choices("ACGT", k=200)), lsu]
    truth, at = {}, 0
    for name, part in zip(("SSU", "ITS1", "5.8S", "ITS2", "LSU"), parts):
        truth[name] = (at + 1, at + len(part))
        at += len(part)
    return "".join(parts), truth


class TestOtherGroups:
    GROUPS = "MTAGCO"

    @pytest.mark.parametrize("mode", list(SearchMode))
    @pytest.mark.parametrize("group", GROUPS)
    def test_every_profile_finds_its_own_junction(self, group, mode):
        db = ProfileDB.bundled(group)
        assert db.organism == Organism[group]
        assert set(db._profiles_by_anchor) == set(AnchorType)
        seqs = {a: {} for a in AnchorType}
        for h in db._hmms:
            text = h.consensus.upper().replace("X", "A").replace("N", "A")
            seqs[AnchorType(int(h.name[0]))][h.name] = text
        ssu, start = (next(iter(seqs[a].values())) for a in (AnchorType.SSU_END, AnchorType.S58_START))
        for end in seqs[AnchorType.S58_END].values():
            for lsu in seqs[AnchorType.LSU_START].values():
                read, truth = build_read(ssu, start + "ACGT" * 6 + end, lsu)
                plus, minus = pyitsx.delimit([("p", read), ("m", revcomp(read))], db, mode=mode)
                assert bounds(plus) == bounds(minus) == truth
                assert not plus.chimeric and not minus.chimeric

    @pytest.mark.parametrize("mode", list(SearchMode))
    @pytest.mark.parametrize("group", ["M", "T"])
    def test_published_ends(self, group, mode):
        """rRNA ends as annotated in GenBank, with random spacers."""
        ssu, s58, lsu, (start_shift, lsu_shift) = PUBLISHED[group]
        read, truth = build_read(ssu, s58, lsu)
        (r,) = pyitsx.delimit([("r", read)], ProfileDB.bundled(group), mode=mode)
        got = bounds(r)
        assert got["SSU"] == truth["SSU"]
        assert got["5.8S"] == (truth["5.8S"][0] + start_shift, truth["5.8S"][1])
        assert got["LSU"] == (truth["LSU"][0] + lsu_shift, truth["LSU"][1])

    def test_command_line(self, tmp_path):
        read, truth = build_read(*PUBLISHED["M"][:3])
        fasta, out = tmp_path / "in.fasta", tmp_path / "out.fasta"
        fasta.write_text(f">r\n{read}\n")
        main(["extract", "-i", str(fasta), "-o", str(out), "--profiles", "bundled",
              "--organism", "M", "--region", "ITS1"])
        assert out.read_text().split("\n")[1] == read[truth["ITS1"][0] - 1:truth["ITS1"][1]]


class TestInsertionInsideAnchor:
    """An insertion splits one gene end into two hits; the junction is in the outer piece."""
    INSERT = "GTAAGTTAAATAAATTATAATTTTTTATAAATTAG"

    @pytest.mark.parametrize("flip", [False, True])
    @pytest.mark.parametrize("mode", list(SearchMode))
    def test_ssu_end(self, db, mode, flip):
        read = YEAST[:60 - 19] + self.INSERT + YEAST[60 - 19:]
        (r,) = pyitsx.delimit([("r", revcomp(read) if flip else read)], db, mode=mode)
        n = len(self.INSERT)
        assert bounds(r) == {k: (a + n if a > 1 else 1, b + n) for k, (a, b) in TRUTH.items()}
        assert not r.chimeric

    def hit(self, env_from, env_to, score, strand=Strand.PLUS, anchor=AnchorType.SSU_END):
        return AnchorHit(anchor_type=anchor, profile_name="p", strand=strand, env_from=env_from,
                         env_to=env_to, score=score, evalue=1e-9)

    def test_a_distant_piece_is_not_joined(self):
        hits = [self.hit(1, 45, 30.0), self.hit(180, 200, 15.0)]
        assert _join_split_hits(hits, [(20, 1, 25), (0, 180, 200)]) == hits

    def test_a_weak_piece_is_not_joined(self):
        hits = [self.hit(1, 45, 30.0), self.hit(40, 60, 5.0)]
        assert _join_split_hits(hits, [(20, 1, 25), (0, 40, 60)]) == hits

    @pytest.mark.parametrize("strand, anchor, far, near, extents, joined", [
        (Strand.PLUS, AnchorType.SSU_END, (1, 45), (50, 70), [(20, 1, 25), (0, 50, 70)], (1, 70)),
        (Strand.MINUS, AnchorType.SSU_END, (100, 56), (50, 30), [(20, 100, 76), (0, 50, 30)], (100, 30)),
        (Strand.PLUS, AnchorType.LSU_START, (56, 100), (30, 50), [(20, 76, 100), (0, 30, 50)], (30, 100)),
        (Strand.MINUS, AnchorType.LSU_START, (45, 1), (70, 50), [(20, 25, 1), (0, 70, 50)], (70, 1)),
    ])
    def test_joined_on_both_strands_and_sides(self, strand, anchor, far, near, extents, joined):
        hits = [self.hit(*far, 30.0, strand, anchor), self.hit(*near, 15.0, strand, anchor)]
        out = _join_split_hits(hits, extents)
        assert (out[0].env_from, out[0].env_to) == joined
        assert out[1] == hits[1]


class TestChimeraGeometry:
    def test_deletion_in_58s_is_not_a_chimera(self, db):
        """Wide 5.8S anchors overlap when 5.8S is short; that is not 'out of order'."""
        (r,) = pyitsx.delimit([("r", YEAST[:421] + S58[:52] + S58[82:] + YEAST[579:])], db)
        assert not r.chimeric
        assert bounds(r)["ITS1"] == (61, 421)
        assert bounds(r)["ITS2"] == (580 - 30, 811 - 30)

    def test_joined_copies(self, db):
        (r,) = pyitsx.delimit([("r", YEAST + YEAST)], db)
        assert r.chimeric

    def test_opposite_strand_copy(self, db):
        (r,) = pyitsx.delimit([("r", YEAST + revcomp(YEAST[421:]))], db)
        assert r.chimeric


def test_random_sequence_is_not_detected(db):
    rng = random.Random(1)
    reads = [(f"r{i}", "".join(rng.sample(YEAST, len(YEAST)))) for i in range(50)]
    assert all(r.chain is None for r in pyitsx.delimit(reads, db))


class TestCli:
    @pytest.fixture
    def fasta(self, tmp_path):
        path = tmp_path / "in.fasta"
        path.write_text("".join(f">r{i}\n{YEAST if i % 2 else revcomp(YEAST)}\n" for i in range(6)))
        return path

    def run(self, *args):
        main(list(map(str, args)))

    def test_extract(self, fasta, tmp_path):
        out = tmp_path / "out.fasta"
        self.run("extract", "-i", fasta, "-o", out, "--profiles", "bundled", "--region", "ITS2")
        seqs = [s for s in out.read_text().split("\n") if s and s[0] != ">"]
        assert seqs == [YEAST[579:811]] * 6

    def test_parallel_matches_single(self, fasta, tmp_path):
        a, b = tmp_path / "a.tsv", tmp_path / "b.tsv"
        self.run("delimit", "-i", fasta, "-o", a, "--profiles", "bundled")
        self.run("delimit", "-i", fasta, "-o", b, "--profiles", "bundled", "--cpus", 2)
        assert a.read_text() == b.read_text() != ""

    def test_itsx_is_still_the_default(self):
        assert parse_args(["delimit", "-i", "x"]).profiles == "itsx"

    @pytest.mark.parametrize("args", [
        ["delimit", "-i", "x", "--profiles", "bundled", "--hmm-dir", "d"],
        ["score", "-i", "x", "--profiles", "bundled"],
    ])
    def test_conflicting_options(self, args, capsys):
        with pytest.raises(SystemExit):
            parse_args(args)
        assert "bundled" in capsys.readouterr().err
