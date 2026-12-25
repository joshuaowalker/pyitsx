import logging
import os
import shutil
from bisect import bisect_left
from collections import Counter, defaultdict
from dataclasses import replace
from pathlib import Path
from typing import Iterable, Optional, Sequence, Union

import pyhmmer
import pyhmmer.easel
import pyhmmer.hmmer
import pyhmmer.plan7

from pyitsx.constants import AnchorType, Organism, SearchMode, Strand
from pyitsx.models import AnchorHit

logger = logging.getLogger(__name__)

WINDOW_LENGTH = 200
DEFAULT_BATCH_SIZE = 1
SHORTCIRCUIT_SCORE = 20.0
SHORTCIRCUIT_EVALUE = 1e-4
BUNDLED_BATCH_SIZE = 256
ANCHOR_SPAN = 45
MIN_TRIMMED_SPAN = 15
# FAST mode with bundled profiles: columns the alignment may stop short of the junction.
MAX_MISSING_EDGE = 5
# Longest insertion that may separate two pieces of one gene end, and the least score of the
# piece at the junction. Both apply to bundled profiles only.
MAX_INSERTION = 60
MIN_EDGE_SCORE = 10.0
# Fixed database size (Mb) for nhmmer E-value calculation.
# Normalizes E-values to per-sequence scale (~1 Kb) so detection
# sensitivity is independent of how many sequences are in the input.
_NHMMER_Z = 0.001

# Empirical profile ordering for fungi, derived from 103K macrofungi dataset.
# Profiles listed first produce confident hits (score >= 20) on the most
# sequences. Used to seed _profile_freq so the first batch gets near-optimal
# short-circuit behavior. Profiles absent from the loaded HMMs are ignored;
# profiles present in HMMs but not listed here start at priority 0.
_DEFAULT_PROFILE_ORDER: dict[str, dict[str, list[str]]] = {
    "F": {
        "SSU_END": [
            "1_SSU_Fungi_Ge_1_SSU_end_onea_long",
            "1_SSU_Fungi_Cr_1_SSU_end_long",
            "1_SSU_Fungi_Tu_1_SSU_end_four_long",
            "1_SSU_Fungi_Ge_1_SSU_end_oneb_long",
            "1_SSU_Fungi_Ca_1_SSU_end_long",
            "1_SSU_Fungi_Ge_1_SSU_end_threeh_long",
            "1_SSU_Fungi_Ge_1_SSU_end_five_long",
            "1_SSU_Fungi_Ge_1_SSU_end_zero_long",
            "1_SSU_Fungi_Ge_1_SSU_end_threej_long",
            "1_SSU_Fungi_Ge_1_SSU_end_nine_long",
        ],
        "S58_START": [
            "2_5.8_Fungi_Ge_58S_start_zero_long",
            "2_5.8_Fungi_Ge_58S_start_threed_long",
            "2_5.8_Fungi_Ca_58S_start_long",
            "2_5.8_Fungi_Ge_58S_start_two_long",
            "2_5.8_Fungi_Ge_58S_start_oned_long",
            "2_5.8_Tedersoo_58S_start_long_one",
        ],
        "S58_END": [
            "3_End_Fungi_Ge_58S_end_fourteenb_long",
            "3_End_Fungi_Ge_58S_end_thirtyfived_long",
            "3_End_Fungi_Ge_58S_end_oneg_long",
            "3_End_Fungi_Ge_58S_end_twentyc_long",
            "3_End_Fungi_Ge_58S_end_thirtythree_long",
            "3_End_Fungi_Ge_58S_end_thirtyfivea_long",
            "3_End_Fungi_Ge_58S_end_thirtyoneb_long",
            "3_End_Fungi_Ge_58S_end_foura_long",
            "3_End_Fungi_Ge_58S_end_thirtyfour_long",
            "3_End_Fungi_Ge_58S_end_thirtytwo_long",
            "3_End_Tedersoo_58S_end_long_ten",
            "3_End_Fungi_Ge_58S_end_threea_long",
            "3_End_Fungi_Ge_58S_end_oned_long",
            "3_End_Fungi_Ge_58S_end_thirtyfivec_long",
            "3_End_Fungi_Ge_58S_end_ninetythree_long",
            "3_End_Fungi_Ge_58S_end_twentysix_long",
            "3_End_Fungi_Ge_58S_end_seventyonea_long",
            "3_End_Fungi_Ge_58S_end_seventyoneb_long",
            "3_end_Calocera_58S_end_long_three",
            "3_End_Fungi_Ge_58S_end_sixtyfive_long",
            "3_End_Fungi_Ge_58S_end_fiftythree_long",
            "3_End_Fungi_Ge_58S_end_nineteen_long",
            "3_End_Fungi_Ge_58S_end_fiftyone_long",
            "3_End_Fungi_Ca_58S_end_one_long",
            "3_End_Fungi_Ge_58S_end_sixtyc_long",
            "3_end_Calocera_58S_end_long_two",
            "3_End_Fungi_Cr_58S_end_one_long",
        ],
        "LSU_START": [
            "4_LSU_Fungi_Ge_4_LSU_start_zeroe_long",
            "4_LSU_Fungi_Ge_4_LSU_start_fortythree_long",
            "4_LSU_Fungi_Ge_4_LSU_start_zerof_long",
            "4_LSU_Fungi_Ge_4_LSU_start_zeroq_long",
            "4_LSU_Fungi_Ge_4_LSU_start_zerok_long",
            "4_LSU_Fungi_Ge_4_LSU_start_sixteen_long",
            "4_LSU_Fungi_Ge_4_LSU_start_fortyfive_long",
            "4_LSU_Fungi_Ge_4_LSU_start_seventeen_long",
            "4_LSU_Fungi_Ge_4_LSU_start_zerog_long",
            "4_LSU_Fungi_Ge_4_LSU_start_zeroj_long",
            "4_LSU_Fungi_Ge_4_LSU_start_fortyfour_long",
            "4_LSU_Fungi_Ge_4_LSU_start_tena_long",
            "4_LSU_Fungi_Ge_4_LSU_start_nine_long",
            "4_LSU_Fungi_Ge_4_LSU_start_elevenc_long",
            "4_LSU_Fungi_Ge_4_LSU_start_zeroc_long",
            "4_LSU_Fungi_Ge_4_LSU_start_twentythreea_long",
            "4_LSU_Fungi_Ge_4_LSU_start_six_long",
            "4_LSU_Fungi_Ge_4_LSU_start_zerob_long",
            "4_LSU_Fungi_Ge_4_LSU_start_seven_long",
            "4_LSU_Fungi_Ge_4_LSU_start_two_long",
            "4_LSU_Fungi_Ge_4_LSU_start_twentyfive_long",
            "4_LSU_Fungi_Cr_4_LSU_start_two_long",
            "4_LSU_Fungi_Ca_4_LSU_start_three_long",
            "4_LSU_Fungi_Tu_4_LSU_start_fourteen_long",
        ],
    },
}

SequenceInput = Union[
    Path,
    pyhmmer.easel.DigitalSequenceBlock,
    Iterable[pyhmmer.easel.DigitalSequence],
    Sequence[str],
    Sequence[tuple[str, str]],
]


class ProfileDB:
    """Loaded HMM profiles for a single organism group.

    ProfileDB(...) loads ITSx's profiles from an ITSx installation.
    ProfileDB.bundled() loads the profiles that ship with pyitsx.
    """

    # True for the profiles that ship with pyitsx. FAST mode then also requires an
    # alignment to come close to the junction before it stops trying further profiles
    # for a sequence. That is cheap with a few profiles but not with ITSx's hundreds.
    _bundled = False

    def __init__(
        self,
        hmm_dir: Optional[Path] = None,
        organism: Union[Organism, str] = Organism.F,
    ):
        if isinstance(organism, str):
            organism = Organism.from_code(organism)
        if hmm_dir is None:
            hmm_dir = find_hmm_dir()
        hmm_path = Path(hmm_dir) / f"{organism.name}.hmm"
        if not hmm_path.exists():
            raise FileNotFoundError(f"HMM profile not found: {hmm_path}")
        self._hmms = _load_hmms(hmm_path)
        self._alphabet = pyhmmer.easel.Alphabet.dna()
        self.organism = organism
        self._profiles_by_anchor = _group_profiles(self._hmms)
        self._profile_freq: Counter = Counter()
        _seed_profile_freq(self._profile_freq, organism.name, self._hmms)
        logger.info(
            "Loaded %d profiles for organism %s from %s",
            len(self._hmms), organism, hmm_dir,
        )

    @classmethod
    def from_hmm_file(cls, hmm_path: Path) -> "ProfileDB":
        db = cls.__new__(cls)
        db._hmms = _load_hmms(hmm_path)
        db._alphabet = pyhmmer.easel.Alphabet.dna()
        db._profiles_by_anchor = _group_profiles(db._hmms)
        db._profile_freq = Counter()
        try:
            _seed_profile_freq(db._profile_freq, hmm_path.stem, db._hmms)
        except (ValueError, KeyError):
            pass
        try:
            db.organism = Organism.from_code(hmm_path.stem)
        except ValueError:
            db.organism = hmm_path.stem
        return db

    @classmethod
    def bundled(cls, organism: Union[Organism, str] = Organism.F) -> "ProfileDB":
        """Load the profiles that ship with pyitsx (no ITSx needed).

        They cover fungi (F, the default), animals (M), vascular plants (T), alveolates (A),
        green algae (G), diatoms (C) and oomycetes (O), and follow the same boundary convention
        as ITSx's profiles. Other groups raise FileNotFoundError.
        """
        if isinstance(organism, str):
            organism = Organism.from_code(organism)
        path = bundled_hmm_path(organism)
        if path is None:
            have = ", ".join(o.name for o in Organism if bundled_hmm_path(o))
            raise FileNotFoundError(
                f"pyitsx has no bundled profiles for organism group {organism.name} "
                f"({organism.value}), only for {have}; use ITSx's profiles for the others"
            )
        db = cls.from_hmm_file(path)
        db.organism = organism
        db._bundled = True
        return db

    @property
    def n_profiles(self) -> int:
        return len(self._hmms)

    def prepare(self, sequences: SequenceInput) -> pyhmmer.easel.DigitalSequenceBlock:
        """Normalize input sequences to a DigitalSequenceBlock.

        Accepts:
          - Path to a FASTA/FASTQ file
          - pyhmmer DigitalSequenceBlock (returned as-is)
          - Iterable of pyhmmer DigitalSequence
          - List of Bio.SeqRecord.SeqRecord
          - List of (name, sequence) string tuples
          - List of bare sequence strings (auto-named seq_0, seq_1, ...)
        """
        if isinstance(sequences, pyhmmer.easel.DigitalSequenceBlock):
            return sequences

        if isinstance(sequences, Path):
            return self._load_from_file(sequences)

        items = list(sequences)
        if not items:
            return pyhmmer.easel.DigitalSequenceBlock(self._alphabet)

        first = items[0]

        if isinstance(first, pyhmmer.easel.DigitalSequence):
            block = pyhmmer.easel.DigitalSequenceBlock(self._alphabet)
            for s in items:
                block.append(s)
            return block

        if isinstance(first, str):
            return self._from_strings(items)

        if isinstance(first, tuple):
            return self._from_tuples(items)

        # Try BioPython SeqRecord (duck-type to avoid hard import)
        if hasattr(first, "seq") and hasattr(first, "id"):
            return self._from_seqrecords(items)

        raise TypeError(
            f"Cannot prepare sequences from {type(first).__name__}. "
            "Expected Path, str, (name, seq) tuple, Bio.SeqRecord, "
            "or pyhmmer DigitalSequence."
        )

    def search(
        self,
        sequences: pyhmmer.easel.DigitalSequenceBlock,
        cpus: int = 1,
        batch_size: int = DEFAULT_BATCH_SIZE,
        mode: SearchMode = SearchMode.FAST,
    ) -> dict[str, list[AnchorHit]]:
        # In FAST mode, sequences with duplicate names share short-circuit
        # state: a hit on one satisfies the other, which may then miss its
        # best-matching profile.  Callers with non-unique IDs should use
        # SearchMode.BEST or deduplicate before searching.
        hits_by_seq: dict[str, list[AnchorHit]] = defaultdict(list)
        pieces: dict[str, list[tuple[int, int, int]]] = defaultdict(list)
        if self._bundled:
            # Results do not depend on the batch size here, so use an efficient one.
            batch_size = max(batch_size, BUNDLED_BATCH_SIZE)
        batches = _make_batches(sequences, max(batch_size, 1), self._alphabet)

        for anchor_type in AnchorType:
            profiles = self._profiles_by_anchor.get(anchor_type, [])
            if not profiles:
                continue
            if not self._bundled:
                profiles = sorted(
                    profiles,
                    key=lambda p: self._profile_freq.get(p.name, 0),
                    reverse=True,
                )
            for block in batches:
                satisfied: set[str] = set()
                n_seqs = len(block)
                for profile in profiles:
                    if mode == SearchMode.FAST and len(satisfied) >= n_seqs:
                        break
                    if mode == SearchMode.FAST and self._bundled and satisfied:
                        block = _without(block, satisfied, self._alphabet)
                        n_seqs = len(block)
                        satisfied = set()
                        if n_seqs == 0:
                            break
                    profile_name = profile.name
                    for top_hits in pyhmmer.hmmer.nhmmer(
                        [profile], block, cpus=cpus, window_length=WINDOW_LENGTH,
                        Z=_NHMMER_Z,
                    ):
                        for hit in top_hits:
                            if not hit.included:
                                continue
                            for domain in hit.domains:
                                env_from, env_to, missing = _extend_to_junction(
                                    domain, anchor_type, profile.M, hit.length
                                )
                                ah = AnchorHit(
                                    anchor_type=anchor_type,
                                    strand=Strand(domain.strand),
                                    env_from=env_from,
                                    env_to=env_to,
                                    score=domain.score,
                                    evalue=domain.i_evalue,
                                    profile_name=profile_name,
                                )
                                hits_by_seq[hit.name].append(ah)
                                if self._bundled:
                                    ali = domain.alignment
                                    pieces[hit.name].append((missing, ali.target_from, ali.target_to))
                                if (ah.score >= SHORTCIRCUIT_SCORE
                                        and ah.evalue <= SHORTCIRCUIT_EVALUE
                                        and (not self._bundled or missing <= MAX_MISSING_EDGE)):
                                    satisfied.add(hit.name)
                                    self._profile_freq[profile_name] += 1

        for name, extents in pieces.items():
            hits_by_seq[name] = _join_split_hits(hits_by_seq[name], extents)
        return {name: _trim_overlaps(hits) for name, hits in hits_by_seq.items()}

    def load_sequences(
        self, path: Path
    ) -> pyhmmer.easel.DigitalSequenceBlock:
        return self.prepare(path)

    def _load_from_file(self, path: Path) -> pyhmmer.easel.DigitalSequenceBlock:
        with pyhmmer.easel.SequenceFile(
            str(path), digital=True, alphabet=self._alphabet
        ) as sf:
            return sf.read_block()

    def _from_strings(
        self, sequences: list[str]
    ) -> pyhmmer.easel.DigitalSequenceBlock:
        block = pyhmmer.easel.DigitalSequenceBlock(self._alphabet)
        for i, seq in enumerate(sequences):
            ts = pyhmmer.easel.TextSequence(
                name=f"seq_{i}".encode(), sequence=seq
            )
            block.append(ts.digitize(self._alphabet))
        return block

    def _from_tuples(
        self, pairs: list[tuple[str, str]]
    ) -> pyhmmer.easel.DigitalSequenceBlock:
        block = pyhmmer.easel.DigitalSequenceBlock(self._alphabet)
        for name, seq in pairs:
            ts = pyhmmer.easel.TextSequence(
                name=name.encode(), sequence=seq
            )
            block.append(ts.digitize(self._alphabet))
        return block

    def _from_seqrecords(self, records: list) -> pyhmmer.easel.DigitalSequenceBlock:
        block = pyhmmer.easel.DigitalSequenceBlock(self._alphabet)
        for rec in records:
            ts = pyhmmer.easel.TextSequence(
                name=str(rec.id).encode(), sequence=str(rec.seq)
            )
            block.append(ts.digitize(self._alphabet))
        return block


def _extend_to_junction(
    domain: "pyhmmer.plan7.Domain",
    anchor_type: AnchorType,
    profile_length: int,
    seq_length: int,
) -> tuple[int, int, int]:
    """Envelope coordinates with the junction end moved to the profile's edge.

    Profiles end on the rRNA/spacer junctions, but an alignment stops short of the
    junction when the bases next to it do not match, and the envelope often does too.
    The unaligned profile columns are counted instead, assuming no gaps among them.

    Also returns how many profile columns the alignment stopped short of that edge.

    The junction is the last profile column for SSU_END and S58_END, and the first
    for S58_START and LSU_START. Coordinates follow pyhmmer: 1-based, and from > to
    on the minus strand.
    """
    ali = domain.alignment
    step = 1 if ali.target_from <= ali.target_to else -1
    env_from, env_to = domain.env_from, domain.env_to
    if anchor_type in (AnchorType.SSU_END, AnchorType.S58_END):
        missing = profile_length - ali.hmm_to
        env_to = ali.target_to + step * missing
        env_to = min(max(env_to, 1), seq_length)
    else:
        missing = ali.hmm_from - 1
        env_from = ali.target_from - step * missing
        env_from = min(max(env_from, 1), seq_length)
        if profile_length > ANCHOR_SPAN:
            # Report at most ANCHOR_SPAN bases, so that the two 5.8S anchors stay apart
            # (and in order) in a 5.8S with an internal deletion.
            limit = env_from + step * (ANCHOR_SPAN - 1)
            env_to = min(env_to, limit) if step == 1 else max(env_to, limit)
    return env_from, env_to, missing


def _join_split_hits(
    hits: list[AnchorHit], extents: list[tuple[int, int, int]]
) -> list[AnchorHit]:
    """Correct the junction of hits that an insertion cut short.

    An insertion in the rRNA can split a match in two. The piece far from the junction often
    scores best, but extending it to the profile's edge ignores the insertion. If another
    piece follows it and does reach the junction, take the junction from that piece.

    extents holds, for each hit, the profile columns missing at the junction and the
    alignment's start and end in the sequence.
    """
    out = []
    for h, (missing, a_from, a_to) in zip(hits, extents):
        if missing > MAX_MISSING_EDGE:
            step = 1 if h.strand == Strand.PLUS else -1
            gene_on_left = h.anchor_type in (AnchorType.SSU_END, AnchorType.S58_END)
            best = None
            for o, (o_missing, o_from, o_to) in zip(hits, extents):
                if (o.anchor_type != h.anchor_type or o.strand != h.strand
                        or o_missing > MAX_MISSING_EDGE or o.score < MIN_EDGE_SCORE):
                    continue
                gap = step * (o_from - a_to if gene_on_left else a_from - o_to) - 1
                if 0 <= gap <= missing + MAX_INSERTION and (best is None or o.score > best.score):
                    best = o
            if best is not None:
                h = replace(h, env_to=best.env_to) if gene_on_left else replace(h, env_from=best.env_from)
        out.append(h)
    return out


def _trim_overlaps(hits: list[AnchorHit]) -> list[AnchorHit]:
    """Shorten 5.8S anchors that overlap a neighbour they are otherwise in order with.

    In a sequence with a deletion in 5.8S, anchors that follow each other correctly can
    still overlap, which would read as anchors out of order. Only the side facing away
    from the junction is shortened, so junctions never move.
    """
    def span(h):
        # increasing 5'->3' on either strand
        return (h.env_from, h.env_to) if h.strand == Strand.PLUS else (-h.env_from, -h.env_to)

    # BEST mode can give hundreds of hits per sequence, so look neighbours up in sorted lists.
    upstream: dict[Strand, set] = defaultdict(set)  # (end, start) of SSU_END and S58_START
    lsu: dict[Strand, set] = defaultdict(set)  # (start, end) of LSU_START
    for h in hits:
        start, end = span(h)
        if h.anchor_type in (AnchorType.SSU_END, AnchorType.S58_START):
            upstream[h.strand].add((end, start))
        elif h.anchor_type == AnchorType.LSU_START:
            lsu[h.strand].add((start, end))
    upstream_sorted = {strand: sorted(spans) for strand, spans in upstream.items()}
    lsu_sorted = {strand: sorted(spans) for strand, spans in lsu.items()}

    out = []
    for h in hits:
        start, end = span(h)
        new_start, new_end = start, end
        if h.anchor_type == AnchorType.S58_END:
            # the last neighbour that starts before this anchor and ends inside it
            others = upstream_sorted.get(h.strand, [])
            for k in range(bisect_left(others, (end - MIN_TRIMMED_SPAN + 1,)) - 1, -1, -1):
                o_end, o_start = others[k]
                if o_end < start:
                    break
                if o_start < start:
                    new_start = o_end + 1
                    break
        elif h.anchor_type == AnchorType.S58_START:
            # the first LSU start that begins inside this anchor and ends after it
            others = lsu_sorted.get(h.strand, [])
            for k in range(bisect_left(others, (start + MIN_TRIMMED_SPAN,)), len(others)):
                o_start, o_end = others[k]
                if o_start > end:
                    break
                if o_end > end:
                    new_end = o_start - 1
                    break
        if (new_start, new_end) != (start, end):
            sign = 1 if h.strand == Strand.PLUS else -1
            h = replace(h, env_from=sign * new_start, env_to=sign * new_end)
        out.append(h)
    return out


def bundled_hmm_path(organism: Organism = Organism.F) -> Optional[Path]:
    """Path of the profile file that ships with pyitsx, or None if there is none."""
    path = Path(__file__).parent / "data" / f"{organism.name}.hmm"
    return path if path.exists() else None


def _parse_anchor_type(profile_name: str) -> Optional[AnchorType]:
    prefix = profile_name.split("_")[0]
    try:
        return AnchorType(int(prefix))
    except (ValueError, KeyError):
        return None


def _group_profiles(
    hmms: list[pyhmmer.plan7.HMM],
) -> dict[AnchorType, list[pyhmmer.plan7.HMM]]:
    groups: dict[AnchorType, list[pyhmmer.plan7.HMM]] = defaultdict(list)
    for hmm in hmms:
        anchor_type = _parse_anchor_type(hmm.name)
        if anchor_type is not None:
            groups[anchor_type].append(hmm)
    return dict(groups)


def _make_batches(
    sequences: pyhmmer.easel.DigitalSequenceBlock,
    batch_size: int,
    alphabet: pyhmmer.easel.Alphabet,
) -> list[pyhmmer.easel.DigitalSequenceBlock]:
    batches = []
    block = pyhmmer.easel.DigitalSequenceBlock(alphabet)
    for s in sequences:
        block.append(s)
        if len(block) >= batch_size:
            batches.append(block)
            block = pyhmmer.easel.DigitalSequenceBlock(alphabet)
    if len(block) > 0:
        batches.append(block)
    return batches


def _without(
    block: pyhmmer.easel.DigitalSequenceBlock,
    names: set[str],
    alphabet: pyhmmer.easel.Alphabet,
) -> pyhmmer.easel.DigitalSequenceBlock:
    return pyhmmer.easel.DigitalSequenceBlock(alphabet, [s for s in block if s.name not in names])


def _seed_profile_freq(
    freq: Counter,
    organism_code: str,
    hmms: list[pyhmmer.plan7.HMM],
) -> None:
    """Seed profile frequency counter from empirical ordering.

    Assigns decreasing synthetic counts so profiles sort in the
    recommended order for short-circuit. Only profiles actually present
    in the loaded HMMs are seeded; unknown names are silently skipped.
    """
    ordering = _DEFAULT_PROFILE_ORDER.get(organism_code)
    if ordering is None:
        return
    loaded_names = {hmm.name for hmm in hmms}
    for anchor_names in ordering.values():
        n = len(anchor_names)
        for i, name in enumerate(anchor_names):
            if name in loaded_names:
                freq[name] = n - i


def is_available(
    organism: Union[Organism, str] = Organism.F,
    hmm_dir: Optional[Path] = None,
) -> bool:
    """Check whether pyitsx can run for the given organism group.

    Returns True if the HMM directory is locatable and contains profiles
    for the requested organism. Returns False on any failure, including an
    empty profile file.
    """
    try:
        if isinstance(organism, str):
            organism = Organism.from_code(organism)
        if hmm_dir is None:
            hmm_dir = find_hmm_dir()
        hmm_path = Path(hmm_dir) / f"{organism.name}.hmm"
        return hmm_path.exists() and not _is_empty(hmm_path)
    except (FileNotFoundError, ValueError):
        return False


def find_hmm_dir() -> Path:
    """Auto-detect the ITSx HMM profile directory.

    Search order:
      1. PYITSX_HMM_DIR environment variable
      2. ITSx_db/HMMs/ alongside the ITSx executable on PATH
    """
    env_dir = os.environ.get("PYITSX_HMM_DIR")
    if env_dir:
        p = Path(env_dir)
        if p.is_dir():
            return p
        raise FileNotFoundError(
            f"PYITSX_HMM_DIR is set to {env_dir} but directory does not exist"
        )

    itsx_bin = shutil.which("ITSx")
    if itsx_bin:
        candidate = Path(itsx_bin).resolve().parent / "ITSx_db" / "HMMs"
        if candidate.is_dir():
            return candidate

    raise FileNotFoundError(
        "Cannot find ITSx HMM profiles. Either pass hmm_dir explicitly, "
        "set PYITSX_HMM_DIR, or install ITSx so it is on PATH. For fungi you can "
        "use the profiles that ship with pyitsx instead: --profiles bundled on the "
        "command line, or ProfileDB.bundled() in Python."
    )


def _is_empty(hmm_path: Path) -> bool:
    return hmm_path.stat().st_size == 0


def _load_hmms(hmm_path: Path) -> list[pyhmmer.plan7.HMM]:
    # ITSx 1.1.3 ships a zero-byte N.hmm (Microsporidia). Raise rather than
    # load no profiles: every sequence would come back undetected, and callers
    # that discard undetected reads would silently lose all of them.
    if _is_empty(hmm_path):
        raise FileNotFoundError(
            f"No HMM profiles for this organism group: {hmm_path} is empty"
        )
    with pyhmmer.plan7.HMMFile(str(hmm_path)) as f:
        return list(f)
