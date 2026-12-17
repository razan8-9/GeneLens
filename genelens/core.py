"""Core sequence operations: validation, composition, transcription, translation.

Sequences are DNA over the alphabet A, C, G, T plus N for an unknown base.
N is kept rather than rejected because real reads contain it, but every
function documents what it does with N instead of silently guessing.
"""

from __future__ import annotations

from dataclasses import dataclass

VALID_BASES = frozenset("ACGTN")
_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")

# Standard genetic code. Built from the compact NCBI ordering so the table
# can be checked at a glance: bases in T, C, A, G order for each position.
_BASE_ORDER = "TCAG"
_AMINO_ACIDS = (
    "FFLLSSSSYY**CC*W"  # T..
    "LLLLPPPPHHQQRRRR"  # C..
    "IIIMTTTTNNKKSSRR"  # A..
    "VVVVAAAADDEEGGGG"  # G..
)
CODON_TABLE: dict[str, str] = {}
_i = 0
for _a in _BASE_ORDER:
    for _b in _BASE_ORDER:
        for _c in _BASE_ORDER:
            CODON_TABLE[_a + _b + _c] = _AMINO_ACIDS[_i]
            _i += 1

START_CODON = "ATG"
STOP_CODONS = frozenset({"TAA", "TAG", "TGA"})


class SequenceError(ValueError):
    """Raised when a sequence cannot be parsed or analysed as given."""


def normalize_sequence(raw: str, *, allow_n: bool = True) -> str:
    """Upper-case a sequence and strip whitespace, validating every base.

    Raises SequenceError naming the offending character and its 1-based
    position in the cleaned sequence, so a bad paste is easy to find.
    RNA input (U) is rejected with a hint rather than converted silently:
    mixing up DNA and RNA changes what transcription/translation mean.
    """
    if raw is None:
        raise SequenceError("no sequence provided")
    cleaned = "".join(raw.split()).upper()
    if not cleaned:
        raise SequenceError("sequence is empty")
    allowed = VALID_BASES if allow_n else frozenset("ACGT")
    for pos, base in enumerate(cleaned, start=1):
        if base not in allowed:
            hint = " (U is RNA; this tool takes DNA — replace U with T if that is what you meant)" if base == "U" else ""
            raise SequenceError(f"invalid base {base!r} at position {pos}{hint}")
    return cleaned


@dataclass(frozen=True)
class Composition:
    length: int
    counts: dict[str, int]          # A, C, G, T, N
    percents: dict[str, float]      # share of total length, 0-100
    gc_percent: float               # GC over ACGT only; N excluded (see below)
    n_count: int


def base_composition(seq: str) -> Composition:
    """Count bases. GC% is computed over A/C/G/T only.

    Counting N in the denominator would drag GC% down for a reason that has
    nothing to do with GC, so N is reported separately instead. If the
    sequence is all N, GC% is 0.0 and n_count == length says why.
    """
    seq = normalize_sequence(seq)
    counts = {base: seq.count(base) for base in "ACGTN"}
    percents = {base: 100.0 * counts[base] / len(seq) for base in counts}
    acgt = len(seq) - counts["N"]
    gc = 100.0 * (counts["G"] + counts["C"]) / acgt if acgt else 0.0
    return Composition(len(seq), counts, percents, gc, counts["N"])


def gc_content(seq: str) -> float:
    """GC percentage (0-100) over A/C/G/T; N bases are excluded."""
    return base_composition(seq).gc_percent


def reverse_complement(seq: str) -> str:
    seq = normalize_sequence(seq)
    return seq.translate(_COMPLEMENT)[::-1]


def transcribe(seq: str) -> str:
    """DNA coding strand -> RNA (T becomes U). N stays N."""
    return normalize_sequence(seq).replace("T", "U")


def translate(seq: str, frame: int = 0, to_stop: bool = False) -> str:
    """Translate in one reading frame (0, 1 or 2) with the standard code.

    A trailing partial codon is ignored. Codons containing N translate to
    X (unknown amino acid) rather than being dropped, so positions in the
    protein still line up with positions in the DNA. Stop codons are '*'
    unless to_stop=True, which ends translation before the first stop.
    """
    seq = normalize_sequence(seq)
    if frame not in (0, 1, 2):
        raise SequenceError(f"frame must be 0, 1 or 2, got {frame!r}")
    protein = []
    for i in range(frame, len(seq) - 2, 3):
        codon = seq[i:i + 3]
        aa = CODON_TABLE.get(codon, "X")
        if aa == "*" and to_stop:
            break
        protein.append(aa)
    return "".join(protein)
