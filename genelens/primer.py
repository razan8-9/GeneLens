"""Primer sanity checks and melting-temperature estimates.

Three Tm formulas are reported side by side because they disagree, and
pretending one number is exact would be misleading:

* Wallace rule — 2*(A+T) + 4*(G+C). A rule of thumb for very short oligos.
* Basic formula — 64.9 + 41*(#G+#C - 16.4)/length, common for primers
  longer than ~13 nt.
* Salt-adjusted — 81.5 + 0.41*(%GC) - 675/length + 16.6*log10[Na+],
  which at least admits salt concentration matters.

None of these is a nearest-neighbour thermodynamic model, so treat the
numbers as estimates for comparing primers, not as measurements. The
recommended value is Wallace below 14 nt and salt-adjusted otherwise.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field

from .core import SequenceError, gc_content, normalize_sequence, reverse_complement


@dataclass(frozen=True)
class PrimerReport:
    sequence: str
    length: int
    gc_percent: float
    tm_wallace: float
    tm_basic: float
    tm_salt_adjusted: float
    tm_recommended: float
    tm_method: str
    gc_clamp_3prime: int        # G/C count in the last 5 bases
    longest_homopolymer: int
    longest_self_complement: int  # longest reverse-complement stem found
    warnings: list[str] = field(default_factory=list)


def melting_temperatures(seq: str, sodium_mm: float = 50.0) -> dict[str, float]:
    seq = normalize_sequence(seq, allow_n=False)
    if sodium_mm <= 0:
        raise SequenceError("sodium concentration must be positive (mM)")
    at = seq.count("A") + seq.count("T")
    gc = seq.count("G") + seq.count("C")
    length = len(seq)
    return {
        "wallace": 2.0 * at + 4.0 * gc,
        "basic": 64.9 + 41.0 * (gc - 16.4) / length,
        "salt_adjusted": (
            81.5 + 0.41 * gc_content(seq) - 675.0 / length
            + 16.6 * math.log10(sodium_mm / 1000.0)
        ),
    }


def _longest_self_complement(seq: str) -> int:
    """Longest substring whose reverse complement also occurs, non-overlapping.

    This is a crude hairpin/self-dimer smell test, not a folding model: it
    ignores loop size, mismatches and stacking energy. A stem of 4+ is
    worth a second look with a proper tool before ordering the primer.
    Primers are short, so the O(n^3) scan is fine.
    """
    best = 0
    n = len(seq)
    for k in range(3, n // 2 + 1):
        found = False
        for i in range(n - k + 1):
            rc = reverse_complement(seq[i:i + k])
            j = seq.find(rc)
            while j != -1:
                if j + k <= i or j >= i + k:  # non-overlapping occurrence
                    found = True
                    break
                j = seq.find(rc, j + 1)
            if found:
                break
        if found:
            best = k
    return best


def check_primer(seq: str, sodium_mm: float = 50.0) -> PrimerReport:
    """Check one primer. N is rejected: a primer with an unknown base is a
    design error, not something to average over."""
    seq = normalize_sequence(seq, allow_n=False)
    if len(seq) < 8:
        raise SequenceError("primer is shorter than 8 bases; that is not a usable primer")
    tms = melting_temperatures(seq, sodium_mm)
    if len(seq) < 14:
        recommended, method = tms["wallace"], "Wallace rule (short oligo)"
    else:
        recommended, method = tms["salt_adjusted"], f"salt-adjusted ({sodium_mm:g} mM Na+)"

    gc = gc_content(seq)
    clamp = sum(1 for b in seq[-5:] if b in "GC")
    homopolymer = max(len(m.group()) for m in re.finditer(r"(.)\1*", seq))
    stem = _longest_self_complement(seq)

    warnings: list[str] = []
    if not 18 <= len(seq) <= 25:
        warnings.append(f"length {len(seq)} nt is outside the usual 18-25 nt range")
    if not 40.0 <= gc <= 60.0:
        warnings.append(f"GC content {gc:.1f}% is outside the usual 40-60% range")
    if seq[-1] not in "GC":
        warnings.append("no G/C at the 3' end (weak GC clamp)")
    if clamp > 3:
        warnings.append(f"{clamp} G/C in the last 5 bases; a very strong 3' clamp can misprime")
    if homopolymer >= 4:
        warnings.append(f"homopolymer run of {homopolymer} identical bases")
    if stem >= 4:
        warnings.append(
            f"self-complementary stem of {stem} bp found; check hairpin/dimer risk "
            "with a folding tool before ordering"
        )

    return PrimerReport(
        sequence=seq, length=len(seq), gc_percent=gc,
        tm_wallace=tms["wallace"], tm_basic=tms["basic"],
        tm_salt_adjusted=tms["salt_adjusted"], tm_recommended=recommended,
        tm_method=method, gc_clamp_3prime=clamp,
        longest_homopolymer=homopolymer, longest_self_complement=stem,
        warnings=warnings,
    )
