"""Compare two sequences with a global (Needleman-Wunsch) alignment.

Why global alignment instead of a position-by-position diff: one inserted
base shifts everything after it, and a naive diff then reports hundreds of
false substitutions. Needleman-Wunsch lines the sequences up first, so an
insertion is reported as one insertion.

Tradeoffs, honestly: the scoring scheme (match/mismatch/gap) is a choice,
not a fact, and a different scheme can give a different alignment for
ambiguous cases. The DP table is O(n*m) in time and memory, so this is for
genes and amplicons, not genomes — inputs over MAX_LENGTH are refused with
a clear message instead of hanging. It also assumes the two sequences are
related end to end; for finding a short sequence inside a long one you want
local alignment (Smith-Waterman / BLAST), which this does not do.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from .core import SequenceError, normalize_sequence

MAX_LENGTH = 2000


@dataclass(frozen=True)
class Difference:
    kind: str            # 'substitution' | 'insertion' | 'deletion'
    ref_position: int    # 1-based in reference; for insertions, base before the insert (0 = at start)
    query_position: int  # 1-based in query; for deletions, base before the deletion
    ref_bases: str       # '' for insertions
    query_bases: str     # '' for deletions


@dataclass(frozen=True)
class Comparison:
    ref_length: int
    query_length: int
    aligned_ref: str
    aligned_query: str
    matches: int
    alignment_length: int
    identity_percent: float
    differences: list[Difference] = field(default_factory=list)


def compare_sequences(
    ref: str, query: str, *, match: int = 1, mismatch: int = -1, gap: int = -2
) -> Comparison:
    ref = normalize_sequence(ref)
    query = normalize_sequence(query)
    if len(ref) > MAX_LENGTH or len(query) > MAX_LENGTH:
        raise SequenceError(
            f"sequences are limited to {MAX_LENGTH} bp for alignment "
            f"(got {len(ref)} and {len(query)}); this tool aligns genes, not genomes"
        )

    n, m = len(ref), len(query)
    # score[i][j] = best score aligning ref[:i] with query[:j]
    score = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        score[i][0] = i * gap
    for j in range(1, m + 1):
        score[0][j] = j * gap
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            diag = score[i - 1][j - 1] + (match if ref[i - 1] == query[j - 1] else mismatch)
            score[i][j] = max(diag, score[i - 1][j] + gap, score[i][j - 1] + gap)

    # Traceback. Ties prefer diagonal, then deletion, then insertion, so the
    # result is deterministic for a given input and scoring scheme.
    aligned_ref, aligned_query = [], []
    i, j = n, m
    while i > 0 or j > 0:
        if i > 0 and j > 0 and score[i][j] == score[i - 1][j - 1] + (
            match if ref[i - 1] == query[j - 1] else mismatch
        ):
            aligned_ref.append(ref[i - 1]); aligned_query.append(query[j - 1]); i -= 1; j -= 1
        elif i > 0 and score[i][j] == score[i - 1][j] + gap:
            aligned_ref.append(ref[i - 1]); aligned_query.append("-"); i -= 1
        else:
            aligned_ref.append("-"); aligned_query.append(query[j - 1]); j -= 1
    aligned_ref_s = "".join(reversed(aligned_ref))
    aligned_query_s = "".join(reversed(aligned_query))

    differences: list[Difference] = []
    matches = 0
    ref_pos = query_pos = 0
    k = 0
    while k < len(aligned_ref_s):
        a, b = aligned_ref_s[k], aligned_query_s[k]
        if a == b:
            matches += 1; ref_pos += 1; query_pos += 1; k += 1
        elif a != "-" and b != "-":
            differences.append(Difference("substitution", ref_pos + 1, query_pos + 1, a, b))
            ref_pos += 1; query_pos += 1; k += 1
        elif a == "-":  # insertion in query; group consecutive inserted bases
            start_ref, start_query = ref_pos, query_pos
            bases = []
            while k < len(aligned_ref_s) and aligned_ref_s[k] == "-":
                bases.append(aligned_query_s[k]); query_pos += 1; k += 1
            differences.append(Difference("insertion", start_ref, start_query + 1, "", "".join(bases)))
        else:  # deletion from ref; group consecutive deleted bases
            start_ref, start_query = ref_pos, query_pos
            bases = []
            while k < len(aligned_ref_s) and aligned_query_s[k] == "-":
                bases.append(aligned_ref_s[k]); ref_pos += 1; k += 1
            differences.append(Difference("deletion", start_ref + 1, start_query, "".join(bases), ""))

    length = len(aligned_ref_s)
    return Comparison(
        ref_length=n, query_length=m,
        aligned_ref=aligned_ref_s, aligned_query=aligned_query_s,
        matches=matches, alignment_length=length,
        identity_percent=100.0 * matches / length if length else 100.0,
        differences=differences,
    )
