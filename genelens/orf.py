"""Open reading frame (ORF) finding across all six reading frames."""

from __future__ import annotations

from dataclasses import dataclass

from .core import START_CODON, STOP_CODONS, SequenceError, normalize_sequence, reverse_complement, translate


@dataclass(frozen=True)
class Orf:
    strand: str        # '+' or '-'
    frame: int         # 0, 1 or 2, relative to the strand being read
    start: int         # 1-based, inclusive, on the forward sequence
    end: int           # 1-based, inclusive, on the forward sequence (stop codon included)
    length_nt: int     # includes the stop codon
    protein: str       # translated, stop codon excluded
    stop_codon: str


def find_orfs(seq: str, min_length_nt: int = 90) -> list[Orf]:
    """Find ORFs in all six frames.

    An ORF here is ATG ... stop (TAA/TAG/TGA) in frame. Two choices worth
    knowing:

    * One ORF per stop codon: when several ATGs precede the same stop, the
      earliest is used, so you get the longest ORF ending at that stop
      instead of a pile of nested duplicates. That is a reporting choice,
      not biology — real genes do not always start at the first ATG.
    * ORFs that run off the end of the sequence without a stop are not
      reported. A partial ORF at a contig edge is real in genomics, but
      guessing where it ends would invent data.

    min_length_nt counts the stop codon. Results are sorted by start
    position, then strand, then frame.
    """
    seq = normalize_sequence(seq)
    if min_length_nt < 6:
        raise SequenceError("min_length_nt must be at least 6 (ATG + stop)")
    n = len(seq)
    orfs: list[Orf] = []

    for strand, strand_seq in (("+", seq), ("-", reverse_complement(seq))):
        for frame in range(3):
            first_start: int | None = None  # 0-based index on strand_seq
            for i in range(frame, n - 2, 3):
                codon = strand_seq[i:i + 3]
                if codon == START_CODON and first_start is None:
                    first_start = i
                elif codon in STOP_CODONS:
                    if first_start is not None:
                        length = i + 3 - first_start
                        if length >= min_length_nt:
                            protein = translate(strand_seq[first_start:i])
                            if strand == "+":
                                start, end = first_start + 1, i + 3
                            else:
                                # Map strand coordinates back to forward.
                                start, end = n - (i + 3) + 1, n - first_start
                            orfs.append(Orf(strand, frame, start, end, length, protein, codon))
                    first_start = None
    orfs.sort(key=lambda o: (o.start, o.strand, o.frame))
    return orfs
