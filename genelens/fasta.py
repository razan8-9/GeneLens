"""FASTA parsing with errors that say where the problem is."""

from __future__ import annotations

from dataclasses import dataclass

from .core import SequenceError, normalize_sequence


@dataclass(frozen=True)
class FastaRecord:
    id: str
    description: str
    sequence: str

    @property
    def length(self) -> int:
        return len(self.sequence)


def parse_fasta(text: str) -> list[FastaRecord]:
    """Parse multi-record FASTA text.

    Sequence lines may wrap and contain spaces; blank lines are ignored.
    Errors are explicit: sequence before the first header, a header with no
    sequence, an empty file, or an invalid base (named with its record).
    Duplicate ids are allowed — files in the wild have them, and rejecting
    the whole file over it would not help anyone.
    """
    if text is None or not text.strip():
        raise SequenceError("FASTA input is empty")

    records: list[FastaRecord] = []
    header: str | None = None
    chunks: list[str] = []

    def finish() -> None:
        if header is None:
            return
        raw = "".join(chunks)
        if not raw.strip():
            raise SequenceError(f"record {header.split()[0]!r} has a header but no sequence")
        parts = header.split(None, 1)
        try:
            sequence = normalize_sequence(raw)
        except SequenceError as exc:
            raise SequenceError(f"in record {parts[0]!r}: {exc}") from exc
        records.append(FastaRecord(parts[0], parts[1] if len(parts) > 1 else "", sequence))

    for lineno, line in enumerate(text.splitlines(), start=1):
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith(">"):
            finish()
            header = stripped[1:].strip()
            if not header:
                raise SequenceError(f"line {lineno}: FASTA header '>' with no id")
            chunks = []
        elif header is None:
            raise SequenceError(
                f"line {lineno}: sequence data before the first '>' header"
            )
        else:
            chunks.append(stripped)
    finish()

    if not records:
        raise SequenceError("no FASTA records found")
    return records
