"""GeneLens — a small DNA sequence analysis toolkit.

Educational / research-learning tool. Not for clinical or diagnostic use.
"""

from .compare import Comparison, Difference, compare_sequences
from .core import (
    CODON_TABLE,
    Composition,
    SequenceError,
    base_composition,
    gc_content,
    normalize_sequence,
    reverse_complement,
    transcribe,
    translate,
)
from .enzymes import ENZYMES, RestrictionSite, digest_fragments, find_sites
from .fasta import FastaRecord, parse_fasta
from .orf import Orf, find_orfs
from .primer import PrimerReport, check_primer, melting_temperatures

__version__ = "0.1.0"
__all__ = [
    "CODON_TABLE", "ENZYMES", "Comparison", "Composition", "Difference",
    "FastaRecord", "Orf", "PrimerReport", "RestrictionSite", "SequenceError",
    "base_composition", "check_primer", "compare_sequences", "digest_fragments",
    "find_orfs", "find_sites", "gc_content", "melting_temperatures",
    "normalize_sequence", "parse_fasta", "reverse_complement", "transcribe",
    "translate",
]
