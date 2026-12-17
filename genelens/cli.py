"""Command-line interface: python3 -m genelens <subcommand> ...

Every subcommand accepts --sample so it can be tried with no input file.
Errors print one clear line to stderr and exit 2, instead of a traceback.
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import asdict
from pathlib import Path

from .compare import compare_sequences
from .core import SequenceError, base_composition, normalize_sequence, reverse_complement, transcribe, translate
from .enzymes import digest_fragments, find_sites
from .fasta import FastaRecord, parse_fasta
from .orf import find_orfs
from .primer import check_primer
from .sample import SAMPLE_FASTA, SAMPLE_PRIMER, SAMPLE_SEQUENCE, SAMPLE_VARIANT

DISCLAIMER = "GeneLens is an educational/research-learning tool, not a clinical or diagnostic one."


def _records(args) -> list[FastaRecord]:
    if getattr(args, "sample", False):
        return parse_fasta(SAMPLE_FASTA)
    if getattr(args, "fasta", None):
        return parse_fasta(Path(args.fasta).read_text(encoding="utf-8"))
    if getattr(args, "sequence", None):
        return [FastaRecord("input", "", normalize_sequence(args.sequence))]
    raise SequenceError("give one of --sample, --fasta FILE or --sequence SEQ")


def _add_input(parser: argparse.ArgumentParser) -> None:
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--sample", action="store_true", help="use the built-in sample sequence")
    group.add_argument("--fasta", metavar="FILE", help="FASTA file (multi-record ok)")
    group.add_argument("--sequence", metavar="SEQ", help="raw DNA sequence")
    parser.add_argument("--json", action="store_true", help="machine-readable JSON output")


def _emit(args, payload, text_lines: list[str]) -> None:
    if getattr(args, "json", False):
        print(json.dumps(payload, indent=2))
    else:
        print("\n".join(text_lines))


def cmd_analyze(args) -> int:
    payload, lines = [], []
    for record in _records(args):
        comp = base_composition(record.sequence)
        payload.append({
            "id": record.id, "description": record.description,
            "length": comp.length, "counts": comp.counts,
            "percents": {k: round(v, 2) for k, v in comp.percents.items()},
            "gc_percent": round(comp.gc_percent, 2), "n_count": comp.n_count,
            "reverse_complement": reverse_complement(record.sequence),
            "rna": transcribe(record.sequence),
            "protein_frame0": translate(record.sequence),
        })
        lines += [
            f">{record.id} {record.description}".rstrip(),
            f"length: {comp.length} bp   GC: {comp.gc_percent:.1f}%   N: {comp.n_count}",
            "composition: " + "  ".join(
                f"{b} {comp.counts[b]} ({comp.percents[b]:.1f}%)" for b in "ACGTN"
            ),
            f"reverse complement: {reverse_complement(record.sequence)}",
            f"RNA (transcribed):  {transcribe(record.sequence)}",
            f"protein (frame 0):  {translate(record.sequence)}",
            "",
        ]
    _emit(args, payload, lines)
    return 0


def cmd_orf(args) -> int:
    payload, lines = [], []
    for record in _records(args):
        orfs = find_orfs(record.sequence, min_length_nt=args.min_length)
        payload.append({"id": record.id, "orfs": [asdict(o) for o in orfs]})
        lines.append(f">{record.id}: {len(orfs)} ORF(s) >= {args.min_length} nt")
        for orf in orfs:
            lines.append(
                f"  {orf.strand} frame {orf.frame}  {orf.start}-{orf.end}  "
                f"{orf.length_nt} nt  stop {orf.stop_codon}  protein {orf.protein}"
            )
    _emit(args, payload, lines)
    return 0


def cmd_digest(args) -> int:
    enzymes = [e.strip() for e in args.enzymes.split(",")] if args.enzymes else None
    payload, lines = [], []
    for record in _records(args):
        sites = find_sites(record.sequence, enzymes)
        fragments = digest_fragments(record.sequence, enzymes)
        payload.append({"id": record.id, "sites": [asdict(s) for s in sites],
                        "fragments_bp": fragments})
        lines.append(f">{record.id}: {len(sites)} site(s)")
        for site in sites:
            lines.append(
                f"  {site.enzyme:<8} {site.recognition} at {site.position} "
                f"(cut after base {site.cut_after})"
            )
        lines.append(f"  fragments (linear DNA, bp): {fragments}")
    _emit(args, payload, lines)
    return 0


def cmd_primer(args) -> int:
    sequence = SAMPLE_PRIMER if args.sample else args.sequence
    if not sequence:
        raise SequenceError("give a primer sequence or --sample")
    report = check_primer(sequence, sodium_mm=args.sodium)
    lines = [
        f"primer: {report.sequence}",
        f"length: {report.length} nt   GC: {report.gc_percent:.1f}%   "
        f"3' GC clamp (last 5): {report.gc_clamp_3prime}",
        f"Tm Wallace: {report.tm_wallace:.1f} C   basic: {report.tm_basic:.1f} C   "
        f"salt-adjusted: {report.tm_salt_adjusted:.1f} C",
        f"Tm to use: {report.tm_recommended:.1f} C ({report.tm_method}) — an estimate, "
        "not a nearest-neighbour calculation",
    ]
    lines += [f"warning: {w}" for w in report.warnings] or ["no warnings"]
    _emit(args, asdict(report), lines)
    return 0


def _one_sequence(sample: bool, fasta: str | None, sequence: str | None, sample_seq: str, label: str) -> str:
    if sample:
        return sample_seq
    if fasta:
        records = parse_fasta(Path(fasta).read_text(encoding="utf-8"))
        if len(records) != 1:
            raise SequenceError(f"{label} FASTA must contain exactly one record, found {len(records)}")
        return records[0].sequence
    if sequence:
        return normalize_sequence(sequence)
    raise SequenceError(f"give {label} via --{label}, --{label}-fasta, or --sample")


def cmd_compare(args) -> int:
    ref = _one_sequence(args.sample, args.ref_fasta, args.ref, SAMPLE_SEQUENCE, "ref")
    query = _one_sequence(args.sample, args.query_fasta, args.query, SAMPLE_VARIANT, "query")
    result = compare_sequences(ref, query)
    lines = [
        f"reference: {result.ref_length} bp   query: {result.query_length} bp",
        f"identity: {result.identity_percent:.1f}% "
        f"({result.matches}/{result.alignment_length} aligned columns)",
    ]
    if args.sample:
        lines.append("(sample vs. sample variant: 1 substitution + a 2 bp insertion were introduced)")
    if not result.differences:
        lines.append("no differences")
    for diff in result.differences:
        if diff.kind == "substitution":
            lines.append(f"  substitution at ref {diff.ref_position}: {diff.ref_bases} -> {diff.query_bases}")
        elif diff.kind == "insertion":
            lines.append(f"  insertion of {diff.query_bases} after ref position {diff.ref_position}")
        else:
            lines.append(f"  deletion of {diff.ref_bases} at ref position {diff.ref_position}")
    lines += ["", result.aligned_ref, result.aligned_query]
    _emit(args, asdict(result), lines)
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="genelens",
        description=f"DNA sequence analysis toolkit. {DISCLAIMER}",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("analyze", help="length, GC, composition, rev-comp, RNA, protein")
    _add_input(p); p.set_defaults(func=cmd_analyze)

    p = sub.add_parser("orf", help="find open reading frames in all 6 frames")
    _add_input(p)
    p.add_argument("--min-length", type=int, default=90,
                   help="minimum ORF length in nt, stop codon included (default 90; try 30 for the sample)")
    p.set_defaults(func=cmd_orf)

    p = sub.add_parser("digest", help="restriction sites and fragment sizes")
    _add_input(p)
    p.add_argument("--enzymes", metavar="LIST",
                   help="comma-separated enzyme names (default: all 10 in the table)")
    p.set_defaults(func=cmd_digest)

    p = sub.add_parser("primer", help="primer Tm estimates and sanity checks")
    p.add_argument("sequence", nargs="?", help="primer sequence (DNA)")
    p.add_argument("--sample", action="store_true", help="use the built-in sample primer")
    p.add_argument("--sodium", type=float, default=50.0, help="Na+ concentration in mM (default 50)")
    p.add_argument("--json", action="store_true", help="machine-readable JSON output")
    p.set_defaults(func=cmd_primer)

    p = sub.add_parser("compare", help="align two sequences and list differences")
    p.add_argument("--ref", metavar="SEQ", help="reference sequence")
    p.add_argument("--query", metavar="SEQ", help="query sequence")
    p.add_argument("--ref-fasta", metavar="FILE")
    p.add_argument("--query-fasta", metavar="FILE")
    p.add_argument("--sample", action="store_true", help="compare the sample with its variant")
    p.add_argument("--json", action="store_true", help="machine-readable JSON output")
    p.set_defaults(func=cmd_compare)
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        return args.func(args)
    except (SequenceError, OSError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
