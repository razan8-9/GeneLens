"""Restriction enzyme recognition sites and simple digest fragments."""

from __future__ import annotations

from dataclasses import dataclass

from .core import SequenceError, normalize_sequence


@dataclass(frozen=True)
class Enzyme:
    name: str
    recognition: str
    # Bases from the start of the recognition site to the cut on the top
    # strand: EcoRI G^AATTC -> 1, PstI CTGCA^G -> 5, SmaI CCC^GGG -> 3.
    cut_offset: int


# A small table of enzymes people actually reach for in teaching labs.
# Every recognition site below is palindromic, so scanning the forward
# strand finds sites on both strands. That is why there is no separate
# reverse-strand pass — and why adding a non-palindromic enzyme to this
# table would need one.
ENZYMES: dict[str, Enzyme] = {
    e.name: e
    for e in [
        Enzyme("EcoRI", "GAATTC", 1),
        Enzyme("BamHI", "GGATCC", 1),
        Enzyme("HindIII", "AAGCTT", 1),
        Enzyme("NotI", "GCGGCCGC", 2),
        Enzyme("XhoI", "CTCGAG", 1),
        Enzyme("PstI", "CTGCAG", 5),
        Enzyme("SalI", "GTCGAC", 1),
        Enzyme("KpnI", "GGTACC", 5),
        Enzyme("SacI", "GAGCTC", 5),
        Enzyme("SmaI", "CCCGGG", 3),
    ]
}


@dataclass(frozen=True)
class RestrictionSite:
    enzyme: str
    recognition: str
    position: int     # 1-based start of the recognition site
    cut_after: int    # cut falls between this base and the next (1-based)


def find_sites(seq: str, enzyme_names: list[str] | None = None) -> list[RestrictionSite]:
    """Find recognition sites, including overlapping ones.

    Unknown enzyme names raise an error listing what is available, rather
    than returning an empty result that looks like 'no sites'.
    """
    seq = normalize_sequence(seq)
    if enzyme_names is None:
        chosen = list(ENZYMES.values())
    else:
        chosen = []
        for name in enzyme_names:
            match = next((e for e in ENZYMES.values() if e.name.lower() == name.lower()), None)
            if match is None:
                raise SequenceError(
                    f"unknown enzyme {name!r}; available: {', '.join(sorted(ENZYMES))}"
                )
            chosen.append(match)

    sites: list[RestrictionSite] = []
    for enzyme in chosen:
        start = 0
        while True:
            idx = seq.find(enzyme.recognition, start)
            if idx == -1:
                break
            sites.append(RestrictionSite(
                enzyme.name, enzyme.recognition, idx + 1, idx + enzyme.cut_offset
            ))
            start = idx + 1  # step by one so overlapping sites are found
    sites.sort(key=lambda s: (s.position, s.enzyme))
    return sites


def digest_fragments(seq: str, enzyme_names: list[str] | None = None) -> list[int]:
    """Fragment lengths (bp) for a linear DNA cut at every site found.

    Sorted largest first, the way you would read them off a gel. Circular
    DNA (plasmids) is not modelled: a circle cut once gives one fragment
    the length of the whole molecule, this gives two pieces. The README
    says so plainly.
    """
    seq = normalize_sequence(seq)
    cuts = sorted({s.cut_after for s in find_sites(seq, enzyme_names)})
    bounds = [0, *cuts, len(seq)]
    fragments = [b - a for a, b in zip(bounds, bounds[1:]) if b > a]
    return sorted(fragments, reverse=True)
