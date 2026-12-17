# GeneLens

![GeneLens app preview](preview/app-preview.svg)

I have a degree in biotechnology and I write software, mostly games in
Unity/C#. GeneLens is where those two meet: a small DNA sequence analysis
toolkit in pure Python (standard library only), with a command-line
interface and a static web demo. I built it because the basic questions I
used to answer with a patchwork of websites — what's the GC content, where
are the reading frames, where does EcoRI cut, is this primer reasonable,
what changed between these two sequences — deserve one tool I can read,
test, and trust to tell me when my input is wrong.

> **Disclaimer:** GeneLens is an educational / research-learning tool. It
> is not a clinical or diagnostic tool, and nothing it outputs should be
> used for medical decisions.

## What it does

- **FASTA parsing** — multi-record files, wrapped lines, and errors that
  name the record and position instead of a traceback.
- **Basic analysis** — length, base composition, GC content, reverse
  complement, transcription (DNA → RNA), translation with the standard
  genetic code.
- **ORF finding** — all six reading frames, minimum length filter, protein
  sequence for each ORF.
- **Restriction digest** — sites and cut positions for 10 common enzymes
  (EcoRI, BamHI, HindIII, NotI, XhoI, PstI, SalI, KpnI, SacI, SmaI), plus
  fragment sizes for linear DNA.
- **Primer checks** — three melting-temperature estimates side by side,
  GC clamp, length/GC/homopolymer warnings, and a simple self-complement
  scan that flags possible hairpin/dimer trouble.
- **Sequence comparison** — Needleman–Wunsch global alignment, reporting
  substitutions, insertions and deletions as grouped events with
  positions, plus percent identity.

## Run it

No dependencies; Python 3.10 or newer. Every command has a `--sample`
flag with a built-in teaching sequence, so you can try it before you have
a file handy:

```bash
python3 -m genelens analyze --sample
python3 -m genelens orf --sample --min-length 30
python3 -m genelens digest --sample
python3 -m genelens primer --sample
python3 -m genelens compare --sample
```

With your own data:

```bash
python3 -m genelens analyze --fasta data/sample.fasta
python3 -m genelens analyze --sequence ATGGCTAAATTTGGCCATGAATTCGGTACCTAA
python3 -m genelens digest --fasta my_gene.fasta --enzymes EcoRI,BamHI
python3 -m genelens primer CCATGAATTCGGTACCTAAG --sodium 50
python3 -m genelens compare --ref ATGGCTAAATTTGGC --query ATGGCTCCAAATTTGGC
```

Add `--json` to any subcommand for machine-readable output.

**Web demo:** open `web/index.html` in a browser (no server needed). Paste
a raw sequence or FASTA, or use the sample it loads with. It mirrors the
core analysis in JavaScript — GC, composition, reverse complement, RNA,
protein, ORFs, restriction sites — and runs entirely in the page. Primer
checks and comparison are CLI-only for now.

**Tests:**

```bash
python3 -m unittest discover
```

## Decisions I made, and why

- **N is allowed, U is not.** Real reads contain N (unknown base), so I
  keep it and say what each function does with it: GC% excludes N from the
  denominator, codons containing N translate to X. RNA input (U) is
  rejected with a hint instead of converted silently, because quietly
  treating RNA as DNA changes what the output means. Primers reject N
  outright — a primer with an unknown base is a design error.
- **One ORF per stop codon.** When several ATGs precede the same stop, I
  report the longest ORF ending there instead of every nested variant.
  That's a reporting choice, not biology. ORFs that run off the end of the
  sequence without a stop codon are not reported; I'd rather say nothing
  than invent an ending.
- **Three Tm formulas, shown together.** Wallace, the basic formula, and a
  salt-adjusted formula disagree with each other, and showing all three is
  more honest than one confident number. The tool recommends Wallace for
  oligos under 14 nt and the salt-adjusted value otherwise. None of them
  is a nearest-neighbour thermodynamic model.
- **Global alignment for comparison.** A position-by-position diff turns
  one inserted base into hundreds of false substitutions, so `compare`
  aligns first (Needleman–Wunsch, match +1 / mismatch −1 / gap −2) and
  then reports grouped insertions and deletions. The scoring scheme is a
  choice, and for ambiguous repeats a different scheme can place an indel
  differently.
- **Standard library only.** Nothing here needs a dependency, and a tool
  with no install step is a tool people actually run. The one exception is
  `tools/make_preview.py`, which uses Pillow if it's available to render
  PNG/GIF previews; the SVG preview needs nothing.

## Where it stands / limits

- Comparison is capped at 2,000 bp per sequence. The alignment table is
  O(n·m), so this is for genes and amplicons, not genomes, and it assumes
  the two sequences are related end to end — it is not a local-alignment
  search like BLAST.
- The enzyme table is 10 enzymes, all with palindromic recognition sites
  (which is why scanning one strand is enough). Adding a non-palindromic
  enzyme would need a reverse-strand pass. Fragment sizes assume linear
  DNA; circular plasmids aren't modelled.
- The primer hairpin check is a smell test — longest reverse-complement
  stem, ignoring loop size and stacking energy. It can tell you to look
  closer with a proper folding tool; it can't clear a primer.
- Translation uses the standard genetic code only. Mitochondrial and
  other variant codes aren't supported yet.
- The sample sequence is made up for teaching. It contains an ORF and a
  site for every enzyme in the table, which is exactly why it isn't from
  a real organism.

## Layout

```
genelens/   core.py fasta.py orf.py enzymes.py primer.py compare.py cli.py
tests/      unittest suite (parsing, analysis, comparison, CLI)
web/        static demo: index.html, app.js, style.css
data/       sample.fasta
tools/      make_preview.py — regenerates preview/ from the sample
preview/    app-preview.svg
```

## License

MIT — see [LICENSE](LICENSE).
