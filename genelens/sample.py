"""Built-in sample so every command works before you have a file handy.

It is a made-up teaching sequence, not taken from any organism: it carries
an EcoRI site, a short ORF (ATG ... TAA), and several other restriction
sites so each subcommand has something to show.
"""

SAMPLE_NAME = "sample_teaching_sequence"
SAMPLE_SEQUENCE = (
    "GAATTC"                      # EcoRI
    "ATGGCTAAATTTGGCCATGAATTCGGTACCTAA"  # ORF: M A K F G H E F G T *
    "GGATCC"                      # BamHI
    "AAGCTT"                      # HindIII
    "GCGGCCGC"                    # NotI
    "CTCGAG"                      # XhoI
    "CTGCAG"                      # PstI
    "GTCGAC"                      # SalI
    "GGTACC"                      # KpnI
    "GAGCTC"                      # SacI
    "CCCGGG"                      # SmaI
)
# Same sample with one substitution and a 2 bp insertion, for `compare --sample`.
SAMPLE_VARIANT = SAMPLE_SEQUENCE[:12] + "C" + SAMPLE_SEQUENCE[13:30] + "TT" + SAMPLE_SEQUENCE[30:]
SAMPLE_PRIMER = "CCATGAATTCGGTACCTAAG"  # 20 nt taken from inside the sample
SAMPLE_FASTA = f">{SAMPLE_NAME} made-up teaching sequence\n{SAMPLE_SEQUENCE}\n"
