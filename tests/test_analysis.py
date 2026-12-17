import unittest

from genelens import (
    SequenceError, check_primer, digest_fragments, find_orfs, find_sites,
    melting_temperatures,
)
from genelens.sample import SAMPLE_SEQUENCE


class TestOrfs(unittest.TestCase):
    def test_forward_orf(self):
        orfs = find_orfs("CCCATGGCTAAATTTTAACCC", min_length_nt=12)
        self.assertEqual(len(orfs), 1)
        orf = orfs[0]
        self.assertEqual((orf.strand, orf.frame, orf.start, orf.end), ("+", 0, 4, 18))
        self.assertEqual(orf.protein, "MAKF")
        self.assertEqual(orf.stop_codon, "TAA")

    def test_reverse_strand_orf_coordinates_map_to_forward(self):
        # Reverse complement of ATGGCTTAA is TTAAGCCAT.
        orfs = find_orfs("GGGTTAAGCCATGGG", min_length_nt=9)
        rev = [o for o in orfs if o.strand == "-"]
        self.assertEqual(len(rev), 1)
        self.assertEqual((rev[0].start, rev[0].end, rev[0].protein), (4, 12, "MA"))

    def test_min_length_filters(self):
        self.assertEqual(find_orfs("ATGGCTTAA", min_length_nt=90), [])
        self.assertEqual(len(find_orfs("ATGGCTTAA", min_length_nt=9)), 1)

    def test_nested_starts_report_longest_only(self):
        orfs = find_orfs("ATGATGGCTTAA", min_length_nt=9)
        self.assertEqual(len(orfs), 1)
        self.assertEqual(orfs[0].start, 1)

    def test_no_stop_no_orf(self):
        self.assertEqual(find_orfs("ATGGCTGCT", min_length_nt=6), [])

    def test_sample_orf(self):
        orfs = find_orfs(SAMPLE_SEQUENCE, min_length_nt=30)
        self.assertEqual(len(orfs), 1)
        self.assertEqual(orfs[0].protein, "MAKFGHEFGT")

    def test_min_length_too_small(self):
        with self.assertRaises(SequenceError):
            find_orfs("ATGGCTTAA", min_length_nt=3)


class TestEnzymes(unittest.TestCase):
    def test_ecori_position_and_cut(self):
        sites = find_sites("TTTGAATTCTTT", ["EcoRI"])
        self.assertEqual(len(sites), 1)
        self.assertEqual((sites[0].position, sites[0].cut_after), (4, 4))

    def test_case_insensitive_enzyme_name(self):
        self.assertEqual(len(find_sites("GAATTC", ["ecori"])), 1)

    def test_unknown_enzyme_is_an_error_not_empty(self):
        with self.assertRaisesRegex(SequenceError, "unknown enzyme"):
            find_sites("ACGT", ["NopeI"])

    def test_sample_has_all_ten_enzymes(self):
        names = {s.enzyme for s in find_sites(SAMPLE_SEQUENCE)}
        self.assertEqual(len(names), 10)

    def test_digest_fragments_sum_to_length(self):
        fragments = digest_fragments(SAMPLE_SEQUENCE)
        self.assertEqual(sum(fragments), len(SAMPLE_SEQUENCE))
        self.assertEqual(fragments, sorted(fragments, reverse=True))

    def test_no_sites_one_fragment(self):
        self.assertEqual(digest_fragments("ACACACAC", ["EcoRI"]), [8])


class TestPrimer(unittest.TestCase):
    def test_wallace_rule(self):
        # 10 nt, 5 AT + 5 GC -> 2*5 + 4*5 = 30
        self.assertEqual(melting_temperatures("ACGTACGTAC")["wallace"], 30.0)

    def test_short_primer_recommends_wallace(self):
        report = check_primer("ACGTACGTACGT")  # 12 nt
        self.assertIn("Wallace", report.tm_method)
        self.assertEqual(report.tm_recommended, report.tm_wallace)

    def test_long_primer_recommends_salt_adjusted(self):
        report = check_primer("CCATGAATTCGGTACCTAAG")
        self.assertIn("salt-adjusted", report.tm_method)
        self.assertEqual(report.warnings, [])

    def test_salt_raises_tm(self):
        low = melting_temperatures("CCATGAATTCGGTACCTAAG", sodium_mm=10)
        high = melting_temperatures("CCATGAATTCGGTACCTAAG", sodium_mm=200)
        self.assertLess(low["salt_adjusted"], high["salt_adjusted"])

    def test_warnings_for_bad_primer(self):
        report = check_primer("AAAAAAAAAAAAAAAAAAAA")
        text = " ".join(report.warnings)
        self.assertIn("GC content", text)
        self.assertIn("homopolymer", text)
        self.assertIn("3' end", text)

    def test_self_complement_detected(self):
        # Contains GAATTC, whose reverse complement is itself.
        report = check_primer("ACGTGAATTCACGTACGTAC")
        self.assertGreaterEqual(report.longest_self_complement, 6)

    def test_n_rejected_and_too_short_rejected(self):
        with self.assertRaises(SequenceError):
            check_primer("ACGTNACGTACGTACGTACG")
        with self.assertRaises(SequenceError):
            check_primer("ACGT")


if __name__ == "__main__":
    unittest.main()
