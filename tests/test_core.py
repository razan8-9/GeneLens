import unittest

from genelens import (
    SequenceError, base_composition, gc_content, normalize_sequence,
    parse_fasta, reverse_complement, transcribe, translate,
)


class TestNormalize(unittest.TestCase):
    def test_lowercase_and_whitespace(self):
        self.assertEqual(normalize_sequence(" ac gt\nAC "), "ACGTAC")

    def test_invalid_base_names_position(self):
        with self.assertRaisesRegex(SequenceError, "invalid base 'X' at position 3"):
            normalize_sequence("ACXT")

    def test_rna_rejected_with_hint(self):
        with self.assertRaisesRegex(SequenceError, "U is RNA"):
            normalize_sequence("ACGU")

    def test_empty_rejected(self):
        with self.assertRaises(SequenceError):
            normalize_sequence("   ")

    def test_n_can_be_disallowed(self):
        with self.assertRaises(SequenceError):
            normalize_sequence("ACN", allow_n=False)


class TestFasta(unittest.TestCase):
    def test_multi_record_wrapped_lines(self):
        records = parse_fasta(">a first gene\nACGT\nACGT\n\n>b\nTTTT\n")
        self.assertEqual([r.id for r in records], ["a", "b"])
        self.assertEqual(records[0].description, "first gene")
        self.assertEqual(records[0].sequence, "ACGTACGT")
        self.assertEqual(records[1].length, 4)

    def test_sequence_before_header(self):
        with self.assertRaisesRegex(SequenceError, "before the first"):
            parse_fasta("ACGT\n>a\nACGT\n")

    def test_header_without_sequence(self):
        with self.assertRaisesRegex(SequenceError, "no sequence"):
            parse_fasta(">a\n>b\nACGT\n")

    def test_empty_input(self):
        with self.assertRaises(SequenceError):
            parse_fasta("")

    def test_invalid_base_names_record(self):
        with self.assertRaisesRegex(SequenceError, "in record 'bad'"):
            parse_fasta(">bad\nACGX\n")


class TestComposition(unittest.TestCase):
    def test_gc_content(self):
        self.assertAlmostEqual(gc_content("ACGT"), 50.0)
        self.assertAlmostEqual(gc_content("GGCC"), 100.0)
        self.assertAlmostEqual(gc_content("AATT"), 0.0)

    def test_gc_excludes_n_from_denominator(self):
        comp = base_composition("GCNN")
        self.assertAlmostEqual(comp.gc_percent, 100.0)
        self.assertEqual(comp.n_count, 2)
        self.assertEqual(comp.counts["G"], 1)

    def test_all_n_gc_is_zero(self):
        self.assertEqual(gc_content("NNN"), 0.0)


class TestTransforms(unittest.TestCase):
    def test_reverse_complement(self):
        self.assertEqual(reverse_complement("ACGTN"), "NACGT")
        seq = "ATGGCTAAATTT"
        self.assertEqual(reverse_complement(reverse_complement(seq)), seq)

    def test_transcribe(self):
        self.assertEqual(transcribe("ACGT"), "ACGU")

    def test_translate_start_and_stop(self):
        self.assertEqual(translate("ATGGCTTAA"), "MA*")
        self.assertEqual(translate("ATGGCTTAA", to_stop=True), "MA")

    def test_translate_frames_and_partial_codon(self):
        self.assertEqual(translate("AATGGCT", frame=1), "MA")
        self.assertEqual(translate("ATGGC"), "M")  # trailing partial ignored

    def test_translate_n_codon_is_x(self):
        self.assertEqual(translate("ATGNNNTAA"), "MX*")

    def test_translate_bad_frame(self):
        with self.assertRaises(SequenceError):
            translate("ATG", frame=3)


if __name__ == "__main__":
    unittest.main()
