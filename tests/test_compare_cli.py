import io
import json
import unittest
from contextlib import redirect_stderr, redirect_stdout

from genelens import SequenceError, compare_sequences
from genelens.cli import main
from genelens.sample import SAMPLE_SEQUENCE, SAMPLE_VARIANT


class TestCompare(unittest.TestCase):
    def test_identical(self):
        result = compare_sequences("ACGTACGT", "ACGTACGT")
        self.assertEqual(result.identity_percent, 100.0)
        self.assertEqual(result.differences, [])

    def test_substitution(self):
        result = compare_sequences("ACGTACGT", "ACGTTCGT")
        self.assertEqual(len(result.differences), 1)
        diff = result.differences[0]
        self.assertEqual((diff.kind, diff.ref_position, diff.ref_bases, diff.query_bases),
                         ("substitution", 5, "A", "T"))

    def test_insertion_is_one_event_not_a_cascade(self):
        result = compare_sequences("ATGGCTAAATTTGGC", "ATGGCTCCAAATTTGGC")
        kinds = [d.kind for d in result.differences]
        self.assertEqual(kinds, ["insertion"])
        self.assertEqual(result.differences[0].query_bases, "CC")
        self.assertEqual(result.differences[0].ref_position, 6)

    def test_deletion_grouped(self):
        result = compare_sequences("ACGTACGTACGT", "ACGTACGT")
        self.assertEqual([d.kind for d in result.differences], ["deletion"])
        self.assertEqual(len(result.differences[0].ref_bases), 4)

    def test_sample_variant(self):
        result = compare_sequences(SAMPLE_SEQUENCE, SAMPLE_VARIANT)
        self.assertEqual([d.kind for d in result.differences],
                         ["substitution", "insertion"])

    def test_too_long_refused(self):
        with self.assertRaisesRegex(SequenceError, "limited to"):
            compare_sequences("A" * 2001, "A" * 10)


def run_cli(argv):
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        code = main(argv)
    return code, out.getvalue(), err.getvalue()


class TestCli(unittest.TestCase):
    def test_analyze_sample(self):
        code, out, _ = run_cli(["analyze", "--sample"])
        self.assertEqual(code, 0)
        self.assertIn("GC:", out)

    def test_analyze_json(self):
        code, out, _ = run_cli(["analyze", "--sequence", "ACGTACGT", "--json"])
        self.assertEqual(code, 0)
        self.assertEqual(json.loads(out)[0]["length"], 8)

    def test_orf_digest_primer_compare_sample(self):
        for argv in (["orf", "--sample", "--min-length", "30"],
                     ["digest", "--sample"],
                     ["primer", "--sample"],
                     ["compare", "--sample"]):
            code, out, _ = run_cli(argv)
            self.assertEqual(code, 0, argv)
            self.assertTrue(out.strip(), argv)

    def test_bad_sequence_exits_2_with_message(self):
        code, _, err = run_cli(["analyze", "--sequence", "ACGX"])
        self.assertEqual(code, 2)
        self.assertIn("invalid base", err)

    def test_missing_input_exits_2(self):
        code, _, err = run_cli(["analyze"])
        self.assertEqual(code, 2)
        self.assertIn("--sample", err)


if __name__ == "__main__":
    unittest.main()
