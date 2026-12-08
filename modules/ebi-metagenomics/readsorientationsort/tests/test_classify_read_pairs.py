"""Unit tests for orientation decisions and original-identifier handling."""

import csv
import gzip
import io
import itertools
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

script_dir = Path(__file__).resolve().parents[1] / "resources" / "usr" / "bin"
sys.path.insert(0, str(script_dir))

from classify_read_pairs import (  # noqa: E402
    choose_pair,
    classify,
    hit_coverage,
    pair_calls,
    read_name,
)


def hit(number=1, mate=1, strand="+", score=20, inclusion="!"):
    return f"{number}/{mate} - model - hmm 1 4 1 4 {strand} no 1 0.5 0.0 {score} 1e-8 {inclusion} -\n"


class DecisionTests(unittest.TestCase):
    def test_all_call_combinations(self):
        expected = {
            ("+", "-"): ("A", "both_mates"),
            ("-", "+"): ("B", "both_mates"),
            ("+", "no_hit"): ("A", "one_mate_inferred"),
            ("no_hit", "-"): ("A", "one_mate_inferred"),
            ("-", "no_hit"): ("B", "one_mate_inferred"),
            ("no_hit", "+"): ("B", "one_mate_inferred"),
        }
        for policy, first, second in itertools.product(
            ("both", "either"), ("+", "-", "tie", "no_hit"), ("+", "-", "tie", "no_hit")
        ):
            with self.subTest(policy=policy, first=first, second=second):
                result = choose_pair(first, second, policy)
                if "tie" in (first, second):
                    self.assertEqual(result, ("rejected", "tied_orientation"))
                elif first == second:
                    reason = "no_hits" if first == "no_hit" else "same_strand_conflict"
                    self.assertEqual(result, ("rejected", reason))
                elif policy == "both" and "no_hit" in (first, second):
                    self.assertEqual(result, ("rejected", "one_mate_no_hit"))
                else:
                    self.assertEqual(result, expected[first, second])

    def test_maximum_across_models_and_inclusion(self):
        rows = (
            hit(score=30)
            + hit(strand="-", score=40)
            + hit(score=50, inclusion="?")
            + hit(mate=2, score=60)
        )
        self.assertEqual(list(pair_calls(io.StringIO(rows))), [(1, "-", "+")])

    def test_ties_negative_scores_and_no_hits(self):
        rows = (
            hit(score=-4)
            + hit(strand="-", score=-4)
            + hit(mate=2, inclusion="?")
            + hit(number=4, score=-3)
        )
        self.assertEqual(
            list(pair_calls(io.StringIO(rows))),
            [(1, "tie", "no_hit"), (4, "+", "no_hit")],
        )
        self.assertEqual(list(pair_calls(io.StringIO("# comment\n\n"))), [])

    def test_malformed_hits_fail(self):
        rows = [
            "short row\n",
            hit(strand="?"),
            hit(inclusion="x"),
            hit(score="nan"),
            hit(score="inf"),
            hit(score="bad"),
            hit(number=0),
            hit(mate=3),
            hit().replace("1/1", "read1"),
            hit(2) + hit(1),
        ]
        for row in rows:
            with self.subTest(row=row), self.assertRaises(ValueError):
                list(pair_calls(io.StringIO(row)))

    def test_original_names(self):
        self.assertEqual(read_name("ERR123.987/1 description", 1), "ERR123.987")
        self.assertEqual(read_name("instrument:read 2:N:0:ACTG", 2), "instrument:read")
        for header, mate in [("", 1), ("/1", 1), ("read/2", 1), ("read 2:N:0:ACTG", 1)]:
            with self.subTest(header=header), self.assertRaises(ValueError):
                read_name(header, mate)


class ClassificationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.args = SimpleNamespace(
            sample="test",
            pair_policy="both",
            outdir=self.root,
            r1_names=self.root / "R1.names",
            r2_names=self.root / "R2.names",
            hits=self.root / "hits.tbl",
        )
        self.args.r1_names.write_text(
            "1/1 original.987/1 note\n2/1 original.987/1 repeated\n3/1 rejected/1 note\n"
        )
        self.args.r2_names.write_text(
            "1/2 original.987/2 note\n2/2 original.987/2 repeated\n3/2 rejected/2 note\n"
        )
        self.args.hits.write_text(
            hit(1, 1, "-") + hit(1, 2, "+") + hit(2, 1, "+") + hit(2, 2, "-")
        )

    def test_duplicate_original_ids_remain_distinct_pairs(self):
        classify(self.args)
        self.assertEqual((self.root / "A.ids").read_text(), "2\n")
        self.assertEqual((self.root / "B.ids").read_text(), "1\n")
        self.assertEqual((self.root / "rejected.ids").read_text(), "3\n")
        with gzip.open(self.root / "test.pair_decisions.tsv.gz", "rt") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(
            [row["output_id"] for row in rows], ["original.987", "original.987", ""]
        )
        self.assertEqual(rows[0]["original_r2_header"], "@original.987/2 note")
        with (self.root / "test.orientation_sort.tsv").open() as handle:
            summary = next(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(summary["retained_pairs"], "2")
        self.assertEqual(summary["rejected_pairs"], "1")

    def test_mismatched_mates(self):
        self.args.r2_names.write_text(
            self.args.r2_names.read_text().replace("original.987", "other")
        )
        with self.assertRaisesRegex(ValueError, "names disagree"):
            classify(self.args)

    def test_different_lengths(self):
        self.args.r2_names.write_text("1/2 original.987/2 note\n")
        with self.assertRaisesRegex(ValueError, "different lengths"):
            classify(self.args)

    def test_numbered_headers_must_match_position_and_mate(self):
        self.args.r1_names.write_text(
            self.args.r1_names.read_text().replace("1/1 original", "2/1 original", 1)
        )
        with self.assertRaisesRegex(ValueError, "numbered read header"):
            classify(self.args)

    def test_unknown_hit_target(self):
        self.args.hits.write_text(self.args.hits.read_text() + hit(4))
        with self.assertRaisesRegex(ValueError, "exceeds input pair count"):
            classify(self.args)

    def test_zero_retained(self):
        self.args.hits.write_text("")
        classify(self.args)
        row = self.summary()
        self.assertEqual(row["classification"], "not_mixed")
        self.assertEqual(row["override_reason"], "insufficient_hits")
        self.assertEqual(row["passthrough_pairs"], "3")
        self.assertEqual(row["retained_pairs"], "3")
        self.assertEqual(row["rejected_pairs"], "0")
        self.assertEqual(row["r1_hit_pct"], "0.000")
        with gzip.open(self.root / "test.pair_decisions.tsv.gz", "rt") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertTrue(all(row["group"] == "passthrough" for row in rows))
        self.assertTrue(all(row["reason"] == "insufficient_hits" for row in rows))
        self.assertTrue(all(row["output_id"] == "" for row in rows))

    def test_empty_input(self):
        for path in (self.args.r1_names, self.args.r2_names, self.args.hits):
            path.write_text("")
        with self.assertRaisesRegex(ValueError, "R1 input is empty"):
            classify(self.args)

    def summary(self):
        with (self.root / "test.orientation_sort.tsv").open() as handle:
            return next(csv.DictReader(handle, delimiter="\t"))

    def test_below_and_exactly_50_percent(self):
        for mate, path in ((1, self.args.r1_names), (2, self.args.r2_names)):
            path.write_text(
                "".join(f"{n}/{mate} read{n}/{mate}\n" for n in range(1, 5))
            )
        for count, expected in ((1, "not_mixed"), (2, "mixed"), (3, "mixed")):
            with self.subTest(r1_reads_with_hits=count):
                # All R2 reads hit; only the number of R1 hits controls bypass.
                rows = "".join(
                    (hit(n, 1, "+") if n <= count else "") + hit(n, 2, "-")
                    for n in range(1, 5)
                )
                self.args.hits.write_text(rows)
                classify(self.args)
                row = self.summary()
                self.assertEqual(row["r1_reads_with_hits"], str(count))
                self.assertEqual(row["r1_reads"], "4")
                self.assertEqual(row["r1_hit_pct"], f"{25 * count:.3f}")
                self.assertEqual(row["classification"], expected)
                self.assertEqual(row["initial_classification"], "mixed")
                if count == 1:
                    self.assertEqual(row["forward_file"], "test.original_1.fastq.gz")
                    self.assertEqual(row["passthrough_pairs"], "4")
                else:
                    self.assertEqual(row["forward_file"], "test.forward_1.fastq.gz")
                    self.assertEqual(row["override_reason"], "none")

    def test_duplicate_hits_and_question_mark_hits_do_not_raise_coverage(self):
        self.args.hits.write_text(
            hit(1, 1) * 10 + hit(1, 2, "-") + hit(2, 1, inclusion="?")
        )
        self.assertEqual(hit_coverage(self.args), (3, 1))
        classify(self.args)
        self.assertEqual(self.summary()["classification"], "not_mixed")

    def test_tied_orientation_counts_as_a_hit(self):
        self.args.hits.write_text(
            hit(1, 1) + hit(1, 2, "-") + hit(2, 1, "+") + hit(2, 1, "-")
        )
        self.assertEqual(hit_coverage(self.args), (3, 2))
        classify(self.args)
        self.assertEqual(self.summary()["classification"], "mixed")
        self.assertEqual(self.summary()["tied_orientation"], "1")

    def test_high_coverage_with_no_usable_pairs_still_fails(self):
        self.args.hits.write_text(hit(1, 1) + hit(1, 2) + hit(2, 1))
        with self.assertRaisesRegex(ValueError, "No usable pairs"):
            classify(self.args)

    def test_low_coverage_does_not_bypass_pair_validation(self):
        self.args.hits.write_text("")
        self.args.r2_names.write_text(
            self.args.r2_names.read_text().replace("original.987", "other")
        )
        with self.assertRaisesRegex(ValueError, "names disagree"):
            classify(self.args)

    def test_r2_only_hits_do_not_count(self):
        self.args.hits.write_text(hit(1, 2) + hit(2, 2) + hit(3, 2))
        self.assertEqual(hit_coverage(self.args), (3, 0))
        classify(self.args)
        self.assertEqual(self.summary()["classification"], "not_mixed")
        self.assertEqual(self.summary()["r1_hit_pct"], "0.000")

    def test_r1_high_coverage_with_fewer_r2_hits_still_sorts(self):
        self.args.hits.write_text(hit(1, 1) + hit(1, 2, "-") + hit(2, 1) + hit(3, 1))
        classify(self.args)
        self.assertEqual(self.summary()["classification"], "mixed")
        self.assertEqual(self.summary()["r1_hit_pct"], "100.000")
        self.assertEqual(self.summary()["retained_pairs"], "1")


if __name__ == "__main__":
    unittest.main()
