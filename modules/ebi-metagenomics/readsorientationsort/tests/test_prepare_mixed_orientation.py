"""Run: python3 -m unittest -v test_prepare_mixed_orientation.py

The integration fixture mocks cmsearch's executable interface. It verifies the
workflow, not the biological accuracy of Infernal or a production database.
"""
import csv
import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import prepare_mixed_orientation as prep


FAKE = '''import sys
from pathlib import Path
table = Path(sys.argv[sys.argv.index("--tblout") + 1])
lines = Path(sys.argv[-1]).read_text().splitlines()
assert "--hmmonly" in sys.argv and "--cut_ga" in sys.argv
assert float(sys.argv[sys.argv.index("-Z") + 1]) == 1000
calls = {"AAAA": [("+", 40, "!"), ("-", 20, "!")],
         "CCCC": [("-", 40, "!")], "GGGG": [],
         "TTTT": [("+", 40, "!"), ("-", 40, "!")],
         "ACAC": [("+", 99, "?")]}
with table.open("w") as out:
    out.write("# synthetic cmsearch table\\n")
    for i in range(0, len(lines), 2):
        for strand, score, flag in calls[lines[i+1]]:
            out.write(f"{lines[i][1:]} - SSU RF00177 hmm 1 4 1 4 {strand} no 1 0.5 0.0 {score} 1e-10 {flag} -\\n")
'''


class WorkflowTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.fake = self.root / "fake.py"
        self.fake.write_text(FAKE)
        self.cm = self.root / "ribo.cm"
        self.cm.write_text("fixture")
        self.r1, self.r2 = self.root / "r1.fq", self.root / "r2.fq.gz"
        self.out = self.root / "result"

    def inputs(self, seqs):
        # Deliberately repeated input IDs: synthetic output IDs must be unique.
        with self.r1.open("w") as a, gzip.open(self.r2, "wt") as b:
            for n, (x, y) in enumerate(seqs):
                for handle, seq, mate, qual in [(a, x, 1, "!#IJ"), (b, y, 2, "ABCD")]:
                    handle.write(f"@repeat/{mate} {mate}:N:0:ACGT\n{seq}\n+repeat/{mate}\n{qual}\n")

    def run_script(self, *extra, classification="mixed", success=True):
        cmd = [sys.executable, str(Path(prep.__file__)), "--sample", "TEST",
               "--r1", str(self.r1), "--r2", str(self.r2), "--outdir", str(self.out),
               "--cm", str(self.cm), "--cmsearch-command", f"{sys.executable} {self.fake}",
               "--chunk-pairs", "2", "--z-mb", "1000", *extra]
        if classification is not None:
            cmd += ["--classification", classification]
        result = subprocess.run(cmd, capture_output=True, text=True)
        if success:
            self.assertEqual(result.returncode, 0, result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0)
            self.assertFalse((self.out / "SUCCESS").exists())
        return result

    def read_output(self, label):
        return list(prep.records(self.out / f"TEST.{label}.fastq.gz"))

    def test_both_mates_sort_concat_and_quality(self):
        self.inputs([("AAAA", "CCCC"), ("CCCC", "AAAA"), ("GGGG", "GGGG"),
                     ("AAAA", "GGGG"), ("TTTT", "CCCC"), ("AAAA", "AAAA"),
                     ("ACAC", "CCCC"), ("AAAA", "CCCC")])
        self.run_script()
        fw, rv = self.read_output("forward_1"), self.read_output("reverse_2")
        self.assertEqual([r[0] for r in fw], ["@TEST.1/1", "@TEST.8/1", "@TEST.2/1"])
        self.assertEqual([r[0] for r in rv], ["@TEST.1/2", "@TEST.8/2", "@TEST.2/2"])
        self.assertEqual([r[1] for r in fw], ["AAAA"] * 3)
        self.assertEqual([r[1] for r in rv], ["CCCC"] * 3)
        self.assertEqual([r[3] for r in fw], ["!#IJ", "!#IJ", "ABCD"])
        self.assertEqual([r[3] for r in rv], ["ABCD", "ABCD", "!#IJ"])
        self.assertEqual(len(self.read_output("read1fw")), 2)
        self.assertEqual(len(self.read_output("read2rv")), 2)
        self.assertEqual(len(self.read_output("read1rv")), 1)
        self.assertEqual(len(self.read_output("read2fw")), 1)
        self.assertEqual(len(self.read_output("rejected_1")), 5)
        self.assertEqual(len(list((self.out / "cmsearch").glob("*.tbl.gz"))), 4)
        with (self.out / "summary.tsv").open() as f:
            row = next(csv.DictReader(f, delimiter="\t"))
        self.assertEqual((row["input_pairs"], row["retained_pairs"], row["rejected_pairs"]), ("8", "3", "5"))
        with (self.out / "samplesheet.csv").open() as f:
            sheet = next(csv.DictReader(f))
        self.assertTrue(Path(sheet["fastq_1"]).is_file())
        self.assertEqual(sheet["single_end"], "false")
        with gzip.open(self.out / "pair_decisions.tsv.gz", "rt") as f:
            self.assertEqual(len(list(csv.DictReader(f, delimiter="\t"))), 8)

    def test_either_policy_only_rescues_no_hit(self):
        self.inputs([("AAAA", "GGGG"), ("GGGG", "CCCC"), ("CCCC", "GGGG"),
                     ("GGGG", "AAAA"), ("TTTT", "CCCC"), ("CCCC", "CCCC")])
        self.run_script("--pair-policy", "either")
        self.assertEqual(len(self.read_output("forward_1")), 4)
        self.assertEqual(len(self.read_output("rejected_1")), 2)

    def test_passthrough_all_nonmixed_statuses(self):
        self.inputs([("GGGG", "GGGG")])
        self.fake.unlink()
        self.cm.unlink()
        for status in ["not_mixed", "no_hits", "no_resolved_hits"]:
            with self.subTest(status=status):
                self.out = self.root / status
                self.run_script(classification=status)
                self.assertFalse((self.out / "cmsearch").exists())
                with (self.out / "samplesheet.csv").open() as f:
                    row = next(csv.DictReader(f))
                self.assertTrue(Path(row["fastq_1"]).samefile(self.r1))
                self.assertTrue(Path(row["fastq_2"]).samefile(self.r2))

    def test_tsv_selects_exact_sample(self):
        self.inputs([("AAAA", "CCCC")])
        tsv = self.root / "calls.tsv"
        tsv.write_text("sample\tclassification\nOTHER\tnot_mixed\nTEST\tmixed\n")
        self.run_script("--orientation-tsv", str(tsv), classification=None)
        self.assertTrue((self.out / "cmsearch").exists())

    def test_duplicate_missing_and_unknown_detection_fail(self):
        self.inputs([("AAAA", "CCCC")])
        tsv = self.root / "calls.tsv"
        for rows in ["OTHER\tmixed\n", "TEST\tmixed\nTEST\tmixed\n", "TEST\terror\n"]:
            tsv.write_text("sample\tclassification\n" + rows)
            self.run_script("--orientation-tsv", str(tsv), classification=None, success=False)

    def test_mismatched_pair_names(self):
        self.inputs([("AAAA", "CCCC")])
        self.r1.write_text(self.r1.read_text().replace("@repeat", "@different"))
        self.run_script(success=False)

    def test_wrong_mate_suffix(self):
        self.inputs([("AAAA", "CCCC")])
        self.r1.write_text(self.r1.read_text().replace("@repeat/1", "@repeat/2"))
        self.run_script(success=False)

    def test_unequal_input_lengths(self):
        self.inputs([("AAAA", "CCCC")])
        self.r1.write_text(self.r1.read_text() * 2)
        self.run_script(success=False)

    def test_invalid_fastq(self):
        self.inputs([("AAAA", "CCCC")])
        self.r1.write_text("@repeat/1\nAAAA\n+\n!!!\n")
        self.run_script(success=False)

    def test_zero_retained_fails_without_samplesheet(self):
        self.inputs([("GGGG", "GGGG")])
        self.run_script(success=False)
        self.assertFalse((self.root / "result.partial" / "samplesheet.csv").exists())

    def test_existing_output_refused(self):
        self.inputs([("AAAA", "CCCC")])
        self.run_script()
        result = subprocess.run(
            [sys.executable, str(Path(prep.__file__)), "--sample", "TEST", "--r1", str(self.r1),
             "--r2", str(self.r2), "--outdir", str(self.out), "--classification", "not_mixed"],
            capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertTrue((self.out / "SUCCESS").exists())

    def test_cmsearch_failure_no_handoff(self):
        self.inputs([("AAAA", "CCCC")])
        self.fake.write_text("raise SystemExit(7)\n")
        self.run_script(success=False)
        self.assertFalse((self.root / "result.partial" / "samplesheet.csv").exists())

    def test_corrupt_gzip(self):
        self.inputs([("AAAA", "CCCC")])
        self.r2.write_bytes(self.r2.read_bytes()[:-6])
        self.run_script(success=False)

    def test_all_pair_calls_are_accounted_for(self):
        for first in ["+", "-", "tie", "no_hit"]:
            for second in ["+", "-", "tie", "no_hit"]:
                for policy in ["both", "either"]:
                    group, _ = prep.choose_pair(first, second, policy)
                    if policy == "both" and group != "rejected":
                        self.assertIn((first, second), [("+", "-"), ("-", "+")])
                    if "tie" in (first, second) or first == second:
                        self.assertEqual(group, "rejected")

    def test_tblout_validation(self):
        table = self.root / "bad.tbl"
        for row in ["bad", "99/1 - SSU RF00177 hmm 1 4 1 4 + no 1 0.5 0 40 1e-10 ! -",
                    "1/1 - SSU RF00177 hmm 1 4 1 4 + no 1 0.5 0 nan 1e-10 ! -"]:
            table.write_text(row + "\n")
            with self.assertRaises(ValueError):
                prep.parse_hits(table, 1, 2)


if __name__ == "__main__":
    unittest.main()
