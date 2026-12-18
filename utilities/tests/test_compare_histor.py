"""Regression tests for the standalone svMultiPhysics history comparison."""

import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).resolve().parents[1] / "compare_histor.py"
FS = " FS 1-1 1.000e+00 [0 1.000e+00 1.000e+00 2.000e-08] [45 -80 68]\n"
MS = " MS 1-1s 2.000e+00 [-10 3.000e-01 4.000e-01 5.000e-09] [12 -90 72]\n"
HISTORY = "Eq N-i T dB Ri/R1 Ri/R0 R/Ri lsIt dB %t\n" + FS + MS


class CompareHistorTest(unittest.TestCase):
    def compare(self, candidate, *options, baseline=HISTORY):
        with tempfile.TemporaryDirectory() as temp:
            left = Path(temp) / "baseline.dat"
            right = Path(temp) / "candidate.dat"
            left.write_text(baseline)
            right.write_text(candidate)
            return subprocess.run(
                [sys.executable, str(SCRIPT), str(left), str(right), *options],
                capture_output=True, text=True, check=False,
            )

    def test_timing_columns_are_ignored(self):
        changes = (
            ("1-1 1.000e+00", "1-1 9.000e+00"),
            ("1-1s 2.000e+00", "1-1s 9.500e+00"),
            ("-80 68]", "-80 99]"),
            ("-90 72]", "-90 12]"),
        )
        candidate = HISTORY
        for old, new in changes:
            candidate = candidate.replace(old, new)
        result = self.compare(candidate, "--expect-steps", "1")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("History differences: 0", result.stdout)

    def test_nontiming_fields_are_compared(self):
        changes = (
            ("1-1s ", "1-1 ", "saved: True -> False"),
            ("[-10 3.000e-01 4.000e-01 5.000e-09]",
             "!-10 3.000e-01 4.000e-01 5.000e-09!", "nonlinear flag"),
            ("[-10", "[-11", "nonlinear dB: -10 -> -11"),
            ("3.000e-01", "3.100e-01", "Ri/R1:"),
            ("4.000e-01", "4.100e-01", "Ri/R0:"),
            ("5.000e-09", "6.000e-09", "R/Ri:"),
            ("[12 -90 72]", "[13 -90 72]", "linear iterations: 12 -> 13"),
            ("[12 -90 72]", "!12 -90 72!", "linear flag"),
            ("[12 -90 72]", "[12 -91 72]", "linear dB: -90 -> -91"),
        )
        for old, new, diagnostic in changes:
            with self.subTest(field=diagnostic):
                result = self.compare(HISTORY.replace(old, new))
                self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
                self.assertIn("step 1 MS iteration 1", result.stdout)
                self.assertIn(diagnostic, result.stdout)

    def test_missing_nonlinear_row_is_reported(self):
        result = self.compare(HISTORY.replace(MS, ""))
        self.assertEqual(result.returncode, 1)
        self.assertIn("step 1 MS iteration 1 occurrence 1: missing from candidate",
                      result.stdout)

    def test_reordered_rows_are_reported(self):
        result = self.compare(HISTORY.replace(FS + MS, MS + FS))
        self.assertEqual(result.returncode, 1)
        self.assertIn("Logged iteration rows differ in order or count", result.stdout)

    def test_matching_but_incomplete_runs_are_reported(self):
        result = self.compare(HISTORY, "--expect-steps", "2")
        self.assertEqual(result.returncode, 1)
        self.assertIn("expected 1-2", result.stdout)

    def test_mismatched_status_delimiters_are_rejected(self):
        for old, new in (("08]", "08!"), ("68]", "68!"), ("[45", "!45"), ("[0", "!0")):
            with self.subTest(delimiter=old):
                result = self.compare(HISTORY.replace(old, new))
                self.assertEqual(result.returncode, 2, result.stdout + result.stderr)
                self.assertIn("unrecognized iteration row", result.stderr)

    def test_unparseable_iteration_row_is_an_error(self):
        result = self.compare(HISTORY.replace(MS, " MS 1-1s broken row\n"))
        self.assertEqual(result.returncode, 2)
        self.assertIn("unrecognized iteration row", result.stderr)


if __name__ == "__main__":
    unittest.main()
