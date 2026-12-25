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
MAX_ITERATIONS_WARNING = (
    "[svMultiPhysics] WARNING: The number of nonlinear iterations (1) has exceeded "
    "the maximum number set by the value of the Add_equation/Max_iterations "
    "parameter in the svMultiPhysics solver input file."
)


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
        self.assertIn("Non-finite residuals: 0", result.stdout)

    def test_matching_nan_residuals_are_reported_separately_and_fail(self):
        history = HISTORY.replace("5.000e-09", "nan")
        result = self.compare(history, "--atol", "1", "--db-atol", "1", baseline=history)
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn("step 1 MS iteration 1 occurrence 1: non-finite residual R/Ri "
                      "(baseline=nan, candidate=nan)", result.stdout)
        self.assertIn("History differences: 0", result.stdout)
        self.assertIn("Non-finite residuals: 1", result.stdout)

    def test_infinity_in_either_run_fails(self):
        for baseline, candidate, diagnostic in (
            (HISTORY.replace("4.000e-01", "inf"), HISTORY, "baseline=inf, candidate=0.4"),
            (HISTORY, HISTORY.replace("4.000e-01", "-inf"), "baseline=0.4, candidate=-inf"),
        ):
            with self.subTest(diagnostic=diagnostic):
                result = self.compare(candidate, baseline=baseline)
                self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
                self.assertIn(f"non-finite residual Ri/R0 ({diagnostic})", result.stdout)
                self.assertIn("History differences: 0", result.stdout)
                self.assertIn("Non-finite residuals: 1", result.stdout)

    def test_finite_difference_in_same_row_is_still_counted(self):
        candidate = HISTORY.replace("4.000e-01", "nan").replace("5.000e-09", "6.000e-09")
        result = self.compare(candidate)
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn("R/Ri: 5e-09 -> 6e-09", result.stdout)
        self.assertIn("History differences: 1", result.stdout)
        self.assertIn("Non-finite residuals: 1", result.stdout)

    def test_nonfinite_residual_in_unmatched_row_is_reported(self):
        baseline = HISTORY.replace("5.000e-09", "nan")
        result = self.compare(HISTORY.replace(MS, ""), baseline=baseline)
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn("missing from candidate", result.stdout)
        self.assertIn("non-finite residual R/Ri (baseline=nan, candidate=missing)",
                      result.stdout)
        self.assertIn("Non-finite residuals: 1", result.stdout)

    def test_nontiming_fields_are_compared(self):
        changes = (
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

    def test_saved_marker_placement_within_a_step_does_not_matter(self):
        candidate = HISTORY.replace(FS, FS.replace("1-1 ", "1-1s "))
        for history in (candidate, candidate.replace(MS, MS.replace("1-1s ", "1-1 "))):
            with self.subTest(history=history):
                result = self.compare(history)
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                self.assertIn("History differences: 0", result.stdout)

    def test_extra_iteration_at_saved_step_is_still_reported(self):
        candidate = HISTORY.replace(MS, MS.replace("1-1s ", "1-1 ") + MS.replace("1-1s ", "1-2s "))
        result = self.compare(candidate)
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn("Logged iteration rows differ in order or count", result.stdout)
        self.assertIn("step 1 MS iteration 2 occurrence 1: missing from baseline", result.stdout)
        self.assertNotIn("Saved time steps only in", result.stdout)
        self.assertNotIn("saved: True -> False", result.stdout)
        self.assertIn("MS: 2 nonlinear rows, 24 linear iterations", result.stdout)

    def test_different_saved_steps_are_reported_for_each_run(self):
        baseline = HISTORY + MS.replace("1-1s ", "2-1 ")
        candidate = HISTORY.replace("1-1s ", "1-1 ") + MS.replace("1-1s ", "2-1s ")
        result = self.compare(candidate, baseline=baseline)
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn("Saved time steps only in baseline: 1", result.stdout)
        self.assertIn("Saved time steps only in candidate: 2", result.stdout)
        self.assertNotIn("Logged iteration rows differ", result.stdout)

    def test_db_columns_stay_exact_with_residual_tolerance(self):
        candidate = HISTORY.replace("[-10", "[-11").replace("[12 -90", "[12 -89")
        result = self.compare(candidate, "--atol", "1", "--rtol", "1")
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn("nonlinear dB: -10 -> -11", result.stdout)
        self.assertIn("linear dB: -90 -> -89", result.stdout)

    def test_db_atol_allows_one_point_in_either_direction(self):
        candidate = HISTORY.replace("[-10", "[-11").replace("[12 -90", "[12 -89")
        result = self.compare(candidate, "--db-atol", "1")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("History differences: 0", result.stdout)

    def test_db_atol_rejects_differences_above_limit(self):
        candidate = HISTORY.replace("[-10", "[-12").replace("[12 -90", "[12 -88")
        result = self.compare(candidate, "--db-atol", "1")
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn("nonlinear dB: -10 -> -12", result.stdout)
        self.assertIn("linear dB: -90 -> -88", result.stdout)

    def test_db_atol_does_not_relax_other_fields(self):
        candidate = HISTORY.replace("[-10", "[-11").replace("5.000e-09", "6.000e-09")
        candidate = candidate.replace("[12 -90 72]", "!13 -89 72!")
        result = self.compare(candidate, "--db-atol", "1")
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn("R/Ri: 5e-09 -> 6e-09", result.stdout)
        self.assertIn("linear iterations: 12 -> 13", result.stdout)
        self.assertIn("linear flag: [ -> !", result.stdout)
        self.assertNotIn("dB:", result.stdout)

    def test_invalid_db_atol_is_an_error(self):
        for value in ("-1", "1.5"):
            with self.subTest(value=value):
                result = self.compare(HISTORY, "--db-atol", value)
                self.assertEqual(result.returncode, 2, result.stdout + result.stderr)
                self.assertIn("--db-atol", result.stderr)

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

    def test_step_summary_applies_count_tolerances_independently(self):
        candidate = HISTORY + MS.replace("1-1s ", "1-2 ").replace("[12 -90", "[3 -90")
        for options, code, nonlinear, linear in (
            ((), 1, " (outside tolerance)", " (outside tolerance)"),
            (("--nonlinear-count-atol", "1"), 1, "", " (outside tolerance)"),
            (("--linear-total-atol", "3"), 1, " (outside tolerance)", ""),
            (("--nonlinear-count-atol", "1", "--linear-total-atol", "3"), 0, "", ""),
        ):
            with self.subTest(options=options):
                result = self.compare(candidate, "--step-summary", *options)
                self.assertEqual(result.returncode, code, result.stdout + result.stderr)
                self.assertIn(f"step 1 MS: nonlinear count: 1 -> 2{nonlinear}; "
                              f"total linear iterations: 12 -> 15{linear}\n", result.stdout)
                self.assertNotIn("step 1 FS: nonlinear count:", result.stdout)
                self.assertIn(f"Iteration summary differences: {code}", result.stdout)
                self.assertNotIn("Logged iteration rows differ", result.stdout)
                self.assertNotIn("iteration 2 occurrence", result.stdout)

    def test_step_summary_does_not_cancel_linear_changes_across_steps_or_equations(self):
        second = MS.replace("1-1s ", "2-1s ")
        baseline = HISTORY + second
        candidate = (HISTORY.replace("[45 -80", "[46 -80").replace("[12 -90", "[10 -90")
                     + second.replace("[12 -90", "[13 -90"))
        result = self.compare(candidate, "--step-summary", baseline=baseline)
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        for step_eq, a, b in (("1 FS", 45, 46), ("1 MS", 12, 10), ("2 MS", 12, 13)):
            self.assertIn(f"step {step_eq}: nonlinear count: 1 -> 1; "
                          f"total linear iterations: {a} -> {b} (outside tolerance)", result.stdout)
        self.assertIn("Iteration summary differences: 3", result.stdout)

    def test_step_summary_does_not_compare_individual_rows(self):
        extra = MS.replace("1-1s ", "1-2 ")
        baseline = HISTORY + extra
        first_changed = MS.replace("[12 -90 72]", "[15 -88 72]").replace(
            "[-10 3.000e-01 4.000e-01 5.000e-09]", "!21 3.100e-01 4.000e-01 5.000e-09!",
        )
        candidate = first_changed + extra.replace("[12 -90 72]", "!9 -90 72!") + FS
        result = self.compare(candidate, baseline=baseline)
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        result = self.compare(candidate, "--step-summary", baseline=baseline)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertNotIn("step 1 MS: nonlinear count:", result.stdout)
        self.assertIn("Iteration summary differences: 0", result.stdout)

    def test_show_all_steps_includes_matches_without_changing_verdict(self):
        candidate = HISTORY.replace("[12 -90", "[13 -90")
        for atol, code in (("0", 1), ("1", 0)):
            with self.subTest(atol=atol):
                options = ("--step-summary", "--linear-total-atol", atol)
                changed_only = self.compare(candidate, *options)
                full = self.compare(candidate, *options, "--show-all-steps")
                matching_row = "step 1 FS: nonlinear count: 1 -> 1; total linear iterations: 45 -> 45"
                self.assertNotIn(matching_row, changed_only.stdout)
                self.assertIn(matching_row, full.stdout)
                for result in (changed_only, full):
                    self.assertEqual(result.returncode, code, result.stdout + result.stderr)
                    self.assertIn("step 1 MS: nonlinear count: 1 -> 1; total linear iterations: 12 -> 13",
                                  result.stdout)
                    self.assertIn(f"Iteration summary differences: {code}", result.stdout)

    def test_show_all_steps_requires_step_summary(self):
        result = self.compare(HISTORY, "--show-all-steps")
        self.assertEqual(result.returncode, 2, result.stdout + result.stderr)
        self.assertIn("--show-all-steps requires --step-summary", result.stderr)

    def test_step_summary_cannot_hide_missing_steps_or_equations(self):
        second = MS.replace("1-1s ", "2-1 ")
        result = self.compare(HISTORY.replace(FS, ""), "--step-summary",
                              "--nonlinear-count-atol", "100", "--linear-total-atol", "100",
                              baseline=HISTORY + second)
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn("step 1 FS: missing from candidate", result.stdout)
        self.assertIn("step 2 MS: missing from candidate", result.stdout)

    def test_step_summary_checks_saved_and_expected_steps(self):
        candidate = HISTORY.replace("1-1s ", "1-1 ")
        result = self.compare(candidate, "--step-summary")
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn("Saved time steps only in baseline: 1", result.stdout)
        result = self.compare(HISTORY, "--step-summary", "--expect-steps", "2")
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn("expected 1-2", result.stdout)

    def test_step_summary_reports_nonfinite_residuals_in_tolerated_extra_rows(self):
        candidate = HISTORY + MS.replace("1-1s ", "1-2 ").replace("5.000e-09", "nan")
        result = self.compare(candidate, "--step-summary",
                              "--nonlinear-count-atol", "1", "--linear-total-atol", "12")
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn("step 1 MS iteration 2 occurrence 1: non-finite residual R/Ri", result.stdout)
        self.assertIn("Iteration summary differences: 0", result.stdout)
        self.assertIn("Non-finite residuals: 1", result.stdout)

    def test_step_summary_still_checks_iteration_limit_warnings(self):
        history = HISTORY + MAX_ITERATIONS_WARNING + "\n"
        result = self.compare(history, "--step-summary")
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn("step 1 MS iteration 1 occurrence 1: candidate only", result.stdout)
        result = self.compare(history, "--step-summary", baseline=history)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("step 1 MS iteration 1 occurrence 1: both runs", result.stdout)

    def test_step_summary_rejects_invalid_or_incompatible_tolerances(self):
        for option in ("--nonlinear-count-atol", "--linear-total-atol"):
            for options in ((), ("--step-summary",)):
                with self.subTest(option=option, options=options):
                    result = self.compare(HISTORY, *options, option, "-1" if options else "0")
                    self.assertEqual(result.returncode, 2, result.stdout + result.stderr)
                    self.assertIn(option, result.stderr)
        for option in ("--atol", "--rtol", "--db-atol"):
            with self.subTest(option=option):
                result = self.compare(HISTORY, "--step-summary", option, "0")
                self.assertEqual(result.returncode, 2, result.stdout + result.stderr)
                self.assertIn("cannot be used with --step-summary", result.stderr)

    def test_matching_iteration_limit_warnings_are_reported_and_pass(self):
        history = HISTORY + MAX_ITERATIONS_WARNING + "\n\n"
        result = self.compare(history, baseline=history)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("Max_iterations warnings: 1 (0 differ)", result.stdout)
        self.assertIn("step 1 MS iteration 1 occurrence 1: both runs", result.stdout)
        self.assertIn("History differences: 0", result.stdout)

    def test_iteration_limit_warning_in_either_run_fails(self):
        history = HISTORY + MAX_ITERATIONS_WARNING + (
            " This may be due to the failure of the linear system solution to converge.\n\n"
        )
        for baseline, candidate, side in ((history, HISTORY, "baseline"),
                                          (HISTORY, history, "candidate")):
            with self.subTest(side=side):
                result = self.compare(candidate, baseline=baseline)
                self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
                self.assertIn("Max_iterations warnings: 1 (1 differ)", result.stdout)
                self.assertIn(f"step 1 MS iteration 1 occurrence 1: {side} only", result.stdout)
                self.assertIn("History differences: 0", result.stdout)

    def test_iteration_limit_warning_is_compared_by_row_occurrence(self):
        warning = MAX_ITERATIONS_WARNING + "\n\n"
        result = self.compare(HISTORY + MS + warning, baseline=HISTORY + warning + MS)
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn("Max_iterations warnings: 2 (2 differ)", result.stdout)
        self.assertIn("step 1 MS iteration 1 occurrence 1: baseline only", result.stdout)
        self.assertIn("step 1 MS iteration 1 occurrence 2: candidate only", result.stdout)

    def test_unrelated_warning_and_residual_growth_do_not_count_as_iteration_limit(self):
        history = HISTORY.replace("[-10", "!30").replace("5.000e-09]", "5.000e-09!")
        result = self.compare(history + "[svMultiPhysics] WARNING: Unrelated warning\n",
                              baseline=history)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("Max_iterations warnings: 0 (0 differ)", result.stdout)

    def test_iteration_limit_warning_without_matching_row_is_an_error(self):
        for candidate in (MAX_ITERATIONS_WARNING + "\n" + HISTORY,
                          HISTORY + MAX_ITERATIONS_WARNING.replace("(1)", "(2)") + "\n"):
            with self.subTest(candidate=candidate):
                result = self.compare(candidate)
                self.assertEqual(result.returncode, 2, result.stdout + result.stderr)
                self.assertIn("Max_iterations warning without a matching preceding iteration row",
                              result.stderr)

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
