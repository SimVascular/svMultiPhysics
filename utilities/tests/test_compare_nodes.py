"""Regression tests for comparing nodal fields in saved solver snapshots."""

import csv
import io
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import meshio
import numpy as np


SCRIPT = Path(__file__).resolve().parents[1] / "compare_nodes.py"
POINTS = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])
CELLS = np.array([[0, 1, 2, 3]])


class CompareNodesTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.baseline = Path(temp.name) / "baseline" / "96-procs"
        self.candidate = Path(temp.name) / "candidate" / "96-procs"
        self.baseline.mkdir(parents=True)
        self.candidate.mkdir(parents=True)

    def snapshot(self, directory, step=5, *, order=None,
                 change=None, connectivity=CELLS, with_pressure=True, pressure_change=None,
                 points=POINTS, extra_fields=None, prefix="result"):
        order = np.arange(len(POINTS)) if order is None else np.asarray(order)
        inverse = np.argsort(order)
        velocity = np.arange(12, dtype=float).reshape(4, 3)
        if change is not None:
            node, component, value = change
            velocity[node, component] = value
        fields = {"Velocity": velocity[order]}
        if with_pressure:
            pressure = np.array([10., 20., 30., 40.])
            if pressure_change is not None:
                node, value = pressure_change
                pressure[node] = value
            fields["Pressure"] = pressure[order]
        if extra_fields:
            fields.update({name: values[order] for name, values in extra_fields.items()})
        meshio.write_points_cells(
            directory / f"{prefix}_{step:03d}.vtu",
            points[order], [("tetra", inverse[connectivity])], point_data=fields,
        )

    def compare(self, *options):
        return subprocess.run(
            [sys.executable, str(SCRIPT), str(self.baseline),
             str(self.candidate), *options],
            capture_output=True, text=True, check=False,
        )

    def csv_rows(self, result):
        return list(csv.DictReader(io.StringIO(result.stdout)))

    def velocity_component(self, result, component):
        return next(row for row in self.csv_rows(result)
                    if row["field"] == "Velocity"
                    and int(row["component_zero_based"]) == component)

    def test_matching_snapshots_across_steps(self):
        for directory in (self.baseline, self.candidate):
            for step in (5, 10):
                self.snapshot(directory, step)
        result = self.compare()
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = self.csv_rows(result)
        self.assertEqual(len(rows), 8)
        self.assertEqual({row["step"] for row in rows}, {"5", "10"})
        self.assertTrue(all(row["changed_finite"] == "0" for row in rows))
        self.assertTrue(all(row["node_id_type"] == "VTK point index (zero-based)"
                            for row in rows))

    def test_only_given_output_directories_are_searched(self):
        for directory in (self.baseline, self.candidate):
            self.snapshot(directory)
            self.snapshot(directory.parent)
            nested = directory / "nested"
            nested.mkdir()
            self.snapshot(nested)
        self.snapshot(self.candidate / "nested", step=10)
        result = self.compare()
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = self.csv_rows(result)
        self.assertEqual(len(rows), 4)
        self.assertEqual({row["step"] for row in rows}, {"5"})

    def test_custom_prefix_is_literal_and_only_matches_that_prefix(self):
        prefix = "run.v1[a]"
        for directory in (self.baseline, self.candidate):
            self.snapshot(directory, prefix=prefix)
        self.snapshot(self.baseline, step=10)
        self.snapshot(self.candidate, step=15, prefix="run-v1a")
        result = self.compare("--prefix", prefix)
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = self.csv_rows(result)
        self.assertEqual(len(rows), 4)
        self.assertEqual({row["step"] for row in rows}, {"5"})

    def test_duplicate_step_in_given_output_directory_is_rejected(self):
        self.snapshot(self.baseline)
        self.snapshot(self.candidate)
        snapshot = self.baseline / "result_005.vtu"
        snapshot.with_name("result_5.vtu").write_bytes(snapshot.read_bytes())
        result = self.compare()
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertIn("multiple snapshots for step 5", result.stderr)

    def test_baseline_rms_is_reported_per_step_and_component_for_exact_matches(self):
        for directory in (self.baseline, self.candidate):
            self.snapshot(directory, step=5)
            self.snapshot(directory, step=10, change=(2, 1, 9.0))
        result = self.compare()
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = {(row["step"], row["component_zero_based"]): row
                for row in self.csv_rows(result) if row["field"] == "Velocity"}
        for key, mean_square in ((("5", "0"), 31.5), (("5", "1"), 41.5),
                                 (("10", "1"), 49.5)):
            with self.subTest(key=key):
                self.assertAlmostEqual(float(rows[key]["baseline_rms"]), mean_square ** 0.5)
                self.assertEqual(rows[key]["worst_node"], "")

    def test_baseline_rms_uses_finite_baseline_values_independently_of_candidate(self):
        self.snapshot(self.baseline, extra_fields={
            "Mixed": np.array([np.nan, np.inf, -3., 4.]),
            "NoFinite": np.full(4, np.nan),
        })
        self.snapshot(self.candidate, extra_fields={
            "Mixed": np.array([0., 0., np.nan, 4.]),
            "NoFinite": np.zeros(4),
        })
        result = self.compare()
        self.assertEqual(result.returncode, 1, result.stderr)
        rows = {row["field"]: row for row in self.csv_rows(result)}
        self.assertAlmostEqual(float(rows["Mixed"]["baseline_rms"]), 12.5 ** 0.5)
        self.assertEqual(float(rows["Mixed"]["rms_difference"]), 0.0)
        self.assertEqual(rows["NoFinite"]["baseline_rms"], "")

    def test_baseline_rms_handles_zeros_and_extreme_finite_scales(self):
        fields = {"Zero": np.zeros(4), "Large": np.full(4, -1e308), "Small": np.full(4, 1e-300)}
        for directory in (self.baseline, self.candidate):
            self.snapshot(directory, extra_fields=fields)
        result = self.compare()
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = {row["field"]: row for row in self.csv_rows(result)}
        for name, expected in (("Zero", 0.0), ("Large", 1e308), ("Small", 1e-300)):
            with self.subTest(field=name):
                self.assertEqual(float(rows[name]["baseline_rms"]), expected)

    def test_global_node_ids_are_rejected_as_integer_point_data(self):
        fields = {"GlobalNodeID": np.array([10, 20, 30, 40], dtype=np.int64)}
        self.snapshot(self.baseline, extra_fields=fields)
        self.snapshot(self.candidate, extra_fields=fields)
        result = self.compare("--steps", "5")
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertIn("'GlobalNodeID': expected floating-point point data", result.stderr)

    def test_difference_reports_component_node_and_norms(self):
        self.snapshot(self.baseline)
        self.snapshot(self.candidate, change=(2, 1, 9.0))
        result = self.compare()
        self.assertEqual(result.returncode, 1, result.stderr)
        row = self.velocity_component(result, 1)
        self.assertEqual(row["changed_finite"], "1")
        self.assertEqual(row["outside_tolerance_finite"], "1")
        self.assertEqual(row["worst_node"], "2")
        self.assertEqual(float(row["baseline_at_worst"]), 7.0)
        self.assertEqual(float(row["candidate_at_worst"]), 9.0)
        self.assertEqual(float(row["max_abs_difference"]), 2.0)
        self.assertEqual(float(row["rms_difference"]), 1.0)
        within = self.compare("--field-atol", "Velocity=2", "--field-rtol", "Velocity=0.3")
        self.assertEqual(within.returncode, 0, within.stderr)
        row = self.velocity_component(within, 1)
        self.assertEqual(row["changed_finite"], "1")
        self.assertEqual(row["outside_tolerance_finite"], "0")

    def test_matching_integer_point_data_is_rejected(self):
        for dtype in (np.int64, np.uint64):
            with self.subTest(dtype=dtype):
                fields = {"Label": np.full(4, 2**53 + 1, dtype=dtype)}
                self.snapshot(self.baseline, extra_fields=fields)
                self.snapshot(self.candidate, extra_fields=fields)
                result = self.compare()
                self.assertEqual(result.returncode, 2)
                self.assertIn("'Label': expected floating-point point data", result.stderr)

    def test_mixed_integer_and_float_field_is_rejected(self):
        self.snapshot(self.baseline, extra_fields={"Label": np.full(4, 2**53 + 1, np.int64)})
        self.snapshot(self.candidate, extra_fields={"Label": np.full(4, float(2**53))})
        result = self.compare()
        self.assertEqual(result.returncode, 2)
        self.assertIn("'Label': expected floating-point point data", result.stderr)
        self.assertIn("baseline=int64, candidate=float64", result.stderr)

    def test_absolute_only_passes_at_zero_baseline(self):
        self.snapshot(self.baseline)
        self.snapshot(self.candidate, change=(0, 0, 0.5))
        result = self.compare("--field-atol", "Velocity=0.5")
        self.assertEqual(result.returncode, 0, result.stderr)
        row = self.velocity_component(result, 0)
        self.assertEqual(row["changed_finite"], "1")
        self.assertEqual(row["outside_tolerance_finite"], "0")
        self.assertEqual(float(row["applied_atol"]), 0.5)
        self.assertEqual(row["applied_rtol"], "")

    def test_relative_only_passes_without_an_absolute_check(self):
        self.snapshot(self.baseline)
        self.snapshot(self.candidate, change=(2, 1, 7.5))
        result = self.compare("--field-rtol", "Velocity=0.1")
        self.assertEqual(result.returncode, 0, result.stderr)
        row = self.velocity_component(result, 1)
        self.assertEqual(row["changed_finite"], "1")
        self.assertEqual(row["outside_tolerance_finite"], "0")
        self.assertEqual(row["applied_atol"], "")
        self.assertEqual(float(row["applied_rtol"]), 0.1)

        self.snapshot(self.candidate, change=(0, 0, 0.5))
        result = self.compare("--field-rtol", "Velocity=0.1")
        self.assertEqual(result.returncode, 1)
        self.assertEqual(self.velocity_component(result, 0)["outside_tolerance_finite"], "1")

    def test_unspecified_fields_stay_exact_and_flags_are_repeatable(self):
        self.snapshot(self.baseline)
        self.snapshot(self.candidate, change=(0, 0, 0.5), pressure_change=(0, 10.25))
        result = self.compare("--field-atol", "Velocity=0.5")
        self.assertEqual(result.returncode, 1)
        self.assertEqual(self.velocity_component(result, 0)["outside_tolerance_finite"], "0")
        pressure = next(row for row in self.csv_rows(result) if row["field"] == "Pressure")
        self.assertEqual(pressure["outside_tolerance_finite"], "1")
        self.assertEqual(float(pressure["applied_atol"]), 0.0)
        result = self.compare("--field-atol", "Velocity=0.5", "--field-atol", "Pressure=0.25")
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_absolute_and_relative_allowances_add(self):
        self.snapshot(self.baseline)
        self.snapshot(self.candidate, change=(2, 1, 9.0))
        # Baseline 7, difference 2. Neither allowance alone reaches 2.
        for atol, rtol, outside in (("0.125", "0.25", 1), ("0.25", "0.25", 0)):
            with self.subTest(atol=atol, rtol=rtol):
                result = self.compare("--field-atol", f"Velocity={atol}",
                                      "--field-rtol", f"Velocity={rtol}")
                self.assertEqual(result.returncode, outside, result.stderr)
                self.assertEqual(self.velocity_component(result, 1)["outside_tolerance_finite"],
                                 str(outside))

    def test_absolute_allowance_applies_at_zero_with_relative_tolerance_set(self):
        self.snapshot(self.baseline)
        self.snapshot(self.candidate, change=(0, 0, 0.5))
        result = self.compare("--field-atol", "Velocity=0.5", "--field-rtol", "Velocity=0.1")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.velocity_component(result, 0)["outside_tolerance_finite"], "0")

    def test_explicit_zero_can_be_paired_with_positive_tolerance(self):
        self.snapshot(self.baseline)
        self.snapshot(self.candidate, change=(2, 1, 9.0))
        for atol, rtol in (("0", "0.3"), ("2", "0")):
            with self.subTest(atol=atol, rtol=rtol):
                result = self.compare("--field-atol", f"Velocity={atol}",
                                      "--field-rtol", f"Velocity={rtol}")
                self.assertEqual(result.returncode, 0, result.stderr)
                row = self.velocity_component(result, 1)
                self.assertEqual(row["outside_tolerance_finite"], "0")
                self.assertEqual(float(row["applied_atol"]), float(atol))
                self.assertEqual(float(row["applied_rtol"]), float(rtol))

    def test_zero_or_omitted_tolerances_require_exact_match(self):
        self.snapshot(self.baseline)
        self.snapshot(self.candidate, change=(0, 0, 0.5))
        options = (
            (),
            ("--field-atol", "Velocity=0"),
            ("--field-rtol", "Velocity=0"),
            ("--field-atol", "Velocity=0", "--field-rtol", "Velocity=0"),
        )
        for flags in options:
            with self.subTest(flags=flags):
                result = self.compare(*flags)
                self.assertEqual(result.returncode, 1, result.stderr)
                self.assertEqual(self.velocity_component(result, 0)["outside_tolerance_finite"], "1")

    def test_invalid_field_tolerances_are_rejected(self):
        self.snapshot(self.baseline)
        self.snapshot(self.candidate)
        failures = (
            (("--field-atol", "Velocity"), "requires FIELD=VALUE"),
            (("--field-atol", "Velocity=-1"), "must be finite and nonnegative"),
            (("--field-rtol", "Velocity=nan"), "must be finite and nonnegative"),
            (("--field-rtol", "Velocity=1", "--field-rtol", "Velocity=2"),
             "specified more than once"),
            (("--field-atol", "Velocitty=1"), "unknown fields in tolerance options: Velocitty"),
        )
        for options, diagnostic in failures:
            with self.subTest(options=options):
                result = self.compare(*options)
                self.assertEqual(result.returncode, 2)
                self.assertIn(diagnostic, result.stderr)

    def test_global_tolerance_flags_are_not_supported(self):
        for flag in ("--atol", "--rtol"):
            with self.subTest(flag=flag):
                result = self.compare(flag, "0.1")
                self.assertEqual(result.returncode, 2)
                self.assertIn(f"unrecognized arguments: {flag}", result.stderr)

    def test_nonfinite_values_are_not_treated_as_matches(self):
        for directory in (self.baseline, self.candidate):
            self.snapshot(directory, change=(1, 0, float("nan")))
        result = self.compare()
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertEqual(self.velocity_component(result, 0)["nonfinite"], "1")

    def test_reordered_nodes_are_rejected(self):
        self.snapshot(self.baseline)
        self.snapshot(self.candidate, order=[2, 0, 3, 1])
        result = self.compare()
        self.assertEqual(result.returncode, 2)
        self.assertIn("point coordinates/order differ", result.stderr)

    def test_changed_connectivity_is_rejected(self):
        self.snapshot(self.baseline)
        self.snapshot(self.candidate, connectivity=np.array([[1, 0, 2, 3]]))
        result = self.compare()
        self.assertEqual(result.returncode, 2)
        self.assertIn("cell connectivity/order differs", result.stderr)

    def test_changed_coordinates_are_rejected(self):
        self.snapshot(self.baseline)
        moved_points = POINTS.copy()
        moved_points[1, 0] += 0.25
        self.snapshot(self.candidate, points=moved_points)
        result = self.compare("--steps", "5")
        self.assertEqual(result.returncode, 2, result.stdout + result.stderr)
        self.assertIn("point coordinates/order differ", result.stderr)

    def test_missing_snapshot_is_an_input_error(self):
        self.snapshot(self.baseline)
        result = self.compare()
        self.assertEqual(result.returncode, 2)
        self.assertIn("missing matched snapshots: [5]", result.stderr)

    def test_missing_candidate_field_keeps_comparing_shared_fields_and_later_steps(self):
        self.snapshot(self.baseline)
        self.snapshot(self.candidate, with_pressure=False, change=(0, 0, 0.5))
        for directory in (self.baseline, self.candidate):
            self.snapshot(directory, step=10)
        result = self.compare()
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertEqual(result.stderr.strip(), "step 5: field 'Pressure' missing from candidate")
        rows = self.csv_rows(result)
        self.assertEqual({(row["step"], row["field"]) for row in rows},
                         {("5", "Velocity"), ("10", "Pressure"), ("10", "Velocity")})
        self.assertEqual(len(rows), 7)
        self.assertEqual(self.velocity_component(result, 0)["outside_tolerance_finite"], "1")

    def test_extra_candidate_field_fails_even_if_shared_fields_match(self):
        self.snapshot(self.baseline)
        self.snapshot(self.candidate, extra_fields={"Extra": np.ones(4)})
        result = self.compare()
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertEqual(result.stderr.strip(), "step 5: field 'Extra' missing from baseline")
        rows = self.csv_rows(result)
        self.assertEqual(len(rows), 4)
        self.assertEqual({row["field"] for row in rows}, {"Pressure", "Velocity"})
        self.assertTrue(all(row["changed_finite"] == "0" for row in rows))

    def test_no_shared_fields_still_reports_the_mismatch(self):
        self.snapshot(self.baseline, with_pressure=False)
        meshio.write_points_cells(
            self.candidate / "result_005.vtu", POINTS, [("tetra", CELLS)],
            point_data={"Extra": np.ones(4)},
        )
        result = self.compare()
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertIn("step 5: field 'Extra' missing from baseline", result.stderr)
        self.assertIn("step 5: field 'Velocity' missing from candidate", result.stderr)
        self.assertEqual(len(result.stdout.splitlines()), 1)
        self.assertEqual(self.csv_rows(result), [])

    def test_unmatched_integer_field_is_still_an_input_error(self):
        self.snapshot(self.baseline)
        self.snapshot(self.candidate, extra_fields={"Label": np.arange(4, dtype=np.int64)})
        result = self.compare()
        self.assertEqual(result.returncode, 2)
        self.assertIn("'Label': expected floating-point point data", result.stderr)

    def test_unreadable_vtu_is_an_error_not_a_numerical_difference(self):
        self.snapshot(self.baseline)
        (self.candidate / "result_005.vtu").write_text('<VTKFile type="PolyData"/>')
        result = self.compare()
        self.assertEqual(result.returncode, 2, result.stdout + result.stderr)
        self.assertIn("step 5:", result.stderr)
        self.assertEqual(len(result.stdout.splitlines()), 1)


if __name__ == "__main__":
    unittest.main()
