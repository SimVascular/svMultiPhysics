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
IDS = np.array([10, 20, 30, 40], dtype=np.int64)


class CompareNodesTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.baseline = Path(temp.name) / "baseline" / "96-procs"
        self.candidate = Path(temp.name) / "candidate" / "96-procs"
        self.baseline.mkdir(parents=True)
        self.candidate.mkdir(parents=True)

    def snapshot(self, directory, step=5, *, order=None, with_ids=True,
                 change=None, connectivity=CELLS, with_pressure=True, pressure_change=None,
                 points=POINTS, extra_fields=None):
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
        if with_ids:
            fields["GlobalNodeID"] = IDS[order]
        if extra_fields:
            fields.update({name: values[order] for name, values in extra_fields.items()})
        meshio.write_points_cells(
            directory / f"result_{step:03d}.vtu",
            points[order], [("tetra", inverse[connectivity])], point_data=fields,
        )

    def compare(self, *options):
        return subprocess.run(
            [sys.executable, str(SCRIPT), str(self.baseline.parent),
             str(self.candidate.parent), *options],
            capture_output=True, text=True, check=False,
        )

    def csv_rows(self, result):
        return list(csv.DictReader(io.StringIO(result.stdout)))

    def velocity_component(self, result, component):
        return next(row for row in self.csv_rows(result)
                    if row["field"] == "Velocity"
                    and int(row["component_zero_based"]) == component)

    def test_matching_snapshots_across_steps_without_global_ids(self):
        for directory in (self.baseline, self.candidate):
            for step in (5, 10):
                self.snapshot(directory, step, with_ids=False)
        result = self.compare()
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = self.csv_rows(result)
        self.assertEqual(len(rows), 8)
        self.assertEqual({row["step"] for row in rows}, {"5", "10"})
        self.assertTrue(all(row["changed_finite"] == "0" for row in rows))
        self.assertTrue(all(row["node_id_type"] == "VTK point index (zero-based)"
                            for row in rows))

    def test_reordered_nodes_align_by_global_id(self):
        self.snapshot(self.baseline)
        self.snapshot(self.candidate, order=[2, 0, 3, 1])
        result = self.compare("--steps", "5")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(len(self.csv_rows(result)), 4)
        self.assertTrue(all(row["node_id_type"] == "GlobalNodeID"
                            for row in self.csv_rows(result)))

    def test_difference_reports_component_node_and_norms(self):
        self.snapshot(self.baseline)
        self.snapshot(self.candidate, order=[2, 0, 3, 1], change=(2, 1, 9.0))
        result = self.compare()
        self.assertEqual(result.returncode, 1, result.stderr)
        row = self.velocity_component(result, 1)
        self.assertEqual(row["changed_finite"], "1")
        self.assertEqual(row["outside_tolerance_finite"], "1")
        self.assertEqual(row["worst_node"], "30")
        self.assertEqual(float(row["baseline_at_worst"]), 7.0)
        self.assertEqual(float(row["candidate_at_worst"]), 9.0)
        self.assertEqual(float(row["max_abs_difference"]), 2.0)
        self.assertEqual(float(row["rms_difference"]), 1.0)
        within = self.compare("--field-atol", "Velocity=2", "--field-rtol", "Velocity=0.3")
        self.assertEqual(within.returncode, 0, within.stderr)
        row = self.velocity_component(within, 1)
        self.assertEqual(row["changed_finite"], "1")
        self.assertEqual(row["outside_tolerance_finite"], "0")

    def test_integer_values_are_compared_without_rounding_or_overflow(self):
        for dtype, left, right in (
            (np.int64, 2**53, 2**53 + 1),
            (np.int64, -(2**63), 2**63 - 1),
            (np.uint64, 0, 2**64 - 1),
        ):
            with self.subTest(dtype=dtype, left=left, right=right):
                self.snapshot(self.baseline, extra_fields={"Label": np.full(4, left, dtype)})
                labels = np.array([right, left, left, left], dtype=dtype)
                self.snapshot(self.candidate, extra_fields={"Label": labels})
                result = self.compare()
                self.assertEqual(result.returncode, 1, result.stderr)
                row = next(row for row in self.csv_rows(result) if row["field"] == "Label")
                self.assertEqual(row["changed_finite"], "1")
                self.assertEqual(row["outside_tolerance_finite"], "1")
                self.assertEqual(row["max_abs_difference"], str(abs(right - left)))
                self.assertEqual(row["baseline_at_worst"], str(left))
                self.assertEqual(row["candidate_at_worst"], str(right))

    def test_mixed_integer_and_float_field_is_rejected(self):
        self.snapshot(self.baseline, extra_fields={"Label": np.full(4, 2**53 + 1, np.int64)})
        self.snapshot(self.candidate, extra_fields={"Label": np.full(4, float(2**53))})
        result = self.compare()
        self.assertEqual(result.returncode, 2)
        self.assertIn("'Label': cannot compare an integer field with a floating-point field",
                      result.stderr)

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

    def test_both_tolerances_for_a_field_must_pass(self):
        self.snapshot(self.baseline)
        self.snapshot(self.candidate, change=(2, 1, 9.0))
        for atol, rtol in (("2", "0.25"), ("1.5", "0.3")):
            with self.subTest(atol=atol, rtol=rtol):
                result = self.compare("--field-atol", f"Velocity={atol}",
                                      "--field-rtol", f"Velocity={rtol}")
                self.assertEqual(result.returncode, 1, result.stderr)
                self.assertEqual(self.velocity_component(result, 1)["outside_tolerance_finite"], "1")
        result = self.compare("--field-atol", "Velocity=2", "--field-rtol", "Velocity=0.3")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.velocity_component(result, 1)["outside_tolerance_finite"], "0")

    def test_zero_plus_positive_is_rejected_before_reading_snapshots(self):
        failures = (
            (("--field-atol", "Velocity=0", "--field-rtol", "Velocity=0.3"),
             "omit --field-atol Velocity=0"),
            (("--field-atol", "Velocity=2", "--field-rtol", "Velocity=0"),
             "omit --field-rtol Velocity=0"),
        )
        for options, diagnostic in failures:
            with self.subTest(options=options):
                result = self.compare(*options)
                self.assertEqual(result.returncode, 2)
                self.assertIn(diagnostic, result.stderr)
                self.assertEqual(result.stdout, "")

    def test_explicit_zero_tolerances_require_exact_match(self):
        self.snapshot(self.baseline)
        self.snapshot(self.candidate, change=(0, 0, 0.5))
        options = (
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

    def test_reordered_nodes_without_global_ids_are_rejected(self):
        self.snapshot(self.baseline, with_ids=False)
        self.snapshot(self.candidate, order=[2, 0, 3, 1], with_ids=False)
        result = self.compare()
        self.assertEqual(result.returncode, 2)
        self.assertIn("no GlobalNodeID and point coordinates/order differ", result.stderr)

    def test_changed_connectivity_is_rejected(self):
        self.snapshot(self.baseline)
        self.snapshot(self.candidate, connectivity=np.array([[1, 0, 2, 3]]))
        result = self.compare()
        self.assertEqual(result.returncode, 2)
        self.assertIn("cell connectivity/order differs", result.stderr)

    def test_changed_coordinates_with_matching_global_ids_are_rejected(self):
        self.snapshot(self.baseline)
        moved_points = POINTS.copy()
        moved_points[1, 0] += 0.25
        self.snapshot(self.candidate, order=[2, 0, 3, 1], points=moved_points)
        result = self.compare("--steps", "5")
        self.assertEqual(result.returncode, 2, result.stdout + result.stderr)
        self.assertIn("point coordinates differ after GlobalNodeID alignment", result.stderr)

    def test_missing_snapshot_or_field_is_rejected(self):
        self.snapshot(self.baseline)
        result = self.compare()
        self.assertEqual(result.returncode, 2)
        self.assertIn("missing matched snapshots: [5]", result.stderr)
        self.snapshot(self.candidate, with_pressure=False)
        result = self.compare()
        self.assertEqual(result.returncode, 2)
        self.assertIn("field 'Pressure' missing", result.stderr)

    def test_unreadable_vtu_is_an_error_not_a_numerical_difference(self):
        self.snapshot(self.baseline)
        (self.candidate / "result_005.vtu").write_text('<VTKFile type="PolyData"/>')
        result = self.compare()
        self.assertEqual(result.returncode, 2, result.stdout + result.stderr)
        self.assertIn("step 5:", result.stderr)
        self.assertEqual(len(result.stdout.splitlines()), 1)


if __name__ == "__main__":
    unittest.main()
