#!/usr/bin/env python3
"""Compare nodal VTU fields across two svMultiPhysics runs; report a CSV."""

import argparse
import csv
import math
import re
import sys
from contextlib import redirect_stdout
from pathlib import Path

import meshio
import numpy as np


def snapshots(path, prefix):
    pat = re.compile(rf"{re.escape(prefix)}_(\d+)\.vtu")
    found = {}
    for file in sorted(path.glob("*.vtu")):
        match = pat.fullmatch(file.name)
        if not match or not file.is_file():
            continue
        step = int(match[1])
        if step in found:
            raise ValueError(f"{path}: multiple snapshots for step {step}")
        found[step] = file
    return found


def check_mesh_alignment(a, b):
    if len(a.points) != len(b.points) or len(a.cells) != len(b.cells):
        raise ValueError("point or cell block counts differ")
    if not np.array_equal(a.points, b.points):
        raise ValueError("point coordinates/order differ")
    for ca, cb in zip(a.cells, b.cells):
        if ca.type != cb.type or not np.array_equal(ca.data, cb.data):
            raise ValueError("cell connectivity/order differs")


def read_snapshot(path):
    # meshio can print a read diagnostic to stdout and then exit with status 1.
    try:
        with redirect_stdout(sys.stderr):
            return meshio.read(path)
    except SystemExit as error:
        raise ValueError(f"could not read VTU snapshot {path}") from error


def scaled_rms(values, scale):
    # Scale before squaring to avoid overflow or underflow.
    return scale * np.sqrt(np.mean((values / scale) ** 2)) if scale else 0


def compare(step, left, right, writer, field_atol, field_rtol):
    a, b = read_snapshot(left), read_snapshot(right)
    t1, t2 = a.field_data.get("TimeValue"), b.field_data.get("TimeValue")
    if (t1 is None) != (t2 is None) or (t1 is not None and not np.array_equal(t1, t2)):
        raise ValueError("snapshot times differ")
    check_mesh_alignment(a, b)
    n = len(a.points)
    fields = a.point_data.keys() | b.point_data.keys()
    if not fields:
        raise ValueError("no nodal fields to compare")
    unknown = (field_atol.keys() | field_rtol.keys()) - fields
    if unknown:
        raise ValueError(f"unknown fields in tolerance options: {', '.join(sorted(unknown))}")
    bad = False
    for name in sorted(fields):
        x, y = a.point_data.get(name), b.point_data.get(name)
        if any(data is not None and not np.issubdtype(data.dtype, np.floating)
               for data in (x, y)):
            left_type = x.dtype if x is not None else "missing"
            right_type = y.dtype if y is not None else "missing"
            raise ValueError(f"{name!r}: expected floating-point point data "
                             f"(baseline={left_type}, candidate={right_type})")
        if x is None or y is None:
            missing_from = "baseline" if x is None else "candidate"
            print(f"step {step}: field {name!r} missing from {missing_from}", file=sys.stderr)
            bad = True
            continue
        abs_tol = field_atol.get(name)
        rel_tol = field_rtol.get(name)
        if abs_tol is None and rel_tol is None:
            abs_tol = 0.0
        if x.shape != y.shape:
            raise ValueError(f"{name!r}: shapes differ: {x.shape} vs {y.shape}")
        x = x.astype(np.float64, copy=False).reshape(n, -1)
        y = y.astype(np.float64, copy=False).reshape(n, -1)
        for j in range(x.shape[1]):
            ref, candidate = x[:, j], y[:, j]
            finite_ref = np.isfinite(ref)
            with np.errstate(invalid="ignore", over="ignore"):
                delta = candidate - ref
                valid = finite_ref & np.isfinite(candidate) & np.isfinite(delta)
                abs_delta = np.abs(delta[valid])
                limit = abs_tol or 0.0
                if rel_tol:
                    limit = limit + rel_tol * np.abs(ref[valid])
                outside = np.count_nonzero(abs_delta > limit)
            nonfinite = n - np.count_nonzero(valid)
            changed = np.count_nonzero(abs_delta)
            baseline_rms = ""
            ref_values = ref[finite_ref]
            if ref_values.size:
                baseline_rms = scaled_rms(ref_values, np.max(np.abs(ref_values)))
            max_abs = rms = worst = ref_worst = candidate_worst = ""
            if abs_delta.size:
                index = int(abs_delta.argmax())
                max_abs = abs_delta[index]
                rms = scaled_rms(abs_delta, max_abs)
                if changed:
                    worst = np.flatnonzero(valid)[index]
                    ref_worst, candidate_worst = ref[worst], candidate[worst]
            writer.writerow((step, name, j, n, changed, outside, nonfinite,
                             max_abs, rms, "VTK point index (zero-based)",
                             worst, ref_worst, candidate_worst,
                             abs_tol, rel_tol, baseline_rms))
            bad |= bool(outside or nonfinite)
    return bad


def parse_field_tolerances(parser, assignments, option):
    tolerances = {}
    for assignment in assignments:
        name, separator, value = assignment.partition("=")
        if not separator or not name.strip():
            parser.error(f"{option} requires FIELD=VALUE")
        name = name.strip()
        if name in tolerances:
            parser.error(f"{option} specified more than once for {name!r}")
        try:
            tolerance = float(value)
        except ValueError:
            parser.error(f"{option} for {name!r} must be finite and nonnegative")
        if not math.isfinite(tolerance) or tolerance < 0:
            parser.error(f"{option} for {name!r} must be finite and nonnegative")
        tolerances[name] = tolerance
    return tolerances


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog="A finite difference passes if it is at most atol + rtol * abs(baseline). "
               "Omitted tolerances contribute zero.",
    )
    parser.add_argument("baseline", type=Path, metavar="BASELINE_OUTPUT")
    parser.add_argument("candidate", type=Path, metavar="CANDIDATE_OUTPUT")
    parser.add_argument("--steps", nargs="+", type=int)
    parser.add_argument("--prefix", default="result",
                        help="snapshot filename prefix in both directories (default: %(default)s)")
    parser.add_argument("--field-atol", action="append", default=[], metavar="FIELD=VALUE",
                        help="absolute tolerance for one field; repeat for other fields")
    parser.add_argument("--field-rtol", action="append", default=[], metavar="FIELD=VALUE",
                        help="relative tolerance for one field; repeat for other fields")
    args = parser.parse_args()
    field_atol = parse_field_tolerances(parser, args.field_atol, "--field-atol")
    field_rtol = parse_field_tolerances(parser, args.field_rtol, "--field-rtol")
    try:
        left = snapshots(args.baseline, args.prefix)
        right = snapshots(args.candidate, args.prefix)
        steps = sorted(set(args.steps) if args.steps else left.keys() | right.keys())
        missing = [s for s in steps if s not in left or s not in right]
        if not steps or missing:
            raise ValueError(f"missing matched snapshots: {missing or 'no snapshots found'}")
        writer = csv.writer(sys.stdout)
        writer.writerow(("step", "field", "component_zero_based", "nodes",
                         "changed_finite", "outside_tolerance_finite", "nonfinite",
                         "max_abs_difference", "rms_difference", "node_id_type",
                         "worst_node", "baseline_at_worst", "candidate_at_worst",
                         "applied_atol", "applied_rtol", "baseline_rms"))
        bad = False
        for step in steps:
            try:
                bad |= compare(step, left[step], right[step], writer, field_atol, field_rtol)
            except Exception as error:
                raise ValueError(f"step {step}: {error}") from error
        return int(bad)
    except (OSError, ValueError) as error:
        parser.exit(2, f"{error}\n")


if __name__ == "__main__":
    raise SystemExit(main())
