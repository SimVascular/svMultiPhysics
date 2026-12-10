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


def snapshots(path):
    pat = re.compile(r"result_(\d+)\.vtu$")
    found = {}
    for file in sorted(path.rglob("result_*.vtu")):
        match = pat.fullmatch(file.name)
        if not match:
            continue
        step = int(match[1])
        if step in found:
            raise ValueError(f"{path}: multiple snapshots for step {step}")
        found[step] = file
    return found


def align(a, b):
    n = len(a.points)
    if n != len(b.points) or len(a.cells) != len(b.cells):
        raise ValueError("point or cell block counts differ")
    ids_a = a.point_data.get("GlobalNodeID")
    ids_b = b.point_data.get("GlobalNodeID")
    if (ids_a is None) != (ids_b is None):
        raise ValueError("GlobalNodeID present in only one snapshot")
    order = np.arange(n)
    if ids_a is not None:
        ids_a, ids_b = ids_a.reshape(-1), ids_b.reshape(-1)
        order_a, order_b = np.argsort(ids_a), np.argsort(ids_b)
        if (ids_a.size != n or ids_b.size != n
                or np.unique(ids_a).size != n
                or not np.array_equal(ids_a[order_a], ids_b[order_b])):
            raise ValueError("GlobalNodeID arrays differ or contain duplicates")
        order[order_a] = order_b
        id_type = "GlobalNodeID"
        if not np.array_equal(a.points, b.points[order]):
            raise ValueError("point coordinates differ after GlobalNodeID alignment")
    else:
        ids_a = order
        id_type = "VTK point index (zero-based)"
        if not np.array_equal(a.points, b.points):
            raise ValueError("no GlobalNodeID and point coordinates/order differ")
    for ca, cb in zip(a.cells, b.cells):
        if ca.type != cb.type or not np.array_equal(order[ca.data], cb.data):
            raise ValueError("cell connectivity/order differs after point alignment")
    return order, ids_a, id_type


def read_snapshot(path):
    # meshio can print a read diagnostic to stdout and then exit with status 1.
    try:
        with redirect_stdout(sys.stderr):
            return meshio.read(path)
    except SystemExit as error:
        raise ValueError(f"could not read VTU snapshot {path}") from error


def compare(step, left, right, writer, field_atol, field_rtol):
    a, b = read_snapshot(left), read_snapshot(right)
    t1, t2 = a.field_data.get("TimeValue"), b.field_data.get("TimeValue")
    if (t1 is None) != (t2 is None) or (t1 is not None and not np.array_equal(t1, t2)):
        raise ValueError("snapshot times differ")
    order, ids, id_type = align(a, b)
    fields = (a.point_data.keys() | b.point_data.keys()) - {"GlobalNodeID"}
    if not fields:
        raise ValueError("no nodal fields to compare")
    unknown = (field_atol.keys() | field_rtol.keys()) - fields
    if unknown:
        raise ValueError(f"unknown fields in tolerance options: {', '.join(sorted(unknown))}")
    bad = False
    for name in sorted(fields):
        if name not in a.point_data or name not in b.point_data:
            raise ValueError(f"field {name!r} missing from one snapshot")
        abs_tol = field_atol.get(name)
        rel_tol = field_rtol.get(name)
        if abs_tol is None and rel_tol is None:
            abs_tol = 0.0
        x, y = a.point_data[name], b.point_data[name]
        if x.shape != y.shape:
            raise ValueError(f"{name!r}: shapes differ: {x.shape} vs {y.shape}")
        integers = np.issubdtype(x.dtype, np.integer)
        if integers != np.issubdtype(y.dtype, np.integer):
            raise ValueError(f"{name!r}: cannot compare an integer field with a floating-point field")
        if not integers:
            x, y = x.astype(np.float64, copy=False), y.astype(np.float64, copy=False)
        x = x.reshape(len(ids), -1)
        y = y[order].reshape(len(ids), -1)
        for j in range(x.shape[1]):
            ref, candidate = x[:, j], y[:, j]
            with np.errstate(invalid="ignore", over="ignore"):
                if integers:
                    # Python integers avoid both Float64 rounding and fixed-width overflow.
                    abs_delta = np.abs(candidate.astype(object) - ref.astype(object))
                    valid = np.ones(ref.shape, dtype=bool)
                else:
                    delta = candidate - ref
                    valid = np.isfinite(ref) & np.isfinite(candidate) & np.isfinite(delta)
                    abs_delta = np.abs(delta[valid])
                exceeded = abs_delta > abs_tol if abs_tol is not None else None
                if rel_tol is not None:
                    relative_limit = rel_tol * np.abs(ref[valid].astype(np.float64, copy=False))
                    exceeds_relative = abs_delta > relative_limit
                    exceeded = exceeds_relative if exceeded is None else exceeded | exceeds_relative
                outside = np.count_nonzero(exceeded)
            nonfinite = len(ids) - np.count_nonzero(valid)
            changed = np.count_nonzero(abs_delta)
            max_abs = rms = worst = ref_worst = candidate_worst = ""
            if abs_delta.size:
                index = int(abs_delta.argmax())
                max_abs = abs_delta[index]
                rms = 0
                if max_abs:
                    scaled = abs_delta.astype(np.float64, copy=False) / max_abs
                    rms = max_abs * np.sqrt(np.mean(scaled ** 2))
                if changed:
                    k = np.flatnonzero(valid)[index]
                    worst, ref_worst, candidate_worst = ids[k], ref[k], candidate[k]
            writer.writerow((step, name, j, len(ids), changed, outside, nonfinite,
                             max_abs, rms, id_type, worst, ref_worst, candidate_worst,
                             abs_tol, rel_tol))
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
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--steps", nargs="+", type=int)
    parser.add_argument("--field-atol", action="append", default=[], metavar="FIELD=VALUE",
                        help="absolute tolerance for one field; repeat for other fields")
    parser.add_argument("--field-rtol", action="append", default=[], metavar="FIELD=VALUE",
                        help="relative tolerance for one field; repeat for other fields")
    args = parser.parse_args()
    field_atol = parse_field_tolerances(parser, args.field_atol, "--field-atol")
    field_rtol = parse_field_tolerances(parser, args.field_rtol, "--field-rtol")
    for field in sorted(field_atol.keys() & field_rtol.keys()):
        abs_zero = field_atol[field] == 0
        if abs_zero != (field_rtol[field] == 0):
            option = "--field-atol" if abs_zero else "--field-rtol"
            parser.error(f"tolerances for {field!r}: zero and positive tolerances "
                         f"cannot be paired; omit {option} {field}=0")
    try:
        left, right = map(snapshots, (args.baseline, args.candidate))
        steps = sorted(set(args.steps) if args.steps else left.keys() | right.keys())
        missing = [s for s in steps if s not in left or s not in right]
        if not steps or missing:
            raise ValueError(f"missing matched snapshots: {missing or 'no snapshots found'}")
        writer = csv.writer(sys.stdout)
        writer.writerow(("step", "field", "component_zero_based", "nodes",
                         "changed_finite", "outside_tolerance_finite", "nonfinite",
                         "max_abs_difference", "rms_difference", "node_id_type",
                         "worst_node", "baseline_at_worst", "candidate_at_worst",
                         "applied_atol", "applied_rtol"))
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
