#!/usr/bin/env python3
"""Compare svMultiPhysics convergence histories, excluding wall-clock metrics."""

import argparse
import math
import re
from collections import Counter
from pathlib import Path


START = re.compile(r"^\s*(\w+)\s+(\d+)-(\d+)(s?)\s+")
BLOCK = r"(\[[^\]!]+\]|![^\]!]+!)"
BLOCKS = re.compile(rf"^\S+\s+{BLOCK}\s+{BLOCK}")
MAX_ITERATIONS_WARNING = re.compile(
    r"^\s*\[svMultiPhysics\] WARNING: The number of nonlinear iterations \((\d+)\) "
    r"has exceeded the maximum number set by the value of the "
    r"Add_equation/Max_iterations parameter in the svMultiPhysics solver input file\."
)
RESIDUALS = ("Ri/R1", "Ri/R0", "R/Ri")


def read_history(path):
    rows = {}
    saved_steps = set()
    max_iterations_warnings = set()
    occurrences = Counter()
    previous_row = None
    for number, line in enumerate(path.read_text().splitlines(), 1):
        start = START.match(line)
        if not start:
            warning = MAX_ITERATIONS_WARNING.match(line)
            if warning:
                if previous_row is None or previous_row[2] != int(warning[1]):
                    raise ValueError(
                        f"{path}:{number}: Max_iterations warning without a matching preceding iteration row"
                    )
                max_iterations_warnings.add(previous_row)
            previous_row = None
            continue
        blocks = BLOCKS.match(line[start.end():])
        if not blocks:
            raise ValueError(f"{path}:{number}: unrecognized iteration row")
        eq, step, iteration, saved = start.groups()
        nl_block, ls_block = blocks.groups()
        nl_status, ls_status = nl_block[0], ls_block[0]
        nl, ls = nl_block[1:-1].split(), ls_block[1:-1].split()
        if len(nl) != 4 or len(ls) != 3:
            raise ValueError(f"{path}:{number}: unexpected history columns")
        step = int(step)
        if saved:
            saved_steps.add(step)
        key = (step, eq, int(iteration))
        occurrences[key] += 1
        previous_row = (*key, occurrences[key])
        rows[previous_row] = (
            nl_status, int(nl[0]), int(ls[0]), ls_status, int(ls[1]),
            *(float(value) for value in nl[1:]),
        )
    if not rows:
        raise ValueError(f"{path}: no iteration rows found")
    return rows, saved_steps, max_iterations_warnings


def step_iteration_counts(rows):
    nonlinear = Counter()
    linear = Counter()
    for (step, eq, _, _), row in rows.items():
        key = (step, eq)
        nonlinear[key] += 1
        linear[key] += row[2]
    return {key: (count, linear[key]) for key, count in nonlinear.items()}


def compare_step_counts(left, right, nonlinear_atol, linear_atol, *, show_all_steps):
    left_counts = step_iteration_counts(left)
    right_counts = step_iteration_counts(right)
    differences = 0
    print("Per-step, per-equation iteration summary "
          f"(nonlinear count tolerance: {nonlinear_atol}, linear total tolerance: {linear_atol})")
    print("Finite residuals, dB values, and per-row flags are not compared in summary mode.")
    if not show_all_steps:
        print("Showing changed or missing counts only; use --show-all-steps for the full report.")
    for step, eq in sorted(left_counts.keys() | right_counts.keys()):
        prefix = f"step {step} {eq}"
        a, b = left_counts.get((step, eq)), right_counts.get((step, eq))
        if a is None or b is None:
            side = "baseline" if a is None else "candidate"
            nonlinear, linear = b if a is None else a
            print(f"{prefix}: missing from {side} "
                  f"(nonlinear count: {nonlinear}, total linear iterations: {linear})")
            differences += 1
            continue
        nonlinear_outside = abs(b[0] - a[0]) > nonlinear_atol
        linear_outside = abs(b[1] - a[1]) > linear_atol
        if show_all_steps or a != b:
            status = " (outside tolerance)"
            print(f"{prefix}: nonlinear count: {a[0]} -> {b[0]}"
                  f"{status if nonlinear_outside else ''}; total linear iterations: {a[1]} -> {b[1]}"
                  f"{status if linear_outside else ''}")
        if nonlinear_outside or linear_outside:
            differences += 1
    return differences


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--expect-steps", type=int)
    parser.add_argument("--atol", type=float)
    parser.add_argument("--rtol", type=float)
    parser.add_argument("--db-atol", type=int,
                        help="maximum absolute difference in either dB column (default: 0)")
    parser.add_argument("--step-summary", action="store_true",
                        help="compare iteration counts per step and equation instead of individual rows")
    parser.add_argument("--show-all-steps", action="store_true",
                        help="include matching counts in the --step-summary report")
    parser.add_argument("--nonlinear-count-atol", type=int, metavar="N",
                        help="absolute tolerance on nonlinear row counts in --step-summary (default: 0)")
    parser.add_argument("--linear-total-atol", type=int, metavar="N",
                        help="absolute tolerance on total linear iterations in --step-summary (default: 0)")
    args = parser.parse_args()
    if args.show_all_steps and not args.step_summary:
        parser.error("--show-all-steps requires --step-summary")
    if args.step_summary and any(x is not None for x in (args.atol, args.rtol, args.db_atol)):
        parser.error("--atol, --rtol, and --db-atol cannot be used with --step-summary")
    for option, value in (("--nonlinear-count-atol", args.nonlinear_count_atol),
                          ("--linear-total-atol", args.linear_total_atol)):
        if value is not None and not args.step_summary:
            parser.error(f"{option} requires --step-summary")
        if value is not None and value < 0:
            parser.error(f"{option} must be nonnegative")
    atol, rtol, db_atol = args.atol or 0, args.rtol or 0, args.db_atol or 0
    if any(not math.isfinite(x) or x < 0 for x in (atol, rtol)):
        parser.error("tolerances must be finite and nonnegative")
    if db_atol < 0:
        parser.error("--db-atol must be nonnegative")
    try:
        left, left_saved, left_warnings = read_history(args.baseline)
        right, right_saved, right_warnings = read_history(args.candidate)
    except (OSError, ValueError) as error:
        parser.exit(2, f"{error}\n")
    differences = 0
    nonfinite_residuals = 0
    for label, rows in (("baseline", left), ("candidate", right)):
        steps = sorted({key[0] for key in rows})
        calls = Counter({eq: 0 for _, eq, _, _ in rows})
        linear_iters = calls.copy()
        for (_, eq, _, _), row in rows.items():
            calls[eq] += 1
            linear_iters[eq] += row[2]
        print(f"{label}: {len(steps)} logged steps ({steps[0]}-{steps[-1]})")
        for eq in sorted(calls):
            print(f"  {eq}: {calls[eq]} nonlinear rows, {linear_iters[eq]} linear iterations")
        if args.expect_steps is not None and steps != list(range(1, args.expect_steps + 1)):
            print(f"  Missing or unexpected steps; expected 1-{args.expect_steps}.")
            differences += 1
    if left_saved != right_saved:
        for label, steps in (("baseline", left_saved - right_saved),
                             ("candidate", right_saved - left_saved)):
            if steps:
                step_list = ", ".join(str(step) for step in sorted(steps))
                print(f"Saved time steps only in {label}: {step_list}")
        differences += 1
    if args.step_summary:
        differences += compare_step_counts(
            left, right, args.nonlinear_count_atol or 0, args.linear_total_atol or 0,
            show_all_steps=args.show_all_steps,
        )
    elif list(left) != list(right):
        print("Logged iteration rows differ in order or count.")
        differences += 1
    labels = ("nonlinear flag", "nonlinear dB", "linear iterations",
              "linear flag", "linear dB", *RESIDUALS)
    for key in sorted(left.keys() | right.keys()):
        step, eq, iteration, occurrence = key
        prefix = f"step {step} {eq} iteration {iteration} occurrence {occurrence}"
        a, b = left.get(key), right.get(key)
        if not args.step_summary and (a is None or b is None):
            print(f"{prefix}: missing from {'baseline' if a is None else 'candidate'}")
            differences += 1
        changes = []
        for index, name in enumerate(labels):
            is_residual = name in RESIDUALS
            if args.step_summary and not is_residual:
                continue
            x = a[index] if a is not None else None
            y = b[index] if b is not None else None
            if is_residual and ((x is not None and not math.isfinite(x))
                                or (y is not None and not math.isfinite(y))):
                print(f"{prefix}: non-finite residual {name} "
                      f"(baseline={x if x is not None else 'missing'}, "
                      f"candidate={y if y is not None else 'missing'})")
                nonfinite_residuals += 1
                continue
            if args.step_summary or a is None or b is None:
                continue
            if is_residual:
                equal = abs(y - x) <= atol + rtol * abs(x)
            elif name in ("nonlinear dB", "linear dB"):
                equal = abs(y - x) <= db_atol
            else:
                equal = x == y
            if not equal:
                changes.append(f"{name}: {x} -> {y}")
        if changes:
            print(f"{prefix}: " + "; ".join(changes))
            differences += 1
    warning_rows = left_warnings | right_warnings
    warning_differences = left_warnings ^ right_warnings
    print(f"Max_iterations warnings: {len(warning_rows)} ({len(warning_differences)} differ)")
    for step, eq, iteration, occurrence in sorted(warning_rows):
        key = (step, eq, iteration, occurrence)
        if key not in warning_differences:
            location = "both runs"
        else:
            location = "baseline only" if key in left_warnings else "candidate only"
        print(f"  step {step} {eq} iteration {iteration} occurrence {occurrence}: {location}")
    summary_label = "Iteration summary differences" if args.step_summary else "History differences"
    print(f"{summary_label}: {differences} (timing ignored)")
    print(f"Non-finite residuals: {nonfinite_residuals}")
    return int(differences > 0 or nonfinite_residuals > 0 or bool(warning_differences))


if __name__ == "__main__":
    raise SystemExit(main())
