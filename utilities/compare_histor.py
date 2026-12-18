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
RESIDUALS = ("Ri/R1", "Ri/R0", "R/Ri")


def read_history(path):
    rows = {}
    occurrences = Counter()
    for number, line in enumerate(path.read_text().splitlines(), 1):
        start = START.match(line)
        if not start:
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
        key = (int(step), eq, int(iteration))
        occurrences[key] += 1
        rows[(*key, occurrences[key])] = (
            bool(saved), nl_status, int(nl[0]), int(ls[0]), ls_status, int(ls[1]),
            *(float(value) for value in nl[1:]),
        )
    if not rows:
        raise ValueError(f"{path}: no iteration rows found")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--expect-steps", type=int)
    parser.add_argument("--atol", type=float, default=0)
    parser.add_argument("--rtol", type=float, default=0)
    args = parser.parse_args()
    if any(not math.isfinite(x) or x < 0 for x in (args.atol, args.rtol)):
        parser.error("tolerances must be finite and nonnegative")
    try:
        left, right = map(read_history, (args.baseline, args.candidate))
    except (OSError, ValueError) as error:
        parser.exit(2, f"{error}\n")
    differences = 0
    for label, rows in (("baseline", left), ("candidate", right)):
        steps = sorted({key[0] for key in rows})
        calls = Counter({eq: 0 for _, eq, _, _ in rows})
        linear_iters = calls.copy()
        for (_, eq, _, _), row in rows.items():
            calls[eq] += 1
            linear_iters[eq] += row[3]
        print(f"{label}: {len(steps)} logged steps ({steps[0]}-{steps[-1]})")
        for eq in sorted(calls):
            print(f"  {eq}: {calls[eq]} nonlinear rows, {linear_iters[eq]} linear iterations")
        if args.expect_steps is not None and steps != list(range(1, args.expect_steps + 1)):
            print(f"  Missing or unexpected steps; expected 1-{args.expect_steps}.")
            differences += 1
    if list(left) != list(right):
        print("Logged iteration rows differ in order or count.")
        differences += 1
    labels = ("saved", "nonlinear flag", "nonlinear dB", "linear iterations",
              "linear flag", "linear dB", *RESIDUALS)
    for key in sorted(left.keys() | right.keys()):
        step, eq, iteration, occurrence = key
        prefix = f"step {step} {eq} iteration {iteration} occurrence {occurrence}"
        a, b = left.get(key), right.get(key)
        if a is None or b is None:
            print(f"{prefix}: missing from {'baseline' if a is None else 'candidate'}")
            differences += 1
            continue
        changes = []
        for index, (name, x, y) in enumerate(zip(labels, a, b)):
            if index < 6:
                equal = x == y
            else:
                equal = (math.isfinite(x) and math.isfinite(y)
                         and abs(y - x) <= args.atol + args.rtol * abs(x))
            if not equal:
                changes.append(f"{name}: {x} -> {y}")
        if changes:
            print(f"{prefix}: " + "; ".join(changes))
            differences += 1
    print(f"History differences: {differences} (timing ignored)")
    return int(differences > 0)


if __name__ == "__main__":
    raise SystemExit(main())
