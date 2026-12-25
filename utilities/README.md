# Utilities

The utilities directory contains pre- and post-processing scripts that can be useful for svMultiphysics. 

The following scripts are provided:
- `fourier_coefficients`: generation of fourier coefficients after providing temporal flow data.
- `fiber_generation`: generate myocardial fiber orientations for biventricular heart models using the Bayer et al. (2012) and Doste et al. (2018) rule-based methods.
- `generate_boundary_condition_data`: generate svMultiPhysics boundary condition inputs, including transient load profiles and spatially varying Robin boundary condition fields defined from user-specified analytical functions.
- `generate_cap_surface`: generate cap surfaces for open VTP surface meshes by filling holes, recomputing normals, and saving both the capped mesh and the extracted cap as separate VTP files.
- `interpolate_uris_valve_velocity`: generate interpolated prescribed valve motion for selected time intervals with a user-specified number of output frames to improve valve velocity estimation.

## Representative-case regression comparisons

These tools compare a baseline run with a candidate run of the same
representative case. Use `compare_histor.py` to see whether the two runs
converged the same way, then use `compare_nodes.py` to see whether they
produced the same saved solution. The history comparison ignores changes in
runtime, while the nodal comparison reports how large any numerical
differences are and where they occur.

Run the same case with the reference and candidate builds, using the same
inputs, time steps, and MPI layout. Run the commands below from the repository
root.

Use Python 3.12 for these comparisons. It is available on our HPC systems
and is the version tested in CI. The pinned NumPy 2.0.2 release provides
wheels for Python 3.12 but not for Python 3.13 or later. Keeping the same
Python version and dependency pins reduces variation between runs.

### Absolute and relative tolerances

Both tools compare a candidate value with the corresponding baseline value.
With no tolerance options, the numeric values must match exactly.

- **Absolute tolerance (`atol`)** allows a fixed difference in the same units as
  the value being compared. It can allow small differences even when the
  baseline is zero.
- **Relative tolerance (`rtol`)** allows a difference proportional to the
  magnitude of the baseline: `rtol * abs(baseline)`. For example, `0.001`
  means 0.1%. A relative tolerance alone allows no difference at a zero
  baseline.

Both tools add the allowances: a finite difference passes if it is at most
`atol + rtol * abs(baseline)`. An omitted tolerance and an explicit zero both
contribute zero. With no positive tolerance, exact matching is required.

### `compare_histor.py`

The history script needs only Python's standard library, so no virtual
environment is required:

```text
python3.12 utilities/compare_histor.py [-h | --help] [--expect-steps N]
    [--atol VALUE] [--rtol VALUE] [--db-atol N] BASELINE_HISTOR CANDIDATE_HISTOR
python3.12 utilities/compare_histor.py --step-summary [--show-all-steps] [--expect-steps N]
    [--nonlinear-count-atol N] [--linear-total-atol N] BASELINE_HISTOR CANDIDATE_HISTOR
```

Pass the two `histor.dat` files in baseline, candidate order. By default, the comparison
checks logged steps, equation and iteration rows, convergence flags, and
printed residuals. It ignores elapsed time and solver time percentage.
`--expect-steps N` requires a fresh run to contain steps 1 through N.

The tool compares the time steps marked saved (`s`) as a separate set. It
reports steps marked only in one run. An extra nonlinear iteration is still
reported as an iteration difference, not as a saved-step difference if both
runs mark the same step.

Use `--atol` and/or `--rtol` to allow differences in the **printed residuals**
only. The history tool adds the two allowances: a residual passes if its
absolute difference is at most `atol + rtol * abs(baseline)`. An omitted
tolerance contributes zero. Steps, iteration counts, and convergence flags
must still match exactly.

Both printed dB columns must also match exactly by default. Use `--db-atol 1`
to allow an absolute difference of at most one in either column. This option
takes a nonnegative integer and does not change the residual checks.

Non-finite residuals (`NaN` or infinity) in either run are reported separately
from history differences, with the step, equation, iteration, and residual
name. They fail the check (exit status 1), even when both runs have a
non-finite value in the same place.

Warnings that exceed the nonlinear iteration limit (`Max_iterations`) are
reported separately from the nonlinear `!` residual-growth flag. Each warning
is tied to its preceding iteration row by time step, equation, iteration,
and occurrence. A warning in only one run at that location returns exit
status 1. Matching warnings are still shown but do not fail the comparison
by themselves. A warning without a matching preceding row is a parse error
(exit status 2).

Use `--step-summary` to compare iteration counts instead of individual rows.
For each logged time step and equation, the tool compares both runs' nonlinear
row counts and the sums of their linear iterations. By default, it prints
only changed or missing counts, including changes within tolerance. Add
`--show-all-steps` to print matching counts too without changing the checks. Use
`--nonlinear-count-atol N` and `--linear-total-atol N` to allow separate
absolute count differences. Both tolerances are nonnegative integers and
default to zero. A missing step or equation, or a count difference above
either tolerance, returns exit status 1.

Summary mode still checks expected and saved steps, non-finite residuals,
and `Max_iterations` warnings. It does not compare row order, finite
residual values, dB values, or per-row convergence flags, and cannot be
combined with `--atol`, `--rtol`, or `--db-atol`. A passing summary does
not imply matching residual histories or saved solutions.

### `compare_nodes.py`

The nodal script requires `meshio` and NumPy. Set up a virtual environment
before running it:

```sh
python3.12 -m venv /path/to/regression-venv
source /path/to/regression-venv/bin/activate
python -m pip install -r utilities/requirements-regression.txt
```

When sharing results that need to be reproduced, record `python --version`
and `python -m pip freeze` from the environment used to run the comparison.

```text
python utilities/compare_nodes.py BASELINE_OUTPUT CANDIDATE_OUTPUT
    [-h | --help] [--steps STEP [STEP ...]] [--prefix PREFIX]
    [--field-atol FIELD=VALUE]... [--field-rtol FIELD=VALUE]...
```

Pass the directories that directly contain the output snapshots, such as
`baseline/96-procs` and `candidate/96-procs`, in that order. The script
searches only those directories, not their subdirectories. It looks for
`result_<step>.vtu` by default. Use `--prefix` if both runs use a different
`Name_prefix_of_saved_VTK_files` setting, for example `--prefix flow` for
`flow_<step>.vtu`. The script compares all saved steps by default;
`--steps` selects specific snapshots.

The tool uses zero-based VTK point indices to pair nodes. Point coordinates
and order, cell types, and cell connectivity and order must match exactly;
the tool does not reorder either mesh.

At each selected snapshot, the nodal script checks every component at every
node for all shared nodal fields, including primary solution fields (such as
velocity and pressure) and derived outputs (such as stress and wall shear
stress). Tolerance options change how a field passes, not whether it is
compared. Fields without a tolerance are checked for exact equality.
The tool expects floating-point nodal fields from solver output and rejects
integer point data, including integer ID arrays.
Cell data and quantities not written to the snapshots are not compared.

A field present in only one snapshot is reported to standard error with the
time step and the side missing it. The script still writes CSV results for
shared fields and continues with later snapshots. A field-set mismatch
returns exit status 1 even when all shared fields match.

Per-field options apply to all components of the named field and can be
repeated for different fields. The absolute and relative allowances add
together for each value, so a positive absolute tolerance can allow a small
difference even at a zero baseline. An explicit zero can be paired with a
positive tolerance for the same field. Unknown field names and repeated
settings of the same tolerance type for a field are errors.

The report is written as CSV to standard output. Redirect it with
`> nodal_differences.csv` to keep a copy. The report includes per-component
differences, worst nodes, and the applied tolerances, and counts changed values
separately from values outside tolerance.

`baseline_rms` is the root mean square of the finite baseline nodal values
for that step and field component, independent of candidate values. It is
blank if the baseline component has no finite values. It gives context for
`rms_difference` but does not change any tolerance checks.

### Exit status and tests

Both scripts return 0 when the comparison passes, 1 when a check fails, and 2
when the comparison cannot be run or completed. A passing nodal comparison can
still contain differences within tolerance.

The Python tool tests run separately from CTest. To run them locally in the
environment above:

```sh
python -m unittest discover -s utilities/tests -v
```
