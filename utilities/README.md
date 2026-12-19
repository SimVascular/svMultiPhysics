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

The two tools apply these limits differently when both tolerances are set.

### `compare_histor.py`

The history script needs only Python's standard library, so no virtual
environment is required:

```text
python3 utilities/compare_histor.py [-h | --help] [--expect-steps N]
    [--atol VALUE] [--rtol VALUE] BASELINE_HISTOR CANDIDATE_HISTOR
```

Pass the two `histor.dat` files in baseline, candidate order. The comparison
checks logged steps, equation and iteration rows, convergence flags, and
printed residuals. It ignores elapsed time and solver time percentage.
`--expect-steps N` requires a fresh run to contain steps 1 through N.

Use `--atol` and/or `--rtol` to allow differences in the **printed residuals**
only. The history tool adds the two allowances: a residual passes if its
absolute difference is at most `atol + rtol * abs(baseline)`. An omitted
tolerance contributes zero. Steps, iteration counts, and convergence flags
must still match exactly.

### `compare_nodes.py`

The nodal script requires `meshio` and NumPy. Set up a virtual environment
before running it:

```sh
python3 -m venv /path/to/regression-venv
source /path/to/regression-venv/bin/activate
python -m pip install -r utilities/requirements-regression.txt
```

```text
python utilities/compare_nodes.py BASELINE_RUN CANDIDATE_RUN
    [-h | --help] [--steps STEP [STEP ...]]
    [--field-atol FIELD=VALUE]... [--field-rtol FIELD=VALUE]...
```

Pass the two run directories in baseline, candidate order. The script finds
`result_<step>.vtu` files in each directory and its subdirectories. It compares
all saved steps by default; `--steps` selects specific snapshots. It uses
`GlobalNodeID` for alignment when available, or point order otherwise.
Point coordinates and cell connectivity must match after alignment.

At each selected snapshot, the nodal script checks every component at every
node for all saved nodal fields, including primary solution fields (such as
velocity and pressure) and derived outputs (such as stress and wall shear
stress). Tolerance options change how a field passes, not whether it is
compared. Fields without a tolerance are checked for exact equality.
`GlobalNodeID` is used for alignment, not compared as a solution field.
Cell data and quantities not written to the snapshots are not compared.

Per-field options apply to all components of the named field and can be
repeated for different fields. If both tolerances are set, a value must pass
both checks independently. If only one is set, only that check applies.

An explicit zero requires an exact match. The nodal tool rejects a zero
paired with a positive tolerance for the same field. To use only the positive
tolerance, omit the zero-valued flag. Unknown field names and repeated settings
of the same tolerance type for a field are also errors.

The report is written as CSV to standard output. Redirect it with
`> nodal_differences.csv` to keep a copy. The report includes per-component
differences, worst nodes, and the applied tolerances, and counts changed values
separately from values outside tolerance.

### Exit status and tests

Both scripts return 0 when the comparison passes, 1 when a check fails, and 2
when the comparison cannot be run or completed. A passing nodal comparison can
still contain differences within tolerance.

The Python tool tests run separately from CTest. To run them locally in the
environment above:

```sh
python -m unittest discover -s utilities/tests -v
```
