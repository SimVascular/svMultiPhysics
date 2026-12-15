import numpy as np

import glob
import math
import pytest
import os
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
import meshio

this_file_dir = os.path.abspath(os.path.dirname(__file__))
cpp_exec = os.environ.get("SVMP_SOLVER_EXECUTABLE") or os.path.join(
    this_file_dir, "..", "build", "svMultiPhysics-build", "bin", "svmultiphysics"
)
cpp_exec_p = os.path.join(this_file_dir, "..", "build-petsc", "svMultiPhysics-build", "bin", "svmultiphysics")


def read_cmake_cache_variable(cache_path, key):
    """Return the value of `key` in a CMakeCache.txt (lines are KEY:TYPE=VALUE),
    or None if the cache file or the key cannot be found."""
    try:
        with open(cache_path) as cache:
            for line in cache:
                line = line.strip()
                if line.startswith(key + ":"):
                    return line.split("=", 1)[1].strip() if "=" in line else ""
    except OSError:
        return None
    return None


def cmake_cache_path_for(exe_path):
    """CMakeCache.txt of the build that produced `exe_path`, which lives at
    <build>/svMultiPhysics-build/bin/svmultiphysics."""
    return os.path.join(os.path.dirname(os.path.dirname(exe_path)), "CMakeCache.txt")


# Whether svMultiPhysics was built with PETSc / Trilinos, read from the
# CMakeCache.txt of the corresponding build (PETSc tests use the separate build
# at cpp_exec_p; Trilinos is linked into the main build at cpp_exec). PETSc is
# enabled when SV_PETSC_DIR is a non-empty path, Trilinos when SV_USE_TRILINOS
# is ON. Package validation supplies the installed executable and configuration
# explicitly because a clean test container has no CMake build cache.
HAS_PETSC = bool(read_cmake_cache_variable(cmake_cache_path_for(cpp_exec_p), "SV_PETSC_DIR"))
if os.environ.get("SVMP_SOLVER_EXECUTABLE"):
    HAS_TRILINOS = os.environ.get("SVMP_SOLVER_CONFIGURATION") == "trilinos"
else:
    HAS_TRILINOS = (
        read_cmake_cache_variable(cmake_cache_path_for(cpp_exec), "SV_USE_TRILINOS") or ""
    ).upper() in ("ON", "1", "TRUE", "YES")

# Reusable markers to decorate PETSc/Trilinos tests at their definition site.
skip_if_no_petsc = pytest.mark.skipif(
    not HAS_PETSC,
    reason="svMultiPhysics not built with PETSc (SV_PETSC_DIR empty in CMakeCache.txt)",
)
skip_if_no_trilinos = pytest.mark.skipif(
    not HAS_TRILINOS,
    reason="svMultiPhysics not built with Trilinos (SV_USE_TRILINOS=OFF in CMakeCache.txt)",
)


def _detect_oversubscribe_flag():
    """Return the mpirun flag needed to allow more ranks than physical cores.

    Open MPI requires ``--oversubscribe``; Intel MPI / MPICH (Hydra) allow
    oversubscription by default and reject the unknown flag, so no flag is used.
    """
    try:
        proc = subprocess.run(
            ["mpirun", "--version"], capture_output=True, text=True, check=False
        )
        version = (proc.stdout or "") + (proc.stderr or "")
    except FileNotFoundError:
        version = ""

    if "Open MPI" in version or "OpenRTE" in version:
        return "--oversubscribe"
    return ""


# Detected once at import; empty string for Intel MPI / MPICH.
OVERSUBSCRIBE_FLAG = _detect_oversubscribe_flag()

# Relative tolerances for each tested field
RTOL = {
    "Membrane_potential": 1.0e-10,
    "Calcium": 1.0e-10,
    "Cauchy_stress": 1.0e-4,
    "Concentration": 1.0e-10,
    "Def_grad": 1.0e-10,
    "Divergence": 1.0e-9,
    "Displacement": 1.0e-10,
    "Jacobian": 1.0e-10,
    "Pressure": 1.0e-6,
    "Stress": 1.0e-4,
    "Strain": 1.0e-10,
    "Temperature": 1.0e-10,
    "Traction": 1.0e-6,
    "Velocity": 1.0e-7,
    "VonMises_stress": 1.0e-3,
    "Vorticity": 1.0e-7,
    "WSS": 1.0e-8,
    "Fiber_stretch": 1.0e-10,
    "Fiber_stretch_rate": 1.0e-10,
    "Active_tension_fibers": 1.0e-10,
    "Active_tension_sheets": 1.0e-10,
    "Active_tension_normal": 1.0e-10,
    **{"Prestrain_F_g" + str(g): 1.0e-10 for g in range(27)},
}

# Relative tolerance for the TimeValue field data. The solver accumulates the
# time as time += dt while the test computes t_max * dt, so the two differ only
# by floating point round-off.
RTOL_TIME_VALUE = 1.0e-12

# MPI rank counts to test; CI selects the fast or full set.
PROCS = [int(value) for value in os.environ.get("SVMP_TEST_PROCS", "1,3,4").split(",")]
if not PROCS or any(value < 1 for value in PROCS):
    raise ValueError("SVMP_TEST_PROCS must be a comma-separated list of positive integers")


def read_time_step_size(name_inp):
    """
    Read the time step size from a svMultiPhysics input file
    Args:
        name_inp: path to the svMultiPhysics input file (.xml)

    Returns:
    Time step size
    """
    general = ET.parse(name_inp).getroot().find("GeneralSimulationParameters")
    if general is None:
        raise ValueError("No GeneralSimulationParameters in " + name_inp)

    time_step_size = general.find("Time_step_size")
    if time_step_size is None:
        raise ValueError("No Time_step_size in " + name_inp)

    return float(time_step_size.text)


# Fixture to parametrize the number of processors for all tests
@pytest.fixture(params=PROCS)
def n_proc(request):
    return request.param


def resolve_case_dir(folder):
    if os.path.isabs(folder):
        return folder
    return os.path.join(this_file_dir, folder)


def solver_command(folder, name, n_proc):
    exe = cpp_exec_p if "petsc" in folder else cpp_exec
    cmd = ["mpirun"]
    if n_proc > 1 and OVERSUBSCRIBE_FLAG:
        cmd.append(OVERSUBSCRIBE_FLAG)
    return cmd + ["-np", str(n_proc), exe, name]


def run_by_name(folder, name, t_max, n_proc=1, clean=True, timeout=None):
    """
    Run a test case and return results
    Args:
        folder: location from which test will be executed
        name: name of svMultiPhysics input file (.xml)
        t_max: time step to compare
        n_proc: number of processors

    Returns:
    Simulation results
    """

    folder = resolve_case_dir(folder)
    # remove old results folders if they exist
    dir_path = os.path.join(folder, str(n_proc) + "-procs")
    if clean and os.path.exists(dir_path):
        shutil.rmtree(dir_path)

    # run simulation (PETSc tests use a dedicated build; see cpp_exec_p)
    cmd = solver_command(folder, name, n_proc)

    # Run the command while capturing the return code and stderr output. This
    # way, if something goes wrong, we can raise an appropriate error message.
    completed = subprocess.run(
        cmd, cwd=folder, stderr=subprocess.PIPE, text=True, timeout=timeout
    )

    # Print the captured stderr to console, so it is visible. Notice that this
    # will print stderr after stdout, so they might be out of order (printing
    # them in order while capturing is apparently not easy through subprocess).
    if completed.stderr:
        print(completed.stderr, end="", file=sys.stderr)

    # If something went wrong, raise an error with the captured stderr output in
    # the message.
    if completed.returncode != 0:
        raise RuntimeError(
            "Exit code {}: {}\n".format(completed.returncode, completed.stderr)
        )

    # read results
    fname = os.path.join(
        folder, str(n_proc) + "-procs", "result_" + str(t_max).zfill(3) + ".vtu"
    )
    if not os.path.exists(fname):
        raise RuntimeError("No svMultiPhysics output: " + fname)
    return meshio.read(fname)


def run_with_reference(
    base_folder,
    test_folder,
    fields,
    n_proc=1,
    t_max=1,
    name_ref=None,
    name_inp="solver.xml",
    check_time_value=True,
    clean=True,
    cell_fields=(),
):
    """
    Run a test case and compare it to a stored reference solution
    Args:
        folder: location from which test will be executed
        fields: array fields to compare (e.g. ["Pressure", "Velocity"])
        n_proc: number of processors
        t_max: time step to compare
        name_inp: name of svMultiPhysics input file (.xml)
        name_ref: name of reference file (.vtu)
        check_time_value: whether to compare the TimeValue field data against
            the time reached at time step t_max
        cell_fields: cell array fields to compare (e.g. ["Prestrain_F_g0"])
    """
    # default reference name
    if not name_ref:
        name_ref = "result_" + str(t_max).zfill(3) + ".vtu"

    # run simulation
    folder = os.path.join(this_file_dir, "cases", base_folder, test_folder)
    res = run_by_name(folder, name_inp, t_max, n_proc, clean)

    # read reference
    fname = os.path.join(folder, name_ref)
    ref = meshio.read(fname)

    # check results
    msg = ""

    # check the time attached to the result as field data. This assumes a
    # constant time step size, which does not hold if the case sets
    # Number_of_initialization_time_steps.
    if check_time_value:
        if "TimeValue" not in res.field_data.keys():
            raise ValueError("Field data TimeValue not in simulation result")

        time_value = res.field_data["TimeValue"][0]
        time_expected = t_max * read_time_step_size(os.path.join(folder, name_inp))

        if not math.isclose(time_value, time_expected, rel_tol=RTOL_TIME_VALUE):
            msg += "Test failed in field data TimeValue."
            msg += " Result is " + str(time_value)
            msg += " instead of " + str(time_expected) + ".\n"

    for f in list(fields) + list(cell_fields):
        # extract field
        res_data = res.cell_data if f in cell_fields else res.point_data
        if f not in res_data.keys():
            raise ValueError("Field " + f + " not in simulation result")
        a = np.concatenate(res_data[f]) if f in cell_fields else res_data[f]

        ref_data = ref.cell_data if f in cell_fields else ref.point_data
        if f not in ref_data.keys():
            raise ValueError("Field " + f + " not in reference result")
        b = np.concatenate(ref_data[f]) if f in cell_fields else ref_data[f]

        # truncate last dimension if solution is 2D but reference is 3D
        if len(a.shape) == 2:
            if a.shape[1] == 2 and b.shape[1] == 3:
                assert not np.any(b[:, 2])
                b = b[:, :2]

        # pick tolerance for current field
        if f not in RTOL:
            raise ValueError("No tolerance defined for field " + f)
        rtol = RTOL[f]

        # relative difference (as computed in np.isclose)
        # note that we consider rtol as absolute zero (and as relative tolerance)
        a_fl = a.flatten()
        b_fl = b.flatten()
        rel_diff = np.abs(a_fl - b_fl) - rtol - rtol * np.abs(b_fl)

        # throw error if not all results are within relative tolerance
        close = rel_diff <= 0.0
        if not np.all(close):
            # portion of individual results that are above the tolerance
            wrong = 1 - np.sum(close) / close.size

            # location of maximum relative difference
            i_max = rel_diff.argmax()

            # maximum relative difference
            max_rel = rel_diff[i_max]

            # maximum absolute difference at same location
            max_abs = np.abs(a_fl[i_max] - b_fl[i_max])

            # throw error message for pytest
            msg += "Test failed in field " + f + "."
            msg += " Results differ by more than rtol=" + str(rtol)
            msg += " in {:.1%}".format(wrong)
            msg += " of results."
            msg += " Max. rel. difference is"
            msg += " {:.1e}".format(max_rel)
            msg += " (abs. {:.1e}".format(max_abs) + ")\n"
    # check all fields first and then throw error if any failed
    if msg:
        raise AssertionError(msg)


def run_expect_failure(folder, name="solver.xml", n_proc=1):
    folder = resolve_case_dir(folder)
    cmd = solver_command(folder, name, n_proc)

    return subprocess.run(cmd, cwd=folder, capture_output=True, text=True)


def run_with_displacement_mean_reduction(
    base_folder,
    baseline_folder,
    test_folder,
    n_proc=1,
    t_max=1,
    min_reduction=0.05,
    name_inp="solver.xml",
):
    """
    Run a baseline and comparison case and assert the mean displacement
    magnitude of the comparison run is reduced by at least min_reduction.
    """
    baseline_path = os.path.join(this_file_dir, "cases", base_folder, baseline_folder)
    test_path = os.path.join(this_file_dir, "cases", base_folder, test_folder)

    baseline = run_by_name(baseline_path, name_inp, t_max, n_proc)
    test = run_by_name(test_path, name_inp, t_max, n_proc)

    if "Displacement" not in baseline.point_data:
        raise ValueError("Field Displacement not in baseline result")
    if "Displacement" not in test.point_data:
        raise ValueError("Field Displacement not in comparison result")

    baseline_mean = np.linalg.norm(baseline.point_data["Displacement"], axis=1).mean()
    test_mean = np.linalg.norm(test.point_data["Displacement"], axis=1).mean()

    if baseline_mean <= 0.0:
        raise AssertionError("Baseline mean displacement magnitude must be positive")

    reduction = 1.0 - test_mean / baseline_mean
    if reduction < min_reduction:
        raise AssertionError(
            "Mean displacement magnitude reduction was "
            f"{reduction:.2%}, below the required {min_reduction:.2%}. "
            f"Baseline={baseline_mean:.6e}, comparison={test_mean:.6e}"
        )


def _read_wall_node_ids_and_normals(wall_surface_path):
    """
    Read wall GlobalNodeIDs and consistent point normals from the undeformed
    wall surface.
    """
    import vtk

    reader = vtk.vtkXMLPolyDataReader()
    reader.SetFileName(wall_surface_path)
    reader.Update()

    normal_generator = vtk.vtkPolyDataNormals()
    normal_generator.SetInputData(reader.GetOutput())
    normal_generator.ComputePointNormalsOn()
    normal_generator.ComputeCellNormalsOff()
    normal_generator.SplittingOff()
    normal_generator.ConsistencyOn()
    normal_generator.AutoOrientNormalsOn()
    normal_generator.Update()

    surface = normal_generator.GetOutput()
    node_id_array = surface.GetPointData().GetArray("GlobalNodeID")
    normal_array = surface.GetPointData().GetNormals()

    if node_id_array is None:
        raise ValueError(f"GlobalNodeID array not found in wall surface: {wall_surface_path}")
    if normal_array is None:
        raise ValueError(f"Point normals not found in wall surface: {wall_surface_path}")

    n_points = surface.GetNumberOfPoints()
    node_ids = np.zeros(n_points, dtype=int)
    normals = np.zeros((n_points, 3), dtype=float)

    for i in range(n_points):
        node_ids[i] = int(node_id_array.GetTuple1(i)) - 1
        normals[i, :] = normal_array.GetTuple3(i)

    normal_magnitudes = np.linalg.norm(normals, axis=1)
    if np.any(normal_magnitudes <= 0.0):
        raise AssertionError("Wall surface contains zero-length normals")

    normals /= normal_magnitudes[:, np.newaxis]
    return node_ids, normals


def _get_saved_result_paths(folder, n_proc=1):
    result_dir = os.path.join(resolve_case_dir(folder), f"{n_proc}-procs")
    result_paths = sorted(glob.glob(os.path.join(result_dir, "result_*.vtu")))

    if not result_paths:
        raise RuntimeError(f"No saved VTU results found in {result_dir}")

    return result_paths


def _compute_normalized_loop_area(pressure_values, displacement_values):
    pressure_closed = np.append(pressure_values, pressure_values[0])
    displacement_closed = np.append(displacement_values, displacement_values[0])

    area = 0.5 * np.abs(
        np.dot(pressure_closed[:-1], displacement_closed[1:])
        - np.dot(displacement_closed[:-1], pressure_closed[1:])
    )

    pressure_range = pressure_values.max() - pressure_values.min()
    displacement_range = displacement_values.max() - displacement_values.min()

    if pressure_range <= 0.0:
        raise AssertionError("Pressure range must be positive for hysteresis analysis")
    if displacement_range <= 0.0:
        raise AssertionError("Normal displacement range must be positive for hysteresis analysis")

    return area / (pressure_range * displacement_range), pressure_range, displacement_range


def extract_pressure_displacement_loop_metrics(folder, wall_surface_path, n_proc=1):
    """
    Compute mean wall pressure and mean wall-normal displacement over the saved
    result series, then return the normalized hysteresis loop area.
    """
    wall_surface_path = resolve_case_dir(wall_surface_path)
    wall_node_ids, wall_normals = _read_wall_node_ids_and_normals(wall_surface_path)
    result_paths = _get_saved_result_paths(folder, n_proc=n_proc)

    pressure_series = np.zeros(len(result_paths), dtype=float)
    displacement_series = np.zeros(len(result_paths), dtype=float)

    for i, result_path in enumerate(result_paths):
        result = meshio.read(result_path)

        if "Pressure" not in result.point_data:
            raise ValueError(f"Field Pressure not found in simulation result: {result_path}")
        if "Displacement" not in result.point_data:
            raise ValueError(f"Field Displacement not found in simulation result: {result_path}")

        wall_pressure = result.point_data["Pressure"][wall_node_ids]
        wall_displacement = result.point_data["Displacement"][wall_node_ids]

        pressure_series[i] = wall_pressure.mean()
        displacement_series[i] = np.einsum("ij,ij->i", wall_displacement, wall_normals).mean()

    area, pressure_range, displacement_range = _compute_normalized_loop_area(
        pressure_series, displacement_series
    )

    return {
        "num_samples": len(result_paths),
        "pressure_series": pressure_series,
        "displacement_series": displacement_series,
        "normalized_area": area,
        "pressure_range": pressure_range,
        "displacement_range": displacement_range,
    }
