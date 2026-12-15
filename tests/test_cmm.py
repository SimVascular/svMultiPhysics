import os
import subprocess
from pathlib import Path

import meshio
import numpy as np

from .conftest import cpp_exec, run_by_name, run_with_reference

# Common folder for all tests in this file
base_folder = "cmm"
cases_dir = Path(__file__).resolve().parent / "cases"
pipe_dir = cases_dir / base_folder / "pipe_3d"

# Fields to test
fields = ["Stress", "Displacement", "Pressure", "Velocity", "Traction", "WSS"]


def test_pipe_3d(n_proc):
    folder = "pipe_3d"
    inflate_folder = os.path.join(folder, "2a-inflate")
    t_max = 3
    run_with_reference(base_folder, inflate_folder, ["Displacement"], 1, t_max)

    inflate_cmm_folder = os.path.join(folder, "3a-inflate-cmm")
    t_max = 5
    run_with_reference(base_folder, inflate_cmm_folder, fields[1::], n_proc, t_max)

    prestress_folder = os.path.join(folder, "2b-prestress")
    t_max = 3
    run_with_reference(base_folder, prestress_folder, fields[0:2], 1, t_max)

    prestress_cmm_folder = os.path.join(folder, "3b-prestress-cmm")
    t_max = 5
    run_with_reference(base_folder, prestress_cmm_folder, fields[1::], n_proc, t_max)


def test_pipe_3d_cmm_robin_zero_uniform(n_proc):
    run_with_reference(
        base_folder, str(pipe_dir / "3c-inflate-cmm-robin-zero-uniform"),
        fields[1:], n_proc, t_max=5, name_ref="../3a-inflate-cmm/result_005.vtu",
    )


def test_pipe_3d_cmm_robin_zero_spatial(n_proc):
    run_with_reference(
        base_folder, str(pipe_dir / "3d-inflate-cmm-robin-zero-spatial"),
        fields[1:], n_proc, t_max=5, name_ref="../3a-inflate-cmm/result_005.vtu",
    )


def test_pipe_3d_robin_type_rejected_for_cmm():
    result = subprocess.run(
        ["mpirun", "-np", "1", cpp_exec, "solver.xml"],
        cwd=pipe_dir / "3e-inflate-cmm-invalid-robin",
        capture_output=True,
        text=True,
    )
    assert result.returncode != 0
    output = result.stdout + result.stderr
    assert "Type = CMM" in output
    assert "Robin support for deformable CMM walls" in output


def test_pipe_3d_cmm_robin_nonzero_uniform_reduces_displacement():
    def mean_displacement(case):
        result = run_by_name(str(pipe_dir / case), "solver.xml", t_max=5)
        return np.linalg.norm(result.point_data["Displacement"], axis=1).mean()

    baseline = mean_displacement("3a-inflate-cmm")
    supported = mean_displacement("3f-inflate-cmm-robin-uniform-nonzero")
    assert baseline > 0.0
    assert supported <= 0.95 * baseline


def _read_wall_node_ids_and_normals(wall_surface_path):
    """
    Read wall GlobalNodeIDs and consistent point normals from the undeformed
    wall surface.
    """
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy

    reader = vtk.vtkXMLPolyDataReader()
    reader.SetFileName(str(wall_surface_path))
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

    node_ids = vtk_to_numpy(node_id_array).astype(int) - 1
    normals = vtk_to_numpy(normal_array).astype(float)
    normal_magnitudes = np.linalg.norm(normals, axis=1)
    if np.any(normal_magnitudes <= 0.0):
        raise AssertionError("Wall surface contains zero-length normals")

    normals /= normal_magnitudes[:, np.newaxis]
    return node_ids, normals


def _normalized_loop_area(case, wall_node_ids, wall_normals):
    results = sorted((case / "1-procs").glob("result_*.vtu"))
    assert len(results) >= 20, case
    pressure = []
    displacement = []
    for path in results:
        fields_at_step = meshio.read(path).point_data
        pressure.append(fields_at_step["Pressure"][wall_node_ids].mean())
        wall_displacement = fields_at_step["Displacement"][wall_node_ids]
        displacement.append(np.einsum("ij,ij->i", wall_displacement, wall_normals).mean())

    pressure_range = np.ptp(pressure)
    displacement_range = np.ptp(displacement)
    assert pressure_range > 0.0, case
    assert displacement_range > 0.0, case

    # Close the pressure-displacement loop and apply the shoelace formula.
    area = 0.5 * np.abs(
        np.dot(pressure, np.roll(displacement, -1))
        - np.dot(displacement, np.roll(pressure, -1))
    )
    return area / (pressure_range * displacement_range)


def test_pipe_3d_cmm_robin_damping_increases_hysteresis():
    wall = cases_dir / "fluid/pipe_RCR_3d/mesh/mesh-surfaces/lumen_wall.vtp"
    wall_node_ids, wall_normals = _read_wall_node_ids_and_normals(wall)
    areas = {}
    for prefix, damping in [("3g", 0), ("3h", 5), ("3i", 20)]:
        case = pipe_dir / f"{prefix}-inflate-cmm-robin-uniform-damping{damping}"
        run_by_name(str(case), "solver.xml", t_max=200)
        areas[damping] = _normalized_loop_area(case, wall_node_ids, wall_normals)

    assert areas[0] < areas[5] < areas[20], areas


def test_iliac_artery_variable_wall_props(n_proc):
    folder = "iliac_artery_variable_wall_props"
    inflate_folder = os.path.join(folder, "2-inflate")
    t_max = 3
    run_with_reference(base_folder, inflate_folder, fields[1:2], 1, t_max)

    inflate_cmm_folder = os.path.join(folder, "3-inflate-cmm")
    t_max = 3
    run_with_reference(base_folder, inflate_cmm_folder, fields[1::], n_proc, t_max)
