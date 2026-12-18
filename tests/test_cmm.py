import os
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import meshio
import numpy as np
import pytest

from .conftest import PROCS, cpp_exec, run_by_name, run_with_reference

# Common folder for all tests in this file
base_folder = "cmm"
cases_dir = Path(__file__).resolve().parent / "cases"
pipe_dir = cases_dir / base_folder / "pipe_3d"

# CI invokes pytest separately for each MPI rank count.
single_rank = pytest.mark.skipif(1 not in PROCS, reason="Single-rank CMM regression")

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


@single_rank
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


@single_rank
def test_pipe_3d_cmm_robin_nonzero_uniform_reduces_displacement():
    def mean_displacement(case):
        result = run_by_name(str(pipe_dir / case), "solver.xml", t_max=5)
        return np.linalg.norm(result.point_data["Displacement"], axis=1).mean()

    baseline = mean_displacement("3a-inflate-cmm")
    supported = mean_displacement("3f-inflate-cmm-robin-uniform-nonzero")
    assert baseline > 0.0
    assert supported <= 0.95 * baseline


def _run_damping_case(tmp_path, damping, steps, save_every):
    template = pipe_dir / "3f-inflate-cmm-robin-uniform-nonzero"
    tree = ET.parse(template / "solver.xml")
    for element in tree.iter():
        if element.tag.endswith("_file_path"):
            element.text = str((template / element.text.strip()).resolve())

    general = tree.find("GeneralSimulationParameters")
    general.find("Number_of_time_steps").text = str(steps)
    general.find("Increment_in_saving_VTK_files").text = str(save_every)
    general.find("Increment_in_saving_restart_files").text = str(steps)
    tree.find(".//Tissue_support/Damping").text = str(damping)

    case = tmp_path / f"damping-{damping}"
    case.mkdir()
    tree.write(case / "solver.xml")
    return case, run_by_name(str(case), "solver.xml", t_max=steps)


def _wall_nodes_and_normals(result):
    # The inflation reference contains the undeformed wall triangulation.
    wall = meshio.read(pipe_dir / "2a-inflate/result_003.vtu")
    indices = {tuple(point): i for i, point in enumerate(result.points)}
    node_ids = np.array([indices[tuple(point)] for point in wall.points])

    triangles = wall.cells_dict["triangle"]
    a, b, c = wall.points[triangles].transpose(1, 0, 2)
    face_normals = np.cross(b - a, c - a)
    face_normals /= np.linalg.norm(face_normals, axis=1, keepdims=True)
    normals = np.zeros_like(wall.points, dtype=float)
    for corner in triangles.T:
        np.add.at(normals, corner, face_normals)
    normals /= np.linalg.norm(normals, axis=1, keepdims=True)
    return node_ids, normals


@single_rank
def test_pipe_3d_cmm_robin_damping_reduces_initial_wall_speed(tmp_path):
    speeds = {}
    for damping in (0, 20):
        _, result = _run_damping_case(tmp_path, damping, steps=1, save_every=1)
        ids, normals = _wall_nodes_and_normals(result)
        normal_velocity = np.einsum("ij,ij->i", result.point_data["Velocity"][ids], normals)
        speeds[damping] = np.abs(normal_velocity).mean()

    assert speeds[20] < speeds[0], speeds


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


@single_rank
@pytest.mark.skipif(
    os.environ.get("SVMP_RUN_LONG_TESTS") != "1",
    reason="Set SVMP_RUN_LONG_TESTS=1 to run the full CMM hysteresis test",
)
def test_pipe_3d_cmm_robin_damping_increases_hysteresis(tmp_path):
    areas = {}
    for damping in (0, 5, 20):
        case, result = _run_damping_case(tmp_path, damping, steps=200, save_every=10)
        ids, normals = _wall_nodes_and_normals(result)
        areas[damping] = _normalized_loop_area(case, ids, normals)

    assert areas[0] < areas[5] < areas[20], areas


def test_iliac_artery_variable_wall_props(n_proc):
    folder = "iliac_artery_variable_wall_props"
    inflate_folder = os.path.join(folder, "2-inflate")
    t_max = 3
    run_with_reference(base_folder, inflate_folder, fields[1:2], 1, t_max)

    inflate_cmm_folder = os.path.join(folder, "3-inflate-cmm")
    t_max = 3
    run_with_reference(base_folder, inflate_cmm_folder, fields[1::], n_proc, t_max)
