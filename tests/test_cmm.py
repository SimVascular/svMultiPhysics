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
robin_dir = pipe_dir / "3c-inflate-cmm-robin"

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


@pytest.fixture
def robin_input():
    tree = ET.parse(robin_dir / "solver.xml")
    # Generated cases run in temporary directories outside the mesh tree.
    for element in tree.iter():
        if element.tag.endswith("_file_path"):
            element.text = str((robin_dir / element.text.strip()).resolve())
    return tree


@pytest.mark.parametrize("support", ["uniform", "spatial"])
def test_pipe_3d_cmm_robin_zero_support(n_proc, tmp_path, robin_input, support):
    tissue = robin_input.find(".//Tissue_support")
    if support == "uniform":
        tissue.find("Stiffness").text = "0"
    else:
        for tag in ("Stiffness", "Damping"):
            tissue.remove(tissue.find(tag))
        ET.SubElement(tissue, "Spatial_values_file_path").text = str(robin_dir / "robin_zero.vtp")
    robin_input.write(tmp_path / "solver.xml")
    run_with_reference(
        base_folder, str(tmp_path), fields[1:], n_proc, t_max=5,
        name_ref=str(pipe_dir / "3a-inflate-cmm/result_005.vtu"),
    )


@single_rank
def test_pipe_3d_robin_type_rejected_for_cmm(tmp_path, robin_input):
    wall = robin_input.find(".//Add_BC[@name='lumen_wall']")
    wall.find("Type").text = "Robin"
    wall.remove(wall.find("Tissue_support"))
    for tag in ("Stiffness", "Damping"):
        ET.SubElement(wall, tag).text = "0"
    robin_input.write(tmp_path / "solver.xml")
    result = subprocess.run(
        ["mpirun", "-np", "1", cpp_exec, "solver.xml"],
        cwd=tmp_path,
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
        result = run_by_name(str(case), "solver.xml", t_max=5)
        return np.linalg.norm(result.point_data["Displacement"], axis=1).mean()

    baseline = mean_displacement(pipe_dir / "3a-inflate-cmm")
    supported = mean_displacement(robin_dir)
    assert baseline > 0.0
    assert supported <= 0.95 * baseline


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
def test_pipe_3d_cmm_robin_damping_reduces_initial_wall_speed(tmp_path, robin_input):
    general = robin_input.find("GeneralSimulationParameters")
    general.find("Number_of_time_steps").text = "1"
    general.find("Increment_in_saving_VTK_files").text = "1"
    speeds = {}
    for damping in (0, 20):
        robin_input.find(".//Tissue_support/Damping").text = str(damping)
        robin_input.write(tmp_path / "solver.xml")
        result = run_by_name(str(tmp_path), "solver.xml", t_max=1)
        ids, normals = _wall_nodes_and_normals(result)
        normal_velocity = np.einsum("ij,ij->i", result.point_data["Velocity"][ids], normals)
        speeds[damping] = np.abs(normal_velocity).mean()

    assert speeds[20] < speeds[0], speeds


def test_iliac_artery_variable_wall_props(n_proc):
    folder = "iliac_artery_variable_wall_props"
    inflate_folder = os.path.join(folder, "2-inflate")
    t_max = 3
    run_with_reference(base_folder, inflate_folder, fields[1:2], 1, t_max)

    inflate_cmm_folder = os.path.join(folder, "3-inflate-cmm")
    t_max = 3
    run_with_reference(base_folder, inflate_cmm_folder, fields[1::], n_proc, t_max)
