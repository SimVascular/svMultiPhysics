from .conftest import run_by_name, run_with_reference, skip_if_no_petsc, skip_if_no_trilinos
import os
import re
import subprocess
import shutil
import xml.etree.ElementTree as ET
from pathlib import Path
import meshio
import numpy as np
import pytest

# Common folder for all tests in this file
base_folder = "fluid"

# Fields to test
fields = ["Velocity", "Pressure", "Traction", "WSS", "Vorticity", "Divergence"]


def test_pipe_RCR_3d(n_proc):
    test_folder = "pipe_RCR_3d"
    t_max = 2
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max)

def test_pipe_restart_with_spaces(n_proc, tmp_path):
    case = tmp_path / "pipe with spaces"
    shutil.copytree(Path(__file__).parent / "cases/fluid/pipe_RCR_3d", case,
                    ignore=shutil.ignore_patterns("*-procs", "histor.dat"))
    tree = ET.parse(case / "solver.xml")
    general = tree.getroot().find("GeneralSimulationParameters")
    general.find("Number_of_time_steps").text = "1"
    general.find("Increment_in_saving_VTK_files").text = "1"
    ET.SubElement(general, "Restart_file_name").text = "restart snapshot"
    tree.write(case / "first step.xml")
    run_by_name(str(case), "first step.xml", 1, n_proc)
    assert (case / f"{n_proc}-procs/restart snapshot_last.bin").is_file()

    general.find("Continue_previous_simulation").text = "true"
    general.find("Number_of_time_steps").text = "2"
    tree.write(case / "second step.xml")
    run_with_reference("", str(case), fields, n_proc, 2, name_inp="second step.xml", clean=False)

def test_pipe_output_error(n_proc, tmp_path):
    case = tmp_path / "unwritable output"
    shutil.copytree(Path(__file__).parent / "cases/fluid/pipe_RCR_3d", case,
                    ignore=shutil.ignore_patterns("*-procs", "histor.dat"))
    (case / f"{n_proc}-procs").write_text("preserve this file")
    with pytest.raises(RuntimeError, match=f"{n_proc}-procs"):
        run_by_name(str(case), "solver.xml", 2, n_proc, clean=False, timeout=30)
    assert (case / f"{n_proc}-procs").read_text() == "preserve this file"

def test_pipe_RCR_3d_fourier_coeff(n_proc):
    test_folder = "pipe_RCR_3d_fourier_coeff"
    t_max = 2
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max)

@skip_if_no_petsc
def test_pipe_RCR_3d_petsc_failed_solve(n_proc, tmp_path, monkeypatch):
    # A PETSc solve that diverges with a NaN norm stops the run.
    case = tmp_path / "petsc failed solve"
    shutil.copytree(Path(__file__).parent / "cases/fluid/pipe_RCR_3d_petsc", case,
                    ignore=shutil.ignore_patterns("*-procs", "histor.dat"))
    monkeypatch.setenv("PETSC_OPTIONS", "-ksp_type richardson -ksp_richardson_scale 1e300")
    with pytest.raises(RuntimeError, match="DIVERGED_NANORINF"):
        run_by_name(str(case), "solver.xml", 2, n_proc)

@skip_if_no_petsc
def test_pipe_RCR_3d_petsc(n_proc):
    test_folder = "pipe_RCR_3d_petsc"
    t_max = 2
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max)

@skip_if_no_petsc
def test_pipe_RCR_3d_petsc_ls_settings(n_proc, tmp_path, capfd):
    # PETSc takes the tolerances and the Krylov space dimension from <LS>, and
    # the options in <Configuration_file> take precedence over them.
    case = tmp_path / "petsc settings"
    shutil.copytree(Path(__file__).parent / "cases/fluid/pipe_RCR_3d_petsc", case,
                    ignore=shutil.ignore_patterns("*-procs", "histor.dat"))
    tree = ET.parse(case / "solver.xml")
    ls = tree.find(".//LS")
    ET.SubElement(ls, "Absolute_tolerance").text = "1e-9"
    ET.SubElement(ls, "Krylov_space_dimension").text = "40"
    ET.SubElement(ls.find("Linear_algebra"), "Configuration_file").text = "petsc options.txt"
    tree.write(case / "solver.xml")
    (case / "petsc options.txt").write_text("-ksp_view\n-ksp_max_it 80\n")
    run_by_name(str(case), "solver.xml", 2, n_proc)
    out = capfd.readouterr().out
    assert "use linear solver config. from file petsc options.txt" in out
    # -ksp_view indents the outer KSP by two spaces and inner KSPs by more.
    tolerances = re.findall(r"^  tolerances: +relative=([^,]+), absolute=([^,]+),", out, re.M)
    assert tolerances
    assert {(float(rel), float(abs_)) for rel, abs_ in tolerances} == {(1e-12, 1e-9)}
    assert set(re.findall(r"^    restart=(\d+)", out, re.M)) == {"40"}
    assert set(re.findall(r"^  maximum iterations=(\d+)", out, re.M)) == {"80"}

@skip_if_no_trilinos
def test_pipe_RCR_3d_trilinos_ilut(n_proc):
    test_folder = "pipe_RCR_3d_trilinos_ilut"
    t_max = 2
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max)

@skip_if_no_trilinos
def test_pipe_RCR_3d_trilinos_bj(n_proc):
    test_folder = "pipe_RCR_3d_trilinos_bj"
    t_max = 2
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max)

def test_pipe_RCR_weak_dir_3d(n_proc):
    test_folder = "pipe_RCR_weak_dir_3d"
    t_max = 2
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max)

def test_pipe_RCR_genBC(n_proc, tmp_path):
    case = tmp_path / "genBC with spaces"
    shutil.copytree(Path(__file__).parent / "cases/fluid/pipe_RCR_genBC", case,
                    ignore=shutil.ignore_patterns("*-procs", "obj", "genBC.exe", "AllData", "InitialData", "GenBC.int"))
    subprocess.run(["make"], cwd=case / "genBC", check=True)
    executable = case / "genBC/coupled solver.exe"
    (case / "genBC/genBC.exe").rename(executable)
    tree = ET.parse(case / "solver.xml")
    tree.find(".//ZeroD_code_file_path").text = str(executable)
    tree.write(case / "solver.xml")
    run_with_reference("", str(case), fields, n_proc, 2)

def test_pipe_RCR_genBC_missing_executable(n_proc, tmp_path):
    case = tmp_path / "missing genBC"
    shutil.copytree(Path(__file__).parent / "cases/fluid/pipe_RCR_genBC", case,
                    ignore=shutil.ignore_patterns("*-procs", "genBC"))
    with pytest.raises(RuntimeError, match="Could not start genBC"):
        run_by_name(str(case), "solver.xml", 2, n_proc)

def test_pipe_RCR_sv0D(n_proc):
    test_folder = "pipe_RCR_sv0D"
    t_max = 2
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max)


def test_driven_cavity_2d(n_proc):
    test_folder = "driven_cavity_2d"
    t_max = 2
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max)


def test_driven_cavity_2d_porous(n_proc):
    test_folder = "driven_cavity_2d_porous"
    t_max = 2
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max)


def test_dye_AD(n_proc):
    test_folder = "dye_AD"
    run_with_reference(base_folder, test_folder, ['Pressure', 'Velocity', 'Concentration'], n_proc)


def test_precomputed_dye_AD(n_proc):
    test_folder = "precomputed_dye_AD"
    run_with_reference(base_folder, test_folder, ['Velocity', 'Concentration'], n_proc)


def test_newtonian(n_proc):
    test_folder = "newtonian"
    run_with_reference(base_folder, test_folder, fields, n_proc)


def test_casson(n_proc):
    test_folder = "casson"
    run_with_reference(base_folder, test_folder, fields, n_proc)


def test_carreau_yasuda(n_proc):
    test_folder = "carreau_yasuda"
    run_with_reference(base_folder, test_folder, fields, n_proc)


def test_iliac_artery(n_proc):
    test_folder = "iliac_artery"
    run_with_reference(base_folder, test_folder, fields, n_proc)

@skip_if_no_petsc
def test_iliac_artery_petsc(n_proc, tmp_path, monkeypatch):
    source = Path(__file__).parent / "cases/fluid"
    case = tmp_path / "iliac_artery_petsc"
    shutil.copytree(source / "iliac_artery", case, ignore=shutil.ignore_patterns("*-procs"))
    tree = ET.parse(case / "solver.xml")
    equation = tree.find("Add_equation")
    equation.remove(equation.find("LS"))
    equation.append(ET.parse(source / "pipe_RCR_3d_petsc/solver.xml").find(".//LS"))
    tree.write(case / "solver.xml")
    # Precondition with a direct solve to isolate the outlet Jacobian; FGMRES
    # then only has to resolve the outlet terms, which the operator adds.
    monkeypatch.setenv("PETSC_OPTIONS", "-mat_type aij -ksp_type fgmres -pc_type redundant "
                                       f"-pc_redundant_number {n_proc}")
    run_with_reference("", str(case), ["Pressure", "Velocity"], n_proc)

@skip_if_no_trilinos
def test_iliac_artery_trilinos_gmres_ilut(n_proc):
    test_folder = "iliac_artery_trilinos_gmres_ilut"
    run_with_reference(base_folder, test_folder, fields, n_proc)

def test_quadratic_tet10(n_proc):
    test_folder = "quadratic_tet10"
    t_max = 3
    fields = ["Velocity", "Pressure", "Vorticity", "Divergence"]
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max) 


@pytest.fixture
def taylor_hood_input(tmp_path):
    case = Path(__file__).parent / "cases/fluid/quadratic_tet10"
    shutil.copytree(case / "quad-mesh-complete", tmp_path / "quad-mesh-complete")
    solver = tmp_path / "solver_taylor_hood.xml"
    shutil.copyfile(case / solver.name, solver)
    return solver


def test_taylor_hood_curved_tet10_edge_pressures(n_proc, taylor_hood_input):
    result = run_by_name(str(taylor_hood_input.parent), taylor_hood_input.name, 1, n_proc)
    pressure = result.point_data["Pressure"].ravel()
    elements = result.cells_dict["tetra10"]
    assert np.ptp(pressure) > 0
    edges = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
    for node, (a, b) in enumerate(edges, start=4):
        expected = 0.5 * (pressure[elements[:, a]] + pressure[elements[:, b]])
        np.testing.assert_allclose(pressure[elements[:, node]], expected, rtol=1e-12, atol=1e-10)


@pytest.mark.parametrize("second_direction, counts", [("(1,0,0)", []), ("(0,1,1)", ["1"])])
def test_taylor_hood_constrained_element_warning(n_proc, tmp_path, taylor_hood_input, capfd, second_direction, counts):
    volume = meshio.read(tmp_path / "quad-mesh-complete/mesh-complete.mesh.vtu")
    element = volume.cells_dict["tetra10"][0]
    element_id = volume.cell_data_dict["GlobalElementID"]["tetra10"][0]
    boundaries = [
        ("fixed", "(1,1,1)", [[1, 2, 3, 5, 9, 8], [2, 0, 3, 6, 7, 9]]),
        ("first", "(1,0,0)", [[0, 2, 1, 6, 5, 4]]),
        ("second", second_direction, [[0, 1, 3, 4, 8, 7]]),
    ]
    tree = ET.parse(taylor_hood_input)
    equation = tree.find("Add_equation")
    equation.find("Add_BC[@name='inflow']/Value").text = "0"
    for name, direction, triangles in boundaries:
        indices, connectivity = np.unique(triangles, return_inverse=True)
        nodes = element[indices]
        meshio.write_points_cells(
            tmp_path / f"{name}.vtu", volume.points[nodes], [("triangle6", connectivity.reshape(-1, 6))],
            point_data={"GlobalNodeID": volume.point_data["GlobalNodeID"][nodes]},
            cell_data={"GlobalElementID": [np.repeat(element_id, len(triangles))]},
        )
        face = ET.SubElement(tree.find("Add_mesh"), "Add_face", name=name)
        ET.SubElement(face, "Face_file_path").text = f"{name}.vtu"
        bc = ET.SubElement(equation, "Add_BC", name=name)
        ET.SubElement(bc, "Type").text = "Dir"
        ET.SubElement(bc, "Value").text = "0"
        ET.SubElement(bc, "Effective_direction").text = direction
    tree.write(taylor_hood_input)
    run_by_name(str(tmp_path), taylor_hood_input.name, 1, n_proc)
    assert re.findall(r"WARNING: (\d+) Taylor-Hood element\(s\)", capfd.readouterr().out) == counts
