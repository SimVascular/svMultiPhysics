from pathlib import Path
import shutil
import xml.etree.ElementTree as ET

import pytest

from .conftest import run_by_name, run_with_reference, skip_if_no_petsc, skip_if_no_trilinos

# Common folder for all tests in this file
base_folder = "fsi"

# Fields to test
fields = ["Displacement", "Pressure", "Velocity"]


def test_pipe_3d(n_proc):
    test_folder = "pipe_3d"
    t_max = 5
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max)

@skip_if_no_petsc
def test_pipe_3d_petsc(n_proc):
    test_folder = "pipe_3d_petsc"
    t_max = 5
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max)

@skip_if_no_petsc
@pytest.mark.parametrize("first_config", [None, "./mesh options.txt", "fsi options.txt"])
def test_pipe_3d_petsc_options_file(n_proc, tmp_path, capfd, first_config):
    case = tmp_path / "petsc options"
    shutil.copytree(Path(__file__).parent / "cases/fsi/pipe_3d_petsc", case,
                    ignore=shutil.ignore_patterns("*-procs", "histor.dat"))
    tree = ET.parse(case / "solver.xml")
    general = tree.find("./GeneralSimulationParameters")
    general.find("Number_of_time_steps").text = "1"
    general.find("Increment_in_saving_VTK_files").text = "1"
    fsi = tree.find("./Add_equation[@type='FSI']/LS/Linear_algebra")
    mesh = tree.find("./Add_equation[@type='mesh']/LS/Linear_algebra")
    mesh.set("type", "petsc")
    mesh.find("Preconditioner").text = "petsc-jacobi"
    ET.SubElement(mesh, "Configuration_file").text = "mesh options.txt"
    (case / "mesh options.txt").write_text("-ms_ksp_view\n")

    if first_config is not None:
        ET.SubElement(fsi, "Configuration_file").text = first_config
        if first_config == "fsi options.txt":
            (case / first_config).write_text("-fs_ksp_view\n")
    tree.write(case / "solver.xml")

    if first_config == "fsi options.txt":
        with pytest.raises(RuntimeError, match="PETSc equations must share one"):
            run_by_name(str(case), "solver.xml", 1, n_proc, timeout=30)
    else:
        run_by_name(str(case), "solver.xml", 1, n_proc)
        assert "KSP Object: (ms_)" in capfd.readouterr().out

@skip_if_no_trilinos
def test_pipe_3d_trilinos_bj(n_proc):
    test_folder = "pipe_3d_trilinos_bj"
    t_max = 5
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max)

@skip_if_no_trilinos
def test_pipe_3d_trilinos_ml(n_proc):
    test_folder = "pipe_3d_trilinos_ml"
    t_max = 5
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max)

def test_pipe_RCR_3d(n_proc):
    test_folder = "pipe_RCR_3d"
    t_max = 5
    run_with_reference(base_folder, test_folder, fields, n_proc, t_max)

    output = Path("cases", base_folder, test_folder, f"{n_proc}-procs")
    reports = list(output.glob("performance_summary_*.txt"))
    assert len(reports) == 1
    summary = reports[0].read_text()
    assert "By equation (share of time stepping)" in summary
    for label in ("Equation 1 (FS)", "Equation 2 (MS)"):
        assert f"{label}: Assembly" in summary
        assert f"{label}: Linear solve" in summary
