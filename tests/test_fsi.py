from pathlib import Path

from .conftest import run_with_reference, skip_if_no_petsc, skip_if_no_trilinos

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
