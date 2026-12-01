import pytest
from pathlib import Path
from svbenchmark.execution import run_command, Command, SolverRun, SolveExecutionContext
from subprocess import CalledProcessError


def test_run_cmd():
    pyfile_path = Path(__file__).parent / "fixtures" / "success_run_cmd.py"
    cmd = Command(argv=("python", pyfile_path.as_posix()), cwd=Path("./"))
    run_result = run_command(cmd, cmd.cwd)
    assert run_result.returncode == 0


def test_run_cmd_error():
    pyfile_path = Path(__file__).parent / "fixtures" / "error_run_cmd.py"
    cmd = Command(argv=("python", pyfile_path.as_posix()), cwd=Path("./"))
    with pytest.raises(CalledProcessError):
        run_result = run_command(cmd, cmd.cwd)


def test_solver_builds_mpiexec_command():
    run = SolverRun(name="solve", input=Path("solver.xml"), cwd=Path("case"))
    context = SolveExecutionContext(
        solver_executable=Path("/opt/bin/svmultiphysics"),
        mpi_ranks=4,
    )

    command = run.build_command(context)

    assert command.argv == (
        "mpiexec",
        "-n",
        "4",
        "/opt/bin/svmultiphysics",
        "solver.xml",
    )
    assert command.cwd == Path("case")
