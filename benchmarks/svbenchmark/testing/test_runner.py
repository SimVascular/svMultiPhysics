import json
from pathlib import Path
import sys

import pytest

from svbenchmark import runner
from svbenchmark.execution import (
    Command,
    NamedCommand,
    SolveExecutionContext,
    SolverRun,
)
from svbenchmark.manifest import Benchmark
from svbenchmark.report import benchmark_to_json, write_benchmark_json


@pytest.fixture
def make_benchmark(tmp_path, monkeypatch):
    # Replace only MPI command construction. The subprocesses are real.
    def build_named_command(solver, context):
        return NamedCommand(
            solver.name,
            Command((str(context.solver_executable), str(solver.input)), solver.cwd),
        )

    monkeypatch.setattr(SolverRun, "build_named_command", build_named_command)

    def make(cleanup_exit=0, *, solver_fails=True, evaluation_value=0):
        fixtures = Path(__file__).resolve().parent / "fixtures"
        success_script = str(fixtures / "success_run_cmd.py")
        failure_script = str(fixtures / "error_run_cmd.py")

        def python(code):
            return {"argv": [sys.executable, "-c", code]}

        return Benchmark.from_toml_dict(
            tmp_path,
            {
                "schema": 1,
                "name": "failing solver",
                "reference_source": "test",
                "solver": {
                    "first": {"input": success_script},
                    "failing": {
                        "input": failure_script if solver_fails else success_script
                    },
                    "later": {"input": success_script},
                },
                "postprocess": {
                    "mark": python(
                        "from pathlib import Path; Path('postprocessed').touch()"
                    ),
                },
                "evaluation": {
                    "check": {
                        **python(
                            "from pathlib import Path; "
                            f"Path('evaluated').touch(); print({evaluation_value!r})"
                        ),
                        "reference": 0,
                        "atol": 0.001,
                    },
                },
                "cleanup": {
                    "first": python(f"raise SystemExit({cleanup_exit})"),
                    "last": python(
                        "from pathlib import Path; Path('cleaned-up').touch()"
                    ),
                },
            },
        )

    return make


@pytest.mark.parametrize("cleanup_exit", [0, 9])
def test_failed_solver_is_reported_and_cleanup_runs(
    make_benchmark, tmp_path, cleanup_exit
):
    context = SolveExecutionContext(solver_executable=Path(sys.executable))
    result = runner.run_benchmark(make_benchmark(cleanup_exit), context)

    report = json.loads(benchmark_to_json(result))
    assert {name: run["returncode"] for name, run in report["solver"].items()} == {
        "first": 0,
        "failing": 1,
    }
    assert report["postprocess"] == {}
    assert report["evaluation"] == {}
    assert not (tmp_path / "postprocessed").exists()
    assert not (tmp_path / "evaluated").exists()

    assert report["cleanup"]["first"]["returncode"] == cleanup_exit
    assert report["cleanup"]["last"]["returncode"] == 0
    assert (tmp_path / "cleaned-up").is_file()


def test_cleanup_runs_when_preprocessing_raises(make_benchmark, tmp_path, monkeypatch):
    original_error = RuntimeError("preprocessing failed")

    def fail_preprocess(benchmark):
        raise original_error

    monkeypatch.setattr(runner, "run_preprocess", fail_preprocess)
    context = SolveExecutionContext(solver_executable=Path(sys.executable))

    with pytest.raises(RuntimeError) as exc_info:
        runner.run_benchmark(make_benchmark(cleanup_exit=9), context)

    assert exc_info.value is original_error
    assert (tmp_path / "cleaned-up").is_file()


@pytest.mark.parametrize(
    ("evaluation_value", "cleanup_exit", "criterion_status", "expected"),
    [
        pytest.param(0, 0, "pass", runner.BenchmarkRunStatus.PASS, id="pass"),
        pytest.param(
            1, 0, "fail", runner.BenchmarkRunStatus.FAIL, id="outside-tolerance"
        ),
        pytest.param(0, 9, "pass", runner.BenchmarkRunStatus.FAIL, id="cleanup-fails"),
    ],
)
def test_determine_benchmark_status_end_to_end(
    make_benchmark, tmp_path, evaluation_value, cleanup_exit, criterion_status, expected
):
    context = SolveExecutionContext(solver_executable=Path(sys.executable))
    benchmark = make_benchmark(
        cleanup_exit, solver_fails=False, evaluation_value=evaluation_value
    )

    result = runner.run_benchmark(benchmark, context)
    report_path = tmp_path / "results.json"
    write_benchmark_json(result, report_path)

    report = json.loads(report_path.read_text(encoding="utf-8"))
    assert all(run["returncode"] == 0 for run in report["solver"].values())
    assert report["evaluation"]["check"]["run_result"]["returncode"] == 0
    assert report["evaluation"]["check"]["status"] == criterion_status
    assert runner.determine_benchmark_status(result) is expected
