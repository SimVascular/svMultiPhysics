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
from svbenchmark.report import benchmark_to_json


@pytest.fixture
def make_benchmark(tmp_path, monkeypatch):
    # Replace only MPI command construction. The subprocesses are real.
    def build_named_command(solver, context):
        return NamedCommand(
            solver.name,
            Command((str(context.solver_executable), str(solver.input)), solver.cwd),
        )

    monkeypatch.setattr(SolverRun, "build_named_command", build_named_command)

    def make(cleanup_exit=0):
        (tmp_path / "success.py").write_text("pass\n", encoding="utf-8")
        (tmp_path / "failure.py").write_text("raise SystemExit(7)\n", encoding="utf-8")

        def python(code):
            return {"argv": [sys.executable, "-c", code]}

        return Benchmark.from_toml_dict(
            tmp_path,
            {
                "schema": 1,
                "name": "failing solver",
                "reference_source": "test",
                "solver": {
                    "first": {"input": "success.py"},
                    "failing": {"input": "failure.py"},
                    "later": {"input": "success.py"},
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
                            "Path('evaluated').touch(); print(0)"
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
        "failing": 7,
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
