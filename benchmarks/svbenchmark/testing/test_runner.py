"""
Tests for runners

Specifically, testing 4 categories:
  1. Clean benchmark (no errors, controlled or uncontrolled) --> overall benchmark PASS
  2. Clean benchmark + failed evaluation (no errors, criterion failures) --> overall benchmark FAIL
  3. Benchmark with controlled errors (errors that are expected, occurring in the called scripts)
      --> overall benchmark FAIL
  4. Benchmark with uncontrolled errors (errors that are not expected, always try to run cleanup
      and output something useful) --> overall benchmark status is NOT return (error is raised)

"""

import json
from pathlib import Path
import sys

import pytest

from svbenchmark import runner, run_benchmark
from svbenchmark.execution import (
    Command,
    NamedCommand,
    SolveExecutionContext,
    SolverRun,
)
from svbenchmark.manifest import Benchmark
from svbenchmark.report import benchmark_to_json

from svbenchmark.evaluation import (
    AbsoluteTolerance,
    EvaluationCriterion,
    EvaluationStatus,
)

FIXTURES_DIR = Path(__file__).resolve().parent / "fixtures"


def make_eval_criterion(name: str, type: str, cwd: Path) -> EvaluationCriterion:
    """
    This makes a single eval criterion and whether or not it will succeed.

    Three types:
        1. "success" (eval script returns value within specified tolerance)
        2. "fail" (eval script returns value that is not within specified tolers)
        3. "error" (eval script does not run successfully)

    """
    match type:
        case "success":
            command = Command(argv=(sys.executable, "-c", "print(0)"), cwd=cwd)
            criterion = EvaluationCriterion(
                name=name,
                command=command,
                reference=0.0,
                tolerance=AbsoluteTolerance(0.001),
            )
            return criterion
        case "fail":
            command = Command(argv=(sys.executable, "-c", "print(1)"), cwd=cwd)
            criterion = EvaluationCriterion(
                name=name,
                command=command,
                reference=0.0,
                tolerance=AbsoluteTolerance(0.001),
            )
            return criterion
        case "error":
            command = Command(
                argv=(
                    sys.executable,
                    str(FIXTURES_DIR / "error_run_cmd.py"),
                ),
                cwd=cwd,
            )
            criterion = EvaluationCriterion(
                name=name,
                command=command,
                reference=0.0,
                tolerance=AbsoluteTolerance(0.001),
            )
            return criterion
        case _:
            raise ValueError(f"{type} not a valid eval type")


def make_benchmark(
    monkeypatch, base_dir, phase_step_error: tuple[str, str] | None
) -> Benchmark:
    """
    Creates a benchmark such that each phase has a "first", "middle", and "last"
    step. If a phase_step_error is provided, then that (phase, step_name) will
    throw an error (not an eval failure)
    """
    names = ("first", "middle", "last")
    cwd = base_dir

    # monkeypatch so that the solver uses Python instead of mpiexec
    def build_python_command(self, context):
        return Command(
            argv=(str(context.solver_executable), str(self.input)),
            cwd=self.cwd,
        )

    monkeypatch.setattr(SolverRun, "build_command", build_python_command)

    def select_step_script(phase: str, name: str) -> Path:
        if (phase, name) == phase_step_error:
            return FIXTURES_DIR / "error_run_cmd.py"
        return FIXTURES_DIR / "success_run_cmd.py"

    def build_phase_commands(phase: str) -> tuple[NamedCommand, ...]:
        return tuple(
            NamedCommand(
                name=name,
                command=Command(
                    argv=(sys.executable, str(select_step_script(phase, name))),
                    cwd=cwd,
                ),
            )
            for name in names
        )

    evaluation_criterions: list[EvaluationCriterion] = []
    for name in names:
        if ("evaluation", name) == phase_step_error:
            evaluation_criterions.append(make_eval_criterion(name, "error", cwd))
        else:
            evaluation_criterions.append(make_eval_criterion(name, "success", cwd))

    return Benchmark(
        name="runner test",
        schema=1,
        reference_source="test",
        base_directory=base_dir,
        preprocess=build_phase_commands("preprocess"),
        solver=tuple(
            SolverRun(name=name, input=select_step_script("solver", name), cwd=cwd)
            for name in names
        ),
        postprocess=build_phase_commands("postprocess"),
        evaluation=tuple(evaluation_criterions),
        cleanup=build_phase_commands("cleanup"),
    )


def test_clean_run(monkeypatch, tmp_path):
    """
    End to end run without errors should return a runner.BenchmarkRunStatus.PASS
    """
    benchmark = make_benchmark(monkeypatch, tmp_path, None)
    context = SolveExecutionContext(solver_executable=Path(sys.executable))

    result = run_benchmark(benchmark, context)

    assert runner.determine_benchmark_status(result) is runner.BenchmarkRunStatus.PASS


@pytest.mark.parametrize("eval_failure_step", ["first", "middle", "last"])
def test_clean_run_eval_failure(monkeypatch, tmp_path, eval_failure_step):
    """
    Tests that benchmark runs clean, but returns a failed benchmark due to eval failures
    """
    _benchmark = make_benchmark(monkeypatch, tmp_path, None)
    context = SolveExecutionContext(solver_executable=Path(sys.executable))

    evaluation_criterions: list[EvaluationCriterion] = []
    steps = ("first", "middle", "last")
    for name in steps:
        if name == eval_failure_step:
            evaluation_criterions.append(make_eval_criterion(name, "fail", tmp_path))
        else:
            evaluation_criterions.append(make_eval_criterion(name, "success", tmp_path))

    # swap the clean benchmark.evaluations with the evaluation_criterions
    benchmark = Benchmark(
        name=_benchmark.name,
        base_directory=_benchmark.base_directory,
        schema=_benchmark.schema,
        reference_source=_benchmark.reference_source,
        preprocess=_benchmark.preprocess,
        solver=_benchmark.solver,
        postprocess=_benchmark.postprocess,
        evaluation=tuple(evaluation_criterions),
        cleanup=_benchmark.cleanup,
    )

    result = run_benchmark(benchmark, context)
    assert runner.determine_benchmark_status(result) is runner.BenchmarkRunStatus.FAIL

    # make sure all steps are still run and output, even if there is eval fail
    reported = json.loads(benchmark_to_json(result))["evaluation"]
    for name in steps:
        if name == eval_failure_step:
            assert reported[name]["status"] == "fail"
        else:
            assert reported[name]["status"] == "pass"


@pytest.mark.parametrize("phase", ("preprocess", "solver", "postprocess", "evaluation"))
def test_run_with_controlled_errors(monkeypatch, tmp_path, phase):
    benchmark = make_benchmark(monkeypatch, tmp_path, (phase, "middle"))
    context = SolveExecutionContext(solver_executable=Path(sys.executable))

    result = run_benchmark(benchmark, context)

    runs = getattr(result, phase)
    expected = {"first": 0, "middle": 1}

    # slightly different interface for evaluation results versus the other steps
    if phase == "evaluation":
        assert {
            name: run.run_result.returncode for name, run in runs.items()
        } == expected
        reported = json.loads(benchmark_to_json(result))["evaluation"]["middle"]
        assert reported["status"] == "run_error"
        assert reported["value"] is None
        assert reported["run_result"]["returncode"] == 1
    else:
        assert {name: run.returncode for name, run in runs.items()} == expected

    assert {name: run.returncode for name, run in result.cleanup.items()} == {
        "first": 0,
        "middle": 0,
        "last": 0,
    }
    assert runner.determine_benchmark_status(result) is runner.BenchmarkRunStatus.FAIL


def test_fail_fast(monkeypatch, tmp_path):
    """
    Make sure that an early failure means that next steps/phases do not run
    """
    benchmark = make_benchmark(monkeypatch, tmp_path, ("preprocess", "first"))
    context = SolveExecutionContext(solver_executable=Path(sys.executable))
    results = run_benchmark(benchmark, context)

    assert runner.determine_benchmark_status(results) == runner.BenchmarkRunStatus.FAIL
    assert results.solver == {}
    assert results.postprocess == {}
    assert results.evaluation == {}


def test_with_uncontrolled_errors(monkeypatch, tmp_path):
    """
    Tests that cleanup is still ran even under unexpected errors. Use a custom error
    injected after a clean benchmark is made
    """

    class UnexpectedTestError(Exception):
        pass

    benchmark = make_benchmark(monkeypatch, tmp_path, None)
    context = SolveExecutionContext(solver_executable=Path(sys.executable))

    error = UnexpectedTestError("injected preprocessing failure")
    target = benchmark.preprocess[0].command
    real_run_command = runner.run_command
    completed = []

    def run_command_with_error(command, cwd):
        if command is target:
            raise error

        result = real_run_command(command, cwd)
        completed.append(id(command))
        return result

    monkeypatch.setattr(runner, "run_command", run_command_with_error)

    # error should be raised, yet cleanup is still ran
    with pytest.raises(UnexpectedTestError) as exc_info:
        run_benchmark(benchmark, context)

    assert exc_info.value is error
    assert benchmark.cleanup
    assert completed == [id(step.command) for step in benchmark.cleanup]
