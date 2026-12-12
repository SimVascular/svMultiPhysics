from enum import StrEnum
from pathlib import Path
from typing import Mapping, cast

from .manifest import Benchmark, BenchmarkRunResult
from .execution import (
    RunCommandError,
    SolveExecutionContext,
    NamedCommand,
    RunResult,
    run_command,
    SolverRunResult,
)
from .evaluation import EvaluationCriterionResult, EvaluationStatus, evaluate_criterion


def run_benchmark(
    benchmark: Benchmark, context: SolveExecutionContext
) -> BenchmarkRunResult:
    """
    Runs all the defined steps in the benchmark. Stops on a command error and always attempts cleanup.
    An out-of-tolerance evaluation fails the benchmark but does not stop execution.
    """

    # Flag to track if failure has occurred up to this point in order to fail fast
    phase_failed: bool = False

    # the outer loop is so that cleanup is always run under any uncontrolled error
    try:
        # Run PreProcessing
        try:
            preprocess_results = run_preprocess(benchmark)
        except RunPhaseError as e:
            phase_failed = True
            preprocess_results = cast(Mapping[str, RunResult], e.results)

        # Run Solver
        solver_results = {}
        if not phase_failed:
            try:
                solver_results = run_solver(benchmark, context)
            except RunPhaseError as e:
                phase_failed = True
                solver_results = cast(Mapping[str, SolverRunResult], e.results)

        # Run PostProcess, if no failures have yet occured
        postprocess_results = {}
        if not phase_failed:
            try:
                postprocess_results = run_postprocess(benchmark)
            except RunPhaseError as e:
                phase_failed = True
                postprocess_results = cast(Mapping[str, RunResult], e.results)

        # Run Evaluation, if no failures have yet occured
        evaluation_results = {}
        if not phase_failed:
            try:
                evaluation_results = run_evaluation(benchmark)
            except RunPhaseError as e:
                phase_failed = True
                evaluation_results = cast(
                    Mapping[str, EvaluationCriterionResult], e.results
                )

    # Always run cleanup
    finally:
        try:
            cleanup_results = run_cleanup(benchmark, continue_on_error=True)
        except RunPhaseError as e:
            cleanup_results = cast(Mapping[str, RunResult], e.results)

    return BenchmarkRunResult.from_results(
        benchmark,
        preprocess_results,
        solver_results,
        postprocess_results,
        evaluation_results,
        cleanup_results,
    )


class RunPhaseError(Exception):
    """
    Exception for a filed run of a phase. This exception keeps the run result(s) that
    caused the exception
    """

    def __init__(
        self,
        failed_names: tuple[str, ...],
        results: Mapping[str, RunResult | SolverRunResult | EvaluationCriterionResult],
    ) -> None:
        super().__init__(f"failed run commands: {', '.join(failed_names)}")
        self.failed_names = failed_names
        self.results = dict(results)


def _run_named_commands(
    named_commands: tuple[NamedCommand, ...], cwd: Path, continue_on_error: bool
) -> Mapping[str, RunResult]:
    """
    Helper function that runs through the named commands, and collects them into a dict[name : str, result : RunResult]

    Raises RunPhaseError if *any* of the calls have errors. continue_on_error indicates if it should keep running other commands, otherwise
    it raises on first error
    """
    return_dict: dict[str, RunResult] = {}
    failed_names: list[str] = []

    for _named_command in named_commands:
        try:
            return_dict[_named_command.name] = run_command(_named_command.command, cwd)
        except RunCommandError as e:
            return_dict[_named_command.name] = e.run_result
            failed_names.append(_named_command.name)
            if not continue_on_error:
                break

    # raise an error if any failures
    if failed_names:
        raise RunPhaseError(failed_names=tuple(failed_names), results=return_dict)

    return return_dict


def run_preprocess(
    benchmark: Benchmark, continue_on_error=False
) -> Mapping[str, RunResult]:
    """
    Runs the preprocessing definitions, returning a mapping between the named preprocess and its run result
    """
    return _run_named_commands(
        benchmark.preprocess, benchmark.base_directory, continue_on_error
    )


def run_solver(
    benchmark: Benchmark,
    context: SolveExecutionContext,
    continue_on_error: bool = False,
) -> Mapping[str, SolverRunResult]:
    """
    Runs the solver definitions, returning a mapping between the defined solve and its result

    """
    # collapse the solver tuple into a named_command
    named_commands: tuple[NamedCommand, ...] = tuple(
        r.build_named_command(context) for r in benchmark.solver
    )

    # run the solver commands, build the results manually because we want to attach the execution context to the
    # result
    return_dict: dict[str, SolverRunResult] = {}
    failed_names: list[str] = []

    for _named_command in named_commands:
        try:
            run_result = run_command(_named_command.command, benchmark.base_directory)

            return_dict[_named_command.name] = SolverRunResult.from_run_result(
                run_result, context
            )
        except RunCommandError as e:
            return_dict[_named_command.name] = SolverRunResult.from_run_result(
                e.run_result, context
            )
            failed_names.append(_named_command.name)
            if not continue_on_error:
                break

    if failed_names:
        raise RunPhaseError(failed_names=tuple(failed_names), results=return_dict)

    return return_dict


def run_postprocess(
    benchmark: Benchmark, continue_on_error=False
) -> Mapping[str, RunResult]:
    """
    Runs the postprocessing definitions, returning a mapping between the named preprocess and its run result
    """
    return _run_named_commands(
        benchmark.postprocess, benchmark.base_directory, continue_on_error
    )


def run_evaluation(
    benchmark: Benchmark, continue_on_error: bool = False
) -> Mapping[str, EvaluationCriterionResult]:
    """
    Runs the evaluation definitions, returning a mapping between the named preprocess and its run result
    """
    return_dict: dict[str, EvaluationCriterionResult] = {}
    failed_names: list[str] = []

    for _criterion in benchmark.evaluation:
        try:
            return_dict[_criterion.name] = evaluate_criterion(
                _criterion, cwd=benchmark.base_directory
            )
        except RunCommandError as e:
            return_dict[_criterion.name] = EvaluationCriterionResult(
                _criterion.reference,
                _criterion.tolerance,
                None,
                EvaluationStatus.RUN_ERROR,
                run_result=e.run_result,
            )
            failed_names.append(_criterion.name)

            if not continue_on_error:
                break

    if failed_names:
        raise RunPhaseError(failed_names=tuple(failed_names), results=return_dict)

    return return_dict


def run_cleanup(
    benchmark: Benchmark, continue_on_error=False
) -> Mapping[str, RunResult]:
    """
    Runs the cleanup definitions, returning a mapping between the named preprocess and its run result
    """
    return _run_named_commands(
        benchmark.cleanup, benchmark.base_directory, continue_on_error
    )


class BenchmarkRunStatus(StrEnum):
    PASS = "pass"
    FAIL = "fail"


def determine_benchmark_status(result: BenchmarkRunResult) -> BenchmarkRunStatus:
    """
    Determines a pass or fail based on the results in the BenchmarkRunResult. Returns a BenchmarkRunStatus.FAIL if *any* of the steps failed.
    Missing required steps (Solver or Evaluation) will also return a BenchmarkRunStatus.FAIL
    """

    if not result.solver or not result.evaluation:
        return BenchmarkRunStatus.FAIL

    command_phases = (
        result.preprocess,
        result.solver,
        result.postprocess,
        result.cleanup,
    )
    if any(run.returncode != 0 for phase in command_phases for run in phase.values()):
        return BenchmarkRunStatus.FAIL

    if any(
        criterion.run_result.returncode != 0
        or criterion.status != EvaluationStatus.PASSED
        for criterion in result.evaluation.values()
    ):
        return BenchmarkRunStatus.FAIL

    return BenchmarkRunStatus.PASS
