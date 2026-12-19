import json
import re
import shutil
import subprocess
import time
from datetime import datetime
from pathlib import Path

import pytest

from .conftest import (OVERSUBSCRIBE_FLAG, cmake_cache_path_for, cpp_exec,
                       read_cmake_cache_variable)


def _init_test_repo(source):
    subprocess.run(["git", "init", "-q", str(source)], check=True)
    for key in ("commit.gpgSign", "tag.gpgSign"):
        subprocess.run(["git", "-C", str(source), "config", "--local", key, "false"],
                       check=True)


def test_release_manifest_and_tag_must_match(tmp_path):
    source = tmp_path / "source"
    module_dir = source / "Code" / "CMake"
    module_dir.mkdir(parents=True)
    repo = Path(__file__).resolve().parents[1]
    shutil.copyfile(repo / "Code/CMake/SimVascularReleaseIdentity.cmake",
                    module_dir / "SimVascularReleaseIdentity.cmake")
    (source / "release.json").write_text(json.dumps({
        "major": 1, "minor": 0, "patch": 0, "build": 2,
    }))
    check = source / "check.cmake"
    check.write_text(
        f'include("{module_dir / "SimVascularReleaseIdentity.cmake"}")\n'
        'if(NOT SV_PACKAGE_VERSION STREQUAL "1.0.0.2")\n'
        '  message(FATAL_ERROR "Incorrect release version")\n'
        'endif()\n'
    )
    _init_test_repo(source)
    subprocess.run(["git", "-C", str(source), "add", "."], check=True)
    subprocess.run(["git", "-C", str(source), "-c", "user.name=Test",
                    "-c", "user.email=test@example.com", "commit", "-qm", "fixture"], check=True)
    command = ["cmake", "-DSV_ENABLE_DISTRIBUTION=ON",
               "-DSV_RELEASE_PACKAGE=ON", "-P", str(check)]

    developer_build = subprocess.run(
        ["cmake", "-P", str(check)], capture_output=True, text=True,
    )
    assert developer_build.returncode == 0, developer_build.stderr

    local_package = subprocess.run(
        ["cmake", "-DSV_ENABLE_DISTRIBUTION=ON", "-P", str(check)],
        capture_output=True, text=True,
    )
    assert local_package.returncode == 0, local_package.stderr

    missing_tag = subprocess.run(command, capture_output=True, text=True)
    assert missing_tag.returncode != 0
    assert "must exist and point to source commit" in missing_tag.stderr

    deferred_tag = subprocess.run(
        ["cmake", "-DSV_ENABLE_DISTRIBUTION=ON", "-DSV_RELEASE_PACKAGE=ON",
         "-DSV_TAG_AFTER_VALIDATION=ON", "-P", str(check)],
        capture_output=True, text=True,
    )
    assert deferred_tag.returncode == 0, deferred_tag.stderr
    assert "svMultiPhysics source: v1.0.0.2" in deferred_tag.stdout

    subprocess.run(["git", "-C", str(source), "tag", "v1.0.0.2"], check=True)
    assert subprocess.run(command, capture_output=True, text=True).returncode == 0
    (source / "release.json").write_text((source / "release.json").read_text() + "\n")
    assert subprocess.run(
        ["cmake", "-DSV_ENABLE_DISTRIBUTION=ON", "-P", str(check)],
        capture_output=True, text=True,
    ).returncode == 0
    dirty_source = subprocess.run(command, capture_output=True, text=True)
    assert dirty_source.returncode != 0
    assert "clean source tree" in dirty_source.stderr
    subprocess.run(["git", "-C", str(source), "restore", "release.json"], check=True)

    subprocess.run(["git", "-C", str(source), "-c", "user.name=Test",
                    "-c", "user.email=test@example.com", "commit", "--allow-empty",
                    "-qm", "later commit"], check=True)
    moved_source = subprocess.run(command, capture_output=True, text=True)
    assert moved_source.returncode != 0
    assert "points to another source commit" in moved_source.stderr
    deferred_wrong_tag = subprocess.run(
        ["cmake", "-DSV_ENABLE_DISTRIBUTION=ON", "-DSV_RELEASE_PACKAGE=ON",
         "-DSV_TAG_AFTER_VALIDATION=ON", "-P", str(check)],
        capture_output=True, text=True,
    )
    assert deferred_wrong_tag.returncode != 0
    assert "points to another source commit" in deferred_wrong_tag.stderr


def test_top_level_build_forwards_deferred_tag_option():
    cmake_lists = (Path(__file__).resolve().parents[1] / "CMakeLists.txt").read_text()
    assert "-DSV_TAG_AFTER_VALIDATION:BOOL=${SV_TAG_AFTER_VALIDATION}" in cmake_lists
    assert "-DSV_PACKAGE_VERSION:STRING=${SV_PACKAGE_VERSION}" not in cmake_lists


@pytest.mark.parametrize("git_metadata", ["none", "directory", "file"])
def test_unresolved_git_head(tmp_path, git_metadata):
    source = tmp_path / "source"
    module_dir = source / "Code" / "CMake"
    module_dir.mkdir(parents=True)
    repo = Path(__file__).resolve().parents[1]
    module = module_dir / "SimVascularReleaseIdentity.cmake"
    shutil.copyfile(repo / "Code/CMake/SimVascularReleaseIdentity.cmake", module)
    (source / "release.json").write_text(json.dumps({
        "major": 1, "minor": 0, "patch": 0, "build": 2,
    }))
    if git_metadata == "directory":
        _init_test_repo(source)
    elif git_metadata == "file":
        subprocess.run(["git", "init", "-q", "--separate-git-dir",
                        str(tmp_path / "git-dir"), str(source)], check=True)

    result = subprocess.run(["cmake", "-P", str(module)],
                            capture_output=True, text=True)
    if git_metadata == "none":
        assert result.returncode == 0, result.stderr
        assert "svMultiPhysics source: unknown (unknown)" in result.stdout
    else:
        git = subprocess.run(["git", "-C", str(source), "rev-parse", "--verify", "HEAD"],
                             capture_output=True, text=True)
        assert result.returncode != 0
        assert "Cannot resolve Git HEAD" in result.stderr
        assert git.stderr.strip() and git.stderr.strip() in result.stderr


def test_developer_build_prefers_matching_release_tag(tmp_path):
    source = tmp_path / "source"
    module_dir = source / "Code" / "CMake"
    module_dir.mkdir(parents=True)
    repo = Path(__file__).resolve().parents[1]
    shutil.copyfile(repo / "Code/CMake/SimVascularReleaseIdentity.cmake",
                    module_dir / "SimVascularReleaseIdentity.cmake")
    (source / "release.json").write_text(json.dumps({
        "major": 1, "minor": 0, "patch": 0, "build": 2,
    }))
    check = source / "check.cmake"
    check.write_text(f'include("{module_dir / "SimVascularReleaseIdentity.cmake"}")\n')
    _init_test_repo(source)
    subprocess.run(["git", "-C", str(source), "add", "."], check=True)
    subprocess.run(["git", "-C", str(source), "-c", "user.name=Test",
                    "-c", "user.email=test@example.com", "commit", "-qm", "fixture"], check=True)

    def reported_tag():
        result = subprocess.run(["cmake", "-P", str(check)], capture_output=True, text=True)
        assert result.returncode == 0, result.stdout + result.stderr
        return result.stdout

    subprocess.run(["git", "-C", str(source), "tag", "March_2025"], check=True)
    assert "svMultiPhysics source: untagged" in reported_tag()
    for tag in ("v1.0.0.2-dev", "v1.0.0.2-rc"):
        subprocess.run(["git", "-C", str(source), "tag", tag], check=True)
        assert f"svMultiPhysics source: {tag}" in reported_tag()
    subprocess.run(["git", "-C", str(source), "-c", "user.name=Test",
                    "-c", "user.email=test@example.com", "tag", "-a", "v1.0.0.2",
                    "-m", "final"], check=True)
    assert "svMultiPhysics source: v1.0.0.2" in reported_tag()


def test_release_manifest_change_reconfigures_reused_build(tmp_path):
    source = tmp_path / "source"
    module_dir = source / "Code" / "CMake"
    module_dir.mkdir(parents=True)
    repo = Path(__file__).resolve().parents[1]
    shutil.copyfile(repo / "Code/CMake/SimVascularReleaseIdentity.cmake",
                    module_dir / "SimVascularReleaseIdentity.cmake")
    manifest = source / "release.json"
    manifest.write_text(json.dumps({"major": 1, "minor": 0, "patch": 0, "build": 2}))
    (source / "CMakeLists.txt").write_text(
        "cmake_minimum_required(VERSION 3.22)\n"
        "project(release_identity NONE)\n"
        f'include("{module_dir / "SimVascularReleaseIdentity.cmake"}")\n'
        'file(WRITE "${CMAKE_BINARY_DIR}/version.txt" "${SV_PACKAGE_VERSION}")\n'
    )
    build = tmp_path / "build"
    configured = subprocess.run(["cmake", "-S", str(source), "-B", str(build)],
                                capture_output=True, text=True)
    assert configured.returncode == 0, configured.stdout + configured.stderr
    assert (build / "version.txt").read_text() == "1.0.0.2"

    time.sleep(1.1)
    manifest.write_text(json.dumps({"major": 1, "minor": 0, "patch": 0, "build": 3}))
    rebuilt = subprocess.run(["cmake", "--build", str(build)], capture_output=True, text=True)
    assert rebuilt.returncode == 0, rebuilt.stdout + rebuilt.stderr
    assert (build / "version.txt").read_text() == "1.0.0.3"

    mismatch = subprocess.run(
        ["cmake", "-S", str(source), "-B", str(tmp_path / "explicit"),
         "-DSV_PACKAGE_VERSION=1.0.0.2"], capture_output=True, text=True,
    )
    assert mismatch.returncode != 0
    assert "SV_PACKAGE_VERSION disagrees with release.json" in mismatch.stderr


def test_new_commit_reconfigures_reused_build(tmp_path):
    source = tmp_path / "source"
    module_dir = source / "Code" / "CMake"
    module_dir.mkdir(parents=True)
    repo = Path(__file__).resolve().parents[1]
    shutil.copyfile(repo / "Code/CMake/SimVascularReleaseIdentity.cmake",
                    module_dir / "SimVascularReleaseIdentity.cmake")
    (source / "release.json").write_text(json.dumps({
        "major": 1, "minor": 0, "patch": 0, "build": 2,
    }))
    (source / "CMakeLists.txt").write_text(
        "cmake_minimum_required(VERSION 3.22)\n"
        "project(release_identity NONE)\n"
        f'include("{module_dir / "SimVascularReleaseIdentity.cmake"}")\n'
        'file(WRITE "${CMAKE_BINARY_DIR}/identity.txt" "${SV_SOURCE_COMMIT}")\n'
    )
    _init_test_repo(source)
    subprocess.run(["git", "-C", str(source), "add", "."], check=True)
    commit = ["git", "-C", str(source), "-c", "user.name=Test",
              "-c", "user.email=test@example.com", "commit", "-qm"]
    subprocess.run(commit + ["first"], check=True)

    build = tmp_path / "build"
    configured = subprocess.run(["cmake", "-S", str(source), "-B", str(build)],
                                capture_output=True, text=True)
    assert configured.returncode == 0, configured.stdout + configured.stderr
    first_commit = subprocess.check_output(["git", "-C", str(source), "rev-parse", "HEAD"], text=True).strip()
    assert (build / "identity.txt").read_text() == first_commit

    time.sleep(1.1)
    (source / "tracked.txt").write_text("second commit\n")
    subprocess.run(["git", "-C", str(source), "add", "tracked.txt"], check=True)
    subprocess.run(commit + ["second"], check=True)
    second_commit = subprocess.check_output(["git", "-C", str(source), "rev-parse", "HEAD"], text=True).strip()
    rebuilt = subprocess.run(["cmake", "--build", str(build)], capture_output=True, text=True)
    assert rebuilt.returncode == 0, rebuilt.stdout + rebuilt.stderr
    assert (build / "identity.txt").read_text() == second_commit


def test_ci_helper_resolves_pinned_svzerodsolver_without_jq(tmp_path):
    commit = "62aecfece16302879257dc4b6a8a93ea19ebf19d"
    manifest = tmp_path / "release.json"
    manifest.write_text(json.dumps({"dependencies": {"svZeroDSolver": {
        "repository": "SimVascular/svZeroDSolver", "tag": "v3.2", "commit": commit,
    }}}))
    helper = Path(__file__).resolve().parents[1] / ".github/actions/ci-helpers.sh"
    identity = subprocess.run(
        ["bash", "-c", f'source "{helper}"; ci_svzerodsolver_identity "{manifest}"'],
        capture_output=True, text=True,
    )
    assert identity.returncode == 0, identity.stderr
    assert identity.stdout.strip() == f"v3.2 {commit}"
    script = (f'source "{helper}"; '
              f'git() {{ printf "%s\\n" "{commit}"; }}; '
              f'ci_resolve_svzerodsolver "{manifest}"')
    result = subprocess.run(["bash", "-c", script], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == commit


def test_ubuntu_package_name_and_metadata(tmp_path):
    repo = Path(__file__).resolve().parents[1]
    cmake_lists = (
        'cmake_minimum_required(VERSION 3.22)\n'
        'project(release_identity C CXX)\n'
        'set(APPLE FALSE)\n'
        'set(LINUX TRUE)\n'
        'set(LSB_DISTRIB Ubuntu)\n'
        'set(LSB_VERSION 26.04)\n'
        'set(SV_INSTALL_RUNTIME_DIR bin)\n'
        'set(SV_MAJOR_VERSION 1)\n'
        'set(SV_MINOR_VERSION 0)\n'
        'set(SV_PATCH_VERSION 0)\n'
        'set(SV_PACKAGE_VERSION 1.0.0.2)\n'
        'set(SV_FULL_VERSION 1.0.0.2)\n'
        f'add_subdirectory("{repo / "Distribution"}" distribution)\n'
    )
    (tmp_path / "CMakeLists.txt").write_text(cmake_lists)
    for release_package in (False, True):
        for configuration in ("default", "trilinos"):
            build = tmp_path / (configuration + ("-release" if release_package else "-local"))
            result = subprocess.run(
                ["cmake", "-S", str(tmp_path), "-B", str(build),
                 f"-DSV_RELEASE_PACKAGE={'ON' if release_package else 'OFF'}",
                 f"-DSV_USE_TRILINOS={'ON' if configuration == 'trilinos' else 'OFF'}"],
                capture_output=True, text=True,
            )
            assert result.returncode == 0, result.stdout + result.stderr
            config = (build / "CPackConfig.cmake").read_text()
            suffix = "" if release_package else "-local"
            version = "1.0.0.2" if release_package else "1.0.0.2~local"
            assert (f'set(CPACK_PACKAGE_FILE_NAME '
                    f'"svMultiPhysics-Ubuntu-26-{configuration}-1.0.0.2{suffix}")') in config
            assert f'set(CPACK_DEBIAN_PACKAGE_VERSION "{version}")' in config


def test_solver_reports_tag_and_commit():
    result = subprocess.run(
        [cpp_exec, "--version"], capture_output=True, text=True, timeout=30,
    )
    assert result.returncode == 0, result.stderr
    version = re.fullmatch(
        r"\[svMultiPhysics\] version [0-9]+(?:\.[0-9]+){3} "
        r"tag \S+ commit ([0-9a-f]{40}|unknown) "
        r"configuration (default|trilinos|petsc|trilinos-petsc) "
        r"build_type (\S+)\n",
        result.stdout,
    )
    assert version
    configured_type = read_cmake_cache_variable(cmake_cache_path_for(cpp_exec), "CMAKE_BUILD_TYPE")
    if configured_type:
        assert version.group(3) == configured_type


def test_solver_reports_architecture_once_per_node():
    command = ["mpirun"]
    if OVERSUBSCRIBE_FLAG:
        command.append(OVERSUBSCRIBE_FLAG)
    command.extend(["-np", "2", cpp_exec, "--architecture"])
    result = subprocess.run(command, capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stderr
    lines = result.stdout.splitlines()
    assert len(lines) == 2
    assert lines[0].startswith("[svMultiPhysics] rank 0/2 version ")
    assert re.match(
        r"\[svMultiPhysics\] node \S+ ranks 0-1/2 architecture ",
        lines[1],
    )
    memory = re.search(r" physical_memory_bytes ([0-9]+) node_gpus ", lines[1])
    assert memory
    assert int(memory.group(1)) > 0
    assert len(re.findall(r" node_gpus \S+\n", result.stdout)) == 1


def test_normal_solver_run_reports_release_identity(tmp_path):
    result = subprocess.run(
        [cpp_exec, str(tmp_path / "missing.xml")],
        capture_output=True, text=True, timeout=30,
    )
    assert result.returncode != 0
    assert "[svMultiPhysics] rank 0/1 version " in result.stdout
    assert re.search(
        r"\[svMultiPhysics\] node \S+ ranks 0/1 architecture ",
        result.stdout,
    )


@pytest.mark.parametrize("results_folder", [None, "custom-results"])
def test_successful_solver_run_reports_phase_timings(tmp_path, results_folder):
    case = Path(__file__).resolve().parent / "cases/fluid/pipe_RCR_3d"
    shutil.copytree(case / "mesh", tmp_path / "mesh")
    for name in ("solver.xml", "lumen_inlet.flow"):
        shutil.copyfile(case / name, tmp_path / name)
    if results_folder:
        solver_xml = tmp_path / "solver.xml"
        solver_xml.write_text(solver_xml.read_text().replace(
            "<GeneralSimulationParameters>",
            "<GeneralSimulationParameters>\n"
            f"  <Save_results_in_folder> {results_folder} </Save_results_in_folder>",
            1,
        ))

    command = ["mpirun"]
    if OVERSUBSCRIBE_FLAG:
        command.append(OVERSUBSCRIBE_FLAG)
    command.extend(["-np", "2", cpp_exec, "solver.xml"])
    result = subprocess.run(command, cwd=tmp_path, capture_output=True, text=True, timeout=90)
    assert result.returncode == 0, result.stdout + result.stderr
    assert result.stdout.count("[svMultiPhysics] Performance summary") == 1
    output_directory = tmp_path / (results_folder or "2-procs")
    reports = list(output_directory.glob("performance_summary_*.txt"))
    assert len(reports) == 1
    timestamp = re.fullmatch(r"performance_summary_(\d{8}T\d{6}Z)\.txt", reports[0].name)
    assert timestamp
    started_at = datetime.strptime(timestamp.group(1), "%Y%m%dT%H%M%SZ")
    assert f"  Started at: {started_at:%Y-%m-%dT%H:%M:%SZ}\n" in result.stdout
    summary = result.stdout[result.stdout.index("[svMultiPhysics] Performance summary"):]
    assert reports[0].read_text() == summary
    version = re.search(
        r"^\[svMultiPhysics\] rank 0/2 version (\S+) tag (\S+) "
        r"commit (\S+) configuration (\S+) build_type (\S+)$",
        result.stdout, re.MULTILINE,
    )
    assert version
    for label, value in zip(
        ("Solver version", "Source tag", "Source commit", "Configuration", "Build type"),
        version.groups(),
    ):
        assert f"  {label}: {value}\n" in summary
    nodes = re.findall(r"^\[svMultiPhysics\] (node .* architecture .*)$",
                       result.stdout, re.MULTILINE)
    assert len(nodes) == 1
    assert "  Compute nodes:\n" in summary
    assert f"    {nodes[0]}\n" in summary
    assert "  Input: solver.xml\n" in result.stdout
    assert "  Status: completed\n" in result.stdout
    assert "  MPI ranks: 2 on 1 node\n" in result.stdout
    assert "  Time steps: 2\n" in result.stdout
    newton = re.search(r"^  Newton iterations: (\d+)$", result.stdout, re.MULTILINE)
    linear = re.search(r"^  Linear solves: (\d+)$", result.stdout, re.MULTILINE)
    assert newton and int(newton.group(1)) > 0
    assert linear and int(linear.group(1)) > 0
    wall = re.search(r"^  Solver wall time: ([0-9]+\.[0-9]{3}) s$", result.stdout, re.MULTILINE)
    assert wall and float(wall.group(1)) > 0
    assert "  Main phases (share of total time):\n" in summary
    assert "  Within time stepping (share of time stepping):\n" in summary

    rows = re.findall(
        r"^  (Read input and mesh|Distribute mesh|Initialize solver|"
        r"Time stepping \(including I/O\)|Finalize solver|Other overhead|"
        r"Assemble systems|Linear solves|Update/coupling and other work|"
        r"Write results and restart files)\s+"
        r"([0-9]+\.[0-9]{3}) s\s+([0-9]+\.[0-9]{3}) s\s+"
        r"([0-9]+\.[0-9]{3}) s\s+(\d+)\s+([0-9]+\.[0-9])%$",
        result.stdout,
        re.MULTILINE,
    )
    assert [row[0] for row in rows] == [
        "Read input and mesh", "Distribute mesh", "Initialize solver",
        "Time stepping (including I/O)", "Finalize solver", "Other overhead",
        "Assemble systems", "Linear solves", "Update/coupling and other work",
        "Write results and restart files",
    ]
    for _, minimum, mean, maximum, slowest_rank, share in rows:
        assert float(minimum) <= float(mean) <= float(maximum)
        assert int(slowest_rank) in (0, 1)
        assert 0 <= float(share) <= 100
    assert abs(sum(float(row[5]) for row in rows[:6]) - 100) < 0.5
    assert abs(sum(float(row[5]) for row in rows[6:]) - 100) < 0.5
