ci_release_version() {
  local manifest="${1:-${GITHUB_WORKSPACE:-.}/release.json}"

  python3 - "$manifest" <<'PY'
import json
import sys

with open(sys.argv[1], encoding="utf-8") as manifest:
    release = json.load(manifest)
parts = [release[key] for key in ("major", "minor", "patch", "build")]
if any(type(part) is not int or part < 0 for part in parts):
    raise SystemExit("release.json needs four non-negative integer version fields")
print(".".join(map(str, parts)))
PY
}

ci_resolve_remote_tag() {
  local remote="$1"
  local tag="$2"
  local commit

  commit=$(git ls-remote "$remote" "refs/tags/$tag^{}" | awk 'NR == 1 { print $1 }') || return 1
  if [[ -z "$commit" ]]; then
    commit=$(git ls-remote --refs "$remote" "refs/tags/$tag" | awk 'NR == 1 { print $1 }') || return 1
  fi
  if [[ ! "$commit" =~ ^[0-9a-f]{40}$ ]]; then
    echo "Tag $tag does not resolve to a full commit SHA at $remote" >&2
    return 1
  fi

  printf '%s\n' "$commit"
}

ci_commit_is_on_remote_main() {
  local commit="$1"
  local remote="$2"
  local tracking_ref="$3"

  git fetch --no-tags "$remote" "refs/heads/main:${tracking_ref}" || return 1
  git merge-base --is-ancestor "$commit" "$tracking_ref"
}

ci_commit_is_on_origin_main() {
  local commit="$1"

  ci_commit_is_on_remote_main "$commit" origin refs/remotes/origin/main
}

ci_resolve_ghcr_image() {
  local requested_image="$1"
  local digest inspect_output repository

  if [[ ! "$requested_image" =~ ^ghcr\.io/[a-z0-9._/-]+(:[A-Za-z0-9_.-]+|@sha256:[0-9a-f]{64})$ ]]; then
    echo 'Image must be a fully qualified GHCR tag or SHA-256 digest' >&2
    return 1
  fi
  inspect_output=$(docker buildx imagetools inspect "$requested_image") || return 1
  digest=$(awk '$1 == "Digest:" && !found++ { print $2 }' <<< "$inspect_output")
  if [[ ! "$digest" =~ ^sha256:[0-9a-f]{64}$ ]]; then
    echo "Could not resolve $requested_image to an image digest" >&2
    return 1
  fi
  if [[ "$requested_image" == *@* && "${requested_image##*@}" != "$digest" ]]; then
    echo "Requested digest ${requested_image##*@} resolved as $digest" >&2
    return 1
  fi
  repository=${requested_image%%@*}
  if [[ "$repository" == "$requested_image" ]]; then
    repository=${requested_image%:*}
  fi

  printf '%s %s %s@%s\n' "$repository" "$digest" "$repository" "$digest"
}

ci_ghcr_image_labels() {
  local image="$1"

  docker buildx imagetools inspect "$image" --format '{{json .Image.Config.Labels}}'
}

ci_ghcr_image_platform() {
  local image="$1"
  local platform

  platform=$(docker buildx imagetools inspect \
    "$image" --format '{{.Image.OS}} {{.Image.Architecture}}') || return 1
  printf '%s\n' "$platform"
}

ci_svzerodsolver_identity() {
  local manifest="${1:-${GITHUB_WORKSPACE:-.}/release.json}"

  python3 - "$manifest" <<'PY'
import json
import re
import sys

with open(sys.argv[1], encoding="utf-8") as manifest:
    dependency = json.load(manifest)["dependencies"]["svZeroDSolver"]
repository, tag, commit = (dependency[key] for key in ("repository", "tag", "commit"))
if (repository != "SimVascular/svZeroDSolver"
        or not isinstance(tag, str)
        or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", tag)
        or not isinstance(commit, str)
        or not re.fullmatch(r"[0-9a-f]{40}", commit)):
    raise SystemExit("release.json must pin the official svZeroDSolver repository, a tag, and a full commit SHA")
print(tag, commit)
PY
}

ci_svzerodsolver_package_identity() {
  local manifest="${1:-${GITHUB_WORKSPACE:-.}/release.json}"
  local checksum commit tag

  read -r tag commit < <(ci_svzerodsolver_identity "$manifest") || return 1
  checksum=$(python3 - "$manifest" <<'PY'
import json
import re
import sys

with open(sys.argv[1], encoding="utf-8") as manifest:
    checksum = json.load(manifest)["dependencies"]["svZeroDSolver"]["ubuntu26_package_sha256"]
if not isinstance(checksum, str) or not re.fullmatch(r"[0-9a-f]{64}", checksum):
    raise SystemExit("release.json must pin the svZeroDSolver Ubuntu 26 package checksum")
print(checksum)
PY
  ) || return 1

  printf 'SimVascular/svZeroDSolver %s %s %s\n' "$tag" "$commit" "$checksum"
}

ci_resolve_svzerodsolver() {
  local manifest="${1:-${GITHUB_WORKSPACE:-.}/release.json}"
  local tag commit remote_commit pinned

  pinned=$(ci_svzerodsolver_identity "$manifest") || return 1
  read -r tag commit <<< "$pinned"

  local remote="https://github.com/SimVascular/svZeroDSolver.git"
  remote_commit=$(ci_resolve_remote_tag "$remote" "$tag") || return 1
  if [[ "$remote_commit" != "$commit" ]]; then
    echo "svZeroDSolver tag $tag resolves to ${remote_commit:-nothing}, not pinned commit $commit" >&2
    return 1
  fi

  printf '%s\n' "$commit"
}

ci_build_svzerodsolver() {
  local jobs="$1"
  local ref="${2:-}"
  local source_commit
  local cmake_args=()
  if [ "${SVMP_OPTIMIZED_CI:-false}" = true ]; then
    cmake_args+=(-DCMAKE_BUILD_TYPE=Release)
  fi

  git clone https://github.com/SimVascular/svZeroDSolver.git
  if [ -n "$ref" ]; then
    git -C svZeroDSolver checkout --detach "$ref" || return 1
  fi
  source_commit=$(git -C svZeroDSolver rev-parse HEAD) || return 1
  printf 'svZeroDSolver source commit: %s\n' "$source_commit"
  mkdir svZeroDSolver/build
  (
    cd svZeroDSolver/build
    cmake .. "${cmake_args[@]}" \
      -DCMAKE_PROJECT_svZeroDSolver_INCLUDE="$GITHUB_WORKSPACE/Code/ThirdParty/eigen/share/eigen3/cmake/Eigen3Config.cmake" \
      -DFETCHCONTENT_SOURCE_DIR_EIGEN="$GITHUB_WORKSPACE/Code/ThirdParty/eigen"
    make -j"$jobs"
  )
}

# Build only the svOneDSolver interface library, at the commit pinned in
# release.json. svOneDSolver has no release tag with the 3D-1D interface, so the
# pin is a commit, checked to be on the svOneDSolver master branch.
ci_build_svonedsolver() {
  local jobs="$1"
  local manifest="${2:-${GITHUB_WORKSPACE:-.}/release.json}"
  local commit

  commit=$(python3 - "$manifest" <<'PY'
import json
import re
import sys

with open(sys.argv[1], encoding="utf-8") as manifest:
    dependency = json.load(manifest)["dependencies"]["svOneDSolver"]
repository, commit = (dependency[key] for key in ("repository", "commit"))
if (repository != "SimVascular/svOneDSolver"
        or not isinstance(commit, str)
        or not re.fullmatch(r"[0-9a-f]{40}", commit)):
    raise SystemExit("release.json must pin the official svOneDSolver repository and a full commit SHA")
print(commit)
PY
  ) || return 1

  git clone https://github.com/SimVascular/svOneDSolver.git || return 1
  if ! git -C svOneDSolver merge-base --is-ancestor "$commit" origin/master; then
    echo "svOneDSolver commit $commit is not on the master branch" >&2
    return 1
  fi
  git -C svOneDSolver checkout --detach "$commit" || return 1
  printf 'svOneDSolver source commit: %s\n' "$commit"
  mkdir svOneDSolver/build
  (
    cd svOneDSolver/build
    cmake .. -DENABLE_UNIT_TEST=OFF -DENABLE_INTERFACE_LIBRARY=ON
    make -j"$jobs" svoned_interface
  )
}

ci_build_solver() {
  local build_dir="$1"
  local jobs="$2"
  shift 2

  local cmake_args=(-DENABLE_COVERAGE=ON -DENABLE_ARRAY_INDEX_CHECKING=ON)
  if [ "${SVMP_OPTIMIZED_CI:-false}" = true ]; then
    cmake_args=(-DCMAKE_BUILD_TYPE="${SVMP_CMAKE_BUILD_TYPE:-Release}" -DENABLE_COVERAGE=OFF -DENABLE_ARRAY_INDEX_CHECKING=OFF)
  fi

  mkdir "$build_dir"
  (
    cd "$build_dir"
    cmake "${cmake_args[@]}" -DENABLE_UNIT_TEST=ON "$@" ..
    make -j"$jobs"
  )
}

ci_run_rank_tests() {
  local rank="$1"
  local workers="$2"
  shift 2

  echo "Running rank-$rank tests with $workers worker(s)"
  SVMP_TEST_PROCS="$rank" pytest -v -rfEP --durations=0 "$@" -n "$workers" --dist=loadfile
}

ci_run_integration_tests() {
  local single_rank_workers="$1"
  local multi_rank_workers="$2"
  local rank
  local ranks=()

  # The sv0D and sv1D test cases leave the interface library folders unset, so
  # the solver's dlopen finds the libraries through the dynamic loader search
  # path.
  local lib_dirs="$GITHUB_WORKSPACE/svZeroDSolver/build/src/interface:$GITHUB_WORKSPACE/svOneDSolver/build/lib"
  if [ "$(uname)" = Darwin ]; then
    # Setting DYLD_FALLBACK_LIBRARY_PATH replaces its default folders, so they
    # are kept when the variable is unset.
    export DYLD_FALLBACK_LIBRARY_PATH="$lib_dirs:${DYLD_FALLBACK_LIBRARY_PATH:-/usr/local/lib:/usr/lib}"
  else
    export LD_LIBRARY_PATH="$lib_dirs${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
  fi

  # pytest runs from the activated environment, not through 'conda run':
  # 'conda run' relaunches through the first bash on PATH, and on macOS
  # System Integrity Protection removes DYLD_* variables when /bin/bash starts.
  eval "$(conda shell.bash hook)"
  conda activate svmultiphysics

  git lfs pull
  cd tests
  if [ "${SVMP_PARALLEL_INTEGRATION_TESTS:-false}" = true ]; then
    pip install pytest-xdist
    IFS=, read -r -a ranks <<< "${SVMP_TEST_PROCS-1,3,4}"
    for rank in "${ranks[@]}"; do
      if [ "$rank" = 1 ]; then
        ci_run_rank_tests "$rank" "$single_rank_workers"
      else
        ci_run_rank_tests "$rank" "$multi_rank_workers" --ignore=test_shell.py
      fi
    done
  else
    pytest -v -rfEP --durations=0
  fi
}

ci_installed_svmultiphysics_paths() {
  local executable="${SVMP_SOLVER_EXECUTABLE:-}"
  local interface

  if [ -z "$executable" ]; then
    executable=$(find /usr/local/sv/svMultiPhysics -type f -name svmultiphysics -executable -print -quit) || return 1
  fi
  interface=$(find /usr/local/sv/svZeroDSolver -type f -name libsvzero_interface.so -print -quit) || return 1
  if [ ! -x "$executable" ]; then
    echo 'Could not locate the installed svMultiPhysics executable' >&2
    return 1
  fi
  if [ ! -f "$interface" ]; then
    echo 'Could not locate the installed svZeroDSolver interface library' >&2
    return 1
  fi

  printf '%s %s\n' "$executable" "$interface"
}

ci_check_installed_svmultiphysics_version() {
  local version="$1"
  local tag="$2"
  local commit="$3"
  local configuration="$4"
  local executable interface actual expected

  read -r executable interface < <(ci_installed_svmultiphysics_paths) || return 1
  actual=$("$executable" --version) || return 1
  expected="[svMultiPhysics] version $version tag $tag commit $commit configuration $configuration"
  if [ "$actual" != "$expected" ]; then
    echo "Expected: $expected" >&2
    echo "Actual:   $actual" >&2
    return 1
  fi
  printf '%s\n' "$actual"
}

ci_check_installed_svmultiphysics_libraries() {
  local executable interface libraries

  read -r executable interface < <(ci_installed_svmultiphysics_paths) || return 1
  libraries=$(ldd "$executable") || return 1
  if grep 'not found' <<< "$libraries"; then
    echo 'svMultiPhysics has missing shared-library dependencies' >&2
    return 1
  fi
  libraries=$(ldd "$interface") || return 1
  if grep 'not found' <<< "$libraries"; then
    echo 'svZeroDSolver has missing shared-library dependencies' >&2
    return 1
  fi
}

ci_check_installed_svmultiphysics_mpi() {
  local rank
  local ranks=()

  IFS=, read -r -a ranks <<< "${SVMP_TEST_PROCS:-1,3,4}"
  for rank in "${ranks[@]}"; do
    mpirun --oversubscribe -np "$rank" /bin/true || return 1
  done
}

ci_run_installed_svmultiphysics_tests() {
  local result_file="$1"
  local conda_executable="${2:-conda}"
  local executable interface

  read -r executable interface < <(ci_installed_svmultiphysics_paths) || return 1
  # Test fixtures of releases that set the Shared_library tag expect the
  # svZeroDSolver interface library in the svZeroDSolver build folder. Fixtures
  # without the tag find the library through the dynamic loader path.
  mkdir -p "$(dirname "$result_file")" "${GITHUB_WORKSPACE}/svZeroDSolver/build/src/interface"
  ln -sfn "$interface" "${GITHUB_WORKSPACE}/svZeroDSolver/build/src/interface/libsvzero_interface.so"
  export SVMP_SOLVER_EXECUTABLE="$executable"
  # The installed packages and images do not ship the svOneDSolver interface
  # library, so the 3D-1D coupling test cannot run against them. It runs in the
  # jobs that build svOneDSolver from source.
  (
    cd "${GITHUB_WORKSPACE}/tests"
    "$conda_executable" run --no-capture-output -n svmultiphysics \
      pytest -v -rfEP --durations=0 --ignore=test_release_identity.py \
      --deselect test_fluid.py::test_Tpipe_svOneD_2faces \
      --junitxml="$result_file"
  )
}
