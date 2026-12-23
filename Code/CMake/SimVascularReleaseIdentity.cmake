# Resolve the identity from the source tree, never from the workflow checkout.
get_filename_component(SV_REPOSITORY_ROOT "${CMAKE_CURRENT_LIST_DIR}/../.." ABSOLUTE)
execute_process(
  COMMAND git -C "${SV_REPOSITORY_ROOT}" rev-parse --verify HEAD
  OUTPUT_VARIABLE SV_SOURCE_COMMIT
  OUTPUT_STRIP_TRAILING_WHITESPACE
  ERROR_VARIABLE _sv_git_error
  ERROR_STRIP_TRAILING_WHITESPACE
  RESULT_VARIABLE _sv_git_result)
if(NOT _sv_git_result STREQUAL "0")
  if(EXISTS "${SV_REPOSITORY_ROOT}/.git")
    message(FATAL_ERROR
      "Cannot resolve Git HEAD in ${SV_REPOSITORY_ROOT}.\n"
      "git rev-parse --verify HEAD failed (${_sv_git_result}):\n${_sv_git_error}")
  endif()
  set(SV_SOURCE_COMMIT "unknown")
else()
  execute_process(
    COMMAND git -C "${SV_REPOSITORY_ROOT}" symbolic-ref --quiet HEAD
    OUTPUT_VARIABLE _sv_branch_ref
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_QUIET)
  # In a worktree, HEAD stays unchanged as the checked-out branch advances.
  foreach(_sv_git_ref HEAD "${_sv_branch_ref}")
    if(_sv_git_ref STREQUAL "")
      continue()
    endif()
    execute_process(
      COMMAND git -C "${SV_REPOSITORY_ROOT}" rev-parse --git-path "${_sv_git_ref}"
      OUTPUT_VARIABLE _sv_git_ref_path
      OUTPUT_STRIP_TRAILING_WHITESPACE
      ERROR_QUIET
      RESULT_VARIABLE _sv_git_path_result)
    if(_sv_git_path_result EQUAL 0)
      get_filename_component(_sv_git_ref_path "${_sv_git_ref_path}" ABSOLUTE
        BASE_DIR "${SV_REPOSITORY_ROOT}")
      set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${_sv_git_ref_path}")
    endif()
  endforeach()
endif()
execute_process(
  COMMAND git -C "${SV_REPOSITORY_ROOT}" status --porcelain --untracked-files=normal
  OUTPUT_VARIABLE _sv_status
  ERROR_QUIET
  RESULT_VARIABLE _sv_status_result)

set(SV_PACKAGE_VERSION "" CACHE STRING "Four-part version from release.json")
file(READ "${SV_REPOSITORY_ROOT}/release.json" _sv_release_json)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${SV_REPOSITORY_ROOT}/release.json")
foreach(_part major minor patch build)
  string(JSON _value ERROR_VARIABLE _error GET "${_sv_release_json}" "${_part}")
  if(_error OR NOT _value MATCHES "^[0-9]+$")
    message(FATAL_ERROR "release.json must contain a numeric ${_part}")
  endif()
  list(APPEND _sv_version_parts "${_value}")
endforeach()
list(JOIN _sv_version_parts "." _sv_manifest_version)
if(SV_PACKAGE_VERSION AND NOT SV_PACKAGE_VERSION STREQUAL _sv_manifest_version)
  message(FATAL_ERROR "SV_PACKAGE_VERSION disagrees with release.json: ${SV_PACKAGE_VERSION} != ${_sv_manifest_version}")
endif()
set(SV_PACKAGE_VERSION "${_sv_manifest_version}")

if(SV_SOURCE_COMMIT STREQUAL "unknown")
  set(SV_RELEASE_TAG "unknown")
elseif(_sv_status_result EQUAL 0 AND _sv_status STREQUAL "")
  set(SV_RELEASE_TAG "untagged")
  foreach(_sv_candidate "v${SV_PACKAGE_VERSION}" "v${SV_PACKAGE_VERSION}-rc" "v${SV_PACKAGE_VERSION}-dev")
    execute_process(
      COMMAND git -C "${SV_REPOSITORY_ROOT}" rev-parse --verify --quiet "refs/tags/${_sv_candidate}^{commit}"
      OUTPUT_VARIABLE _sv_candidate_commit
      OUTPUT_STRIP_TRAILING_WHITESPACE
      RESULT_VARIABLE _sv_candidate_result)
    if(_sv_candidate_result EQUAL 0 AND _sv_candidate_commit STREQUAL SV_SOURCE_COMMIT)
      set(SV_RELEASE_TAG "${_sv_candidate}")
      break()
    endif()
  endforeach()
else()
  set(SV_RELEASE_TAG "uncommitted")
endif()

if(SV_RELEASE_PACKAGE)
  if(NOT SV_ENABLE_DISTRIBUTION)
    message(FATAL_ERROR "SV_RELEASE_PACKAGE requires SV_ENABLE_DISTRIBUTION")
  endif()
  if(NOT _sv_status_result EQUAL 0 OR NOT _sv_status STREQUAL "")
    message(FATAL_ERROR "Release builds require a clean source tree")
  endif()
  execute_process(
    COMMAND git -C "${SV_REPOSITORY_ROOT}" rev-parse --verify "refs/tags/v${SV_PACKAGE_VERSION}^{commit}"
    OUTPUT_VARIABLE _sv_tag_commit
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_QUIET
    RESULT_VARIABLE _sv_tag_result)
  if(_sv_tag_result EQUAL 0 AND NOT _sv_tag_commit STREQUAL SV_SOURCE_COMMIT)
    message(FATAL_ERROR "Release tag v${SV_PACKAGE_VERSION} points to another source commit, not ${SV_SOURCE_COMMIT}")
  endif()
  if(NOT _sv_tag_result EQUAL 0 AND NOT SV_TAG_AFTER_VALIDATION)
    message(FATAL_ERROR "Release tag v${SV_PACKAGE_VERSION} must exist and point to source commit ${SV_SOURCE_COMMIT}")
  endif()
  set(SV_RELEASE_TAG "v${SV_PACKAGE_VERSION}")
endif()

message(STATUS "svMultiPhysics source: ${SV_RELEASE_TAG} (${SV_SOURCE_COMMIT})")
