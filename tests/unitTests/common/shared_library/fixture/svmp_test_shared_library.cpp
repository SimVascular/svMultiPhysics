/**
 * @file svmp_test_shared_library.cpp
 * @brief Fixture shared library loaded by test_SharedLibrary.cpp.
 */

#include <cstdlib>

/// @brief Return 1, so the tests can check that the symbol was called.
extern "C" int svmp_test_shared_library_function()
{
  return 1;
}

/// @brief Allocate memory with malloc.
///
/// The returned pointer leaves the library, so the compiler cannot remove the
/// call, and the linker keeps the C library as a dependency of this library.
/// The tests rely on this to find malloc through this library with dlsym.
///
/// @param[in] size Number of bytes to allocate.
///
/// @return The allocated memory.
extern "C" void* svmp_test_shared_library_allocate(std::size_t size)
{
  return std::malloc(size);
}
