/**
 * @file svmp_test_shared_library.cpp
 * @brief Fixture shared library loaded by test_SharedLibrary.cpp.
 */

/// @brief Return 1, so the tests can check that the symbol was called.
extern "C" int svmp_test_shared_library_function()
{
  return 1;
}
