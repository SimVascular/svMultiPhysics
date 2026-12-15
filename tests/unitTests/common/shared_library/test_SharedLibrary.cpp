/**
 * @file test_SharedLibrary.cpp
 * @brief Tests for loading shared libraries and their symbols.
 *
 * The tests load the fixture library libsvmp_test_shared_library, built with
 * the unit tests into the folder SHARED_LIBRARY_TEST_DIR.
 */

#include <gtest/gtest.h>

#include "Core/Exception.h"
#include "shared_library/SharedLibrary.h"

#include <string>

using svmp::DependencyException;
using svmp::SharedLibrary;

namespace {

/// @brief File name of the fixture library, without the extension.
const std::string fixture_name = "libsvmp_test_shared_library";

/// @brief File name of a library that does not exist, without the extension.
const std::string missing_name = "libsvmp_missing_shared_library";

} // namespace

TEST(SharedLibrary, CallsSymbolFromFolder) {
  const SharedLibrary library(SHARED_LIBRARY_TEST_DIR, fixture_name);

  int (*function)() = nullptr;
  *(void**)(&function) = library.get_symbol("svmp_test_shared_library_function");

  ASSERT_NE(function, nullptr);
  EXPECT_EQ(function(), 1);
}

TEST(SharedLibrary, ThrowsForMissingLibraryInFolder) {
  EXPECT_THROW(SharedLibrary(SHARED_LIBRARY_TEST_DIR, missing_name), DependencyException);
}

TEST(SharedLibrary, ThrowsForMissingFolder) {
  const std::string folder = std::string(SHARED_LIBRARY_TEST_DIR) + "/missing_folder";
  EXPECT_THROW(SharedLibrary(folder, fixture_name), DependencyException);
}

TEST(SharedLibrary, ThrowsForMissingLibraryOnLoaderPath) {
  EXPECT_THROW(SharedLibrary("", missing_name), DependencyException);
}

TEST(SharedLibrary, ThrowsForMissingSymbol) {
  const SharedLibrary library(SHARED_LIBRARY_TEST_DIR, fixture_name);
  EXPECT_THROW(library.get_symbol("svmp_missing_symbol"), DependencyException);
}

TEST(SharedLibrary, ThrowsForSymbolFromAnotherFile) {
  // dlsym also searches the dependencies of the library, so malloc is found in
  // the C library, a different file than the fixture library. The message
  // tells this error apart from a symbol that is not found at all.
  const SharedLibrary library(SHARED_LIBRARY_TEST_DIR, fixture_name);
  try {
    library.get_symbol("malloc");
    FAIL() << "get_symbol did not throw";
  } catch (const DependencyException& exception) {
    const std::string message = exception.what();
    EXPECT_NE(message.find("was loaded from"), std::string::npos) << message;
  }
}
