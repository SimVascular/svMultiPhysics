// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#ifndef SVMP_COMMON_SHARED_LIBRARY_SHAREDLIBRARY_H
#define SVMP_COMMON_SHARED_LIBRARY_SHAREDLIBRARY_H

#include <string>

namespace svmp {

/**
 * @brief A shared library opened with dlopen and closed on destruction.
 *
 * The library file is <name>.dylib on macOS and <name>.so otherwise.
 * With an empty folder, dlopen searches for that file name, in order:
 * - on Linux: LD_LIBRARY_PATH, the executable's rpath, the folders registered
 *   with ldconfig, then the system library folders;
 * - on macOS: DYLD_LIBRARY_PATH, the executable's rpath, the current working
 *   directory, then DYLD_FALLBACK_LIBRARY_PATH (/usr/local/lib and /usr/lib if
 *   unset).
 *
 * With a folder, the library must be loaded from that folder: on macOS, a file
 * with the same name in a DYLD_LIBRARY_PATH folder takes precedence over the
 * given path, and get_symbol() detects this.
 */
class SharedLibrary {
 public:
  /**
   * @brief Open a shared library.
   *
   * @param[in] folder Folder containing the library, or empty to search the
   *   dynamic loader path.
   * @param[in] name Library file name without the extension, e.g.
   *   "libsvzero_interface".
   *
   * @throws DependencyException if dlopen fails.
   */
  SharedLibrary(const std::string& folder, const std::string& name);

  /**
   * @brief Close the library with dlclose.
   */
  ~SharedLibrary();

  /**
   * @brief Deleted copy constructor: the object owns the dlopen handle.
   */
  SharedLibrary(const SharedLibrary&) = delete;

  /**
   * @brief Deleted copy assignment: the object owns the dlopen handle.
   */
  SharedLibrary& operator=(const SharedLibrary&) = delete;

  /**
   * @brief Get the address of a symbol in the library.
   *
   * @param[in] symbol Name of the symbol.
   *
   * @return The address of the symbol.
   *
   * @throws DependencyException if the symbol is not found, or if the library
   *   was opened from a folder and the symbol comes from a different file.
   */
  void* get_symbol(const std::string& symbol) const;

 private:
  /// @brief Path passed to dlopen: the file name, prefixed with the folder if given.
  std::string path_;

  /// @brief Whether the library was opened from a given folder.
  bool from_folder_ = false;

  /// @brief Handle returned by dlopen.
  void* handle_ = nullptr;
};

}  // namespace svmp

#endif  // SVMP_COMMON_SHARED_LIBRARY_SHAREDLIBRARY_H
