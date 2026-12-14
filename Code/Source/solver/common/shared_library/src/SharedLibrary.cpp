// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#include "shared_library/SharedLibrary.h"

#include "Core/Exception.h"

#include <dlfcn.h>

#include <filesystem>
#include <system_error>

namespace svmp {

SharedLibrary::SharedLibrary(const std::string& folder, const std::string& name)
    : from_folder_(!folder.empty())
{
#ifdef __APPLE__
  const std::string file = name + ".dylib";
#else
  const std::string file = name + ".so";
#endif
  path_ = from_folder_ ? (std::filesystem::path(folder) / file).string() : file;

  handle_ = dlopen(path_.c_str(), RTLD_LAZY);
  throw_if<DependencyException>(
      handle_ == nullptr,
      "[SharedLibrary] Could not load shared library '" + path_ + "': " +
          (handle_ ? "" : dlerror()));
}

SharedLibrary::~SharedLibrary()
{
  dlclose(handle_);
}

void* SharedLibrary::get_symbol(const std::string& symbol) const
{
  // Clear any existing error.
  dlerror();

  void* address = dlsym(handle_, symbol.c_str());
  const char* error = dlerror();
  throw_if<DependencyException>(
      error != nullptr,
      "[SharedLibrary] Could not find the symbol '" + symbol + "' in the shared library '" +
          path_ + "': " + (error ? error : ""));

  if (from_folder_) {
    Dl_info info;
    const bool found = dladdr(address, &info) != 0 && info.dli_fname != nullptr;
    const std::string loaded = found ? info.dli_fname : "an unknown file";
    std::error_code ec;
    throw_if<DependencyException>(
        !found || !std::filesystem::equivalent(loaded, path_, ec),
        "[SharedLibrary] The symbol '" + symbol + "' was requested from the shared library '" +
            path_ + "', but was loaded from '" + loaded + "'. This happens when the symbol " +
            "is defined in a dependency of the library, or, on macOS, when a library with " +
            "the same file name in a DYLD_LIBRARY_PATH folder takes precedence over the " +
            "requested path.");
  }

  return address;
}

}  // namespace svmp
