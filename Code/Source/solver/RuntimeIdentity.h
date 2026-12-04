// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#ifndef SV_RUNTIME_IDENTITY_H
#define SV_RUNTIME_IDENTITY_H

#include <string>
#include <vector>

namespace runtime_identity {

struct Snapshot {
  std::string version;
  std::string tag;
  std::string commit;
  std::string configuration;
  std::string build_type;
  std::vector<std::string> nodes;
};

void print_version(int rank = -1, int size = 0);
Snapshot print_runtime_identity(int rank, int size);

} // namespace runtime_identity

#endif
