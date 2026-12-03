// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#ifndef SV_RUNTIME_IDENTITY_H
#define SV_RUNTIME_IDENTITY_H

namespace runtime_identity {

void print_version(int rank = -1, int size = 0);
void print_runtime_identity(int rank, int size);

} // namespace runtime_identity

#endif
