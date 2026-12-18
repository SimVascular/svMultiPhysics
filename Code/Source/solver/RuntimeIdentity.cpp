// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#include "RuntimeIdentity.h"
#include "simvascular_version.h"

#include <mpi.h>

#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#if defined(__linux__) || defined(__APPLE__)
#include <sys/utsname.h>
#endif
#if defined(__APPLE__)
#include <sys/sysctl.h>
#endif
#if defined(__linux__)
#include <unistd.h>
#endif

namespace runtime_identity {

static const char* configuration_name()
{
#if defined(WITH_TRILINOS) && defined(USE_PETSC)
  return "trilinos-petsc";
#elif defined(WITH_TRILINOS)
  return "trilinos";
#elif defined(USE_PETSC)
  return "petsc";
#else
  return "default";
#endif
}


void print_version(int rank, int size)
{
  std::cout << "[svMultiPhysics] ";
  if (rank >= 0) {
    std::cout << "rank " << rank << '/' << size << ' ';
  }
  std::cout << "version " << SV_FULL_VERSION
            << " tag " << SV_SOURCE_TAG
            << " commit " << SV_SOURCE_COMMIT
            << " configuration " << configuration_name()
            << " build_type " << SV_CMAKE_BUILD_TYPE << std::endl;
}


static std::string gpu_devices()
{
#if defined(__linux__)
  std::vector<std::string> devices;
  std::error_code error;
  std::filesystem::directory_iterator entry("/sys/bus/pci/devices", error);
  const std::filesystem::directory_iterator end;
  for (; !error && entry != end; entry.increment(error)) {
    std::string pci_class;
    std::string vendor;
    std::string device;
    std::ifstream(entry->path() / "class") >> pci_class;
    if (pci_class.compare(0, 4, "0x03") != 0) {
      continue;
    }
    std::ifstream(entry->path() / "vendor") >> vendor;
    std::ifstream(entry->path() / "device") >> device;
    // Exclude display-only adapters such as the SKX nodes' management video device.
    if (vendor != "0x10de" && vendor != "0x1002" && vendor != "0x8086") {
      continue;
    }
    if (!vendor.empty() && !device.empty()) {
      devices.push_back(entry->path().filename().string() + "=" + vendor + ":" + device);
    }
  }
  if (error) {
    return "unknown";
  }
  if (devices.empty()) {
    return "none";
  }
  std::sort(devices.begin(), devices.end());
  std::ostringstream result;
  for (const auto& device : devices) {
    if (result.tellp() > 0) {
      result << ',';
    }
    result << device;
  }
  return result.str();
#else
  return "unknown";
#endif
}


static std::string rank_ranges(std::vector<int> ranks)
{
  std::sort(ranks.begin(), ranks.end());
  std::ostringstream ranges;
  for (size_t first = 0; first < ranks.size();) {
    size_t last = first;
    while (last + 1 < ranks.size() && ranks[last + 1] == ranks[last] + 1) {
      ++last;
    }
    if (first != 0) {
      ranges << ',';
    }
    ranges << ranks[first];
    if (last != first) {
      ranges << '-' << ranks[last];
    }
    first = last + 1;
  }
  return ranges.str();
}


static std::string physical_memory_bytes()
{
#if defined(__linux__)
  const long pages = sysconf(_SC_PHYS_PAGES);
  const long page_size = sysconf(_SC_PAGESIZE);
  if (pages > 0 && page_size > 0 &&
      static_cast<std::uint64_t>(pages) <=
          std::numeric_limits<std::uint64_t>::max() / static_cast<std::uint64_t>(page_size)) {
    return std::to_string(static_cast<std::uint64_t>(pages) *
                          static_cast<std::uint64_t>(page_size));
  }
#elif defined(__APPLE__)
  std::uint64_t bytes = 0;
  size_t length = sizeof(bytes);
  if (sysctlbyname("hw.memsize", &bytes, &length, nullptr, 0) == 0 &&
      length == sizeof(bytes) && bytes > 0) {
    return std::to_string(bytes);
  }
#endif
  return "unknown";
}


static std::string architecture_line(const std::string& ranks, int size)
{
  std::string host = "unknown";
  std::string os = "unknown";
  std::string machine = "unknown";
#if defined(__linux__) || defined(__APPLE__)
  struct utsname system_info;
  if (uname(&system_info) == 0) {
    host = system_info.nodename;
    os = system_info.sysname;
    machine = system_info.machine;
  }
#endif

  std::string cpu_model = "unknown";
#if defined(__linux__)
  std::ifstream cpuinfo("/proc/cpuinfo");
  std::string cpuinfo_line;
  while (std::getline(cpuinfo, cpuinfo_line)) {
    if (cpuinfo_line.compare(0, 10, "model name") == 0) {
      const auto colon = cpuinfo_line.find(':');
      if (colon != std::string::npos) {
        const auto start = cpuinfo_line.find_first_not_of(" \t", colon + 1);
        if (start != std::string::npos) {
          cpu_model = cpuinfo_line.substr(start);
          break;
        }
      }
    }
  }
#elif defined(__APPLE__)
  size_t brand_size = 0;
  if (sysctlbyname("machdep.cpu.brand_string", nullptr, &brand_size, nullptr, 0) == 0 && brand_size > 0) {
    std::string brand(brand_size, '\0');
    if (sysctlbyname("machdep.cpu.brand_string", &brand[0], &brand_size, nullptr, 0) == 0) {
      brand.resize(brand_size - 1);
      cpu_model = brand;
    }
  }
#endif

  const auto logical_cpus = std::thread::hardware_concurrency();
  std::ostringstream line;
  line << "node " << host << " ranks " << ranks << '/' << size
       << " architecture"
       << " os " << os << " machine " << machine
       << " cpu " << cpu_model
       << " logical_cpus " << (logical_cpus ? std::to_string(logical_cpus) : "unknown")
       << " physical_memory_bytes " << physical_memory_bytes()
       << " node_gpus " << gpu_devices();
  return line.str();
}


Snapshot print_runtime_identity(int rank, int size)
{
  MPI_Comm node_comm;
  MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, rank, MPI_INFO_NULL, &node_comm);
  int node_rank, node_size;
  MPI_Comm_rank(node_comm, &node_rank);
  MPI_Comm_size(node_comm, &node_size);
  std::vector<int> node_ranks(node_rank == 0 ? node_size : 0);
  MPI_Gather(&rank, 1, MPI_INT,
             node_rank == 0 ? node_ranks.data() : nullptr, 1, MPI_INT,
             0, node_comm);
  const std::string local_line = node_rank == 0
      ? architecture_line(rank_ranges(node_ranks), size) : "";
  MPI_Comm_free(&node_comm);

  const int local_length = static_cast<int>(local_line.size());
  std::vector<int> lengths(rank == 0 ? size : 0);
  MPI_Gather(&local_length, 1, MPI_INT, lengths.data(), 1, MPI_INT, 0, MPI_COMM_WORLD);

  std::vector<int> offsets(rank == 0 ? size : 0);
  int total_length = 0;
  if (rank == 0) {
    for (int i = 0; i < size; ++i) {
      offsets[i] = total_length;
      total_length += lengths[i];
    }
  }
  std::vector<char> gathered(rank == 0 ? total_length : 0);
  MPI_Gatherv(local_length ? local_line.data() : nullptr, local_length, MPI_CHAR,
              gathered.data(), lengths.data(), offsets.data(), MPI_CHAR,
              0, MPI_COMM_WORLD);

  Snapshot snapshot;
  if (rank == 0) {
    snapshot.version = SV_FULL_VERSION;
    snapshot.tag = SV_SOURCE_TAG;
    snapshot.commit = SV_SOURCE_COMMIT;
    snapshot.configuration = configuration_name();
    snapshot.build_type = SV_CMAKE_BUILD_TYPE;
    print_version(rank, size);
    for (int i = 0; i < size; ++i) {
      if (lengths[i] == 0) {
        continue;
      }
      snapshot.nodes.emplace_back(gathered.data() + offsets[i], lengths[i]);
      std::cout << "[svMultiPhysics] " << snapshot.nodes.back() << '\n';
    }
    std::cout.flush();
  }
  return snapshot;
}


} // namespace runtime_identity
