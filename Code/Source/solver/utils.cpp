// SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
// SPDX-License-Identifier: BSD-3-Clause

#include "utils.h"

#include <bitset>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <limits>
#include <system_error>

#include <ios>
#include <iostream>
#include <fstream>
#ifdef _WIN32
#include <process.h>
#else
#include <spawn.h>
#include <sys/resource.h>
#include <sys/wait.h>
extern char** environ;
#endif

#include "FE/Common/FEException.h"

/* MacOS
#include <mach/task.h>
#include <mach/mach_init.h>
*/

namespace utils {

void run_process(std::string executable, std::string input_file)
{
#ifdef _WIN32
  // The CRT joins argv into a command line; quote both filenames for spaces.
  const auto program = '"' + executable + '"', argument = '"' + input_file + '"';
  const char* arguments[] = {program.c_str(), argument.c_str(), nullptr};
  const auto status = _spawnvp(_P_WAIT, executable.c_str(), arguments);
  if (status == -1) throw std::system_error(errno, std::generic_category(), "Could not start " + executable);
#else
  char* arguments[] = {executable.data(), input_file.data(), nullptr};
  pid_t process;
  const int error = posix_spawnp(&process, executable.c_str(), nullptr, nullptr, arguments, environ);
  if (error) throw std::system_error(error, std::generic_category(), "Could not start " + executable);
  int status;
  while (waitpid(process, &status, 0) == -1) {
    if (errno != EINTR) throw std::system_error(errno, std::generic_category(), "Could not wait for " + executable);
  }
  if (WIFSIGNALED(status)) throw std::runtime_error("Process terminated by signal " + std::to_string(WTERMSIG(status)) + ": " + executable);
  status = WEXITSTATUS(status);
#endif
  if (status != 0) throw std::runtime_error("Process exited with status " + std::to_string(status) + ": " + executable);
}

std::string build_shared_library_path(const std::string& folder, const std::string& name)
{
#ifdef __APPLE__
  const std::string file = "lib" + name + ".dylib";
#else
  const std::string file = "lib" + name + ".so";
#endif
  return folder.empty() ? file : (std::filesystem::path(folder) / file).string();
}

/// @brief Count the number of bits in an int.
//
int CountBits(int n)
{
  int count = 0;
  while (n) {
    count += n & 1;
    n >>= 1;
  }
  return count;
}

double cput()
{
  const auto now = std::chrono::system_clock::now();
  return std::chrono::duration<double>(now.time_since_epoch()).count();
}

double generalized_alpha_time(const double endpoint_time,
                              const double time_step,
                              const double alpha_f)
{
  return endpoint_time - (1.0 - alpha_f) * time_step;
}

Vector<double> 
cross(const Array<double>& V) 
{
  int num_rows = V.nrows();
  Vector<double> U(num_rows);

  if (num_rows == 2) {
    U(0) =  V(1,0);
    U(1) = -V(0,0);
  } else { 
    U(0) = V(1,0)*V(2,1) - V(2,0)*V(1,1);
    U(1) = V(2,0)*V(0,1) - V(0,0)*V(2,1);
    U(2) = V(0,0)*V(1,1) - V(1,0)*V(0,1);
  } 

  return U;
}

bool btest(int value, int pos)
{
  return value & (1 << pos); 
}

bool dequeue(queueType& que, int& iVal) 
{
  int i;
  bool flag;

  if (que.n == 0) { 
    iVal = -1;
    flag = false; 
  } else { 
    iVal = que.v(0);
    for (i = 1; i < que.n; i++) { 
      que.v(i-1) = que.v(i);
    } 
    que.n = que.n - 1;
    flag  = true; 
  }

  return flag;
}

void enqueue(queueType& que, int iVal) 
{
  if (que.maxN == 0) {
    que.n = 1;
    que.maxN = 8;
    que.v.resize(que.maxN);
    que.v = -1;
    que.v(0) = iVal;

  } else { 
    if (que.maxN <= que.n) {
      Vector<int> tmp(que.maxN);
      tmp = que.v;
      que.maxN = 4 * que.maxN;
      que.v.resize(que.maxN);
      que.v = -1;

      for (int i = 0; i < que.n; i++) {
        que.v(i) = tmp(i);
      }
    }

    // Check if the new val to be added is already a member of the queue
    bool flag = true;

    for (int i = 0; i < que.n; i++) {
      if (que.v(i) == iVal) {
        flag = false;
        break;
      }
    }

    if (!flag) {
      return;
    }
    que.v(que.n) = iVal;
    que.n = que.n + 1;
  }
}

/// @brief Clear a bit. 
//
int ibclr(int value, int pos)
{
  return value & ~(1UL << pos);
}

/// @brief Returns 'value' with the bit at position 'pos' set to one.
//
int ibset(int value, int pos)
{
  return value | 1UL << pos;
}

bool is_zero(double value1, double value2)
{
  double a = std::abs(value1);
  double b = std::abs(value2);

  if (b > a) { 
    double tmp = a;
    a = b;
    b = tmp;
  } 

  double eps = std::numeric_limits<double>::epsilon();
  double nrm = std::fmax(a,eps);

  if ((a-b)/nrm < 10.0*eps) { 
    return true;
  }

  return false;
}

double mem_usage(const bool print_usage, const std::string& prefix) 
{
  int who = RUSAGE_SELF;
  struct rusage usage;
  int ret;
  ret = getrusage(who, &usage);
  double resident_set = usage.ru_maxrss; 

  std::string pr_prefix = "[cpp] ";
  if (prefix != "") {
    pr_prefix += ": " + prefix + " ";
  } 

  if (print_usage) {
    double s2 = (1024.0 * 1024.0);
    int m_rss = static_cast<int>(round(resident_set/s2));
    std::cout << std::endl;
    std::cout << pr_prefix << "#########################################################" << std::endl;
    std::cout << pr_prefix << "###############   m e m o r y   u s a g e  ##############" << std::endl;
    std::cout << pr_prefix << "#########################################################" << std::endl;
    std::cout << pr_prefix << "Current resident set: " << m_rss << std::endl;
    std::cout << pr_prefix << "#########################################################" << std::endl;
    std::cout << std::endl;
  }

  /* MacOS
  task_t task = MACH_PORT_NULL;
  struct task_basic_info t_info;
  mach_msg_type_number_t t_info_count = TASK_BASIC_INFO_COUNT;
  double vm_usage = 0.0;

  if (KERN_SUCCESS != task_info(mach_task_self(), TASK_BASIC_INFO, (task_info_t)&t_info, &t_info_count)) {
    vm_usage = 0.0;
  }
  double s2 = (1024.0 * 1024.0);
  int m_rss = static_cast<int>(round(t_info.resident_size/s2));
  std::cout << "####### Mac Current resident set: " << m_rss << std::endl;
  //vm_usage = t_info.resident_size;
  */

  return resident_set;
}

/// @brief This function will compute the squared Euclidean norm of a vector.
///
/// Replicates 'PURE FUNCTION NORMS(U, V)' defined in UTIL.f.
//
double norm_squared(const Vector<double>& U)
{
  double norm_squared = 0.0;
  for (int i = 0; i < U.size(); i++) {
    norm_squared += U(i)*U(i);
  }
  return norm_squared;
}

double norm_squared(const Array<double>& U)
{
  int m = U.nrows();
  int n = U.ncols();
  double norm_squared = 0.0;

  // Array::operator(const int) allows linear access into the 2D array elements,
  // so that we can compute the norm by using a single for loop.
  for (int i = 0; i < U.size(); ++i) {
    norm_squared += U(i) * U(i);
  }

  return norm_squared;
}

double norm(const Vector<double> &U)
{
  return std::sqrt(norm_squared(U));
}

double norm(const Array<double> &U)
{
  return std::sqrt(norm_squared(U));
}

void print_mem(const std::string& type, const std::string& prefix, const double memory_in_use, const double memory_returned)
{
  double s = (1024.0);
  double s2 = (1024.0 * 1024.0);
  int muse = static_cast<int>(round(memory_in_use/s));
  int mret = static_cast<int>(round(memory_returned/s));

  double resident_set = mem_usage();
  int m_rss = static_cast<int>(round(resident_set/s2));

  std::string pr_prefix = "[" + type + "] ";
  if (prefix != "") {
    pr_prefix += ": " + prefix + " ";
  } 

  std::cout << std::endl;
  std::cout << pr_prefix << "#########################################################" << std::endl;
  std::cout << pr_prefix << "####################   m e m o r y   ####################" << std::endl;
  std::cout << pr_prefix << "#########################################################" << std::endl;
  std::cout << pr_prefix << "Memory in use: " << muse << std::endl;
  std::cout << pr_prefix << "Memory returned: " << mret << std::endl;
  std::cout << pr_prefix << "Current resident set: " << m_rss << std::endl;
  std::cout << pr_prefix << "#########################################################" << std::endl;
  std::cout << std::endl;
}

void print_stats(const std::string& type, const std::string& prefix, const int allocated, const int active)
{
  std::string pr_prefix = "[" + type + "] ";
  if (prefix != "") {
    pr_prefix += ": " + prefix + " ";
  } 

  std::cout << pr_prefix << "#########################################################" << std::endl;
  std::cout << pr_prefix << "####################   s t a t s   ######################" << std::endl;
  std::cout << pr_prefix << "#########################################################" << std::endl;
  std::cout << pr_prefix << "Number of allocated: " << allocated << std::endl;
  std::cout << pr_prefix << "Number of active: " << active << std::endl;
  std::cout << pr_prefix << "#########################################################" << std::endl;
}

bool pull_stack(stackType& stk, int& iVal)
{
  bool flag;

  if (stk.n == 0) {
    iVal = -1;
    flag = false;
  } else { 
    stk.n = stk.n - 1;
    iVal  = stk.v[stk.n];
    flag  = true;
  } 

  return flag;
}

/// @brief Push a list of values onto the stack.
//
void push_stack(stackType& stk, std::initializer_list<int> values)
{
  for (int value : values) {
    push_stack(stk, value);
  }
}

/// @brief Push a single value onto the stack.
//
void push_stack(stackType& stk, int iVal)
{
  // This is a new stack
  if (stk.maxN == 0) {
    stk.maxN = 1000;
    stk.v = Vector<int>(stk.maxN);
  }

  stk.v[stk.n] = iVal;
  stk.n += 1;

  if (stk.maxN == stk.n) {
   stk.maxN = 4*stk.maxN;
   stk.v.grow(stk.maxN, -1);
  }
}

int sign(double value)
{
  int result = -1;

  if (is_zero(value)) { 
    result = 0; 
  } else if (value > 0.0) { 
    result = 1; 
  }

  return result; 
}

void swap(int& value1, int& value2)
{
  std::swap(value1, value2);
}

/// @brief Reproduces 'FINDLOC' in Fortran for 2D arrays.
void find_loc(const Array<int>& array, int value, std::array<int, 2>& ind) 
{
  ind = {-1, -1};
  for (size_t i = 0; i < array.nrows(); ++i) {
    for (size_t j = 0; j < array.ncols(); ++j) {
      if (array(i,j) == value) {
          ind = {static_cast<int>(i), static_cast<int>(j)};
          return; // Exit the function after finding the first occurrence
      }
    }
  }
}

};
