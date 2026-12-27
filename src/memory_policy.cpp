#include "talus/memory_policy.hpp"
#include <cerrno>
#include <string>
#ifdef __linux__
#include <linux/mempolicy.h>
#include <sched.h>
#include <sys/syscall.h>
#include <unistd.h>
#endif

namespace ps {
#ifdef __linux__
namespace {
// The directory of a processor has a link to its memory node. -1: there is none.
int memory_node(int processor) {
  const auto name = "/sys/devices/system/cpu/cpu" + std::to_string(processor) + "/node";
  for (int node = 0; node < 256; ++node)
    if (access((name + std::to_string(node)).c_str(), F_OK) == 0) return node;
  return -1;
}
bool on_one_memory_node() {
  cpu_set_t mine;
  CPU_ZERO(&mine);
  if (sched_getaffinity(0, sizeof(mine), &mine) != 0) return false;
  int node = -1;
  for (int processor = 0; processor < CPU_SETSIZE; ++processor) {
    if (!CPU_ISSET(processor, &mine)) continue;
    const int its = memory_node(processor);
    if (its < 0 || (node >= 0 && its != node)) return false;
    node = its;
  }
  return node >= 0;
}
} // namespace
void keep_pages_in_place() {
  if (pages_can_move() && on_one_memory_node()) syscall(SYS_set_mempolicy, MPOL_LOCAL, nullptr, 0);
}
bool pages_can_move() {
  int policy = MPOL_DEFAULT;
  // A container may refuse the question. Without memory nodes the kernel does not know it.
  if (syscall(SYS_get_mempolicy, &policy, nullptr, 0, nullptr, 0) != 0) return errno != ENOSYS;
  return policy == MPOL_DEFAULT;
}
#else
void keep_pages_in_place() {}
bool pages_can_move() { return false; }
#endif
} // namespace ps
