#include "talus/core_waker.hpp"
#include "talus/parallel.hpp"
#include <chrono>
#ifdef __linux__
#include <sched.h>
#endif

namespace ps {
CoreWaker::CoreWaker() {
#ifdef __linux__
  cpu_set_t mine;
  CPU_ZERO(&mine);
  if (sched_getaffinity(0, sizeof(mine), &mine)) return;
  for (int i = 0; i < CPU_SETSIZE; ++i)
    if (CPU_ISSET(i, &mine)) processors.push_back(i);
  const auto threads = static_cast<std::size_t>(thread_count());
  if (processors.size() > threads && processors.size() <= 2 * threads) thread = background_thread([this] { run(); });
#endif
}
CoreWaker::~CoreWaker() {
  if (!thread.joinable()) return;
  {
    const std::lock_guard<std::mutex> lock(mutex);
    stop = true;
  }
  ended.notify_one();
  thread.join();
}
void CoreWaker::run() {
#ifdef __linux__
  std::unique_lock<std::mutex> lock(mutex);
  while (!ended.wait_for(lock, std::chrono::milliseconds(100), [this] { return stop; }))
    for (int processor : processors) { // the call returns on that processor
      cpu_set_t one;
      CPU_ZERO(&one);
      CPU_SET(processor, &one);
      sched_setaffinity(0, sizeof(one), &one);
    }
#endif
}
} // namespace ps
