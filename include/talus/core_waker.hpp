#pragma once
#include <condition_variable>
#include <mutex>
#include <thread>
#include <vector>

namespace ps {
// While it lives, a thread runs for an instant on every processor of this rank, ten times a second.
// Seen on the Xeon Max 9480: after the other hardware thread of a core has fallen into a deep sleep, the
// core may stay at two thirds of its memory speed, for seconds, until that thread wakes up for some reason.
// It does nothing where the rank is not bound to its cores, or has no such threads.
class CoreWaker {
public:
  CoreWaker();
  ~CoreWaker();
  CoreWaker(const CoreWaker &) = delete;
  CoreWaker &operator=(const CoreWaker &) = delete;

private:
  void run();
  std::vector<int> processors;
  std::mutex mutex;
  std::condition_variable ended;
  bool stop = false;
  std::thread thread;
};
} // namespace ps
