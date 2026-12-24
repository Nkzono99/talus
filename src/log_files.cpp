#include "talus/log_files.hpp"
#include "talus/mesh.hpp"
#include <signal.h>
#include <system_error>
#include <utility>

namespace ps {
std::ostream &LogFiles::open(const std::string &path) {
  std::ofstream out(path);
  require(bool(out), "Cannot write " + path);
  const std::lock_guard<std::mutex> lock(mutex); // the writer walks the list of files
  auto &file = files.emplace_back();
  file.path = path;
  file.out = std::move(out);
  return file.lines;
}
void LogFiles::hand_over() {
  for (auto &file : files) {
    file.pending += file.lines.str();
    file.lines.str({});
  }
  if (!started) {
    started = true;
    // Signals stay with the threads of the simulation.
    sigset_t all, previous;
    sigfillset(&all);
    pthread_sigmask(SIG_SETMASK, &all, &previous);
    try {
      writer = std::thread([this] {
        std::unique_lock<std::mutex> lock(mutex);
        while (true) {
          work.wait(lock, [&] { return requested || stop; });
          if (!requested) return;
          write(lock);
          idle.notify_all();
        }
      });
    } catch (const std::system_error &) {
      // Without a thread the caller writes the lines itself.
    }
    pthread_sigmask(SIG_SETMASK, &previous, nullptr);
  }
  requested = true;
}
// The mutex is free during the file operations.
void LogFiles::write(std::unique_lock<std::mutex> &lock) {
  requested = false;
  busy = true;
  for (std::size_t i = 0; i < files.size(); ++i) {
    auto &file = files[i];
    const std::string text = std::exchange(file.pending, {});
    if (text.empty() || !failure.empty()) continue;
    lock.unlock();
    file.out.write(text.data(), static_cast<std::streamsize>(text.size()));
    file.out.flush();
    const bool good = bool(file.out);
    lock.lock();
    if (!good) failure = "Cannot write " + file.path;
  }
  busy = false;
}
void LogFiles::check() const { require(failure.empty(), failure); }
void LogFiles::commit() {
  if (files.empty()) return;
  std::unique_lock<std::mutex> lock(mutex);
  hand_over();
  if (writer.joinable()) work.notify_one();
  else write(lock);
  check();
}
void LogFiles::drain() {
  if (files.empty()) return;
  std::unique_lock<std::mutex> lock(mutex);
  hand_over();
  if (writer.joinable()) {
    work.notify_one();
    idle.wait(lock, [&] { return !requested && !busy; });
  } else write(lock);
  check();
}
LogFiles::~LogFiles() {
  try {
    drain();
  } catch (const std::exception &) {
    // The caller learnt of a failed write from commit or drain, or is leaving because of another error.
  }
  if (!writer.joinable()) return;
  {
    const std::lock_guard<std::mutex> lock(mutex);
    stop = true;
  }
  work.notify_one();
  writer.join();
}
} // namespace ps
