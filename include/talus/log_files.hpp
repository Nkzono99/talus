#pragma once
#include <condition_variable>
#include <deque>
#include <fstream>
#include <mutex>
#include <ostream>
#include <sstream>
#include <string>
#include <thread>

namespace ps {
// Text logs that a background thread writes. A write to a shared file system can block for seconds, and
// with the thread only the text waits, not the ranks. The caller adds lines to the streams, commits them
// once per step, and drains the logs where the files must be complete. Lines that arrive while a write
// blocks are written together afterwards. The thread makes no MPI calls.
class LogFiles {
public:
  LogFiles() = default;
  LogFiles(const LogFiles &) = delete;
  LogFiles &operator=(const LogFiles &) = delete;
  ~LogFiles(); // writes every line that was added, committed or not
  // An empty file at path, and the stream that takes its lines. The stream lives as long as the logs.
  std::ostream &open(const std::string &path);
  void commit(); // hand the added lines over, without waiting for the file system
  void drain();  // commit, and wait until the lines are written
  // commit and drain throw after a write has failed.
private:
  struct File {
    std::string path;
    std::ofstream out;       // used by the thread that writes
    std::ostringstream lines; // used by the caller
    std::string pending;     // guarded by mutex
  };
  void hand_over(); // with the mutex held
  void write(std::unique_lock<std::mutex> &lock);
  void check() const;
  std::deque<File> files; // open() does not move the streams
  std::mutex mutex;
  std::condition_variable work, idle;
  std::thread writer;
  std::string failure;
  bool started = false, requested = false, busy = false, stop = false;
};
} // namespace ps
