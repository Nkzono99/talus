// The background writer of the text logs: contents, a file that blocks, a write that fails, and lines left at the end.
#include "talus/log_files.hpp"
#include <chrono>
#include <cstdlib>
#include <fcntl.h>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <sys/stat.h>
#include <unistd.h>

namespace {
void check(bool ok, const char *what) {
  if (ok) return;
  std::cerr << "FAIL " << what << '\n';
  std::exit(1);
}
std::string text(const std::filesystem::path &path) {
  std::ifstream in(path);
  return {std::istreambuf_iterator<char>(in), {}};
}
template <class F> bool throws(F &&f) {
  try { f(); } catch (const std::exception &) { return true; }
  return false;
}
} // namespace

int main() {
  const auto folder = std::filesystem::current_path() / ("log_files_" + std::to_string(getpid()));
  std::filesystem::create_directory(folder);
  std::string expected;
  {
    ps::LogFiles logs;
    auto &a = logs.open(folder / "a.csv"), &b = logs.open(folder / "b.csv");
    check(std::filesystem::exists(folder / "b.csv"), "a file exists once it is open");
    a << std::setprecision(17) << "step,value\n";
    expected = "step,value\n";
    for (int step = 0; step < 2000; ++step) {
      a << step << ',' << step * .1 << '\n';
      std::ostringstream line;
      line << std::setprecision(17) << step << ',' << step * .1 << '\n';
      expected += line.str();
      if (step % 500 == 0) b << step << '\n';
      logs.commit();
      if (step == 1000) {
        logs.drain();
        check(text(folder / "a.csv") == expected, "a drained file holds every line so far");
      }
    }
    logs.drain();
    check(text(folder / "a.csv") == expected && text(folder / "b.csv") == "0\n500\n1000\n1500\n", "contents and order");
    b << "last\n"; // neither committed nor drained
  }
  check(text(folder / "b.csv") == "0\n500\n1000\n1500\nlast\n", "the destructor writes the lines that are left");

  // Nobody reads this pipe at first, so the writer blocks once the pipe is full (64 KiB).
  const auto pipe = folder / "pipe";
  check(mkfifo(pipe.c_str(), 0600) == 0, "mkfifo");
  const int reader = open(pipe.c_str(), O_RDWR);
  check(reader >= 0, "open the pipe");
  {
    ps::LogFiles logs;
    auto &out = logs.open(pipe);
    const auto start = std::chrono::steady_clock::now();
    std::string sent;
    for (int step = 0; step < 5000; ++step) {
      const std::string line = std::to_string(step) + std::string(100, '.') + '\n';
      out << line;
      sent += line;
      logs.commit(); // would never return if the caller wrote the line
    }
    const std::chrono::duration<double> spent = std::chrono::steady_clock::now() - start;
    check(spent.count() < 5, "a blocked file does not hold the caller");
    std::string received;
    std::thread drain_pipe([&] {
      char buffer[65536];
      while (received.size() < sent.size()) {
        const auto n = read(reader, buffer, sizeof buffer);
        if (n <= 0) break;
        received.append(buffer, static_cast<std::size_t>(n));
      }
    });
    logs.drain();
    drain_pipe.join();
    check(received == sent, "the lines of the blocked file arrive later, complete and in order");
  }
  close(reader);

  if (std::filesystem::exists("/dev/full")) {
    ps::LogFiles logs;
    auto &out = logs.open("/dev/full");
    out << "lost\n";
    check(throws([&] { logs.drain(); }), "a failed write is reported");
    out << "more\n";
    check(throws([&] { logs.commit(); }), "and stays reported");
  }
  {
    ps::LogFiles logs;
    check(throws([&] { logs.open(folder / "missing" / "a.csv"); }), "a file that cannot be opened is reported");
    logs.commit();
    logs.drain();
  }
  std::filesystem::remove_all(folder);
  std::cout << "PASS log_files\n";
}
