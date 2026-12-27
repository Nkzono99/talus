#pragma once
#include <cstdlib>
#include <new>
#include <vector>

namespace ps {
constexpr std::size_t page_size = 4096;
// Gives every array pages of its own. The network has to know the pages of a long message, in a way that depends on
// the length, and remembers them. Messages of different lengths that share a page make it forget each other's: to
// tell it again in every step takes longer than the messages.
template <class T> struct OwnPages {
  using value_type = T;
  OwnPages() = default;
  template <class U> OwnPages(const OwnPages<U> &) {}
  T *allocate(std::size_t count) {
    const std::size_t bytes = (count * sizeof(T) + page_size - 1) / page_size * page_size;
    if (void *memory = std::aligned_alloc(page_size, bytes)) return static_cast<T *>(memory);
    throw std::bad_alloc();
  }
  void deallocate(T *memory, std::size_t) { std::free(memory); }
  template <class U> bool operator==(const OwnPages<U> &) const { return true; }
  template <class U> bool operator!=(const OwnPages<U> &) const { return false; }
};
// What is sent or received in every step.
template <class T> using MessageBuffer = std::vector<T, OwnPages<T>>;
} // namespace ps
