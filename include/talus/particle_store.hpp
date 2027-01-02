#pragma once
#include "random.hpp"
#include "types.hpp"
#include <memory>

namespace ps {
// A particle with all that belongs to it, as events, messages and files handle it.
struct Particle {
  std::uint64_t id = 0;
  RandomState random_state{};
  V3 x{}, v{};
  double weight = 1, remaining = 0;
  double end_kick = 0;
  // Charge and mass follow from the species: ParticleSet::charge() and mass().
  int cell = 0, species = 0, crossings = 0;
  // Index into drift's sparse transient wall records; occupies former padding.
  int wall_state = -1;
};
// Leaves new memory as it is, instead of filling it with zeros: a page takes no space before it is used.
template <class T> struct RawAllocator : std::allocator<T> {
  template <class U> struct rebind {
    using other = RawAllocator<U>;
  };
  RawAllocator() = default;
  template <class U> RawAllocator(const RawAllocator<U> &) {}
  template <class U> void construct(U *place) { ::new (static_cast<void *>(place)) U; }
};
// One component of all particles, on whole cache lines. There is always room behind the last particle for a
// group of eight. The columns begin at different places of a page, so that the components of a particle do not
// compete for the same few places in the cache.
template <class T> class Column {
  struct alignas(64) Line {
    T value[64 / sizeof(T)];
  };
  std::vector<Line, RawAllocator<Line>> lines_;
  std::size_t skipped_; // lines before the first value

public:
  explicit Column(std::size_t skipped) : skipped_(skipped) {}
  void fit(std::size_t capacity) { lines_.resize(skipped_ + capacity * sizeof(T) / sizeof(Line) + 2); }
  T *data() { return reinterpret_cast<T *>(lines_.data() + skipped_); }
  const T *data() const { return reinterpret_cast<const T *>(lines_.data() + skipped_); }
  T &operator[](std::size_t i) { return data()[i]; }
  const T &operator[](std::size_t i) const { return data()[i]; }
};
// The particles at rest, that is between two steps, by component. The columns move in memory, when particles
// leave and when they are sorted. What few particles need in a step stands in a record, which stays where it is.
class ParticleStore {
public:
  struct alignas(32) Record {
    std::uint64_t id = 0;
    RandomState random_state{};
    double end_kick = 0;
  };
  // A particle by itself: a value from each column, and its record. The tag counts up to the species.
  struct Row {
    std::array<double, 3> x, v;
    double weight;
    std::uint64_t tag;
    Record record;
  };
  // A tag has the cell in its lowest bits; then come the species, own_kick and the place of the record.
  static constexpr int cell_bits = 26, species_bits = 6, record_bits = 31;
  static constexpr std::uint64_t own_kick = std::uint64_t{1} << (cell_bits + species_bits);
  static constexpr std::size_t bytes = 7 * sizeof(double) + sizeof(std::uint64_t) + sizeof(Record); // per particle
  static int cell_of(std::uint64_t tag) { return static_cast<int>(tag & ((1u << cell_bits) - 1)); }
  static int species_of(std::uint64_t tag) { return static_cast<int>(tag >> cell_bits & ((1u << species_bits) - 1)); }
  static std::uint32_t record_of(std::uint64_t tag) { return static_cast<std::uint32_t>(tag >> (64 - record_bits)); }
  static std::uint64_t with_cell(std::uint64_t tag, int cell) {
    return (tag & ~((std::uint64_t{1} << cell_bits) - 1)) | static_cast<std::uint64_t>(cell);
  }

  std::array<Column<double>, 3> x{Column<double>(0), Column<double>(7), Column<double>(14)};
  std::array<Column<double>, 3> v{Column<double>(21), Column<double>(28), Column<double>(35)};
  Column<double> weight{42};
  Column<std::uint64_t> tag{49};
  // The closing half kick that the velocities still lack, except for tags with own_kick: theirs is in the record.
  double end_kick = 0;

  std::size_t size() const { return size_; }
  bool empty() const { return size_ == 0; }
  std::size_t records() const { return records_.size(); } // with the unused ones
  int cell(std::size_t i) const { return cell_of(tag[i]); }
  int species(std::size_t i) const { return species_of(tag[i]); }
  V3 position(std::size_t i) const { return {x[0][i], x[1][i], x[2][i]}; }
  V3 velocity(std::size_t i) const { return {v[0][i], v[1][i], v[2][i]}; }
  void set_velocity(std::size_t i, const V3 &value) {
    for (int d = 0; d < 3; ++d) v[d][i] = value[d];
  }
  const Record &record(std::uint64_t tag) const { return records_[record_of(tag)]; }
  double kick_of(std::uint64_t tag) const { return tag & own_kick ? record(tag).end_kick : end_kick; }

  void reserve(std::size_t);
  void clear() { *this = {}; }
  // So many new particles instead of the present ones; set then fills in each, on any thread.
  void resize(std::size_t);
  void push_back(const Particle &);
  void push_back(const Row &);
  // The particle with this tag has left. It disappears with the next keep.
  void release(std::uint64_t tag) { unused_.push_back(record_of(tag)); }
  // Only what is in these ranges, given by begin and end, in this order.
  void keep(const std::vector<std::array<std::size_t, 2>> &ranges);
  // Place i takes the particle order[i].
  void arrange(const std::vector<std::uint32_t> &order);

  // Whole particles by value, for everything that is not done in every step.
  Particle operator[](std::size_t i) const;
  void set(std::size_t i, const Particle &);
  void rename(std::size_t i, std::uint64_t id, const RandomState &state) {
    auto &r = records_[record_of(tag[i])];
    r.id = id;
    r.random_state = state;
  }
  class Iterator {
    const ParticleStore *store_;
    std::size_t i_;

  public:
    Iterator(const ParticleStore &store, std::size_t i) : store_(&store), i_(i) {}
    Particle operator*() const { return (*store_)[i_]; }
    Iterator &operator++() {
      ++i_;
      return *this;
    }
    bool operator!=(const Iterator &other) const { return i_ != other.i_; }
  };
  Iterator begin() const { return {*this, 0}; }
  Iterator end() const { return {*this, size_}; }
  template <class Change> void modify(Change change) {
    for (std::size_t i = 0; i < size_; ++i) {
      auto p = (*this)[i];
      change(p);
      set(i, p);
    }
  }
  std::vector<Particle> list() const;
  void assign(const std::vector<Particle> &); // end_kick stays as it is

private:
  std::size_t size_ = 0, capacity_ = 0;
  std::uint64_t next_place(); // for one more particle: makes room and returns the number of its record
  std::vector<Record> records_;
  std::vector<std::uint32_t> unused_; // records of particles that have left
  Column<double> spare_{56};          // for arrange, which allocates them
  Column<std::uint64_t> spare_tag_{63};
  template <class F> void each_column(F f) {
    for (auto &column : x) f(column);
    for (auto &column : v) f(column);
    f(weight);
    f(tag);
  }
};
} // namespace ps
