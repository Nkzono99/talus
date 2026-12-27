#include "talus/particle_store.hpp"
#include "talus/parallel.hpp"
#include <algorithm>
#include <cstring>

namespace ps {
void ParticleStore::reserve(std::size_t n) {
  if (n <= capacity_) return;
  each_column([&](auto &column) { column.fit(n); });
  records_.reserve(n);
  capacity_ = n;
}
std::uint64_t ParticleStore::next_place() {
  if (size_ == capacity_) reserve(std::max<std::size_t>(256, capacity_ + capacity_ / 2));
  std::uint64_t record;
  if (unused_.empty()) {
    record = records_.size();
    require(record < std::uint64_t{1} << record_bits, "Too many particles on one rank");
    records_.emplace_back();
  } else {
    record = unused_.back();
    unused_.pop_back();
  }
  return record;
}
void ParticleStore::push_back(const Particle &p) {
  const auto record = next_place();
  tag[size_] = record << (64 - record_bits);
  set(size_++, p);
}
void ParticleStore::push_back(const Row &row) {
  const auto record = next_place();
  for (int d = 0; d < 3; ++d) {
    x[d][size_] = row.x[d];
    v[d][size_] = row.v[d];
  }
  weight[size_] = row.weight;
  records_[record] = row.record;
  tag[size_++] = record << (64 - record_bits) | (row.record.end_kick == end_kick ? 0 : own_kick) |
                 (row.tag & (own_kick - 1));
}
void ParticleStore::set(std::size_t i, const Particle &p) {
  require(p.cell >= 0 && p.cell < (1 << cell_bits), "Invalid particle cell");
  require(p.species >= 0 && p.species < (1 << species_bits), "Invalid particle species");
  require(p.remaining == 0, "A particle at rest has no time left");
  for (int d = 0; d < 3; ++d) {
    x[d][i] = p.x[d];
    v[d][i] = p.v[d];
  }
  weight[i] = p.weight;
  const std::uint64_t record = record_of(tag[i]);
  records_[record] = {p.id, p.random_state, p.end_kick};
  tag[i] = record << (64 - record_bits) | (p.end_kick == end_kick ? 0 : own_kick) |
           static_cast<std::uint64_t>(p.species) << cell_bits | static_cast<std::uint64_t>(p.cell);
}
Particle ParticleStore::operator[](std::size_t i) const {
  const auto &r = record(tag[i]);
  Particle p;
  p.id = r.id;
  p.random_state = r.random_state;
  p.x = position(i);
  p.v = velocity(i);
  p.weight = weight[i];
  p.end_kick = kick_of(tag[i]);
  p.cell = cell(i);
  p.species = species(i);
  return p;
}
void ParticleStore::keep(const std::vector<std::array<std::size_t, 2>> &ranges) {
  std::vector<std::size_t> to(ranges.size() + 1);
  for (std::size_t r = 0; r < ranges.size(); ++r) to[r + 1] = to[r] + ranges[r][1] - ranges[r][0];
  if (!(ranges.size() == 1 && ranges[0][0] == 0)) {
    std::vector<char *> columns;
    each_column([&](auto &column) {
      static_assert(sizeof(column[0]) == 8);
      columns.push_back(reinterpret_cast<char *>(column.data()));
    });
    parallel_for(columns.size(), [&](std::size_t c) {
      for (std::size_t r = 0; r < ranges.size(); ++r)
        std::memmove(columns[c] + 8 * to[r], columns[c] + 8 * ranges[r][0], 8 * (to[r + 1] - to[r]));
    }, 1);
  }
  size_ = to.back();
}
void ParticleStore::arrange(const std::vector<std::uint32_t> &order) {
  require(order.size() == size_, "The order must name every particle");
  constexpr std::size_t block = 4096;
  const auto move = [&](auto &column, auto &spare) {
    // The spare column stays allocated: a fresh one costs more in page faults than the copy.
    spare.fit(capacity_);
    const auto *from = column.data();
    auto *to = spare.data();
    parallel_for((size_ + block - 1) / block, [&](std::size_t b) {
      const auto end = std::min(size_, (b + 1) * block);
      for (auto i = b * block; i < end; ++i) to[i] = from[order[i]];
    }, 1);
    std::swap(column, spare);
  };
  for (auto &column : x) move(column, spare_);
  for (auto &column : v) move(column, spare_);
  move(weight, spare_);
  move(tag, spare_tag_);
}
std::vector<Particle> ParticleStore::list() const {
  std::vector<Particle> all;
  all.reserve(size_);
  for (const auto &p : *this) all.push_back(p);
  return all;
}
void ParticleStore::resize(std::size_t n) {
  require(n <= std::size_t{1} << record_bits, "Too many particles on one rank");
  const double kick = end_kick;
  clear();
  end_kick = kick;
  reserve(n);
  records_.resize(n);
  parallel_for(n, [&](std::size_t i) { tag[i] = std::uint64_t{i} << (64 - record_bits); });
  size_ = n;
}
void ParticleStore::assign(const std::vector<Particle> &all) {
  resize(all.size());
  parallel_for(all.size(), [&](std::size_t i) { set(i, all[i]); });
}
} // namespace ps
