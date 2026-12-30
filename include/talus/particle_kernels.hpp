#pragma once
#include "mesh.hpp"
#include "particles.hpp"

namespace ps {
// Eight particles at a time with AVX-512. Every kernel performs the operations of
// its scalar counterpart in the same order and without fused multiply-add, so the
// two agree to the last bit; anything unusual is left to the scalar code.
// The CPU is asked at run time, so one binary serves machines with and without it.
bool vector_kernels();              // supported by this CPU and not switched off
void allow_vector_kernels(bool on); // -particle_simd
const char *kernel_name();          // "avx512" or "scalar"

constexpr int flight_block = 128;
constexpr int flight_unfinished = -2;
// Walk count <= flight_block free flights through the mesh. terminal[i] is -1 where flight i ends in an
// owned cell and 4 + rank where it ends in a halo cell (its cell is then the owner's index), as
// trace_to_event returns them. It is flight_unfinished where the flight has been left at some point of its
// way for trace_to_event: at a wall, a periodic or rank boundary, or too near a face.
void trace_flights(Flight *flights, int count, const Mesh &mesh, const std::vector<ParticleWallState> &walls, int *terminal);

// boris_velocity for up to eight species or particles. Without a magnetic field only factor counts.
struct KickTable {
  alignas(64) double factor[8]{}, half[3][8]{}, turn[3][8]{};
  void set(int i, double charge_mass, double dt, const V3 &magnetic);
};
// What push_particles needs for one step of the particles at rest.
struct Push {
  const Mesh &mesh;
  const ParticleStore &particles;
  const Physics &physics;
  const std::vector<V3> *electric; // none: free flight without kicks
  V3 magnetic;
  double dt;
  bool closes;          // the closing half kick of the last step is still due, in the present field
  int *crossings;       // by cell: counts the other cells that the particles now in it have crossed
  bool shared = false;  // other threads count too
  bool vector, rotates; // set by the constructor, like the following
  double extent = 0;    // no coordinate is larger
  KickTable closing, opening;
  alignas(64) double charge_mass[8]{}, charge[8]{}, half_mass[8]{};
  Push(const ParticleSet &, const std::vector<V3> *electric, double dt, bool closes, int *crossings);
};
inline void count_crossings(const Push &push, int cell, int crossed) {
  if (push.shared) __atomic_fetch_add(push.crossings + cell, crossed, __ATOMIC_RELAXED);
  else push.crossings[cell] += crossed;
}
// A block of particles after the step. One at rest has its cell in home and its charge at the nodes of the cell
// in share. One that has left, or that trace_to_event has to follow further, has home -1 and a Stop.
struct alignas(64) PushedBlock {
  struct Stop {
    int index, terminal, cell, crossings;
    double remaining;
  };
  // Eight entries more than necessary let the last group be written as a whole.
  double x[3][flight_block + 8], v[3][flight_block + 8], weight[flight_block + 8];
  std::uint64_t tag[flight_block + 8];
  FaceLoad share[flight_block + 8];
  int home[flight_block + 8];
  Stop stops[flight_block]; // in the order of the particles
  int stopped = 0;
};
// The closing half kick of the last step, the first one of this step and the way through the mesh for
// count <= flight_block particles from first on, which stay as they are. Adds the charge and the kinetic energy
// between the two kicks to sum.
void push_particles(const Push &, std::size_t first, int count, PushedBlock &, std::array<double, 2> &sum);
// Writes the particles of the block that are at rest to the places from first on, in their order. Adds their
// charge to the loads and to the moments of the cells, where these are given. Returns their number.
int settle_particles(const PushedBlock &, int count, ParticleStore &, std::size_t first, FaceLoad *load, double *moments,
                     std::size_t species);
// load[cell][node] += weight charge[species] barycentric[node], for the particles from first on.
void deposit_particles(const ParticleStore &, std::size_t first, const Mesh &, const std::vector<double> &charge,
                       std::vector<FaceLoad> &load);
} // namespace ps
