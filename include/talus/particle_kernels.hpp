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
// The first half kick without a magnetic field, for particles at the start of a step.
struct Launch {
  const std::vector<V3> *electric = nullptr;
  std::array<double, 8> factor{}; // q/m dt/2 of each species
  int species = 0;
  double dt = 0;
};
// Walk count <= flight_block free flights, stride bytes apart, through the mesh;
// launch, if given, starts all of them first.
// terminal[i] is -1 where flight i ends in an owned cell and 4 + rank where it ends
// in a halo cell (p.cell is then the owner's index), as trace_to_event returns them.
// It is flight_unfinished where the particle has been left at some point of its way
// for trace_to_event: at a wall, a periodic or rank boundary, or too near a face.
void trace_flights(Particle *first, std::size_t stride, int count, const Mesh &mesh,
                   const Launch *launch, int *terminal);
// load[cell][node] += weight charge[species] barycentric[node], in storage order.
void deposit_particles(const Particle *first, std::size_t count, const Mesh &mesh,
                       const std::vector<double> &charge, std::vector<FaceLoad> &load);
// The closing half kick without a magnetic field; adds {charge, kinetic energy} to sum.
void finish_particles(Particle *first, std::size_t count, const std::vector<V3> &electric,
                      const std::vector<Species> &species, std::array<double, 2> &sum);
} // namespace ps
