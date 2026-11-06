#pragma once
#include "field.hpp"

namespace ps {
struct Particle {
  std::uint64_t id = 0;
  V3 x{}, v{};
  double weight = 1, charge = -1, mass = 1, remaining = 0;
  int cell = 0, species = 0, crossings = 0;
};
using FaceLoad = std::array<double, 4>;
using CellSurface = std::array<FaceLoad, 4>;
struct ParticleSet {
  const Mesh &mesh;
  std::vector<Particle> particles;
  std::vector<CellSurface> surface;
  double electrode_charge = 0, absorbed_energy = 0;
  std::uint64_t dielectric_hits = 0, electrode_hits = 0, migrations = 0;
  explicit ParticleSet(const Mesh &m) : mesh(m), surface(m.cells.size()) {}
  void initialize(int ppc, double density, double ion_mass, double ion_temperature,
                  std::uint64_t seed);
  void deposit(Field &field) const;
  // Velocity Verlet: kick half step, trace drift and migrate, solve, kick half.
  void kick(const Field &field, double dt);
  void drift(double dt);
  double plasma_charge() const;
  double surface_charge() const;
  double kinetic_energy() const;
  std::uint64_t count() const;
};
} // namespace ps
