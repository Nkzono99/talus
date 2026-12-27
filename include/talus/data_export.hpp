#pragma once
#include <memory>
#include <mpi.h>
#include <string>

namespace ps {
class Field;
struct Mesh;
struct ParticleSet;
// Throws if the [export] table of a case, given as JSON, is not valid. Makes no MPI call.
void check_export_settings(const std::string &settings);
// Sends quantities of the running simulation to other programs of the same job, as [export] in the case says.
// The simulation registers what it can provide; the library CoToCoA extracts what the connections take and
// sends it from the ranks that own it. Without [export] every call returns at once.
class DataExport {
public:
  // Before MPI_Init: the last ranks of the job become the receiving programs of [export] and do not return.
  // Reports an error in [export] and ends the program, which has no communicator to abort yet.
  DataExport(int argc, char **argv);
  ~DataExport();
  DataExport(const DataExport &) = delete;
  DataExport &operator=(const DataExport &) = delete;
  // After MPI_Init, collective over the job. Returns the communicator of the simulation alone.
  MPI_Comm open();
  // Collective over the simulation, like publish: the tables and grids that connections can name.
  void define(const Mesh &);
  // Whether a connection takes velocities at this step: publish then needs particles with their closing kick.
  bool needs_velocities(int step);
  // What the connections take of the state at the end of a step.
  void publish(const Field &, const ParticleSet &, int step, double time);
  // Collective over the job, after the receiving programs took what was sent.
  void close();
  // Reports an error and ends the job with the receiving programs. Returns at once if there are none.
  void abort(const std::string &message, int rank);

private:
  struct Link;
  std::unique_ptr<Link> link; // null without [export]
};
} // namespace ps
