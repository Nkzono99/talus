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
// Why the connection of an external potential has no selection: the only axis is the number of the node.
inline constexpr const char *whole_potential =
    "[export] potential: a selection would take numbers of nodes, which say nothing about places and change with the "
    "number of ranks; leave it out and give the potential of every node";
// Sends quantities of the running simulation to other programs of the same job, and takes fields from them, as
// [export] in the case says. The simulation registers what it can provide and what it can take; the library CoToCoA
// extracts what the connections ask for and sends it between the ranks that own it. Without [export] every call
// returns at once.
class DataExport {
public:
  // Before MPI_Init: the last ranks of the job become the other programs of [export] and do not return.
  // Reports an error in [export] and ends the program, which has no communicator to abort yet.
  DataExport(int argc, char **argv);
  ~DataExport();
  DataExport(const DataExport &) = delete;
  DataExport &operator=(const DataExport &) = delete;
  // After MPI_Init, collective over the job. Returns the communicator of the simulation alone.
  MPI_Comm open();
  // Collective over the simulation, like the following three: the names that [export] can use. Sends the nodes of
  // the mesh, which a program may need before it gives a potential. step: the one that the run starts from.
  void define(const Mesh &, int step, double time);
  // The fields that other programs give for a step, for its solve and for the kicks that follow. They have seen
  // what publish sent for the steps before. True if there is a new one.
  bool take_inputs(Field &, ParticleSet &, int step, double time, double dt);
  // Whether a connection takes velocities at this step: publish then needs particles with their closing kick.
  bool needs_velocities(int step);
  // What the connections take of the state at the end of a step.
  void publish(const Field &, const ParticleSet &, int step, double time);
  // Collective over the job, after the other programs took what was sent.
  void close();
  // Reports an error and ends the job with the other programs. Returns at once if there are none.
  void abort(const std::string &message, int rank);

private:
  struct Link;
  std::unique_ptr<Link> link; // null without [export]
};
} // namespace ps
