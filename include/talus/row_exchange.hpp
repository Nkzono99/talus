#pragma once
#include "message_buffer.hpp"
#include "node_team.hpp"

namespace ps {
// Between the ranks that solve for the rows of a vector, all on one node, and the ranks anywhere that have shares in
// these rows and want the solution there.
//
// Many ranks can have a share in the same few rows, where the cells are large and full of particles. So the ranks of
// a node first add up their shares in common memory, each of them for a slice of the rows. On the node of the ranks
// that solve, the slices are the rows that they solve for. Each rank of another node sends the sums of its slice in
// one message to a rank there, which hands them on in common memory. The solution comes back the same way.
//
// Every rank gives, then those that solve add up and hand out, then every rank takes. Without a solution to hand
// out, every rank calls pass instead. The sums depend only on the shares and on which ranks share a node.
class RowExchange {
public:
  // rows: of the vector. solved: those that this rank solves for. heading: how many numbers come with the solution.
  // Collective.
  RowExchange(MPI_Comm comm, PetscInt rows, const std::vector<PetscInt> &solved, int heading);
  // For sums alone. The ranks of one node have about as many rows each.
  RowExchange(MPI_Comm comm, PetscInt rows);
  // rows: what this rank deals with from now on, each once. In the first `often` of them it has a share every time.
  // Collective, and needed before the first exchange.
  void connect(const std::vector<PetscInt> &rows, int often);
  // Shares in the order of the rows: of all, or of the first ones.
  void give(const double *shares, bool all);
  // Sets the sums of the rows that this rank solves for.
  void add(double *sums);
  void hand_out(const double *solution, const double *heading);
  // The solution in the order of the rows.
  void take(double *values, double *heading);
  void pass();
  // All of this, with the sums for a solution: the shares of this rank in its rows become the sums over all ranks.
  void sum(double *values);

private:
  // Consecutive entries in the box of a rank of this node, first those with a share every time.
  struct Piece {
    int place;
    int first, often, count;
    int begin; // of the list with their rows
  };
  struct Letter { // to and from a rank of another node: entries of this rank's box
    int rank, first, count;
    std::size_t out; // where the way there begins
  };
  struct Box { // of a rank, in common memory
    std::atomic<std::uint64_t> *given, *arrived, *solved; // the last round
    double *heading, *shares, *letters;
  };
  MPI_Comm comm_;
  int heading_, solves_ = 0;
  std::unique_ptr<NodeTeam> team_, boxes_team_; // of the same ranks; the second one has the memory of the boxes
  std::unique_ptr<NodeMap> map_;
  int home_ = 0;           // the node of the ranks that solve
  std::vector<int> part_;  // by place on that node: where its rows begin, in the order of these ranks; and the end
  int *number_ = nullptr;  // by row: its number in this order. In common memory
  double *solution_ = nullptr; // by number, in common memory
  std::vector<Box> boxes_; // by place
  std::array<int, 2> capacity_{}; // of a box, for shares and letters
  // This rank's rows, by slice: their places in the list of the caller, and their numbers.
  std::vector<Piece> slices_;
  std::vector<int> places_, numbers_;
  // The slice of this rank: the sums, on another node only of the rows that somebody has there, and the shares in it.
  std::vector<int> slice_;
  MessageBuffer<double> sums_;
  std::vector<Piece> givers_;
  std::vector<int> entries_;
  int partner_ = -1; // for the slice, on the node that solves; -1: none
  // On that node: the messages of this rank, those who solve for their rows, and what is in the messages of all ranks
  // for the rows of this one.
  std::vector<Letter> letters_;
  std::vector<int> letter_numbers_, letter_solvers_;
  std::vector<Piece> arrivals_;
  std::vector<int> arrival_rows_;
  MessageBuffer<double> out_, in_;
  std::vector<double> own_sums_;
  std::vector<MPI_Request> sends_, receives_;
  std::uint64_t round_ = 0;
  void number_rows(PetscInt rows, const std::vector<PetscInt> &solved);
  std::vector<int> divide(const std::vector<int> &numbers) const;
  void provide_boxes(int shares, int letters);
  void finish_sends();
};
} // namespace ps
