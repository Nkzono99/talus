#include "plasmasim/shadow.hpp"
#include "plasmasim/distributed.hpp"
#include "plasmasim/parallel.hpp"
#include <iostream>
#include <iomanip>
#include <numeric>

int main(int argc, char **argv) {
  ps::MpiRuntime runtime(argc, argv);
  PetscInitialize(&argc, &argv, nullptr, nullptr);
  try {
    int rank, size;
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank); MPI_Comm_size(PETSC_COMM_WORLD, &size);
    PetscInt total = 100000, samples = 65;
    PetscOptionsGetInt(nullptr,nullptr,"-shadow_triangles",&total,nullptr);
    PetscOptionsGetInt(nullptr,nullptr,"-shadow_samples",&samples,nullptr);
    ps::require(total >= 4 && total % 4 == 0 && samples > 0, "Benchmark requires triangles divisible by four");
    const auto per_layer = total / 2;
    const int nx = static_cast<int>(std::ceil(std::sqrt(per_layer / 2.)));
    const int ny = static_cast<int>((per_layer / 2 + nx - 1) / nx);
    std::vector<ps::ShadowTriangle> local;
    for (PetscInt i = rank; i < total; i += size) {
      const auto square = (i % per_layer) / 2;
      const double x = static_cast<double>(square % nx) / nx, y = static_cast<double>(square / nx) / ny;
      const double dx = 1. / nx, dy = 1. / ny, z = i < per_layer ? 0 : .5;
      const ps::V3 a{x,y,z}, b{x+dx,y,z}, c{x+dx,y+dy,z}, d{x,y+dy,z};
      local.push_back({i%2 ? std::array<ps::V3,3>{a,c,d} : std::array<ps::V3,3>{a,b,c}, static_cast<std::uint64_t>(i)});
    }
    MPI_Barrier(PETSC_COMM_WORLD);
    const double start = MPI_Wtime();
    auto all = ps::allgather_records(local, PETSC_COMM_WORLD);
    const double gathered = MPI_Wtime();
    ps::ShadowGeometry geometry(std::move(all),{0,0,0},{1,1,1},{});
    const double built = MPI_Wtime();
    std::vector<double> lit(local.size());
    ps::parallel_for(local.size(),[&](std::size_t i) { lit[i] = geometry.lit_fraction(local[i],{.5,.2,1},samples); });
    const double traced = MPI_Wtime();
    const double sum = ps::global_sum(std::accumulate(lit.begin(),lit.end(),0.),PETSC_COMM_WORLD);
    const double gather = ps::global_max(gathered-start,PETSC_COMM_WORLD);
    const double build = ps::global_max(built-gathered,PETSC_COMM_WORLD);
    const double rays = ps::global_max(traced-built,PETSC_COMM_WORLD);
    const double rss = ps::global_max(ps::peak_rss_bytes(),PETSC_COMM_WORLD);
    ps::require(sum > total*.5 && sum < total, "Benchmark must exercise blocked and clear rays");
    if (!rank) std::cout << std::setprecision(17) << "SHADOW_BENCHMARK triangles=" << total
      << " ranks=" << size << " threads=" << ps::thread_count() << " samples=" << samples
      << " rays=" << static_cast<std::uint64_t>(total)*samples << " lit_sum=" << sum
      << " gather_seconds=" << gather << " build_seconds=" << build << " ray_seconds=" << rays
      << " bvh_bytes_per_rank=" << geometry.bytes() << " max_rank_rss_bytes=" << rss << '\n';
    PetscFinalize();
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n'; MPI_Abort(PETSC_COMM_WORLD,1);
  }
}
