#include <fstream>
#include <cmath>
#include <iostream>
#include <algorithm>
#include <chrono>
#include "mode_perf.h"

#include <Kokkos_Core.hpp>
#include <KokkosSparse_CrsMatrix.hpp>



double norm1_vec(const VectorType& v) {
  const int n = static_cast<int>(v.extent(0));
  double total = 0.0;

  Kokkos::parallel_reduce(
      "norm1_vec",
      Kokkos::RangePolicy<>(0, n),
      KOKKOS_LAMBDA(const int i, double& local_sum) {
        local_sum += std::abs(v(i));
      },
      total);

  return total;
}


template <typename SolverType>
double estimate_cond_spd(const CrsMatrixType& A,
                         SolverType& solver,
                         const Parameters& params,
                         const HelmSystem* helm_system,
                         SourceTerm* source_term,
                         const Precond* precond) {
  const int n = static_cast<int>(A.numRows());
  const int m = static_cast<int>(A.numCols());
  if (n == 0 || m == 0 || source_term == nullptr) return 0.0;

  // 1. Norme 1 de A : max_j sum_i |A_ij|
  Kokkos::View<double*, Kokkos::DefaultExecutionSpace> col_sums("col_sums", m);
  Kokkos::deep_copy(col_sums, 0.0);

  auto row_map = A.graph.row_map;
  auto entries = A.graph.entries;
  auto values  = A.values;

  Kokkos::parallel_for(
      "norm1_crs_cols",
      Kokkos::RangePolicy<>(0, n),
      KOKKOS_LAMBDA(const int i) {
        for (int k = row_map(i); k < row_map(i + 1); ++k) {
          const int col = static_cast<int>(entries(k));
          const double val = std::abs(static_cast<double>(values(k)));
          Kokkos::atomic_add(&col_sums(col), val);
        }
      });

  auto h_col_sums = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), col_sums);
  double norm1_A = 0.0;
  for (int j = 0; j < m; ++j) {
    norm1_A = std::max(norm1_A, h_col_sums(j));
  }

  // Sauvegarde du second membre d'origine pour le restaurer après les sondes
  const VectorType saved_b = source_term->vect_b;

  // 2. Estimation de ||A^{-1}||_1 via quelques résolutions sondes avec le solveur Kokkos
  double norm1_invA_est = 0.0;
  std::vector<double> dummy_residu;

  VectorType b("probe_b", n);
  const double inv_sqrt_n = 1.0 / std::sqrt(static_cast<double>(n));
  Kokkos::deep_copy(b, inv_sqrt_n);

  VectorType x("probe_x", n);
  Kokkos::deep_copy(x, 0.0);

  source_term->vect_b = b;
  solver.res_system(params, helm_system, source_term, precond, x, dummy_residu);
  const double b_norm1 = norm1_vec(b);
  if (b_norm1 > 0.0) {
    norm1_invA_est = std::max(norm1_invA_est, norm1_vec(x) / b_norm1);
  }

  for (int idx : {0, n / 2, n - 1}) {
    if (idx >= 0 && idx < n) {
      VectorType e("probe_e", n);
      Kokkos::deep_copy(e, 0.0);
      Kokkos::deep_copy(Kokkos::subview(e, idx), 1.0);

      VectorType y("probe_y", n);
      Kokkos::deep_copy(y, 0.0);

      source_term->vect_b = e;
      solver.res_system(params, helm_system, source_term, precond, y, dummy_residu);
      norm1_invA_est = std::max(norm1_invA_est, norm1_vec(y));
    }
  }

  // Restauration de vect_b initial
  source_term->vect_b = saved_b;

  return norm1_A * norm1_invA_est;
}


//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


void perf_study( Parameters & params, HelmSystem * helm_system, SourceTerm * source_term, AlgoIteratif * algo )
{
  std::ofstream file;
  
  std::vector<double> list_time;
  Precond * precond = nullptr;
  std::vector<double> list_residu;

  std::mt19937 gen(42);
  std::uniform_real_distribution<double> dist(-1.0, 1.0);

  std::vector<int> list_N;

  params.n_x = params.list_n_perf[0];
  params.n_y = params.list_n_perf[0];
  params.n_z = params.list_n_perf[0];

  std::cout << "aaaaaaaaaaaaaa" << std::endl;
  
  for (int i(0); i<params.list_n_perf.size(); i++)
    {

      if (params.list_fix[0] == 0){params.n_x = params.list_n_perf[i];}
      if (params.list_fix[1] == 0){params.n_y = params.list_n_perf[i];}
      if (params.list_fix[2] == 0){params.n_z = params.list_n_perf[i];}

      std::cout << "bbbbbbbbbbbbbbbb" << std::endl;
      
      params.n_x = params.list_n_perf[i];
      params.n_y = params.list_n_perf[i];
      params.n_z = params.list_n_perf[i];

      params.h_x = (params.b_x - params.a_x) / (params.n_x - 1);
      params.h_y = (params.b_y - params.a_y) / (params.n_y - 1);
      params.h_z = (params.b_z - params.a_z) / (params.n_z - 1);

      params.list_x.resize(params.n_x);
      for (int ix = 0; ix < params.n_x; ++ix) {
	params.list_x[ix] = params.a_x + ix * params.h_x;
      }

      params.list_y.resize(params.n_y);
      for (int iy = 0; iy < params.n_y; ++iy) {
	params.list_y[iy] = params.a_y + iy * params.h_y;
      }

      params.list_z.resize(params.n_z);
      for (int iz = 0; iz < params.n_z; ++iz) {
	params.list_z[iz] = params.a_z + iz * params.h_z;
      }

      const int N = (params.n_x - 2) *
	(params.dimension > 1 ? params.n_y - 2 : 1) *
	(params.dimension > 2 ? params.n_z - 2 : 1);

      list_N.push_back(N);
      
      
      helm_system->create_A( params );
      source_term->create_source( params );

      precond = get_precond( params, helm_system->mat_A );

      VectorType X("X", N);
      auto h_X = Kokkos::create_mirror_view(X);
      for (int idx = 0; idx < N; ++idx) {
	h_X(idx) = dist(gen);
      }
      Kokkos::deep_copy(X, h_X);

      
      Kokkos::fence();
      auto debut = std::chrono::steady_clock::now();

      algo->res_system(params, helm_system, source_term, precond, X, list_residu);

      Kokkos::fence();
      auto fin = std::chrono::steady_clock::now();

      const double secondes = std::chrono::duration<double>(fin - debut).count();

      std::cout << "Temps d'exécution pour une taille de matrice de " << list_N[i] << " : t = " << secondes << std::endl;
      
      list_time.push_back(secondes);

      delete precond;
      precond = nullptr;

      std::cout << "cccccccccccccc" << std::endl;
    }


  const std::string step = "\t"; 
  if (params.save_output){
    
    file = std::ofstream( "results/perf_" + params.output );

    for (int i(0); i<list_N.size(); i++)
      {

	file << list_N[i] << step << list_time[i] << std::endl;
      
      }

    file.close();
  }
  


  
  
}
