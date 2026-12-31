#include <fstream>
#include <cmath>
#include <iostream>
#include <algorithm>
#include <chrono>
#include "mode_perf.h"

#include <Kokkos_Core.hpp>
#include <KokkosSparse_CrsMatrix.hpp>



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
  
  for (int i(0); i < static_cast<int>(params.list_n_perf.size()); i++)
    {

      if (params.list_fix[0] == 0){params.n_x = params.list_n_perf[i];}
      if (params.list_fix[1] == 0){params.n_y = params.list_n_perf[i];}

      params.h_x = (params.b_x - params.a_x) / (params.n_x - 1);
      params.h_y = (params.b_y - params.a_y) / (params.n_y - 1);

      params.list_x.resize(params.n_x);
      for (int ix = 0; ix < params.n_x; ++ix) {
	params.list_x[ix] = params.a_x + ix * params.h_x;
      }

      params.list_y.resize(params.n_y);
      for (int iy = 0; iy < params.n_y; ++iy) {
	params.list_y[iy] = params.a_y + iy * params.h_y;
      }

      const int N = (params.n_x - 2) *
	(params.dimension > 1 ? params.n_y - 2 : 1);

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

    }


  const std::string step = "\t"; 
  if (params.save_output){
    
    file = std::ofstream( "results/perf_" + params.output );

    for (int i(0); i < static_cast<int>(list_N.size()); i++)
      {

	file << list_N[i] << step << list_time[i] << std::endl;
      
      }

    file.close();
  }
  


  
  
}
