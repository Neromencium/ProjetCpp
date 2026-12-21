#include <fstream>
#include <cmath>
#include <iostream>
#include <chrono>
#include "mode_perf.h"



void perf_study( Parameters & params, HelmSystem * helm_system, SourceTerm * source_term, AlgoIteratif * algo )
{
  std::ofstream file;
  
  std::vector<double> list_time;
  Precond * precond;
  std::vector<double> list_residu;
  
  for (int i(0); i<params.list_n_perf.size(); i++)
    {

      params.n_x = params.list_n_perf(i);
      params.n_y = params.list_n_perf(i);
      params.n_z = params.list_n_perf(i);

      params.h_x = (params.b_x - params.a_x) / (params.n_x - 1);
      params.h_y = (params.b_y - params.a_y) / (params.n_y - 1);
      params.h_z = (params.b_z - params.a_z) / (params.n_z - 1);

      helm_system->create_A( params );
      source_term->create_source( params );

      precond = get_precond( params, helm_system->mat_A );

      Eigen::VectorXd X = Eigen::VectorXd::Random( (params.n_x - 2) *
						   (params.dimension > 1 ? params.n_y - 2 : 1) *
						   (params.dimension > 2 ? params.n_z - 2 : 1) );

      auto debut = std::chrono::steady_clock::now();
      algo->res_system( params, helm_system, source_term, precond, X, list_residu );
      auto fin = std::chrono::steady_clock::now();
      auto duree = std::chrono::duration<double>(fin - debut);
      double secondes = duree.count();
      
      std::cout << "Temps d'exécution pour n = " << params.list_n_perf(i) << " : t = " << secondes << std::endl;
      list_time.push_back(secondes);
      
    }


  const std::string step = "\t"; 
  if (params.save_output){
    
    file = std::ofstream( "results/perf_" + params.output );

    for (int i(0); i<params.list_n_perf.size(); i++)
      {

	file << params.list_n_perf(i) << step << list_time[i] << std::endl;
      
      }

    file.close();
  }
  


  
  
}
