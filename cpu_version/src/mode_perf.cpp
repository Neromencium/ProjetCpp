#include <fstream>
#include <cmath>
#include <iostream>
#include <chrono>
#include "mode_perf.h"


// Fonction pour estimer le conditionnement d'une matrice A
double estimate_cond_spd(const Eigen::SparseMatrix<double>& A) {
  const int n = static_cast<int>(A.rows());
  if (n == 0) return 0.0;

  // Norme 1 de A : max_j sum_i |A_ij|
  double norm1_A = 0.0;
  for (int k = 0; k < A.outerSize(); ++k) {
    double col_sum = 0.0;
    for (Eigen::SparseMatrix<double>::InnerIterator it(A, k); it; ++it) {
      col_sum += std::abs(it.value());
    }
    norm1_A = std::max(norm1_A, col_sum);
  }

  // Factorisation creuse une seule fois
  Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> solver;
  solver.compute(A);
  if (solver.info() != Eigen::Success) return -1.0;

  // Estimation de ||A^{-1}||_1 sur quelques vecteurs probes
  double norm1_invA_est = 0.0;
  Eigen::VectorXd b = Eigen::VectorXd::Ones(n) / std::sqrt(static_cast<double>(n));
  Eigen::VectorXd x = solver.solve(b);
  if (solver.info() != Eigen::Success) return -1.0;
  norm1_invA_est = std::max(norm1_invA_est, x.lpNorm<1>() / b.lpNorm<1>());

  for (int idx : {0, n / 2, n - 1}) {
    if (idx >= 0 && idx < n) {
      Eigen::VectorXd e = Eigen::VectorXd::Zero(n);
      e(idx) = 1.0;
      Eigen::VectorXd y = solver.solve(e);
      if (solver.info() == Eigen::Success) {
        norm1_invA_est = std::max(norm1_invA_est, y.lpNorm<1>());
      }
    }
  }

  return norm1_A * norm1_invA_est;
}


////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


void perf_study( Parameters & params, HelmSystem * helm_system, SourceTerm * source_term, AlgoIteratif * algo )
{
  std::ofstream file;
  
  std::vector<double> list_time;
  Precond * precond;
  std::vector<double> list_residu;
  std::vector<int> list_N;

  params.n_x = params.list_n_perf(0);
  params.n_y = params.list_n_perf(0);
      
  for (int i(0); i<params.list_n_perf.size(); i++)
    {

      if (params.list_fix(0) == 0){params.n_x = params.list_n_perf(i);} // Si le maillage de l'axe des x n'a pas été fixé, on augmente le nombre de noeuds
      if (params.list_fix(1) == 0){params.n_y = params.list_n_perf(i);} // Si le maillage de l'axe des y n'a pas été fixé, on augmente le nombre de noeuds

      // Recalcul des pas de l'espace
      params.h_x = (params.b_x - params.a_x) / (params.n_x - 1);
      params.h_y = (params.b_y - params.a_y) / (params.n_y - 1);

      // Calcul de la position des noeuds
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

      Eigen::VectorXd X = Eigen::VectorXd::Random( (params.n_x - 2) *
						   (params.dimension > 1 ? params.n_y - 2 : 1) );

      // Chronométrage du temps de résolution du système linéaire
      auto debut = std::chrono::steady_clock::now();
      algo->res_system( params, helm_system, source_term, precond, X, list_residu );
      auto fin = std::chrono::steady_clock::now();
      auto duree = std::chrono::duration<double>(fin - debut);
      double secondes = duree.count();

						   
      std::cout << "Temps d'exécution pour une taille de matrice de " << list_N[i] << " : t = " << secondes
		<< " avec conditionnement de la matrice A : " << estimate_cond_spd(helm_system->mat_A)  << std::endl;
      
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
