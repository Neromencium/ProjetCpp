#include "meth_res.h"
#include <iostream>
#include <cmath>

#include <KokkosSparse_spmv.hpp>
#include <KokkosBlas1_axpby.hpp>
#include <KokkosBlas2_gemv.hpp>


// Fonction qui coorespond à la fabrique
AlgoIteratif * get_algo( const Parameters & params )
{ 
  if (params.algo_type == 0) {
    return new Grad_Conj();
  }

  if (params.algo_type == 1) {
    return new Gmres(params.restart);
  }

  else {
    std::cerr << " AlgoIteratif inconnu" << std::endl;
    exit(-2);
    return NULL;
  }
}


// Fonction pour calculer le produit scalaire
double dot_product(const VectorType& u, const VectorType& v) {
  const int N = static_cast<int>(u.extent(0));
  double result = 0.0;

  Kokkos::parallel_reduce(
      "dot_product",
      Kokkos::RangePolicy<>(0, N),
      KOKKOS_LAMBDA(const int i, double& local_sum) {
        local_sum += u(i) * v(i);
      },
      result);

  return result;
}


// Fonction pour calculer la norme 2
double norm2(const VectorType & v){
  return std::sqrt(dot_product(v, v));
}

////


/**********************
* Les classes filles.
**********************/

void Grad_Conj::res_system( const Parameters & params, const HelmSystem * helm_system, const SourceTerm * source_term, const Precond * precond,
                            VectorType & X, std::vector<double> & list_residu ){

  list_residu.clear();
  int N = (params.n_x - 2) *
    (params.dimension > 1 ? params.n_y - 2 : 1) *
    (params.dimension > 2 ? params.n_z - 2 : 1) ;

  double norm_b = norm2( (source_term->vect_b) );
    
  if ( norm_b == 0 ){X = VectorType("X", N);}

  else
  {
    VectorType r("r", N);
    Kokkos::deep_copy(r, source_term->vect_b);
    KokkosSparse::spmv("N", -1.0, helm_system->mat_A, X, 1.0, r); // r = b - A*X
    
    int k = 0;
    double rho_0 = 1.0;
    double rho, gamma, delta, alpha;
    VectorType z("z", N), p("p", N), q("q",N);

    double res_rel = norm2(r) / norm_b;

    while ( res_rel > params.tol && k <= params.n_iter_max )
    {  
      if (params.debug){ std::cout << res_rel << " " << k << std::endl; }
      if (params.mode_perf == false){ list_residu.push_back( res_rel ); }
      
      precond->apply_precond(helm_system->mat_A, r, z);
      rho = dot_product(r, z);

      if (rho == 0){std::cerr << "Échec de l'algorithme rho = 0\n"; break;}

      if (k == 0){Kokkos::deep_copy(p,z);}
      else
      {
        gamma = rho/rho_0;
	KokkosBlas::axpby(gamma, p, 0.0, p); 
	KokkosBlas::axpby(1.0, z, 1.0, p);  // p = gamma*p + z
	  
      }

      KokkosSparse::spmv("N", 1.0, helm_system->mat_A, p, 0.0, q);
      delta = dot_product(p, q);

      if (delta == 0){std::cerr << "Échec de l'algorithme delta = 0\n"; break;}

      alpha = rho/delta;

      KokkosBlas::axpby(alpha, p, 1.0, X); // X = X + alpha * p;
      KokkosBlas::axpby(-alpha, q, 1.0, r); // r = r - alpha * q;
      rho_0 = rho;
      k = k+1;
      res_rel = norm2(r) / norm_b;
    }

    if (params.debug){ std::cout << res_rel << " " << k << std::endl; }
    if (params.mode_perf == false){ list_residu.push_back( res_rel ); }
  }
}


//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


void Gmres::res_system(const Parameters & params,
                       const HelmSystem * helm_system,
                       const SourceTerm * source_term,
                       const Precond * precond,
                       VectorType & X,
                       std::vector<double> & list_residu) {
  list_residu.clear();

  const int N = (params.n_x - 2) *
                (params.dimension > 1 ? params.n_y - 2 : 1) *
                (params.dimension > 2 ? params.n_z - 2 : 1);

  if (N <= 0 || helm_system == nullptr || source_term == nullptr) {
    return;
  }

  const double norm_b = norm2(source_term->vect_b);
  if (norm_b == 0.0) {
    X = VectorType("X_zero", N);
    Kokkos::deep_copy(X, 0.0);
    if (!params.mode_perf) {
      list_residu.push_back(0.0);
    }
    return;
  }

  const int m = std::max(1, params.restart);

  // Pré-allocation unique des vecteurs de travail et de la base de Krylov
  VectorType r("gmres_r", N);
  VectorType w("gmres_w", N);

  std::vector<VectorType> list_v(m + 1);
  std::vector<VectorType> list_z(m);
  for (int idx = 0; idx <= m; ++idx) {
    list_v[idx] = VectorType("gmres_v_" + std::to_string(idx), N);
  }
  for (int idx = 0; idx < m; ++idx) {
    list_z[idx] = VectorType("gmres_z_" + std::to_string(idx), N);
  }

  // Buffers hôte réutilisés à chaque cycle de redémarrage
  std::vector<double> g_vec(m + 1, 0.0);
  std::vector<std::vector<double>> H(m + 1, std::vector<double>(m, 0.0));
  std::vector<double> list_c(m, 0.0);
  std::vector<double> list_s(m, 0.0);
  std::vector<double> y_sol(m, 0.0);

  // Résidu initial : r = b - A * X
  Kokkos::deep_copy(r, source_term->vect_b);
  KokkosSparse::spmv("N", -1.0, helm_system->mat_A, X, 1.0, r);
  double res_rel = norm2(r) / norm_b;

  if (!std::isfinite(res_rel)) {
    if (params.debug) {
      std::cout << res_rel << " " << 0 << std::endl;
    }
    if (!params.mode_perf) {
      list_residu.push_back(res_rel);
    }
    return;
  }

  int k = 0;

  while (res_rel > params.tol && k < params.n_iter_max) {
    const double beta = norm2(r);
    if (!std::isfinite(beta) || beta == 0.0) {
      break;
    }

    // Réinitialisation propre des structures du cycle courant
    std::fill(g_vec.begin(), g_vec.end(), 0.0);
    std::fill(list_c.begin(), list_c.end(), 0.0);
    std::fill(list_s.begin(), list_s.end(), 0.0);
    for (int row = 0; row <= m; ++row) {
      std::fill(H[row].begin(), H[row].end(), 0.0);
    }

    KokkosBlas::axpby(1.0 / beta, r, 0.0, list_v[0]);
    g_vec[0] = beta;

    int j = 1;
    while (j <= m && k < params.n_iter_max &&
           (std::abs(g_vec[j - 1]) / norm_b) > params.tol) {
      if (params.debug) {
        std::cout << res_rel << " " << k << std::endl;
      }
      if (!params.mode_perf) {
        list_residu.push_back(res_rel);
      }

      // Préconditionnement : z_{j-1} = M^{-1} v_{j-1}
      if (precond != nullptr) {
        precond->apply_precond(helm_system->mat_A, list_v[j - 1], list_z[j - 1]);
      } else {
        Kokkos::deep_copy(list_z[j - 1], list_v[j - 1]);
      }

      // Produit matrice-vecteur : w = A * z_{j-1}
      KokkosSparse::spmv("N", 1.0, helm_system->mat_A, list_z[j - 1], 0.0, w);

      // Orthogonalisation d'Arnoldi
      for (int i = 0; i < j; ++i) {
        const double hij = dot_product(w, list_v[i]);
        H[i][j - 1] = hij;
        KokkosBlas::axpby(-hij, list_v[i], 1.0, w);
      }

      const double h_next = norm2(w);
      H[j][j - 1] = h_next;

      if (h_next > 1e-14 && std::isfinite(h_next)) {
        KokkosBlas::axpby(1.0 / h_next, w, 0.0, list_v[j]);
      } else {
        Kokkos::deep_copy(list_v[j], 0.0);
      }

      // Application des rotations de Givens précédentes sur la colonne j - 1
      for (int i = 0; i < j - 1; ++i) {
        const double L1 = H[i][j - 1];
        const double L2 = H[i + 1][j - 1];
        H[i][j - 1]     = list_c[i] * L1 - list_s[i] * L2;
        H[i + 1][j - 1] = list_s[i] * L1 + list_c[i] * L2;
      }

      // Nouvelle rotation de Givens
      const double h_jj = H[j - 1][j - 1];
      const double h_nj = H[j][j - 1];
      const double alpha = std::sqrt(h_jj * h_jj + h_nj * h_nj);

      if (alpha > 0.0 && std::isfinite(alpha)) {
        list_c[j - 1] = h_jj / alpha;
        list_s[j - 1] = -h_nj / alpha;
        H[j - 1][j - 1] = alpha;
        H[j][j - 1] = 0.0;

        g_vec[j]     = list_s[j - 1] * g_vec[j - 1];
        g_vec[j - 1] = list_c[j - 1] * g_vec[j - 1];
      } else {
        break;
      }

      ++k;
      ++j;
    }

    const int m_eff = j - 1;
    if (m_eff > 0) {
      std::fill(y_sol.begin(), y_sol.begin() + m_eff, 0.0);

      for (int row = m_eff - 1; row >= 0; --row) {
        double sum = g_vec[row];
        for (int col = row + 1; col < m_eff; ++col) {
          sum -= H[row][col] * y_sol[col];
        }
        const double diag = H[row][row];
        y_sol[row] = (std::abs(diag) > 1e-15) ? (sum / diag) : 0.0;
      }

      for (int idx = 0; idx < m_eff; ++idx) {
        if (y_sol[idx] != 0.0) {
          KokkosBlas::axpby(y_sol[idx], list_z[idx], 1.0, X);
        }
      }
    }

    // Recalcul du résidu vrai : r = b - A * X
    Kokkos::deep_copy(r, source_term->vect_b);
    KokkosSparse::spmv("N", -1.0, helm_system->mat_A, X, 1.0, r);
    res_rel = norm2(r) / norm_b;
  }

  if (params.debug) {
    std::cout << res_rel << " " << k << std::endl;
  }
  if (!params.mode_perf) {
    list_residu.push_back(res_rel);
  }
}
