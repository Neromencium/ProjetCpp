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


/*
void Gmres::res_system( const Parameters & params, const HelmSystem * helm_system, const SourceTerm * source_term, const Precond * precond,
                        VectorType & X, std::vector<double> & list_residu ){

  list_residu.clear();
  const int N = (params.n_x - 2) *
    (params.dimension > 1 ? params.n_y - 2 : 1) *
    (params.dimension > 2 ? params.n_z - 2 : 1) ;

  const double norm_b = norm2( (source_term->vect_b) );
  
  if ( norm_b == 0 ){X = VectorType("X", N); Kokkos::deep_copy(X, 0.0);}

  
  else
  {
    int m = params.restart;

    VectorType r("r", N), w("w", N);
    
    Kokkos::deep_copy(r, source_term->vect_b);
    KokkosSparse::spmv("N", -1.0, helm_system->mat_A, X, 1.0, r); // r = b - A*X
    double res_rel = norm2(r) / norm_b;

    int k = 0;
    int j;

    //std::cout << norm_b << " " << norm2(r) << " " << norm2(X) << std::endl;
    
    while ( res_rel > params.tol && k <= params.n_iter_max )
    {

      double beta = norm2(r);
      j = 1;
      
      std::vector<VectorType> list_v, list_z;
      list_v.reserve(m + 1);
      list_z.reserve(m);

      VectorType v0("v0", N);
      KokkosBlas::axpby(1.0 / beta, r, 0.0, v0);
      list_v.push_back(v0);

      std::vector<double> h_vec(m + 1, 0.0);
      std::vector<double> g_vec(m + 1, 0.0);
      g_vec[0] = beta;

      // Stockage de la matrice de Hessenberg supérieure (m+1) x m côté CPU
      std::vector<std::vector<double>> H(m + 1, std::vector<double>(m, 0.0));
      std::vector<double> list_c(m, 0.0);
      std::vector<double> list_s(m, 0.0);

      VectorType z_j("z_j", N);
      VectorType v_next("v_next", N);
   
      //**************************************

      while( j <= m && k <= params.n_iter_max && std::abs(g_vec[j - 1]) / norm_b > params.tol )
        {
          if (params.debug){ std::cout << res_rel << " " << k << std::endl; }
          if (params.mode_perf == false){ list_residu.push_back( res_rel ); }

	  
	  precond->apply_precond(helm_system->mat_A, list_v[j - 1], z_j);
	  list_z.push_back(z_j);

	  KokkosSparse::spmv("N", 1.0, helm_system->mat_A, list_z[j - 1], 0.0, w); // w = helm_system->mat_A * list_z[j-1];

	  
	  for (int i = 0; i < j; ++i) {
	    const double hij = dot_product(w, list_v[i]);
	    H[i][j - 1] = hij;
	    KokkosBlas::axpby(-hij, list_v[i], 1.0, w); // w -= mat_H(i-1, j-1) * list_v[i-1];
	  }

	  
	  const double h_next = norm2(w);
	  H[j][j - 1] = h_next;
	


	  if (h_next > 1e-14) {
	    KokkosBlas::axpby(1.0 / h_next, w, 0.0, v_next);
	  } else {
	    Kokkos::deep_copy(v_next, 0.0);
	  }
	  list_v.push_back(v_next);

	  
	  for (int i = 0; i < j - 1; ++i) {
	    const double L1 = H[i][j-1];
	    const double L2 = H[i+1][j-1];
	    H[i][j-1] = list_c[i] * L1 - list_s[i] * L2;
	    H[i+1][j-1] = list_s[i] * L1 + list_c[i] * L2;
	  }

	      
	  const double alpha = std::sqrt( std::pow(H[j-1][j-1],2) + std::pow(H[j][j-1],2) );

	  list_c[j-1] =  H[j-1][j-1]/alpha;
	  list_s[j-1] = -H[j][j-1]/alpha;

	  H[j-1][j-1] = alpha;
	  H[j][j-1] = 0;

	  g_vec[j] = list_s[j-1] * g_vec[j-1];
	  g_vec[j-1] = list_c[j-1] * g_vec[j-1];
	  
	  k++;
          j++;
        }

      //**************************************
      
      const int m_eff = j - 1;  // m effectif pour prendre une sous matrice de H

      if (m_eff > 0) {
	// Résolution triangulaire à la main

	std::vector<double> y_sol(m_eff, 0.0);
	for (int row = m_eff - 1; row >= 0; --row) {
	  double sum = g_vec[row];
	  for (int col = row + 1; col < m_eff; ++col) {
	    sum -= H[row][col] * y_sol[col];
	  }
	  const double diag = H[row][row];
	  y_sol[row] = (std::abs(diag) > 1e-15) ? (sum / diag) : 0.0;
	}

	// Mise à jour de X
	for (int idx = 0; idx < m_eff; ++idx) {
	  KokkosBlas::axpby(y_sol[idx], list_z[idx], 1.0, X);
	}
      }

      
      Kokkos::deep_copy(r, source_term->vect_b);
      KokkosSparse::spmv("N", -1.0, helm_system->mat_A, X, 1.0, r);
      res_rel = norm2(r) / norm_b;
      
    }

    if (params.debug){ std::cout << res_rel << " " << k << std::endl; }
    if (params.mode_perf == false){ list_residu.push_back( res_rel ); }
  }
}
*/

void Gmres::res_system( const Parameters & params, const HelmSystem * helm_system, const SourceTerm * source_term, const Precond * precond,
                        VectorType & X, std::vector<double> & list_residu ){
 
  list_residu.clear();
  const int N = (params.n_x - 2) *
    (params.dimension > 1 ? params.n_y - 2 : 1) *
    (params.dimension > 2 ? params.n_z - 2 : 1) ;
 
  if (static_cast<int>(X.extent(0)) != N) { X = VectorType("X", N); }
 
  const double norm_b = norm2( source_term->vect_b );
 
  if ( norm_b == 0 ) { Kokkos::deep_copy(X, 0.0); return; }
 
  const int m = std::max(1, std::min(static_cast<int>(params.restart), N));
 
  // ---------- Allocations : une seule fois pour toute la résolution ----------
  using MemSpace  = typename VectorType::memory_space;
  using BasisType = Kokkos::View<double**, Kokkos::LayoutLeft, MemSpace>;
 
  VectorType r("r", N), w("w", N);
 
  // Une colonne = un vecteur, chacun avec sa propre mémoire
  BasisType V(Kokkos::view_alloc("V", Kokkos::WithoutInitializing), N, m + 1);
  BasisType Z(Kokkos::view_alloc("Z", Kokkos::WithoutInitializing), N, m);
 
  Kokkos::View<double*, MemSpace> coef("coef", m);   // coefficients côté device
  auto coef_host = Kokkos::create_mirror_view(coef);
 
  // Hessenberg et rotations de Givens côté CPU
  std::vector<std::vector<double>> H(m + 1, std::vector<double>(m, 0.0));
  std::vector<double> g_vec(m + 1, 0.0), list_c(m, 0.0), list_s(m, 0.0), y_sol(m, 0.0);
 
  // ---------- Résidu initial ----------
  Kokkos::deep_copy(r, source_term->vect_b);
  KokkosSparse::spmv("N", -1.0, helm_system->mat_A, X, 1.0, r); // r = b - A*X
  double beta = norm2(r);
  double res_rel = beta / norm_b;
 
  if (params.mode_perf == false) { list_residu.push_back( res_rel ); }
  if (params.debug) { std::cout << res_rel << " " << 0 << std::endl; }
 
  int k = 0;
  bool stagnation = false;
 
  while ( res_rel > params.tol && k < params.n_iter_max && !stagnation )
  {
    VectorType v0 = Kokkos::subview(V, Kokkos::ALL, 0);
    KokkosBlas::axpby(1.0 / beta, r, 0.0, v0);
 
    std::fill(g_vec.begin(), g_vec.end(), 0.0);
    g_vec[0] = beta;
 
    int j = 0; // nombre de colonnes valides dans ce cycle
 
    //**************************************
    while ( j < m && k < params.n_iter_max && std::abs(g_vec[j]) / norm_b > params.tol )
    {
      VectorType v_j = Kokkos::subview(V, Kokkos::ALL, j);
      VectorType z_j = Kokkos::subview(Z, Kokkos::ALL, j);
 
      Kokkos::deep_copy(z_j, 0.0);
      precond->apply_precond(helm_system->mat_A, v_j, z_j);
 
      KokkosSparse::spmv("N", 1.0, helm_system->mat_A, z_j, 0.0, w); // w = A*z_j
 
      // Gram-Schmidt classique, deux passes (CGS2)
      auto Vj      = Kokkos::subview(V, Kokkos::ALL, std::make_pair(0, j + 1));
      auto h_dev   = Kokkos::subview(coef, std::make_pair(0, j + 1));
      auto h_host  = Kokkos::subview(coef_host, std::make_pair(0, j + 1));
 
      for (int i = 0; i <= j; ++i) { H[i][j] = 0.0; }
 
      for (int pass = 0; pass < 2; ++pass) {
        KokkosBlas::gemv("T",  1.0, Vj, w, 0.0, h_dev); // h = V^T w
        KokkosBlas::gemv("N", -1.0, Vj, h_dev, 1.0, w); // w = w - V h
        Kokkos::deep_copy(h_host, h_dev);
        for (int i = 0; i <= j; ++i) { H[i][j] += h_host(i); }
      }
 
      const double h_next = norm2(w);
 
      // Norme de A*z_j, obtenue sans calcul supplémentaire sur le device
      double col_norm = h_next;
      for (int i = 0; i <= j; ++i) { col_norm = std::hypot(col_norm, H[i][j]); }
 
      // Rotations de Givens précédentes
      for (int i = 0; i < j; ++i) {
        const double L1 = H[i][j];
        const double L2 = H[i+1][j];
        H[i][j]   = list_c[i] * L1 - list_s[i] * L2;
        H[i+1][j] = list_s[i] * L1 + list_c[i] * L2;
      }
 
      const double alpha = std::hypot(H[j][j], h_next);
 
      // Breakdown singulier : la colonne n'apporte rien, on l'écarte et on arrête
      if (alpha <= 1e-14 * col_norm) { stagnation = true; break; }
 
      list_c[j] =  H[j][j] / alpha;
      list_s[j] = -h_next / alpha;
      H[j][j]   = alpha;
      H[j+1][j] = 0.0;
 
      g_vec[j+1] = list_s[j] * g_vec[j];
      g_vec[j]   = list_c[j] * g_vec[j];
 
      ++k;
      ++j;
 
      // Résidu estimé de CETTE itération
      const double res_est = std::abs(g_vec[j]) / norm_b;
      if (params.debug) { std::cout << res_est << " " << k << std::endl; }
      if (params.mode_perf == false) { list_residu.push_back( res_est ); }
 
      // "Happy breakdown" : l'espace de Krylov est invariant
      if (h_next <= 1e-14 * col_norm) { break; }
 
      VectorType v_next = Kokkos::subview(V, Kokkos::ALL, j);
      KokkosBlas::axpby(1.0 / h_next, w, 0.0, v_next);
    }
    //**************************************
 
    if (j > 0) {
      // Résolution triangulaire
      for (int row = j - 1; row >= 0; --row) {
        double sum = g_vec[row];
        for (int col = row + 1; col < j; ++col) { sum -= H[row][col] * y_sol[col]; }
        y_sol[row] = sum / H[row][row];
      }
 
      // Mise à jour de X en un seul noyau : X = X + Z*y
      for (int i = 0; i < j; ++i) { coef_host(i) = y_sol[i]; }
      auto y_dev  = Kokkos::subview(coef, std::make_pair(0, j));
      auto y_host = Kokkos::subview(coef_host, std::make_pair(0, j));
      Kokkos::deep_copy(y_dev, y_host);
 
      auto Zj = Kokkos::subview(Z, Kokkos::ALL, std::make_pair(0, j));
      KokkosBlas::gemv("N", 1.0, Zj, y_dev, 1.0, X);
    }
 
    // Vrai résidu, pour le redémarrage et le critère d'arrêt
    Kokkos::deep_copy(r, source_term->vect_b);
    KokkosSparse::spmv("N", -1.0, helm_system->mat_A, X, 1.0, r);
    beta = norm2(r);
    res_rel = beta / norm_b;
 
    // Le dernier point de l'historique devient le vrai résidu
    if (params.mode_perf == false) { list_residu.back() = res_rel; }
    if (params.debug) { std::cout << res_rel << " " << k << std::endl; }
  }
}
 
