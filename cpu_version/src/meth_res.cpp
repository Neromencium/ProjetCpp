#include "meth_res.h"
#include <Eigen/Sparse>
#include <iostream>
#include <cmath>


// Fonction qui coorespond à la fabrique
AlgoIteratif * get_algo( const Parameters & params )
{ 
  if (params.algo_type == 0) {
    return new Grad_Conj();
  }

  if (params.algo_type == 1) {
    return new Gmres(params.restart);
  }

  if (params.algo_type == 2) {
    return new BiCGSTAB();
  }

  if (params.algo_type == 3) {
    return new RBGS();
  }

  else {
    std::cerr << " AlgoIteratif inconnu" << std::endl;
    exit(-2);
    return NULL;
  }
}


/**********************
* Les classes filles.
**********************/

void Grad_Conj::res_system( const Parameters & params, const HelmSystem * helm_system, const SourceTerm * source_term, const Precond * precond,
                            Eigen::VectorXd & X, std::vector<double> & list_residu ){

  list_residu.clear();
  int N = (params.n_x - 2) *
    (params.dimension > 1 ? params.n_y - 2 : 1) ;

  if ( (source_term->vect_b).norm() == 0 ){X = Eigen::VectorXd::Zero(N);}

  else
  {
    Eigen::VectorXd r = source_term->vect_b - helm_system->mat_A * X;
    int k = 0;
    double rho_0 = 1.0;
    double rho, gamma, delta, alpha;
    Eigen::VectorXd z, p, q;

    double res_rel = r.norm() / source_term->vect_b.norm();

    while ( res_rel > params.tol && k <= params.n_iter_max )
    {  
      if (params.debug){ std::cout << res_rel << " " << k << std::endl; }
      if (params.mode_perf == false){ list_residu.push_back( res_rel ); }
      
      precond->apply_precond(helm_system->mat_A, r, z);
      rho = r.dot(z);

      if (rho == 0){std::cerr << "Échec de l'algorithme rho = 0\n";}

      if (k == 0){p = z;}
      else
      {
        gamma = rho/rho_0;
        p = gamma*p + z;
      }

      q = helm_system->mat_A * p;
      delta = p.dot(q);

      if (delta == 0){std::cerr << "Échec de l'algorithme delta = 0\n";}

      alpha = rho/delta;
      X = X + alpha * p;
      r = r - alpha * q;
      rho_0 = rho;
      k = k+1;
      res_rel = r.norm() / source_term->vect_b.norm();
    }

    if (params.debug){ std::cout << res_rel << " " << k << std::endl; }
    if (params.mode_perf == false){ list_residu.push_back( res_rel ); }
  }
}


//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


void Gmres::res_system( const Parameters & params, const HelmSystem * helm_system, const SourceTerm * source_term, const Precond * precond,
                        Eigen::VectorXd & X, std::vector<double> & list_residu ){

  list_residu.clear();
  int N = (params.n_x - 2) *
    (params.dimension > 1 ? params.n_y - 2 : 1) ;

  if ( (source_term->vect_b).norm() == 0 ){X = Eigen::VectorXd::Zero(N);}

  
  else
  {
    int m = params.restart;
    Eigen::VectorXd r = source_term->vect_b - helm_system->mat_A * X;
    int k = 0;
    Eigen::VectorXd z, w, y;
    double res_rel = r.norm() / source_term->vect_b.norm();

    double beta, L1, L2;
    Eigen::VectorXd g(m+1);
    std::vector<Eigen::VectorXd> list_v, list_z;
    std::vector<double> list_c, list_s;
    Eigen::MatrixXd mat_H(m+1,m);
    int j;
    double alpha;

    while ( res_rel > params.tol && k <= params.n_iter_max )
    {  
      beta = r.norm();
      j = 1;
      
      g.setZero();
      g(0) = beta;

      list_v.clear();
      list_v.push_back(r/beta);

      list_z.clear();
      list_c.clear();
      list_s.clear();
      
      mat_H.setZero();
      
      //**************************************

      while( j <= m && k <= params.n_iter_max && std::abs(g(j-1)) / (source_term->vect_b.norm()) > params.tol )
        {
          if (params.debug){ std::cout << res_rel << " " << k << std::endl; }
          if (params.mode_perf == false){ list_residu.push_back( res_rel ); }

          precond->apply_precond(helm_system->mat_A, list_v[j-1], z);
          list_z.push_back(z);
          
          w = helm_system->mat_A * list_z[j-1];

          for (int i(1) ; i<=j ; i++)
            {
              mat_H(i-1, j-1) = w.dot(list_v[i-1]);
              w -= mat_H(i-1, j-1) * list_v[i-1];
            }

          double h_next = w.norm(); 
          mat_H(j,j-1) = h_next;
          if (h_next > 1e-14)
            {
              list_v.push_back( w / mat_H(j,j-1) );
            }
          else
            {
              list_v.push_back( Eigen::VectorXd::Zero(N) );
            }

          for (int i(1) ; i<=j-1 ; i++)
            {
              L1 = mat_H(i-1,j-1);
              L2 = mat_H(i,j-1);
              mat_H(i-1,j-1) = list_c[i-1] * L1 - list_s[i-1] * L2;
              mat_H(i,j-1) = list_s[i-1] * L1 + list_c[i-1] * L2;
            }

          alpha = std::sqrt( std::pow(mat_H(j-1,j-1),2) + std::pow(mat_H(j,j-1),2) );
          list_c.push_back( mat_H(j-1,j-1)/alpha );
          list_s.push_back( -mat_H(j,j-1)/alpha );

          mat_H(j-1,j-1) = alpha;
          mat_H(j,j-1) = 0;

          g(j) = list_s[j-1] * g(j-1);
          g(j-1) = list_c[j-1] * g(j-1);

	  k = k+1;
          j += 1;
        }

      //**************************************
      
      y = ( (mat_H.block(0, 0, j-1, j-1)).triangularView<Eigen::Upper>() ).solve(g.head(j-1));

      for (int i(1) ; i<=j-1 ; i++)
        {
          X += y(i-1) * list_z[i-1];
        }

      r = source_term->vect_b - helm_system->mat_A * X;
      res_rel = r.norm() / source_term->vect_b.norm();
      
    }

    if (params.debug){ std::cout << res_rel << " " << k << std::endl; }
    if (params.mode_perf == false){ list_residu.push_back( res_rel ); }
  }
}



//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


void BiCGSTAB::res_system( const Parameters & params, const HelmSystem * helm_system, const SourceTerm * source_term, const Precond * precond,
			   Eigen::VectorXd & X, std::vector<double> & list_residu ){

  list_residu.clear();
  int N = (params.n_x - 2) *
    (params.dimension > 1 ? params.n_y - 2 : 1) ;

  if ( (source_term->vect_b).norm() == 0 ){X = Eigen::VectorXd::Zero(N);}

  
  else
    {
      double norm_b = source_term->vect_b.norm();
      
      Eigen::VectorXd r = source_term->vect_b - helm_system->mat_A * X;
      int k = 0;

      Eigen::VectorXd r_0 = r;
      Eigen::VectorXd p = r;
      Eigen::VectorXd p_tild, s_tild;

      double rho = r_0.dot(r) ;

      double res_rel = r.norm() / norm_b;

      while ( res_rel > params.tol && k <= params.n_iter_max )
	{  
	  if (params.debug){ std::cout << res_rel << " " << k << std::endl; }
	  if (params.mode_perf == false){ list_residu.push_back( res_rel ); }
	  
	  precond->apply_precond(helm_system->mat_A, p, p_tild);

	  Eigen::VectorXd v = helm_system->mat_A * p_tild;
	  double alpha = rho / ( r_0.dot(v) );
	  
	  Eigen::VectorXd s = r - alpha * v;
	  precond->apply_precond(helm_system->mat_A, s, s_tild);

	  Eigen::VectorXd t = helm_system->mat_A * s_tild;

	  double omega = t.dot(s) / t.dot(t);

	  X += alpha * p_tild + omega * s_tild;

	  r = s - omega * t;
	  double rho_0 = rho;
	  rho = r_0.dot(r);
	  double beta = (rho/rho_0) * (alpha/omega);
	  p = r + beta * (p - omega * v);
	  k = k + 2;

	  res_rel = r.norm() / norm_b;
	}

      if (params.debug){ std::cout << res_rel << " " << k << std::endl; }
      if (params.mode_perf == false){ list_residu.push_back( res_rel ); }

    }
}


//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


void RBGS::res_system(const Parameters & params, const HelmSystem * helm_system,
                      const SourceTerm * source_term, const Precond * precond,
                      Eigen::VectorXd & X, std::vector<double> & list_residu) {
  
  list_residu.clear();

  const int nx_in = params.n_x - 2;
  const int ny_in = params.n_y - 2;
  const int N = nx_in * ny_in;

  if (N <= 0 || helm_system == nullptr || source_term == nullptr) {
    return;
  }

  const Eigen::VectorXd & b = source_term->vect_b;
  const double norm_b = b.norm();

  if (norm_b == 0.0) {
    X = Eigen::VectorXd::Zero(N);
    return;
  }

  if (X.size() != N) {
    X = Eigen::VectorXd::Zero(N);
  }

  const auto & A = helm_system->mat_A;

  std::vector<int> red_rows, black_rows;
  red_rows.reserve((N + 1) / 2);
  black_rows.reserve((N + 1) / 2);

  // Création de deux listes, une pour avoir les indices des noeuds rouges et l'autre pour avoir les noeuds noirs
  for (int j = 0; j < ny_in; ++j) {
    for (int i = 0; i < nx_in; ++i) {
      const int row = j * nx_in + i;
      if (((i + j) & 1) == 0) {
        red_rows.push_back(row);
      } else {
        black_rows.push_back(row);
      }
    }
  }

  // Calcul et stockage des 1/A_ii
  std::vector<double> inv_diag(N, 1.0);
  for (int row = 0; row < N; ++row) {
    const double d = A.coeff(row, row);
    inv_diag[row] = (std::abs(d) > 1e-15) ? (1.0 / d) : 0.0;
  }

  // Fonction lambda permettant de mettre à jour plusieurs inconnues, leurs indices est l'argument d'entrée
  auto sweep = [&](const std::vector<int> & indices) {
    for (int idx = 0; idx < static_cast<int>(indices.size()); ++idx) {

      // Récupération de l'indice de l'inconnu à mettre à jour
      const int row = indices[idx];

      // Initialisation de la variable associée à la contribution de tous les autres coefficients de la ligne
      double sigma = 0.0;

      for (Eigen::SparseMatrix<double, Eigen::RowMajor>::InnerIterator it(A, row); it; ++it) {
        if (static_cast<int>(it.col()) != row) {
          sigma += it.value() * X[it.col()];
        }
      }

      X[row] = (b[row] - sigma) * inv_diag[row];
    }

    // En somme cela calcule X_i = 1/A_ii * (b_i - somme (A_ij Xj) pour j != i )
    // Il s'agit de la formule de Gauss-Seidel
  };


  // Début actuel de l'algorithme
  Eigen::VectorXd r = b - A * X;
  double res_rel = r.norm() / norm_b;
  int iter = 0;
  const int check_every = 10;

  while (res_rel > params.tol && iter < params.n_iter_max) {

    // Mis à jour des inconnues rouges
    sweep(red_rows);

    // Mis a jour des inconnues noires
    sweep(black_rows);
    ++iter;

    // Le résidu relatif est recalculé tous les "check_every" itérations
    if (iter % check_every == 0 || iter == params.n_iter_max) {
      r.noalias() = b - A * X;
      res_rel = r.norm() / norm_b;
      if (!params.mode_perf) {
        list_residu.push_back(res_rel);
      }
      if (params.debug) {
        std::cout << res_rel << " " << iter << std::endl;
      }
    }
  }

  // Calcul du résidu à la dernière itération après convergence 
  if (iter % check_every != 0 && iter != params.n_iter_max) {
    r.noalias() = b - A * X;
    res_rel = r.norm() / norm_b;
    if (!params.mode_perf) {
      list_residu.push_back(res_rel);
    }
  }

  if (params.debug) {
    std::cout << res_rel << " " << iter << std::endl;
  }
}
