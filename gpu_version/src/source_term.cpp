#include "source_term.h"
#include <cmath>
#include <iostream>


// Fonction qui coorespond à la fabrique
SourceTerm * get_source_term( const Parameters & params )
{ 
  if (params.dimension == 1) {
    return new SourceTerm_1D();
  }
  else if (params.dimension == 2){
    return new SourceTerm_2D();
  }

  else {
    std::cerr << "HelmSystem inconnu" << std::endl;
    exit(-2);
    return NULL;
  }
}


/**********************
* Les classes filles.
**********************/


void SourceTerm_1D::create_source( const Parameters & params ) {

  VectorType d_vec("rhs", params.n_x - 2);
  auto h_vec = Kokkos::create_mirror_view(d_vec);
  

  for (int i(0); i < (params.n_x - 2); i++)
  {
    h_vec[i] = params.function_source( params.list_x[i+1], 0, 0 );
  }

  if (params.list_cond_1D[0] == 0)
    {
      h_vec[0] += params.list_val_cond_1D[0] / std::pow(params.h_x, 2); 
    }
  else
    {
      h_vec[0] = h_vec(0) * 0.5;
      h_vec[0] -= params.list_val_cond_1D[0] / params.h_x;  
    }

  if (params.list_cond_1D[1] == 0)
    {
      h_vec(params.n_x - 3) += params.list_val_cond_1D[1] / std::pow(params.h_x, 2); 
    }
  else
    {
      h_vec(params.n_x - 3) = h_vec(params.n_x - 3) * 0.5;
      h_vec(params.n_x - 3) -= params.list_val_cond_1D[1] / params.h_x;  
    }

  Kokkos::deep_copy(d_vec, h_vec);
  this->vect_b = d_vec;
}



////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////



void SourceTerm_2D::create_source(const Parameters & params) {
  const int nx_in = params.n_x - 2;
  const int ny_in = params.n_y - 2;

  if (nx_in <= 0 || ny_in <= 0) {
    this->vect_b = VectorType();
    return;
  }

  const double inv_hx2 = 1.0 / (params.h_x * params.h_x);
  const double inv_hy2 = 1.0 / (params.h_y * params.h_y);

  VectorType d_vec("rhs_2d", nx_in * ny_in);
  auto h_vec = Kokkos::create_mirror_view(d_vec);
  Kokkos::deep_copy(h_vec, 0.0);

  auto id = [nx_in](int i, int j) { return j * nx_in + i; };

  for (int j = 0; j < ny_in; ++j) {
    for (int i = 0; i < nx_in; ++i) {
      const int row = id(i, j);
      h_vec(row) = params.function_source(params.list_x[i + 1], params.list_y[j + 1], 0);
    }
  }

  // Bord gauche et droit sauf coins

  // Bord gauche
  for (int j = 1; j < ny_in - 1; ++j) {
    const int row = id(0, j);

    if (params.list_cond_2D[0] == 0) {
      h_vec(row) += params.list_val_cond_2D[0] * inv_hx2;
    } else {
      h_vec(row) *= 0.5;
      h_vec(row) -= params.list_val_cond_2D[0] / params.h_x;
    }
  }

  // Bord droit
  for (int j = 1; j < ny_in - 1; ++j) {
    const int row = id(nx_in - 1, j);

    if (params.list_cond_2D[1] == 0) {
      h_vec(row) += params.list_val_cond_2D[1] * inv_hx2;
    } else {
      h_vec(row) *= 0.5;
      h_vec(row) -= params.list_val_cond_2D[1] / params.h_x;
    }
  }

  // Bord bas et haut sauf coins

  // Bord bas
  for (int i = 1; i < nx_in - 1; ++i) {
    const int row = id(i, 0);

    if (params.list_cond_2D[2] == 0) {
      h_vec(row) += params.list_val_cond_2D[2] * inv_hy2;
    } else {
      h_vec(row) *= 0.5;
      h_vec(row) -= params.list_val_cond_2D[2] / params.h_y;
    }
  }

  // Bord haut
  for (int i = 1; i < nx_in - 1; ++i) {
    const int row = id(i, ny_in - 1);

    if (params.list_cond_2D[3] == 0) {
      h_vec(row) += params.list_val_cond_2D[3] * inv_hy2;
    } else {
      h_vec(row) *= 0.5;
      h_vec(row) -= params.list_val_cond_2D[3] / params.h_y;
    }
  }

  // Les coins

  // Bas gauche
  int row = id(0, 0);
  if (params.list_cond_2D[0] == 1 || params.list_cond_2D[2] == 1) {
    h_vec(row) *= 0.5;
  }
  h_vec(row) += (params.list_cond_2D[0] == 0)
                  ? (params.list_val_cond_2D[0] * inv_hx2)
                  : (-params.list_val_cond_2D[0] / params.h_x);
  h_vec(row) += (params.list_cond_2D[2] == 0)
                  ? (params.list_val_cond_2D[2] * inv_hy2)
                  : (-params.list_val_cond_2D[2] / params.h_y);

  // Bas droit
  row = id(nx_in - 1, 0);
  if (params.list_cond_2D[1] == 1 || params.list_cond_2D[2] == 1) {
    h_vec(row) *= 0.5;
  }
  h_vec(row) += (params.list_cond_2D[1] == 0)
                  ? (params.list_val_cond_2D[1] * inv_hx2)
                  : (-params.list_val_cond_2D[1] / params.h_x);
  h_vec(row) += (params.list_cond_2D[2] == 0)
                  ? (params.list_val_cond_2D[2] * inv_hy2)
                  : (-params.list_val_cond_2D[2] / params.h_y);

  // Haut gauche
  row = id(0, ny_in - 1);
  if (params.list_cond_2D[0] == 1 || params.list_cond_2D[3] == 1) {
    h_vec(row) *= 0.5;
  }
  h_vec(row) += (params.list_cond_2D[0] == 0)
                  ? (params.list_val_cond_2D[0] * inv_hx2)
                  : (-params.list_val_cond_2D[0] / params.h_x);
  h_vec(row) += (params.list_cond_2D[3] == 0)
                  ? (params.list_val_cond_2D[3] * inv_hy2)
                  : (-params.list_val_cond_2D[3] / params.h_y);

  // Haut droit
  row = id(nx_in - 1, ny_in - 1);
  if (params.list_cond_2D[1] == 1 || params.list_cond_2D[3] == 1) {
    h_vec(row) *= 0.5;
  }
  h_vec(row) += (params.list_cond_2D[1] == 0)
                  ? (params.list_val_cond_2D[1] * inv_hx2)
                  : (-params.list_val_cond_2D[1] / params.h_x);
  h_vec(row) += (params.list_cond_2D[3] == 0)
                  ? (params.list_val_cond_2D[3] * inv_hy2)
                  : (-params.list_val_cond_2D[3] / params.h_y);

  Kokkos::deep_copy(d_vec, h_vec);
  this->vect_b = d_vec;
}
