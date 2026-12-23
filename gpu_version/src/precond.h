#ifndef _PRECOND_H
#define _PRECOND_H

#include <Kokkos_Core.hpp>
#include <KokkosSparse_CrsMatrix.hpp>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <utility>
#include <vector>

#include "parameters.h"
#include "kokkos_function.h"



using CrsMatrixType = KokkosSparse::CrsMatrix<
    double, int, Kokkos::DefaultExecutionSpace, void, int>;

using VectorType = Kokkos::View<double*, Kokkos::DefaultExecutionSpace>;



class Precond {
public:
  virtual ~Precond() = default;
  virtual void apply_precond(const CrsMatrixType& mat_A, const VectorType& r, VectorType& z) const = 0;
};


// La fabrique
Precond* get_precond(const Parameters& params, const CrsMatrixType& mat_A);


/******************
 * Classes filles
 *****************/

class Identity : public Precond {
 public:
  void apply_precond(const CrsMatrixType& mat_A, const VectorType& r, VectorType& z) const override;
};


class GS : public Precond {
  CrsMatrixType mat_L, mat_U;
  VectorType diag_A;

 public:
  explicit GS(const CrsMatrixType& mat_A);
  void apply_precond(const CrsMatrixType& mat_A, const VectorType& r, VectorType& z) const override;
};


class Cholesky : public Precond {
 public:
  CrsMatrixType mat_L_chol, mat_LT_chol;

 public:
  explicit Cholesky(const CrsMatrixType& mat_A);
  void apply_precond(const CrsMatrixType& mat_A, const VectorType& r, VectorType& z) const override;
};

#endif
