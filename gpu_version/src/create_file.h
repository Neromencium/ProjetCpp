#ifndef _CREATE_FILE_H
#define _CREATE_FILE_H

#include "parameters.h"
#include "eq_helm.h"


using VectorType = Kokkos::View<double*, Kokkos::DefaultExecutionSpace>;


void file_create1(const VectorType & X_GPU, const Parameters & params, HelmSystem * helm_system, const std::vector<double> & list_residu);

void file_create2(const VectorType & X_GPU, const Parameters & params, HelmSystem * helm_system, const std::vector<double> & list_residu);

#endif
