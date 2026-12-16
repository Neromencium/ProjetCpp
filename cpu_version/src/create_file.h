#ifndef _CREATE_FILE_H
#define _CREATE_FILE_H

#include "parameters.h"
#include "eq_helm.h"
#include <Eigen/Dense>

void file_create1(const Eigen::VectorXd & X, const Parameters & params, HelmSystem * helm_system, const std::vector<double> & list_residu);

void file_create2(const Eigen::VectorXd & X, const Parameters & params, HelmSystem * helm_system, const std::vector<double> & list_residu);

#endif
