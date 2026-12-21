#ifndef _MODE_PERF_H
#define _MODE_PERF_H


#include "parameters.h"
#include "eq_helm.h"
#include "source_term.h"
#include "precond.h"
#include "meth_res.h"

void perf_study( Parameters & params, HelmSystem * helm_system, SourceTerm * source_term, AlgoIteratif * algo );


#endif
