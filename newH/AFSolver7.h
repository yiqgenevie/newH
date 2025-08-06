#ifndef AFSOLVER7_H
#define AFSOLVER7_H

#include "Types.h"
#include "Conversions.h"
#include "Flux.h"
#include "CKnew.h"

// #include "ExactRiemannSolver.h"
#include "ERS.h"
#include <cstdio>    
#include <cstdlib>   
// #include <cmath>

// Array1D AFSolver(const VecofArray1D &QxDers_L, const VecofArray1D &QxDers_R, double dt, double dx, double alpha, double cmax);
Array1D AFSolver(const VectofArray1D &QxDers_L, const VectofArray1D &QxDers_R,
                 double dt, double dx, double alpha, double Gamma, const FluxType& flux,const EulerSimulation& sim, int ADER_ORDER);
Array1D GaussLegendreNumerical(const double& xc, const double& dx, std::function<Array1D(double)> func, int nGaussPoints);
VectofArray1D ComputeJacobian(const Array1D& Q, double Gamma);
Array1D ComputeEigenvalues(const Array1D& Q, double Gamma);
VectofArray1D ComputeRightEigenvectors(const Array1D& Q, double Gamma);
VectofArray1D ComputeLeftEigenvectors(const Array1D& Q, double Gamma);
Array1D ExactLinearRiemannSolver(const Array1D& QLead, const Array1D& QL, const Array1D& QR, double Gamma);
// Array1D predictWithViscosity(const Array1D &QL, const Array1D &QR, const Array1D &QLL, double dt, double dx, double alpha0);

#endif // AFSOLVER_H
