#ifndef Flux_h
#define Flux_h

#include "Alpha4.0.h"
#include "Test.h"
#include <cmath>
#include <algorithm>
#include <iostream>
#include <vector>

Array1D EulerFlux(const Array1D& con, double Gamma);

Array1D LaxFriedrichsFlux(const Array1D& QL, const Array1D& QR, double dx, double dt, double Gamma);

Array1D FORCEFlux(const Array1D& QL, const Array1D& QR, double dx, double dt, double Gamma);

Array1D FORCE_AlphaFlux(const Array1D& QL, const Array1D& QR, double dx, double dt, double alpha, double Gamma);

#endif // Flux_h
