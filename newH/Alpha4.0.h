
#pragma once
#include "Conversions.h"
#include "Types.h"
#include <cmath>
#include <iostream>

enum AlphaStrategy { Strategy_A, Strategy_B, Strategy_C, Strategy_D, Strategy_E};

class AlphaSolver {
public:
    AlphaSolver(double alpha1_, double alpha2_);
    double ThrowAlphaFallback(double c, double threshold) const;
    double AdaptiveAlpha(const Array1D& QL, const Array1D& QR,
                         double dt, double dx, AlphaStrategy strategy, double Gamma) const;
    
    double ComputeCmax(double CFLcoe, AlphaStrategy strategy) const;
    double CFL_C12() const;
    double CFL_C1lim() const;
    double CFL_C2lim() const;
    double CFL_CF() const;
    double alpha1, alpha2;
private:
    // 1 = C, 2 = C+
    
};

