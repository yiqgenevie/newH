#include "Alpha4.0.h"
#include <cmath>
#include <iostream>
#include <cstdlib>

AlphaSolver::AlphaSolver(double alpha1_, double alpha2_)
    : alpha1(alpha1_), alpha2(alpha2_) {}

// For Algorithm C: C12 = 1 / sqrt(alpha1 * alpha2)
double AlphaSolver::CFL_C12() const {
    return 1.0 / std::sqrt(alpha1 * alpha2);
}

// For Algorithm C+: C2lim = sqrt(2 * alpha2 - 1) / alpha2
double AlphaSolver::CFL_C2lim() const {
    return std::sqrt(2.0 * alpha2 - 1.0) / alpha2;
}

double AlphaSolver::CFL_C1lim() const {
    return std::sqrt(2.0 * alpha1 - 1.0) / alpha1;
}

double AlphaSolver::CFL_CF() const {
    // For Algorithm C+: C_F = 1 / (2 * alpha2)
    return 1.0 / std::sqrt(alpha1) ;
}

double AlphaSolver::ThrowAlphaFallback(double c, double threshold) const {
    std::cerr << "\n [AlphaSolver] CFL violation triggered!\n";
    std::cerr << "👉 Caller passed c = " << c << " | threshold = " << threshold << "\n";

    if (std::isnan(c)) std::cerr << "Incoming c is NaN! The problem is NOT in this function.\n";

    return alpha1;
}

double AlphaSolver::AdaptiveAlpha(const Array1D& QL, const Array1D& QR,
                                  double dt, double dx,
                                  AlphaStrategy strategy, double Gamma) const {
    // Compute wave speeds
    double lambda = ComputeMaxWaveSpeed_ANRS(QL, QR, Gamma, 2.0);
    double c = lambda * dt / dx;
    // std::cout << "AdaptiveAlpha: lambda = " << lambda << "\n";                                
    // std::cout << "AdaptiveAlpha: c = " << c << "\n";

    switch (strategy) {
        case Strategy_A: { // Algorithm C
            double cThreshold = CFL_C12(); // fix alpha2
            return (c <= cThreshold) ? alpha2 : ThrowAlphaFallback(c, cThreshold);
        }

        case Strategy_B: { // Algorithm C+
            double c12 = CFL_C12();
            double c2lim = CFL_C2lim();

            if (c <= c12)
                return alpha2;
            else if (c <= c2lim)
                return alpha1;
            else
                return ThrowAlphaFallback(c, c2lim); 
        }

        case Strategy_C: { // Algorithm C+
            double c12 = CFL_C12();
            double cF = CFL_CF();
            double c2lim = CFL_C2lim();
            double c1lim = CFL_C1lim();

            // if (c <= c12)
            //     return alpha2; // C12
            // else if (c <= cF)
            //     return alpha1; // C_F
            // else if (c <= c2lim)
            //     return alpha1;

            if (c <= c12)
                return alpha2; 
            else if (c <= cF)
                return alpha1;
            else
                return ThrowAlphaFallback(c, cF);
        }

        case Strategy_D: { // Algorithm C++
            double c12 = CFL_C12();
            double cF = CFL_CF();
            double c2lim = CFL_C2lim();
            double c1lim = CFL_C1lim();

            if (c <= c12)
                return alpha2;
            else if (c <= c2lim)
                return alpha1;
            else if (c <= c1lim)
                return 1.0 / c1lim;
            else
                return ThrowAlphaFallback(c, c1lim);
        }

        case Strategy_E: { // Algorithm C++
            double c12 = CFL_C12();
            double cF = CFL_CF();
            double c2lim = CFL_C2lim();
            double c1lim = CFL_C1lim();

            if (c <= c12)
                return alpha2; // C12
            else if (c <= c2lim)
                return alpha1;
            else if (c <= c1lim)
                return 1.0 / c1lim;
            else
                return ThrowAlphaFallback(c, c1lim);
        }
        default: {
            std::cerr << "❌ [AlphaSolver] Unknown AlphaStrategy!\n";
            std::exit(EXIT_FAILURE);
        }
    }
}



double AlphaSolver::ComputeCmax(double CFLcoe, AlphaStrategy strategy) const {
    double CFLMAX;

    switch (strategy) {
        case Strategy_A:
            CFLMAX = CFL_C12();   // For Algorithm C
            break;

        case Strategy_B:
            CFLMAX = CFL_C2lim(); // For Algorithm C+
            break;

        case Strategy_C:
            // CFLMAX = CFL_C2lim();    // For Algorithm C++
            CFLMAX = CFL_CF(); 

            break;
        case Strategy_D:
            CFLMAX = CFL_C1lim(); // For Algorithm C++
            break;

        case Strategy_E:
            CFLMAX = CFL_C1lim();
            break;

        default:
            std::cerr << "❌ [AlphaSolver] Unknown strategy in ComputeCmax!\n";
            std::exit(EXIT_FAILURE);
    }

    return CFLcoe * CFLMAX;
}
