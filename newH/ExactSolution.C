#include "ExactSolution.h"

double ExactDensity(EulerSimulation& sim, double xc, double dx) {
    double L = sim.xEnd - sim.xStart; 

    auto f = [&](double x_local) -> Array1D {
        double xShifted = x_local - sim.Tfinal;

        xShifted = std::fmod(xShifted - sim.xStart, L);
        if (xShifted < 0) xShifted += L;
        xShifted += sim.xStart;

        return Initialize(xShifted, sim.ICtype, sim.gamma);
    };

    Array1D avg = GaussLegendreNumerical(xc, dx, f, 5);  
    return avg[0];
}


// double ExactDensity(EulerSimulation& sim, double xc, double dx) {
//     auto f = [&](double x_local) -> Array1D {
//         double xShifted = x_local - sim.Tfinal;
//         return Initialize(xShifted, sim.ICtype, sim.gamma);
//     };

//     Array1D avg = GaussLegendreNumerical(xc, dx, f, 5);
//     return avg[0];
// }


// double ExactDensity(const EulerSimulation& sim, double xc, double dx) {
//     // const double pi = 3.141592653589793;

//     if (sim.ICtype == IC_SineWave) {
//         auto f = [&](double x_local) -> Array1D {
//             double rho = 2 +  std::pow(std::sin(M_PI * (x_local - sim.Tfinal)), 4);
//             return {rho, 1.0, 1.0};  // 保持与 Initialize 一致
//         };

//         // 用 Gauss-Legendre average，和初始化一致
//         Array1D avg = GaussLegendreNumerical(xc, dx, f, 6);
//         return avg[0];
//     }

//     // // 对于非周期性 IC（如 MSod）
//     // auto f = [&](double x_local) -> Array1D {
//     //     return Initialize(x_local, sim.ICtype, sim.gamma);
//     // };

//     // Array1D avg = GaussLegendreNumerical(xc, dx, f, 5);  // 或者直接 f(xc)[0] 用点值
//     // return avg[0];
// }

// double ExactDensity(const EulerSimulation& sim, double xc, double dx) {
   
//     auto piecewise_density = [&](double x) -> double {
//         if (x < 0.3)
//             return 0.1;
//         else if (x < 0.7)
//             return 1.0;
//         else
//             return 0.1;
//     };

//     auto f = [&](double x_local) -> Array1D {
//         return {piecewise_density(x_local), 0.0, 0.0};
//     };

//     Array1D avg = GaussLegendreNumerical(xc, dx, f, 2);
//     return avg[0];
// }

ErrorNorms ComputeDensityErrors(EulerSimulation& sim,
                                const VectofArray1D& Q,
                                int nCells, double dx)
{
    int NG = sim.nGhost;
    double L1 = 0.0, L2 = 0.0, Linf = 0.0;

    for (int i = NG; i < nCells + NG ; i++) {
        double xc = sim.xStart + (i - NG + 0.5) * dx;
        double exact_rho = ExactDensity(sim, xc, dx);
        // std::cout << "Exact density at x = " << xc << ": " << exact_rho << "\n";
        double rho_num   = Q[i][0];
        // std::cout << "Numerical density at x = " << xc << ": " << rho_num << "\n";
        double error     = std::abs(rho_num - exact_rho);

        L1   += error * dx;
        L2   += error * error * dx;
        Linf = std::max(Linf, error);
    }

    return {L1, std::sqrt(L2), Linf};
}