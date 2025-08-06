#include <iostream>
#include <vector>
#include <cmath>
#include <fstream>
#include <string>
#include <iomanip>
#include <chrono>
#include <map>
#include <mutex>
#include <omp.h>
#include "Test.h"
#include "Flux.h"
#include "WENOT9.h"
#include "Alpha4.0.h"
#include "AFSolver7.h"
#include "Conversions.h"
#include "ExactSolution.h"

double ComputeMaxWaveSpeed(const Array1D& Q, double gamma) {
    double rho = Q[RHO];
    double u   = Q[MOM] / rho;
    double p   = (gamma - 1.0) * (Q[ENG] - 0.5 * rho * u * u);
    double a   = std::sqrt(gamma * p / rho);
    return std::abs(u) + a;
}

double Computedt(const VectofArray1D& Q, EulerSimulation& sim,
                 int nCells, int NG, double dx, double CFLcoe,
                 FluxType fluxType, const AlphaSolver& alphaSolver,
                 AlphaStrategy strategy)
{
    double Smax = 1e-12;

    // #pragma omp parallel for reduction(max:Smax)
    for (int i = NG; i < nCells + NG ; i++) {
        const Array1D& QL = Q[i - NG ];
        const Array1D& QR = Q[i - NG + 1];

        double lambda = ComputeMaxWaveSpeed_ANRS(QL, QR, sim.gamma, 2.0);
        Smax = std::max(Smax, lambda);
    }

    // for (int i = NG; i < nCells + NG; i++) {
    //     const Array1D& Qi = Q[i - NG];
    //     double lambda = ComputeMaxWaveSpeed(Qi, sim.gamma);
    //     Smax = std::max(Smax, lambda);
    // }
    // std::cout << "Max wave speed Smax = " << Smax << "\n";
    if (Smax == 0.0) {
        std::cerr << "⚠️ Warning: Max wave speed is zero, dt set to large value\n";
        return 1e9;
    }

    // ✅ choose alphaStrategy 对应的 cmax
    if (fluxType == FORCEALPHA_A || fluxType == FORCEALPHA_B || fluxType == FORCEALPHA_C || fluxType == FORCEALPHA_D || fluxType == FORCEALPHA_E) 
    {
        double cmax = alphaSolver.ComputeCmax(CFLcoe, strategy);
        return cmax * dx / Smax;
    }
    else {
        return CFLcoe * dx / Smax;
    }
}

std::string GetFluxName(FluxType flux) {
    switch (flux) {
        case ExactRP: return "ExactRP";
        case FORCE: return "FORCE";
        case FORCEALPHA_A: return "FORCEALPHAHybrid_A";
        case FORCEALPHA_B: return "FORCEALPHAHybrid_B";
        case FORCEALPHA_C: return "FORCEALPHAHybrid_C";
        case FORCEALPHA_D: return "FORCEALPHAHybrid_D";
        case FORCEALPHA_E: return "FORCEALPHAHybrid_E";
    
        default: return "UNKNOWN";
    }
}

// void ComputeFlux(const EulerSimulation& sim, const VectofArray1D& Q_WenoL, const VectofArray1D& Q_WenoR, VectofArray1D& Flux,
//                  double dx, double dt, const AlphaSolver& alphaSolver,
//                  AlphaStrategy strategy, const WENO1d& WENO, int nCells, FluxType flux)
// {
//     int NG = sim.nGhost;

//     // #pragma omp parallel for
//     for (int i = NG; i < nCells + NG + 1; i++) {
        
//         // VectofArray1D Q_WenoL(NG);
//         // VectofArray1D Q_WenoR(NG);

//          double alpha = 0.0;

//         // WENO.WENO_reconstructionForFluxEvaluation(Q, i - NG, Q_WenoL, Q_WenoR, NG);

//         if (flux == FORCEALPHA_A || flux == FORCEALPHA_B || flux == FORCEALPHA_C || flux == FORCEALPHA_D || flux == FORCEALPHA_E) {      
//             alpha = alphaSolver.AdaptiveAlpha(Q_WenoL[0], Q_WenoR[0], dt, dx, strategy, sim.gamma);
//         }     

//         Flux[i] = AFSolver(Q_WenoL, Q_WenoR, dt, dx, alpha, sim.gamma, flux, sim);
        
//     }
    
// }

// #include <sstream>

void ComputeFlux(const EulerSimulation& sim, const VectofArray1D& Q, VectofArray1D& Flux,
                 double dx, double dt, const AlphaSolver& alphaSolver,
                 AlphaStrategy strategy, const WENO1d& WENO, int nCells, const FluxType& flux)
{
    int NG = sim.nGhost;

    // #pragma omp parallel for
    for (int i = NG; i < nCells + NG + 1; i++) {

        VectofArray1D Q_WenoL(NG, Array1D{0.0, 0.0, 0.0});
        VectofArray1D Q_WenoR(NG, Array1D{0.0, 0.0, 0.0});

        double alpha = 0.0;

        WENO.WENO_reconstructionForFluxEvaluation(Q, i - NG, Q_WenoL, Q_WenoR, NG);

        if (flux == FORCEALPHA_A || flux == FORCEALPHA_B || flux == FORCEALPHA_C || flux == FORCEALPHA_D || flux == FORCEALPHA_E) {
            alpha = alphaSolver.AdaptiveAlpha(Q_WenoL[0], Q_WenoR[0], dt, dx, strategy, sim.gamma);
        }

        Flux[i] = AFSolver(Q_WenoL, Q_WenoR, dt, dx, alpha, sim.gamma, flux, sim, sim.nGhost);


        // std::lock_guard<std::mutex> lock(write_mutex);
        // std::ofstream fout_append("alpha_log.txt", std::ios::app);
        // fout_append << thread_buffer.str();
    }
}


Array1D GaussLegendreAverage(double xc, double dx, InitialCondition IC, double Gamma, int nGaussPoints) {
    
    auto ConFunc = [&](double x_local) -> Array1D {
        return Initialize(x_local, IC, Gamma);
    };

    return GaussLegendreNumerical(xc, dx, ConFunc, nGaussPoints);
}


void OutputToFile(const std::string& filename, const VectofArray1D& x, const VectofArray1D& q, int NG, int nCells) {
    std::ofstream fout(filename);
    for (int i = NG; i < nCells + NG; i++)
        fout << x[i][0] << " " << q[i][0] << "\n";
    fout.close();
    std::cout << "✅ Written to " << filename << "\n";
}

int main() {
    omp_set_num_threads(8);
    std::map<FluxType, int> iteration_count_map;
    int TestCase = 5; // 1: MSod, 2: Scontact, 3: TripleState, 4: Test4, 5: SineWave，
                      // 6: BlastWave, 7: BlastLeft, 8: 2Contact, 9: Lax
    double CFLcoe = 0.85;

    std::vector<int> GridSizes = { 20,40, 80, 160, 320,640 };
    std::vector<double> alpha2List = {6.0};
    std::vector<FluxType> fluxList = {   FORCEALPHA_B};  
    const int ADER_ORDER = 6; // 6th order ADER
    int WENOorder = ADER_ORDER - 1; // WENO order is one less than ADER order

    for (double alpha2 : alpha2List) {
        
        for (FluxType flux : fluxList) {

            double alpha1;
            if (flux == FORCEALPHA_C || flux == FORCEALPHA_E) {
                // alpha1 = std::sqrt(alpha2);  
                alpha1 = alpha2 / std::sqrt(2 * alpha2 - 1.0); 

            } else {
                alpha1 = 4.0; 
            }

            AlphaSolver alphaSolver(alpha1, alpha2);
            AlphaStrategy strategy;
            if (flux == FORCEALPHA_B)
                strategy = Strategy_B;
            else if (flux == FORCEALPHA_C)
                strategy = Strategy_C;
            else if (flux == FORCEALPHA_D)
                strategy = Strategy_D;
            else if (flux == FORCEALPHA_E)
                strategy = Strategy_E;
            else
                strategy = Strategy_A;

            EulerSimulation sim_name_for_csv = IC(TestCase, ADER_ORDER); 
            std::ostringstream csvname;
            csvname << "dataSine0.85/" << sim_name_for_csv.name << "_" << GetFluxName(flux)
                    << "_a2_" << std::fixed << std::setprecision(2) << alpha2
                    << "_Error.csv";

            std::ofstream fout(csvname.str());
            fout << "N,dx,L1,L1Rate,L2,L2Rate,Linf,LinfRate,CPUTime\n";
            fout.close(); 

            std::vector<double> L1s, L2s, Linfs, dxs;

            std::cout << "\n🔸 Flux = " << GetFluxName(flux)
                      << ", α₂ = " << alpha2
                      << ", Strategy = " << ((strategy == Strategy_B) ? "C+" : "C") << "\n";
            std::cout << std::setw(8)  << "N"
                      << std::setw(12) << "L1 Error"
                      << std::setw(12) << "L1 Rate"
                      << std::setw(12) << "L2 Error"
                      << std::setw(12) << "L2 Rate"
                      << std::setw(12) << "Linf Error"
                      << std::setw(12) << "Linf Rate"
                      << std::setw(12) << "CPU Time\n";

            for (int N : GridSizes) {
                EulerSimulation sim = IC(TestCase, ADER_ORDER);
                int NG = sim.nGhost;
                double gamma = sim.gamma;
                int nCells = N;
                double dx = (sim.xEnd - sim.xStart) / nCells;
                double time = 0.0;

                VectofArray1D x(nCells + 2 * NG), Q(nCells + 2 * NG + 1), Q_init(nCells + 2 * NG + 1);
                #pragma omp parallel for
                for (int i = 0; i < nCells + 2 * NG; i++)
                    x[i][0] = sim.xStart + (i - NG + 0.5) * dx;

                #pragma omp parallel for
                for (int i = 0; i < nCells + 2 * NG; i++)
                    // Q_init[i] = Initialize(x[i][0], sim.ICtype, gamma);
                    Q_init[i] = GaussLegendreAverage(x[i][0], dx, sim.ICtype, sim.gamma, ADER_ORDER - 1);

                ApplyBoundaryCondition(Q_init, nCells, sim);
                Q = Q_init;

                VectofArray1D Flux(nCells + 2 * NG );
                WENO1d WENO(WENOorder, dx, true); 

                auto start = std::chrono::high_resolution_clock::now();

                while (time < sim.Tfinal) {
                    iteration_count_map[flux]++;

                    // #pragma omp parallel for      
                    double dt = Computedt(Q, sim, nCells, NG, dx, CFLcoe, flux, alphaSolver, strategy);
                    // std::cout << "Time = " << time << ", dt = " << dt << "\n";
                    if (time + dt > sim.Tfinal) dt = sim.Tfinal - time;

                    ComputeFlux(sim, Q, Flux, dx, dt, alphaSolver, strategy, WENO, nCells, flux);
                    // ApplyBoundaryCondition(Flux, nCells, sim);
                    #pragma omp parallel for
                    for (int i = NG; i < nCells + NG ; i++)
                        for (int v = 0; v < sim.NVARS; v++)
                            Q[i][v] -= dt / dx * (Flux[i + 1][v] - Flux[i][v]);

                    ApplyBoundaryCondition(Q, nCells, sim);
                    time += dt;
                }

                VectofArray1D Q_prim(nCells + 2 * NG);
                #pragma omp parallel for
                for (int i = 0; i < nCells + 2 * NG; i++)
                    Q_prim[i] = ConToPri(Q[i], gamma);
                ApplyBoundaryCondition(Q_prim, nCells, sim);

                auto end = std::chrono::high_resolution_clock::now();
                ErrorNorms errs = ComputeDensityErrors(sim, Q, nCells, dx);               
                double cpu_time = std::chrono::duration<double>(end - start).count();

            
                // std::ostringstream fname;
                // fname << "dat/" << sim.name << "_" << GetFluxName(flux)
                //       << "_a2_" << std::fixed << std::setprecision(2) << alpha2
                //       << "_N" << nCells << ".dat";
                // OutputToFile(fname.str(), x, Q_prim, NG, nCells);


                dxs.push_back(dx);
                L1s.push_back(errs.L1);
                L2s.push_back(errs.L2);
                Linfs.push_back(errs.Linf);

                int k = L1s.size() - 1;
                double L1Rate = (k == 0) ? 0.0 : std::log(L1s[k - 1] / L1s[k]) / std::log(dxs[k - 1] / dxs[k]);
                double L2Rate = (k == 0) ? 0.0 : std::log(L2s[k - 1] / L2s[k]) / std::log(dxs[k - 1] / dxs[k]);
                double LinfRate = (k == 0) ? 0.0 : std::log(Linfs[k - 1] / Linfs[k]) / std::log(dxs[k - 1] / dxs[k]);

                std::cout << std::setw(8)  << N
                          << std::setw(12) << errs.L1
                          << std::setw(12) << L1Rate
                          << std::setw(12) << errs.L2
                          << std::setw(12) << L2Rate
                          << std::setw(12) << errs.Linf
                          << std::setw(12) << LinfRate
                          << std::setw(12) << cpu_time << "\n";

                std::ofstream fout_append(csvname.str(), std::ios::app);
                // fout_append << std::scientific << std::setprecision(14);
                fout_append << N << "," << dx << "," 
                            << errs.L1 << "," << L1Rate << ","
                            << errs.L2 << "," << L2Rate << ","
                            << errs.Linf << "," << LinfRate << ","
                            << cpu_time << "\n";
                fout_append.close();
            }
        }
    }
    // std::cout << "\n🔁 Iteration Summary:\n";
    // for (const auto& [flux, count] : iteration_count_map) {
    //     std::cout << "    " << std::setw(20) << GetFluxName(flux)
    //             << " : " << count << " steps\n";
    // }

    std::cout << "\n🎉 All FORCE-α tests finished.\n";
    return 0;
}
