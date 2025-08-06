#include "Test.h"
#include <cmath>
#include <stdexcept>

EulerSimulation IC(int TestCase, int ADER_ORDER) {
    EulerSimulation sim;

    sim.NVARS  = 3;
    sim.nGhost = ADER_ORDER;
    // sim.cmax   = cmax;
    sim.Ccfl   = 0.9;
    sim.BC     = "Transmissive";
    sim.gamma  = 1.4;  

    switch (TestCase) {
        case 1:  // MSod
            sim.name    = "MSod";
            sim.xStart  = 0.0;
            sim.xEnd    = 1.0;
            sim.Tfinal  = 0.27;
            sim.ICtype  = IC_MSod;
            break;

        case 2:  // Scontact
            sim.name    = "Scontact";
            sim.xStart  = 0.0;
            sim.xEnd    = 1.0;
            sim.Tfinal  = 0.012;
            sim.ICtype  = IC_Scontact;
            break;

        case 3:  // TripleState
            sim.name    = "TripleState";
            sim.xStart  = 0.0;
            sim.xEnd    = 1.0;
            sim.Tfinal  = 0.5;
            sim.ICtype  = IC_TripleState;
            break;

        case 4:  // Test4
            sim.name    = "Test4";
            sim.xStart  = 0.0;
            sim.xEnd    = 1.0;
            sim.Tfinal  = 0.035;
            sim.ICtype  = IC_Test4;
            break;

        case 5:  // SineWave
            sim.name    = "SineWave";
            sim.xStart  = -1.0;
            sim.xEnd    = 1.0;
            sim.Tfinal  = 10.0;
            // sim.Ccfl    = 0.8;
            sim.BC      = "Periodic";
            sim.ICtype  = IC_SineWave;
            break;

        case 6:  // BlastWave (Woodward–Colella)
            sim.name    = "BlastWave";
            sim.xStart  = 0.0;
            sim.xEnd    = 1.0;
            sim.Tfinal  = 0.038;
            sim.BC      = "Reflective";
            sim.ICtype  = IC_BlastWave;
            break;

        case 7:  // BlastLeft
            sim.name    = "BlastLeft";
            sim.xStart  = 0.0;
            sim.xEnd    = 1.0;
            sim.Tfinal  = 0.012;
            sim.ICtype  = IC_BlastLeft;
            break;

        case 8:  // 2Contact
            sim.name    = "2Contact";
            sim.xStart  = 0.0;
            sim.xEnd    = 1.0;
            sim.Tfinal  = 10.0;
            sim.ICtype  = IC_2Contact;
            // sim.BC      = "Periodic";
            break;

        case 9:  // Lax
            sim.name    = "Lax";
            sim.xStart  = 0.0;
            sim.xEnd    = 1.0;
            sim.Tfinal  = 0.14;
            sim.ICtype  = IC_Lax;
            break;

        case 10:  // Modified shock–turbulence
            sim.name    = "ShockTurbulence";
            sim.xStart  = -5.0;
            sim.xEnd    =  5.0;
            sim.Tfinal  =  5.0;
            sim.BC      = "Transmissive";
            sim.ICtype  = IC_ShockTurbulence;
            break;

        case 11:  // shu-osher
            sim.name    = "ShuOsher";
            sim.xStart  = -5.0;
            sim.xEnd    = 5.0;
            sim.Tfinal  = 1.8;
            sim.BC      = "Transmissive";  
            sim.ICtype  = IC_ShuOsher;
            break;



        default:
            throw std::invalid_argument("❌ Invalid TestCase number in IC(...)!");
    }

    return sim;
}


void ApplyBoundaryCondition(VectofArray1D& Q, int nCells, const EulerSimulation& sim) {
    int NG = sim.nGhost;

    if (sim.BC == "Periodic") {
        for (int g = 0; g < NG; ++g) {
            Q[g]                = Q[nCells + g];        
            Q[nCells + NG + g]  = Q[NG + g];          
        }
    }
    else if (sim.BC == "Transmissive") {
        for (int g = 0; g < NG; ++g) {
            Q[g]                = Q[NG];                // 左 ghost = 第一个内点
            Q[nCells + NG + g]  = Q[nCells + NG - 1];   // 右 ghost = 最后一个内点
        }
    }
    else if (sim.BC == "Reflective") {
        for (int g = 0; g < NG; ++g) {
            //rho*u
            Q[g] = Q[NG + g];
            Q[g][1] *= -1.0;

            //rho*u
            Q[nCells + NG + g] = Q[nCells + g - 1];
            Q[nCells + NG + g][1] *= -1.0;
        }
    }
    else {
        std::cerr << "❌ Unknown boundary condition type: " << sim.BC << "\n";
        std::exit(1);
    }
}

Array1D Initialize(double x, InitialCondition IC, double Gamma) {
    if (IC == IC_TripleState) {
        if (x < 0.3) return PriToCon({0.1, 0.0, 1.0}, Gamma);
        else if (x < 0.7) return PriToCon({1.0, 0.0, 1.0}, Gamma);
        else return PriToCon({0.1, 0.0, 1.0}, Gamma);

    } else if (IC == IC_SineWave) {
        double rho = 2 + std::pow(std::sin(M_PI * x), 4);
        return PriToCon({rho, 1.0, 1.0}, Gamma);

    } else if (IC == IC_Scontact) {
        return (x < 0.8) ? PriToCon({1.0, -19.59745, 1000.0}, Gamma)
                        : PriToCon({1.0, -19.59745, 0.01}, Gamma);

    } else if (IC == IC_Test4) {
        return (x < 0.4) ? PriToCon({5.99924, 19.5975, 460.894}, Gamma)
                        : PriToCon({5.99242, -6.19633, 46.0950}, Gamma);

    } else if (IC == IC_BlastWave) {
        if (x < 0.1)       return PriToCon({1.0, 0.0, 1000.0}, Gamma);
        else if (x < 0.9)  return PriToCon({1.0, 0.0, 0.01},   Gamma);
        else               return PriToCon({1.0, 0.0, 100.0},  Gamma);

    } else if (IC == IC_BlastLeft) {
        if (x < 0.5) return PriToCon({1.0, 0.0, 1000.0}, Gamma);
        else if (x > 0.5) return PriToCon({1.0, 0.0, 0.01}, Gamma);
        else return PriToCon({1.0, 0.0, 1000.0}, Gamma); 
    
    } else if (IC == IC_2Contact) {
    if (x < 0.3)
        return PriToCon({1.0, 0.0, 1.0}, Gamma);  
    else if (x < 0.7)
        return PriToCon({1.5, 0.0, 1.0}, Gamma);  
    else
        return PriToCon({1.0, 0.0, 1.0}, Gamma);  

    } else if (IC == IC_Lax) {
        if (x < 0.6) return PriToCon({0.445,0.698,3.528}, Gamma);
        else return PriToCon({0.5, 0.0, 0.571}, Gamma);

    } else if (IC == IC_ShockTurbulence) {
        const double epsilon = 0.1;
        const double k = 20.0 * M_PI;

        if (x < -4.5) {
            return PriToCon({1.515695, 0.523346, 1.805}, Gamma);
        } else {
            double rho = 1.0 + epsilon * std::sin(k * x);
            return PriToCon({rho, 0.0, 1.0}, Gamma);
        }
    } else if (IC == IC_ShuOsher) {
        const double epsilon = 0.2;
        const double k = 5.0;

        if (x < -4.0) {
            double rho = 3.857143;
            double u   = 2.629369;  // ≈ 0.6816
            double P   = 10.33333;
            return PriToCon({rho, u, P}, Gamma);
        } else {
            double rho = 1.0 + epsilon * std::sin(k * x);
            return PriToCon({rho, 0.0, 1.0}, Gamma);
        }
    }

    else { // IC_MSod
        return (x < 0.3) ? PriToCon({1.0, 0.75, 1.0}, Gamma)
                        : PriToCon({0.125, 0.0, 0.1}, Gamma);
    }
}