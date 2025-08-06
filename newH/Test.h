#pragma once

#include "Types.h"
#include "Conversions.h"
#include <iostream>
#include <string>
#include <functional>
#include <cmath>


enum InitialCondition {
    IC_MSod,
    IC_Scontact,
    IC_TripleState,
    IC_Test4,
    IC_SineWave,
    IC_BlastWave,
    IC_BlastLeft,
    IC_2Contact,
    IC_Lax,
    IC_ShuOsher,  // Shu-Osher problem
    IC_ShockTurbulence  
};

struct EulerSimulation {

    std::string name; 
    
    int NVARS = 3;    
    int nGhost = 6;

    double gamma = 1.4;  
    double Ccfl = 0.9;
    // double cmax = 1.0;

    double xStart = -1.0;
    double xEnd   = 1.0;
    double Tfinal = 0.5;

    // std::function<Array1D(double)> InitFunc;
    InitialCondition ICtype; 

    std::string BC = "Transmissive";  
};

EulerSimulation IC(int TestCase, int ADER_ORDER);

void ApplyBoundaryCondition(VectofArray1D& Q, int nCells, const EulerSimulation& sim);

Array1D Initialize(double x, InitialCondition IC, double Gamma);