#pragma once
#include "Types.h"
#include "Test.h"
#include "AFSolver7.h"

double ExactDensity(EulerSimulation& sim, double xc, double dx);

ErrorNorms ComputeDensityErrors(EulerSimulation& sim,
                                const VectofArray1D& Q,
                                int nCells, double dx);