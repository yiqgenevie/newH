#pragma once

#include "Types.h"
#include "WENOT9.h"
#include "Conversions.h"
#include <cmath>

void conservativeToprimitive(const Array1D& Qcons, Array1D& Qprim);

void primitiveToconservative(const Array1D& Qprim, Array1D& Qcons);

double getSoundSpeed(const Array1D& Qprim);

void getRPGodunovExactSolution(Array1D& consExact, const Array1D& consL, const Array1D& consR, const double CSI);

