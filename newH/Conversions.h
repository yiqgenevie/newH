#ifndef CONVERSIONS_H
#define CONVERSIONS_H
#include "Types.h"
// #include "Test1.h"

double ComputeInternalE_pri(const Array1D& con, double Gamma);
double ComputeCs(const Array1D& Pri, double Gamma);
Array1D ConToPri(const Array1D& con, double Gamma);
Array1D PriToCon(const Array1D& pri, double Gamma);

double MaxWaveSpeed(const Array1D& Q, double Gamma);

double ComputeP_Star_ANRS(double rhoL, double uL, double pL,
                          double rhoR, double uR, double pR,
                          double gamma, double Q_user);

double ComputeMaxWaveSpeed_ANRS(const Array1D& QL, const Array1D& QR, double gamma, double Q_user);


#endif // CONVERSIONS_H