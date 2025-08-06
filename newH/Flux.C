#include "Flux.h"

Array1D EulerFlux(const Array1D& con, double Gamma) {

    Array1D F;
    double rho  = con[0];
    double rhov = con[1];
    double E    = con[2];
    double v = rhov / rho;
    double p = (Gamma - 1.0) * (E - 0.5 * rho * v * v);

    F[0] = rhov;
    F[1] = rho * v * v + p;
    F[2] = v * (E + p);

    return F;

}


Array1D LaxFriedrichsFlux(const Array1D& QL, const Array1D& QR, double dx, double dt, double Gamma) {
    
    Array1D FL = EulerFlux(QL, Gamma);
    Array1D FR = EulerFlux(QR, Gamma);

    Array1D Flux;
    for (int i = 0; i < 3; ++i)
        Flux[i] = 0.5 * (FL[i] + FR[i]) - 0.5 * dx / dt * (QR[i] - QL[i]);

    return Flux;
}


Array1D FORCEFlux(const Array1D& QL, const Array1D& QR, double dx, double dt, double Gamma) {
    
    Array1D LF = LaxFriedrichsFlux(QL, QR, dx, dt, Gamma);

    Array1D Q_half;
    for (int i = 0; i < 3; ++i)
        Q_half[i] = 0.5 * (QL[i] + QR[i]) - 0.5 * dt / dx * (EulerFlux(QR, Gamma)[i] - EulerFlux(QL, Gamma)[i]);

    Array1D LW = EulerFlux(Q_half, Gamma);

    Array1D Flux;
    for (int i = 0; i < 3; i++)
        Flux[i] = 0.5 * (LF[i] + LW[i]);

    return Flux;
}


Array1D FORCE_AlphaFlux(const Array1D& QL, const Array1D& QR, double dx, double dt, double alpha, double Gamma) {
    // double alpha = alphaSolver.AdaptiveAlpha(Smax, dt, dx, strategy, Gamma);

    Array1D FL = EulerFlux(QL, Gamma);
    Array1D FR = EulerFlux(QR, Gamma);

    Array1D LF_alpha, Q_half, LW;
    for (int i = 0; i < 3; i++) {
        LF_alpha[i] = 0.5 * (FL[i] + FR[i]) - 0.5 * dx / (alpha * dt) * (QR[i] - QL[i]);
        Q_half[i] = 0.5 * (QL[i] + QR[i]) - 0.5 * alpha * dt / dx * (FR[i] - FL[i]);
    }

    LW = EulerFlux(Q_half, Gamma);

    Array1D Flux;
    for (int i = 0; i < 3; i++)
        Flux[i] = 0.5 * (LF_alpha[i] + LW[i]);

    return Flux;
}
