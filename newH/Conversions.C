#include "Conversions.h"

double ComputeInternalE_pri(const Array1D& pri, double Gamma) {

    double rho = pri[0];
    double p   = pri[2];

    return p / ((Gamma - 1.0) * rho);

}

double ComputeCs(const Array1D& Pri, double Gamma) {
    
    double rho = Pri[0];
    double p   = Pri[2];
    return sqrt(Gamma * p / rho);
}


Array1D ConToPri(const Array1D& con, double Gamma) {

    Array1D pri;
    double rho  = con[0];
    double rhov = con[1];
    double E    = con[2];
    double v    = rhov / rho;   
    double e    = (E - 0.5 * rho * v * v) / rho;    

    pri[0] = rho;
    pri[1] = v;
    pri[2] = (Gamma - 1.0) * rho * e;
    
    return pri;

}

Array1D PriToCon(const Array1D& pri, double Gamma) {

    Array1D con;
    double e    = ComputeInternalE_pri(pri, Gamma);

    double rho  = pri[0];
    double v    = pri[1];   

    con[0] = rho;
    con[1] = rho * v;
    con[2] = 0.5 * rho * v * v + rho * e;
    
    return con;
}

double MaxWaveSpeed(const Array1D& Q, double Gamma) {
    double rho  = Q[0];
    double rhou = Q[1];
    double E    = Q[2];

    double u = rhou / rho;
    double p = (Gamma - 1.0) * (E - 0.5 * rho * u * u);
    double a = std::sqrt(Gamma * p / rho); 

    return std::abs(u) + a; 
}

double ComputeP_Star_ANRS(double rhoL, double uL, double pL,
                          double rhoR, double uR, double pR,
                          double gamma, double Q_user)
{
    // === Step 1: Sound speeds ===
    double aL = std::sqrt(gamma * pL / rhoL);
    double aR = std::sqrt(gamma * pR / rhoR);

    // === Step 2: PVRS estimate ===
    double rhoBar = 0.5 * (rhoL + rhoR);
    double aBar   = 0.5 * (aL + aR);
    double pPVRS  = 0.5 * (pL + pR) - 0.5 * (uR - uL) * rhoBar * aBar;

    // === Step 3: Pressure ratio Q ===
    double pmin = std::min(pL, pR);
    double pmax = std::max(pL, pR);
    double Q    = pmax / pmin;

    // === Step 4: Use PVRS if acceptable ===
    if ((Q < Q_user) && (pPVRS > pmin) && (pPVRS < pmax)) {
        return pPVRS;
    }

    // === Step 5: Use TRRS if rarefaction ===
    if (pPVRS < pmin) {
        double z = (gamma - 1.0) / (2.0 * gamma);
        double PLR = std::pow(pL / pR, z);
        double denom = aL / std::pow(pL, z) + aR / std::pow(pR, z);
        double numerator = aL + aR - 0.5 * (gamma - 1.0) * (uR - uL);
        double pTRRS = std::pow(numerator / denom, 1.0 / z);
        return pTRRS;
    }

    // === Step 6: Use TSRS if shock ===
    auto A = [&](double rho) {
        return 2.0 / ((gamma + 1.0) * rho);
    };
    auto B = [&](double p) {
        return (gamma - 1.0) / (gamma + 1.0) * p;
    };
    auto g = [&](double p, double rho) {
        return std::sqrt(A(rho) / (p + B(p)));
    };

    double gL = g(pPVRS, rhoL);
    double gR = g(pPVRS, rhoR);
    double du = uR - uL;

    double pTSRS = (gL * pL + gR * pR - du) / (gL + gR);
    return pTSRS;
}

// double ComputeMaxWaveSpeed_ANRS(const Array1D& QL, const Array1D& QR,
//                                 double gamma, double Q_user)
// {
//     auto [rhoL, uL, pL] = ConToPri(QL, gamma);
//     auto [rhoR, uR, pR] = ConToPri(QR, gamma);

//     double aL = std::sqrt(gamma * pL / rhoL);
//     double aR = std::sqrt(gamma * pR / rhoR);

//     // === ANRS pressure estimate ===
//     double p_star = ComputeP_Star_ANRS(rhoL, uL, pL,
//                                        rhoR, uR, pR,
//                                        gamma, Q_user);

//     // === qL, qR computation ===
//     double qL = (p_star <= pL) ? 1.0 :
//         std::sqrt(1.0 + (gamma + 1.0) / (2.0 * gamma) * (p_star / pL - 1.0));
//     double qR = (p_star <= pR) ? 1.0 :
//         std::sqrt(1.0 + (gamma + 1.0) / (2.0 * gamma) * (p_star / pR - 1.0));

//     double SL = uL - aL * qL;
//     double SR = uR + aR * qR;

//     return std::max(std::abs(SL), std::abs(SR));
// }


double ComputeMaxWaveSpeed_ANRS(const Array1D& QL, const Array1D& QR,
                                double gamma, double Q_user)
{

    Array1D primL,primR;

    primL = ConToPri(QL, gamma);
    primR = ConToPri(QR, gamma);
    // conservativeToprimitive(consL,primL);
    // conservativeToprimitive(consR,primR);

    double ul = primL[1];
    double ur = primR[1];

    double pl = primL[2];
    double pr = primR[2];

    double al = ComputeCs(primL, gamma);
    double ar = ComputeCs(primR, gamma);

    // Pressure–Based Wave Speed Estimates (ideal gases)

    double ql,qr;

    // Two-rarefaction Riemann solver TRRS for computing Pstar

    double Gamma = 1.4;

    double z = (Gamma-1)/(2.0*Gamma);

    double pLR = pow(pl/pr,z);

    double ustar = (pLR*ul/al+ur/ar+2.0*(pLR-1.0)/(Gamma-1.0))/(pLR/al+1.0/ar);

    double pstar = 0.5*(pl*pow(1.0+(Gamma-1.0)/(2.0*al)*(ul-ustar),1.0/z)+pr*pow(1.0+(Gamma-1.0)/(2.0*ar)*(ustar-ur),1.0/z));

    if(pstar <= pl)
    {
    ql = 1.0;
    }
    else
    {
    ql = sqrt(1.0+(Gamma+1.0)/(2.0*Gamma)*(pstar/pl-1.0));
    }

    if(pstar <= pr)
    {
    qr = 1.0;
    }
    else
    {
    qr = sqrt(1.0+(Gamma+1.0)/(2.0*Gamma)*(pstar/pr-1.0));
    }

    double Sl, Sr;

    Sl = ul-al*ql;
    Sr = ur+ar*qr;

    return std::max(std::abs(Sl), std::abs(Sr));
}