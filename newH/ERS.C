#include "ERS.h"

void getRPGodunovExactSolution(Array1D& consExact, const Array1D& consL, const Array1D& consR, const double CSI)
{
    bool verbose = false; // Set to true for debugging output

    // Define useful constants

    double Gamma = 1.4;

    double G1 = (Gamma-1.0)/(2.0*Gamma);
    double G2 = (Gamma+1.0)/(2.0*Gamma);
    double G3 = 2.0*Gamma/(Gamma-1.0);
    double G4 = 2.0/(Gamma-1.0);
    double G5 = 2.0/(Gamma+1.0);
    double G6 = (Gamma-1.0)/(Gamma+1.0);
    double G7 = (Gamma-1.0)/2.0;

    Array1D primL,primR,primExact;

    conservativeToprimitive(consL,primL);
    conservativeToprimitive(consR,primR);

    double rhoL = primL[0];
    double rhoR = primR[0];

    double uL = primL[1];
    double uR = primR[1];

    double pL = primL[2];
    double pR = primR[2];

    double cL = getSoundSpeed(primL);
    double cR = getSoundSpeed(primR);

    double Deltau = uR-uL;

    bool Vacuum = (G4*cL+G4*cR) <= Deltau;

    if(Vacuum)
    {
        std::cerr << "getRPGodunovExactSolution routine. Vacuum generated. Program stopped";
        std::exit(EXIT_FAILURE);
    }

/* Newton-Raphson method */

// Lambda Functions for Newton method

std::function<double(double,double,double,double)> FpNewtonRaphson = [G1,G4,G5,G6](double p,double pLR,double rhoLR,double cLR)
{
double f;

double A = G5/rhoLR;
double B = G6*pLR;

if(p>pLR)
{
    f = (p - pLR)*sqrt(A/(p + B));
}
else
{
    f = G4*cLR*(pow(p/pLR,G1)-1.0);
}

return f;
};

std::function<double(double,double,double,double)> dFpNewtonRaphson = [G1,G2,G5,G6](double p,double pLR,double rhoLR,double cLR)
{
    double df;

    double A = G5/rhoLR;
    double B = G6*pLR;

if(p>pLR)
{
    df = sqrt(A/(B+p))*(1.0-0.5*(p-pLR)/(B+p));
}
else
{
    df = (1.0/(rhoLR*cLR))*pow(p/pLR,-G2) ;
}

    return df;
};

std::function<double()> GuessPressureNewtonRaphson = [&primL,&primR,cL,cR,G1,G3,G4,G5,G6,G7]()
{
    double Guess;

    // COMPUTE GUESS PRESSURE FROM PVRS RIEMANN SOLVER

    int QUSER;
    double CUP,PPV,PMIN,PMAX,QMAX;

    CUP = 0.25*(primL[0]+primR[0])*(cL+cR);

    PPV = 0.5*(primL[2]+primR[2])+0.5*(primL[1]-primR[1])*CUP;
    PPV = std::max(0.0,PPV);

    PMIN = std::min(primL[2],primR[2]);
    PMAX = std::max(primL[2],primR[2]);

    QMAX = PMAX/PMIN;
    QUSER = 2;

    bool FirstCond = (QMAX <= QUSER) && ((PMIN <= PPV) && (PMAX >= PPV));

    if(FirstCond)
    {
    // SELECT PVRS RIEMANN SOLVER
        Guess = PPV;
    }
    else
    {
    if( PPV < PMIN )
    {
    // SELECT TWO-RAREFACTION RIEMANN SOLVER

        double PQ,UM,PTL,PTR;

    PQ = pow(primL[2]/primR[2],G1);

    UM = (PQ*primL[1]/cL+primR[1]/cR+G4*(PQ-1.0))/(PQ/cL+1.0/cR);

    PTL = 1.0+G7*(primL[1]-UM)/cL;
    PTR = 1.0+G7*(UM-primR[1])/cR;

    Guess = 0.5*(primL[2]*pow(PTL,G3)+primR[2]*pow(PTR,G3));

    }
    else
        {
    // SELECT TWO-SHOCK RIEMANN SOLVER WITH PVRS AS ESTIMATE

        double GEL,GER;

        GEL = sqrt((G5/primL[0])/(G6*primL[2]+PPV));
        GER = sqrt((G5/primR[0])/(G6*primR[2]+PPV));

        Guess = (GEL*primL[2]+GER*primR[2]-(primR[1]-primL[1]))/(GEL+GER);
        }
    }

    return Guess;
};

int Iteration = 0, maxIteration = 100;

double Error = 1.0, Tolerance = 1.0E-9;

double pStar, fL, fR, dfL, dfR;

double pStarOld = GuessPressureNewtonRaphson();

while(Error > Tolerance && Iteration < maxIteration)
{
fL = FpNewtonRaphson(pStarOld,pL,rhoL,cL);
fR = FpNewtonRaphson(pStarOld,pR,rhoR,cR);
dfL = dFpNewtonRaphson(pStarOld,pL,rhoL,cL);
dfR = dFpNewtonRaphson(pStarOld,pR,rhoR,cR);

pStar = pStarOld-(fL+fR+(uR-uL))/(dfL+dfR);

Error = 2.0*std::abs((pStar-pStarOld)/(pStar+pStarOld));

pStarOld = std::max(pStar,Tolerance);

Iteration += 1;
}

if(Iteration >= maxIteration || isnan(pStarOld))
{
std::cout<<"Iter =" << Iteration << std::endl;
std::cout<<"pStar =" << pStar << std::endl;

std::cout<<"Wl =" << rhoL << " " << uL << " " << pL << std::endl;
std::cout<<"Wr =" << rhoR << " " << uR << " " << pR << std::endl;

}
if(Iteration >= maxIteration || isnan(pStarOld))
{
std::cerr << "getRPGodunovExactSolution routine. Newton Raphson method could not converge. Program stopped";
std::exit(EXIT_FAILURE);
}

pStar = pStarOld;

double uStar = 0.5*(uL+uR)+0.5*(fR-fL);

if(verbose)
{
std::cout<< "RP EXACT solver:: Newton Raphson :: pstar = " << pStar << " ustar = " << uStar << std::endl;
}

// SAMPLE THE SOLUTION AT x/t = csi

// Lambda Function for sampling the solution at given csi

std::function<double(double)> Sampling = [uStar,pStar,&primL,&primR,&primExact,rhoL,uL,pL,cL,rhoR,uR,pR,cR,Gamma,G1,G2,G3,G4,G5,G6,G7](double csi)
{
    if(uStar > csi)
    {
        if(pStar > pL)
        {
        // Left shock

        double pStarL = pStar/pL;

        double sL = uL-cL*sqrt(G2*pStarL+G1);

        if(csi <= sL)
        {
        // Sampled point is left data state
        primExact[0] = rhoL;
        primExact[1] = uL;
        primExact[2] = pL;
        }
        else
        {
            primExact[0] = rhoL*(pStarL+G6)/(pStarL*G6+1.0);
            primExact[1] = uStar;
            primExact[2] = pStar;
        }
        }
        else
        {
        // Left Rarefaction

        double sHL = uL-cL;

        if(csi <= sHL)
        {
            // Sampled point is left data state
            primExact[0] = rhoL;
            primExact[1] = uL;
            primExact[2] = pL;
        }
        else
        {
            double cStarL = cL*pow(pStar/pL,G1);
            double sTL = uStar-cStarL;

        if(csi > sTL)
        {
        // Sampled point is Star left state
            primExact[0] = rhoL*pow(pStar/pL,1.0/Gamma);
            primExact[1] = uStar;
            primExact[2] = pStar;
        }
        else
        {
            // Sampled point is inside left fan
            double c = G5*(cL+G7*(uL-csi));

            primExact[0] = rhoL*pow(c/cL,G4);
            primExact[1] = G5*(cL+G7*uL+csi);
            primExact[2] = pL*pow(c/cL,G3);
        }
        }
        }
    }
    else
    {
    // choose right to the contact wave

    if(pStar > pR)
    {
    // Right shock

    double pStarR = pStar/pR;

    double sR = uR+cR*sqrt(G2*pStarR+G1);

    if(csi >= sR)
    {
    // Sampled point is left data state
    primExact[0] = rhoR;
    primExact[1] = uR;
    primExact[2] = pR;
    }
    else
    {
    primExact[0] = rhoR*(pStarR+G6)/(pStarR*G6+1.0);
    primExact[1] = uStar;
    primExact[2] = pStar;
    }
    }
    else
    {
    // Right Rarefaction

    double sHR = uR+cR;

    if(csi >= sHR)
    {
    // Sampled point is left data state
    primExact[0] = rhoR;
    primExact[1] = uR;
    primExact[2] = pR;
    }
    else
    {
    double cStarR = cR*pow(pStar/pR,G1);

    double sTR = uStar+cStarR;

    if(csi <= sTR)
    {
    // Sampled point is Star left state
    primExact[0] = rhoR*pow(pStar/pR,1.0/Gamma);
    primExact[1] = uStar;
    primExact[2] = pStar;
    }
    else
    {
    // Sampled point is inside right fan
    double c = G5*(cR-G7*(uR-csi));

    primExact[0] = rhoR*pow(c/cR,G4);
    primExact[1] = G5*(-cR+G7*uR+csi);
    primExact[2] = pR*pow(c/cR,G3);
    }
    }
    }
    }

    return 0.0;

    };

    double dummy = Sampling(CSI);

    primitiveToconservative(primExact,consExact);

    if(verbose)
    {
    std::cout << "Exact Solution at x/t = 0 : { " << consExact[0] << ", " << consExact[1] << ", " << consExact[2] << " } " << std::endl;
    }
}
