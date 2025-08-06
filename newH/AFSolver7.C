#include "AFSolver7.h"

Array1D AFSolver(const VectofArray1D &QxDers_L, const VectofArray1D &QxDers_R,
                 double dt, double dx, double alpha, double Gamma,const FluxType& flux,const EulerSimulation& sim, int ADER_ORDER)
{

    VectofArray1D QxL_n(ADER_ORDER), QxR_n(ADER_ORDER);
    for (int k = 0; k < ADER_ORDER; ++k) {
        QxL_n[k] = QxDers_L[k];
        QxR_n[k] = QxDers_R[k];
    }

    // 构造时间导数展开 QtL_n[k], QtR_n[k], k = 0 ~ ADER_ORDER - 2
    VectofArray1D QtL_n(ADER_ORDER - 1), QtR_n(ADER_ORDER - 1);
    CauchyKowaleskayaNew(QxL_n, QtL_n, ADER_ORDER, Gamma);
    CauchyKowaleskayaNew(QxR_n, QtR_n, ADER_ORDER, Gamma);

    // 定义 FluxFunc
    auto FluxFunc = [&](double tau) -> Array1D {
        Array1D QL_tau = QxL_n[0]; // QL
        Array1D QR_tau = QxR_n[0]; // QR

        for (int v = 0; v < NVARS; ++v) {
            double tau_pow = tau;
            double factorial = 1.0;

            for (int k = 0; k < ADER_ORDER - 1; ++k) {
                double coeff = tau_pow / factorial;
                QL_tau[v] += coeff * QtL_n[k][v];
                QR_tau[v] += coeff * QtR_n[k][v];

                tau_pow *= tau;
                factorial *= (k + 2);  // (k+1)! → (k+2)!
            }
        }

        Array1D G_Flux;

        switch (flux) {
        case ExactRP: {
            Array1D G;
            getRPGodunovExactSolution(G, QL_tau, QR_tau, 0.0);  // CSI = 0
            G_Flux = EulerFlux(G, Gamma);
            break;
        }
        case FORCE: {
            G_Flux = FORCEFlux(QL_tau, QR_tau, dx, dt, Gamma);
            break;
        }
        case FORCEALPHA_A:
        case FORCEALPHA_B:
        case FORCEALPHA_C:
        case FORCEALPHA_D:
        case FORCEALPHA_E: {
            G_Flux = FORCE_AlphaFlux(QL_tau, QR_tau, dx, dt, alpha, Gamma);
            break;
        }
        default:
            std::cerr << "❌ Unknown flux type in HEOCSolver!\n";
            std::exit(1);
        }

        return G_Flux;
    };

    // 使用高阶 Gauss-Legendre 积分
    double tau_center = dt / 2.0;
    Array1D IntegralFlux = GaussLegendreNumerical(tau_center, dt, FluxFunc, ADER_ORDER - 1);

    return IntegralFlux;
}

Array1D GaussLegendreNumerical(const double& xc, const double& dx, std::function<Array1D(double)> func, int nGaussPoints)
{
    std::vector<double> Weights;
    std::vector<double> Location;

    // Define quadrature points and weights
    switch(nGaussPoints)
    {
        case(1):
            Location = {0.0};
            Weights  = {1.0};
            break;

        case(2):
            Location = {-dx / (2.0 * sqrt(3.0)), dx / (2.0 * sqrt(3.0))};
            Weights  = {0.5 , 0.5};
            break;

        case(3):
            Location = {-dx * (sqrt(0.6)) / 2.0, 0.0, dx * (sqrt(0.6))/ 2.0};
            Weights  = {5.0 / 18.0, 4.0 / 9.0, 5.0 / 18.0};
            break;
        
        
        case 4: {

            double sqrt6_5 = std::sqrt(6.0 / 5.0);
            double r1 = std::sqrt((3.0 / 7.0) + (2.0 / 7.0) * sqrt6_5);
            double r2 = std::sqrt((3.0 / 7.0) - (2.0 / 7.0) * sqrt6_5);
            
            Location = {
                -r1 * dx * 0.5,
                -r2 * dx * 0.5,
                    r2 * dx * 0.5,
                    r1 * dx * 0.5
            };
        
            Weights = {
                (18.0 - std::sqrt(30.0)) / 72.0,
                (18.0 + std::sqrt(30.0)) / 72.0,
                (18.0 + std::sqrt(30.0)) / 72.0,
                (18.0 - std::sqrt(30.0)) / 72.0
            };
        
            break;
        }
        
        case 5: {
            // 定义公式中出现的常量
            double sqrt70 = std::sqrt(70.0);
            double sqrtInner1 = std::sqrt(5.0 - 2.0 * sqrt70 / 7.0);
            double sqrtInner2 = std::sqrt(5.0 + 2.0 * sqrt70 / 7.0);

            // 节点位置（对称 ±）
            Location = {
                -dx * 0.5 * (1.0 / 3.0) * sqrtInner2,
                -dx * 0.5 * (1.0 / 3.0) * sqrtInner1,
                0.0,
                dx * 0.5 * (1.0 / 3.0) * sqrtInner1,
                dx * 0.5 * (1.0 / 3.0) * sqrtInner2
            };

            // 权重
            Weights = {
                0.5 * (322.0 - 13.0 * sqrt70) / 900.0,
                0.5 * (322.0 + 13.0 * sqrt70) / 900.0,
                0.5 * (128.0 / 225.0),
                0.5 * (322.0 + 13.0 * sqrt70) / 900.0,
                0.5 * (322.0 - 13.0 * sqrt70) / 900.0
            };

            break;
        }
    
        case 6:
        Location = 
        {
            -0.9324695142 * dx * 0.5,
            -0.6612093865 * dx * 0.5,
            -0.2386191861 * dx * 0.5,
            0.2386191861 * dx * 0.5,
            0.6612093865 * dx * 0.5,
            0.9324695142 * dx * 0.5
        };
        
        Weights = 
        {
            0.1713244924 * 0.5,
            0.3607615730 * 0.5,
            0.4679139346 * 0.5,
            0.4679139346 * 0.5,
            0.3607615730 * 0.5,
            0.1713244924 * 0.5
        };
        break;

        // case 6:
        //     Location = {
        //         -0.9324695142,
        //         -0.6612093865,
        //         -0.2386191861,
        //         0.2386191861,
        //         0.6612093865,
        //         0.9324695142
        //     };
        //     Weights = {
        //         0.1713244924,
        //         0.3607615730,
        //         0.4679139346,
        //         0.4679139346,
        //         0.3607615730,
        //         0.1713244924
        //     };
        //     for (auto& w : Weights) w *= 0.5;
        //     break;

        default:
            std::cerr << "Number of Gauss-Legendre quadrature points not implemented\n";
            std::exit(EXIT_FAILURE);
    }

    // Initialize integral as zero vector
    Array1D integral = {0.0, 0.0, 0.0};

    // Compute numerical integration
    for (int igauss = 0; igauss < nGaussPoints; igauss++)
    {
        integral = integral + (Weights[igauss] * func(xc + Location[igauss]));
    }

    return integral;
}

VectofArray1D ComputeJacobian(const Array1D& Q, double Gamma){

    double rho  = Q[0];  
    double rhou = Q[1];  
    double E    = Q[2];  
    double u    = rhou / rho;

    VectofArray1D A(3, Array1D{0.0, 0.0, 0.0});

    A[0] = {0, 1, 0};
    A[1] = {(Gamma - 3) / 2 * u * u, (3 - Gamma) * u, Gamma - 1};
    A[2] = {(Gamma - 1) * pow(u, 3) - Gamma * u * E / rho, Gamma * E / rho - 1.5 * (Gamma - 1) * u * u, Gamma * u};

    return A;
}

Array1D ComputeEigenvalues(const Array1D& Q, double Gamma) {

    Array1D Pri = ConToPri(Q, Gamma);
    double u   = Pri[1];
    double Cs  = ComputeCs(Pri, Gamma);

    Array1D Lambda;
    Lambda[0] = u - Cs;
    Lambda[1] = u;
    Lambda[2] = u + Cs;

    return Lambda;
}

VectofArray1D ComputeRightEigenvectors(const Array1D& Q, double Gamma) {

    Array1D Pri = ConToPri(Q, Gamma);
    double rho = Pri[0];
    double u   = Pri[1];
    double p   = Pri[2];
    double E   = Q[2];
    double H   = (E + p) / rho;
    double Cs  = ComputeCs(Pri, Gamma);

    VectofArray1D R(3, Array1D{0.0, 0.0, 0.0});
    R[0] = {1, 1, 1};
    R[1] = {u - Cs, u, u + Cs};
    R[2] = {H - u * Cs, 0.5 * u * u, H + u * Cs};

    return R;

}

VectofArray1D ComputeLeftEigenvectors(const Array1D& Q, double Gamma) {

    Array1D Pri = ConToPri(Q, Gamma);
    double u   = Pri[1];
    // double H   = (E + p) / rho;
    double Cs  = ComputeCs(Pri, Gamma);
    double B1  = (Gamma - 1) / (Cs * Cs);
    double B2  = B1 * u * u / 2;

    VectofArray1D L(3, Array1D{0.0, 0.0, 0.0});
    L[0] = {0.5 * (B2 + u / Cs), - 0.5 * (B1 * u + 1 / Cs), 0.5 * B1};
    L[1] = {1 - B2, B1 * u, - B1};
    L[2] = {0.5 * (B2 - u / Cs), - 0.5 * (B1 * u - 1 / Cs), 0.5 * B1};

    return L;
}


Array1D ExactLinearRiemannSolver(const Array1D& QLead, const Array1D& QL, const Array1D& QR, double Gamma) {

    Array1D lambda = ComputeEigenvalues(QLead, Gamma);

    VectofArray1D R = ComputeRightEigenvectors(QLead, Gamma);
    VectofArray1D L = ComputeLeftEigenvectors(QLead, Gamma);

    // Compute characteristic variables v_p from QL and QR
    Array1D alpha = {0.0, 0.0, 0.0}, beta = {0.0, 0.0, 0.0};

    // Project QL and QR onto eigenvectors using L (left eigenvectors)
    for (int p = 0; p < 3; p++) {
        alpha[p] = L[p][0] * QL[0] + L[p][1] * QL[1] + L[p][2] * QL[2];  // Decompose QL
        beta[p]  = L[p][0] * QR[0] + L[p][1] * QR[1] + L[p][2] * QR[2];  // Decompose QR
    }

    //  Determine which state to use based on x
    Array1D V;
    for (int p = 0; p < 3; p++) {
        V[p] = (lambda[p] > 0) ? alpha[p] : beta[p]; 
    }

    // Compute the final solution using eigenvector expansion
    Array1D U = {0.0, 0.0, 0.0};
    for (int i = 0; i < 3; i++) {
        for (int p = 0; p < 3; p++) {
            U[i] += R[i][p] * V[p] ;
        }
    }

    return U;
}