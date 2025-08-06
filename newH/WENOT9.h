#include <iostream>
#include <fstream>
#include <string>
#include <cmath>
#include <math.h>
#include <algorithm>
#include <vector>
#include <functional>
#include <chrono>
#include <Eigen/Core>
#include <Eigen/Dense>

#include "Types.h"

   // Number of variables (e.g. ρ, ρu, E)
typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> MatrixXd;

// WENO CLASS

#ifndef _WENOT9_h_
#define _WENOT9_h_

void conservativeToprimitive(const Array1D& cons, Array1D& prim);
void primitiveToconservative(const Array1D& prim, Array1D& cons);
double getSoundSpeed(const Array1D& prim);
void getEigenStructure(const Array1D& cons, VectofArray1D& eigenL, VectofArray1D& eigenR, Array1D& Lambda);
void getEigenStructure(const Array1D& cons, Eigen::MatrixXd& eigenL, Eigen::MatrixXd& eigenR, Eigen::VectorXd& Lambda);

class WENO1d
{
public:

	WENO1d(int PolyDegree, double dx, bool use_chars);

	int m_M;
    int m_TotalStencilsize;
    int m_PolyStencilsize;
    bool m_use_chars; // Declare m_use_chars
	double m_dx;
    void WENO_reconstructionForFluxEvaluation(const VectofArray1D& Ubc, const int i_interface, VectofArray1D& U_WenoL, VectofArray1D& U_WenoR, int nGhost) const;

 

protected:

  std::vector<MatrixXd> m_CMatsL;
  std::vector<MatrixXd> m_CMatsR;

  std::vector<MatrixXd> m_BMats;

  Eigen::VectorXd m_optWeightsL;
  Eigen::VectorXd m_optWeightsR;

  void getStencil(const VectofArray1D& Ubc, const int i_interface, Eigen::MatrixXd& eig_L, Eigen::MatrixXd& eig_R, Eigen::MatrixXd& stencil, int nGhost) const;

  void reconstructAtInterface(const Eigen::VectorXd& U1l, const Eigen::VectorXd& U1r, Eigen::VectorXd& dqWENOL, Eigen::VectorXd& dqWENOR) const;

  void computeWeights(const Eigen::VectorXd& U1l, const Eigen::VectorXd& U1r, Eigen::VectorXd& WeightsL, Eigen::VectorXd& WeightsR) const;
private:

  double m_epsilon = 1.0E-6;
  int m_qPower = 2;

  void setCoefficients(void);

};
#endif
