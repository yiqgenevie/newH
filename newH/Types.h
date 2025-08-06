#ifndef TYPES_H
#define TYPES_H

#include <cmath>
#include <array>
#include <vector>
#include <iostream>
#include <fstream>
#include <Eigen/Core>
#include <Eigen/Dense>
#include <functional>
#include <cstdio>    
#include <cstdlib>   

constexpr double Gamma = 1.4;
constexpr int NVARS = 3;

using Array1D = std::array<double, 3>;
using VectofArray1D   = std::vector<Array1D>;
using VectOfDouble    = std::vector<double> ;
using VectOfVectDouble = std::vector<std::vector<double>> ;
using Vect3Double = std::vector<std::vector<std::vector<double>>> ;

enum DerOrder { FIRST_DERIVATIVE = 1, SECOND_DERIVATIVE = 2 , THIRD_DERIVATIVE = 3, FOURTH_DERIVATIVE = 4, FIFTH_DERIVATIVE = 5 , SIXTH_DERIVATIVE = 6 };

enum FluxType { ExactRP, FORCE, FORCEALPHA_A, FORCEALPHA_B , FORCEALPHA_C, FORCEALPHA_D, FORCEALPHA_E };

enum Direction {
    LEFT,
    RIGHT
};

enum StencilLocation {
    LOC_0 = 1,
    LOC_1 = 2,
    LOC_2 = 3,
    LOC_3 = 4
};
enum AlphaAlgorithm {
    ALG_A,
    ALG_B,
    ALG_C
};

enum 
{
    RHO  = 0,
    MOM  = 1,
    ENG  = 2,

};

struct ErrorNorms {
    double L1;
    double L2;
    double Linf;
};


using Array1D = std::array<double, 3>;
using VectofArray1D   = std::vector<Array1D>;
using VectOfDouble    = std::vector<double> ;
using VectOfVectDouble = std::vector<std::vector<double>> ;
using Vect3Double = std::vector<std::vector<std::vector<double>>> ;

inline Array1D operator+(const Array1D& a, const Array1D& b) {
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}

// Scalar multiplication
inline Array1D operator*(double scalar, const Array1D& vec) {
    return {scalar * vec[0], scalar * vec[1], scalar * vec[2]};
}

// Scalar multiplication (Reverse order)
inline Array1D operator*(const Array1D& vec, double scalar) {
    return {vec[0] * scalar, vec[1] * scalar, vec[2] * scalar};
}

#endif // TYPES_H

