#ifndef CKPROCEDURE_H
#define CKPROCEDURE_H

#include "Types.h"
#include "Test.h"
#include "Conversions.h"

Array1D MatrixVectorMult(const VectofArray1D& A, const Array1D& x);

void CharBasedCauchyKowaleskaya(
    const VectofArray1D& Charin,
    VectofArray1D& CharHighOrderTime,
    const Array1D& Lambda,
    int m_ADER_ORDER);

void CharBasedCauchyKowaleskayaAdvanced(
    const VectofArray1D& Charin,
    VectofArray1D& CharHighOrderTime,
    const Array1D& Lambda,
    const VectofArray1D& dLambdadU,
    const VectofArray1D& eigenR,
    int m_ADER_ORDER);

void CauchyKowaleskayaOld(
    const VectofArray1D& Uin,
    VectofArray1D& UHighOrderTime,
    int m_ADER_ORDER,
    double Gam);

void CauchyKowaleskayaNew(
    const VectofArray1D& Uin,
    VectofArray1D& UHighOrderTime,
    int m_ADER_ORDER,
    double Gamma);

#endif // CKPEOCEUDRE_H