#ifndef GERSHGORIN_H
#define GERSHGORIN_H

#include <AMReX_REAL.H>
#include <AMReX_GpuQualifiers.H>
#include <cmath>

// The largest absolute row sum bounds the spectral radius by
// Gershgorin's circle theorem. Accumulate the diagonal first as in RKC.
template <int neq, typename MatrixType>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real gershgorin_row_sum (const MatrixType& jacobian, int i)
{
    amrex::Real sum = std::abs(jacobian(i, i));
    for (int j = 1; j <= neq; ++j) {
        if (j != i) {
            sum += std::abs(jacobian(i, j));
        }
    }
    return sum;
}

#endif
