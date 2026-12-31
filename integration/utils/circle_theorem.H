#ifndef CIRCLE_THEOREM_H
#define CIRCLE_THEOREM_H

#include <ArrayUtilities.H>
#include <gershgorin.H>
#ifdef STRANG
#include <integrator_type_strang.H>
#include <integrator_rhs_strang.H>
#else
#include <integrator_type_sdc.H>
#include <integrator_rhs_sdc.H>
#endif
#include <limits>
#include <numerical_jacobian.H>

template<typename BurnT, typename T>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void circle_theorem_sprad(const amrex::Real time, BurnT& state, T& int_state, amrex::Real& sprad)
{

    ArrayUtil::MathArray2D<jac_t, 1, INT_NEQS, 1, INT_NEQS> jac_array;

    if (int_state.jacobian_type == 1) {
        jac(time, state, int_state, jac_array);
    } else {
#ifdef STRANG
        integrator_to_burn(int_state, state);
#else
        int_to_burn(time, int_state, state);
#endif
        jac_info_t jac_info;
        jac_info.h = 0.0_rt;
        numerical_jac(state, jac_info, jac_array);
    }

    sprad = std::numeric_limits<amrex::Real>::lowest();
    for (int i = 1; i <= INT_NEQS; ++i) {
        sprad = std::max(sprad, gershgorin_row_sum<INT_NEQS>(jac_array, i));
    }
}

#endif
