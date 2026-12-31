#ifndef ROSENBROCK_TYPE_H
#define ROSENBROCK_TYPE_H

#include <AMReX_Array.H>
#include <AMReX_REAL.H>

#include <ArrayUtilities.H>
#include <network.H>
#include <integrator_data.H>

#if !defined(AMREX_USE_GPU) || defined(ALLOW_GPU_PRINTF)
#include <rosenbrock_rejection.H>
#include <rosenbrock_stiffness.H>
#endif

#ifdef STRANG
#include <integrator_type_strang.H>
#endif
#ifdef SDC
#include <integrator_type_sdc.H>
#endif

// When checking the integration time to see if we're done,
// be careful with roundoff issues.

constexpr amrex::Real timestep_safety_factor = 1.0e-4_rt;

template <int int_neqs>
struct rosenbrock_t {

    amrex::Real t;      // the starting time
    amrex::Real tout;   // the stopping time
    amrex::Real dt;     // next internal timestep

    int n_step;
    int n_rhs;
    int n_jac;

    amrex::Real atol_spec;
    amrex::Real rtol_spec;

    amrex::Real atol_enuc;
    amrex::Real rtol_enuc;

    amrex::Array1D<amrex::Real, 1, int_neqs> y;
    amrex::Array1D<amrex::Real, 1, int_neqs> ynew;
    amrex::Array1D<amrex::Real, 1, int_neqs> ak1;
    amrex::Array1D<amrex::Real, 1, int_neqs> ak2;
    amrex::Array1D<amrex::Real, 1, int_neqs> ak3;
    amrex::Array1D<amrex::Real, 1, int_neqs> ak4;
    amrex::Array1D<amrex::Real, 1, int_neqs> ak5;
    amrex::Array1D<amrex::Real, 1, int_neqs> ak6;
    amrex::Array1D<amrex::Real, 1, int_neqs> ak7;
    amrex::Array1D<amrex::Real, 1, int_neqs> ak8;
    amrex::Array1D<amrex::Real, 1, int_neqs> work;

    ArrayUtil::MathArray2D<jac_t, 1, int_neqs, 1, int_neqs> jac;
    IArray1D pivot;

    short jacobian_type;

#if !defined(AMREX_USE_GPU) || defined(ALLOW_GPU_PRINTF)
    // Keep these per-burn records out of GPU threads when printing is disabled.
    // The most recent Jacobian and the last rejection can be from different steps.
    rosenbrock::stiffness_t stiffness;
    rosenbrock::rejection_stats rejections;
#endif
};

#endif
