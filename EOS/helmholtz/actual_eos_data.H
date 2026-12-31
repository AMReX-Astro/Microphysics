#ifndef actual_eos_data_H
#define actual_eos_data_H

#include <AMReX.H>
#include <microphysics_data.H>
#include <AMReX_REAL.H>

namespace helmholtz
{

    using namespace amrex::literals;

    // for the tables

    constexpr int imax = 541;
    constexpr int jmax = 201;

    constexpr amrex::Real tlo   = 3.0e0_rt;
    constexpr amrex::Real thi   = 13.0e0_rt;
    constexpr amrex::Real tstp  = (thi - tlo) / (static_cast<amrex::Real>(jmax-1));
    constexpr amrex::Real tstpi = 1.0e0_rt / tstp;
    constexpr amrex::Real dlo   = -12.0e0_rt;
    constexpr amrex::Real dhi   = 15.0e0_rt;
    constexpr amrex::Real dstp  = (dhi - dlo) / (static_cast<amrex::Real>(imax-1));
    constexpr amrex::Real dstpi = 1.0e0_rt / dstp;

    struct HelmholtzData {
        int do_coulomb;
        int input_is_constant;

        amrex::Real d[imax];
        amrex::Real t[jmax];

        // for the helmholtz free energy tables
        amrex::Real f[jmax][imax][9];

        // for the pressure derivative with density tables
        amrex::Real dpdf[jmax][imax][4];

        // for chemical potential tables
        amrex::Real ef[jmax][imax][4];

        // for the number density tables
        amrex::Real xf[jmax][imax][4];

        // for storing the differences
        amrex::Real dt_sav[jmax];
        amrex::Real dt2_sav[jmax];
        amrex::Real dti_sav[jmax];
        amrex::Real dt2i_sav[jmax];

        amrex::Real dd_sav[imax];
        amrex::Real dd2_sav[imax];
        amrex::Real ddi_sav[imax];
        amrex::Real dd2i_sav[imax];
    };

    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
    HelmholtzData const& helmholtz_data () noexcept
    {
        return microphysics::Data<HelmholtzData>::get();
    }

    // 2006 CODATA physical constants
    constexpr amrex::Real h = 6.6260689633e-27;
    constexpr amrex::Real avo_eos = 6.0221417930e23;
    constexpr amrex::Real kerg = 1.380650424e-16;
    constexpr amrex::Real amu = 1.66053878283e-24;
}

#endif
