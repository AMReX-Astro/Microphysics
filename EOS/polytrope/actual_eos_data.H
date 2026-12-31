#ifndef actual_eos_data_H
#define actual_eos_data_H

#include <AMReX.H>
#include <microphysics_data.H>
#include <AMReX_REAL.H>

struct PolytropeData {
    amrex::Real gamma_const;
    amrex::Real K_const;
    amrex::Real mu_e;
    int  polytrope;
    amrex::Real gm1;
    amrex::Real polytrope_index;
};

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
PolytropeData const& polytrope_data () noexcept
{
    return microphysics::Data<PolytropeData>::get();
}

#endif
