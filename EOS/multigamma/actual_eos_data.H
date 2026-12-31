#ifndef actual_eos_data_H
#define actual_eos_data_H

#include <AMReX.H>
#include <microphysics_data.H>
#include <AMReX_REAL.H>
#include <network.H>

struct MultigammaData {
    amrex::Real gammas[NumSpec];
};

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
MultigammaData const& multigamma_data () noexcept
{
    return microphysics::Data<MultigammaData>::get();
}

#endif
