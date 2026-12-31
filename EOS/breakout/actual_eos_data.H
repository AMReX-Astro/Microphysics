#ifndef actual_eos_data_H
#define actual_eos_data_H

#include <AMReX.H>
#include <microphysics_data.H>
#include <AMReX_REAL.H>

struct BreakoutData {
    amrex::Real gamma_const;
};

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
BreakoutData const& breakout_data () noexcept
{
    return microphysics::Data<BreakoutData>::get();
}

#endif
