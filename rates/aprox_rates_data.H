#ifndef APROX_RATES_DATA_H
#define APROX_RATES_DATA_H

#include <AMReX.H>
#include <microphysics_data.H>
#include <AMReX_Array.H>
#include <AMReX_Vector.H>
#include <AMReX_REAL.H>

struct AproxRates {
    amrex::Array1D<amrex::Real,1,6> rv;
    amrex::Array1D<amrex::Real,1,14> tv;
    amrex::Array3D<amrex::Real,1,2,1,6,1,14> datn;
    amrex::Array1D<amrex::Real,1,4> rfdm;
    amrex::Array1D<amrex::Real,1,4> rfd0;
    amrex::Array1D<amrex::Real,1,4> rfd1;
    amrex::Array1D<amrex::Real,1,4> rfd2;
    amrex::Array1D<amrex::Real,1,12> tfdm;
    amrex::Array1D<amrex::Real,1,12> tfd0;
    amrex::Array1D<amrex::Real,1,12> tfd1;
    amrex::Array1D<amrex::Real,1,12> tfd2;
};


AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
AproxRates const& aprox_rates () noexcept
{
    return microphysics::Data<AproxRates>::get();
}

#endif
