#ifndef NSE_TABLE_DATA_H
#define NSE_TABLE_DATA_H

#include <AMReX_Array.H>
#include <microphysics_data.H>
#include <AMReX_REAL.H>

#include <network_properties.H>
#include <nse_table_size.H>

namespace nse_table
{

  constexpr int npts = nse_table_size::ntemp * nse_table_size::nden * nse_table_size::nye;

  struct Tables {
      amrex::Array1D<amrex::Real, 1, npts> abartab;
      amrex::Array1D<amrex::Real, 1, npts> beatab;
      amrex::Array1D<amrex::Real, 1, npts> dyedttab;
      amrex::Array1D<amrex::Real, 1, npts> dabardttab;
      amrex::Array1D<amrex::Real, 1, npts> dbeadttab;
      amrex::Array1D<amrex::Real, 1, npts> enutab;

      amrex::Array2D<amrex::Real, 1, NumSpec, 1, npts> massfractab;
  };

  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
  Tables const& get () noexcept
  {
      return microphysics::Data<Tables>::get();
  }
}

#endif
