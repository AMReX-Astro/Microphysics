#ifndef EOS_DATA_H
#define EOS_DATA_H

#include <microphysics_data.H>
#include <AMReX_REAL.H>

// store some global limits set at initialization time

namespace EOSData
{
  inline bool initialized;

  namespace detail {
    struct Limits {
      amrex::Real mintemp;
      amrex::Real maxtemp;
      amrex::Real mindens;
      amrex::Real maxdens;
      amrex::Real minx;
      amrex::Real maxx;
      amrex::Real minye;
      amrex::Real maxye;
      amrex::Real mine;
      amrex::Real maxe;
      amrex::Real minp;
      amrex::Real maxp;
      amrex::Real mins;
      amrex::Real maxs;
      amrex::Real minh;
      amrex::Real maxh;
    };
    using Storage = microphysics::Data<Limits>;
  }

  // Match generated parameters. Deleted overloads prevent accidental
  // function pointer conversions when a call is missing parentheses.
  AMREX_GPU_HOST_DEVICE void mintemp (int) = delete;
  void set_mintemp () = delete;
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
  amrex::Real mintemp () noexcept { return detail::Storage::get().mintemp; }
  inline void set_mintemp (amrex::Real value) { detail::Storage::set(&detail::Limits::mintemp, value); }

  AMREX_GPU_HOST_DEVICE void maxtemp (int) = delete;
  void set_maxtemp () = delete;
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
  amrex::Real maxtemp () noexcept { return detail::Storage::get().maxtemp; }
  inline void set_maxtemp (amrex::Real value) { detail::Storage::set(&detail::Limits::maxtemp, value); }

  AMREX_GPU_HOST_DEVICE void mindens (int) = delete;
  void set_mindens () = delete;
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
  amrex::Real mindens () noexcept { return detail::Storage::get().mindens; }
  inline void set_mindens (amrex::Real value) { detail::Storage::set(&detail::Limits::mindens, value); }

  AMREX_GPU_HOST_DEVICE void maxdens (int) = delete;
  void set_maxdens () = delete;
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
  amrex::Real maxdens () noexcept { return detail::Storage::get().maxdens; }
  inline void set_maxdens (amrex::Real value) { detail::Storage::set(&detail::Limits::maxdens, value); }

  AMREX_GPU_HOST_DEVICE void minx (int) = delete;
  void set_minx () = delete;
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
  amrex::Real minx () noexcept { return detail::Storage::get().minx; }
  inline void set_minx (amrex::Real value) { detail::Storage::set(&detail::Limits::minx, value); }

  AMREX_GPU_HOST_DEVICE void maxx (int) = delete;
  void set_maxx () = delete;
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
  amrex::Real maxx () noexcept { return detail::Storage::get().maxx; }
  inline void set_maxx (amrex::Real value) { detail::Storage::set(&detail::Limits::maxx, value); }

  AMREX_GPU_HOST_DEVICE void minye (int) = delete;
  void set_minye () = delete;
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
  amrex::Real minye () noexcept { return detail::Storage::get().minye; }
  inline void set_minye (amrex::Real value) { detail::Storage::set(&detail::Limits::minye, value); }

  AMREX_GPU_HOST_DEVICE void maxye (int) = delete;
  void set_maxye () = delete;
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
  amrex::Real maxye () noexcept { return detail::Storage::get().maxye; }
  inline void set_maxye (amrex::Real value) { detail::Storage::set(&detail::Limits::maxye, value); }

  AMREX_GPU_HOST_DEVICE void mine (int) = delete;
  void set_mine () = delete;
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
  amrex::Real mine () noexcept { return detail::Storage::get().mine; }
  inline void set_mine (amrex::Real value) { detail::Storage::set(&detail::Limits::mine, value); }

  AMREX_GPU_HOST_DEVICE void maxe (int) = delete;
  void set_maxe () = delete;
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
  amrex::Real maxe () noexcept { return detail::Storage::get().maxe; }
  inline void set_maxe (amrex::Real value) { detail::Storage::set(&detail::Limits::maxe, value); }

  AMREX_GPU_HOST_DEVICE void minp (int) = delete;
  void set_minp () = delete;
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
  amrex::Real minp () noexcept { return detail::Storage::get().minp; }
  inline void set_minp (amrex::Real value) { detail::Storage::set(&detail::Limits::minp, value); }

  AMREX_GPU_HOST_DEVICE void maxp (int) = delete;
  void set_maxp () = delete;
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
  amrex::Real maxp () noexcept { return detail::Storage::get().maxp; }
  inline void set_maxp (amrex::Real value) { detail::Storage::set(&detail::Limits::maxp, value); }

  AMREX_GPU_HOST_DEVICE void mins (int) = delete;
  void set_mins () = delete;
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
  amrex::Real mins () noexcept { return detail::Storage::get().mins; }
  inline void set_mins (amrex::Real value) { detail::Storage::set(&detail::Limits::mins, value); }

  AMREX_GPU_HOST_DEVICE void maxs (int) = delete;
  void set_maxs () = delete;
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
  amrex::Real maxs () noexcept { return detail::Storage::get().maxs; }
  inline void set_maxs (amrex::Real value) { detail::Storage::set(&detail::Limits::maxs, value); }

  AMREX_GPU_HOST_DEVICE void minh (int) = delete;
  void set_minh () = delete;
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
  amrex::Real minh () noexcept { return detail::Storage::get().minh; }
  inline void set_minh (amrex::Real value) { detail::Storage::set(&detail::Limits::minh, value); }

  AMREX_GPU_HOST_DEVICE void maxh (int) = delete;
  void set_maxh () = delete;
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
  amrex::Real maxh () noexcept { return detail::Storage::get().maxh; }
  inline void set_maxh (amrex::Real value) { detail::Storage::set(&detail::Limits::maxh, value); }
}
#endif
