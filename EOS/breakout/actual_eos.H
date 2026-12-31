#ifndef ACTUAL_EOS_H
#define ACTUAL_EOS_H

#include <AMReX.H>
#include <AMReX_REAL.H>
#include <extern_parameters.H>
#include <fundamental_constants.H>
#include <network.H>
#include <actual_eos_data.H>
#include <string_view>

constexpr std::string_view eos_name = "breakout";
constexpr bool EOS_NEEDS_INVERSION{};

inline
void actual_eos_init ()
{
    microphysics::Data<BreakoutData>::initialize([] (auto& data) {

        // constant ratio of specific heats
        if (eos_rp::eos_gamma() > 0.e0_rt) {
            data.gamma_const = eos_rp::eos_gamma();
        } else {
            data.gamma_const = 5.0_rt / 3.0_rt;
        }

        // this EOS assumes that has a 1/mu entry -- make sure that is valid
        if (aux_names_cxx[AuxZero::iinvmu] != "invmu") {
            amrex::Error("invalid aux state for breakout EOS");
        }
    });
}

template <typename I>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool is_input_valid (I input)
{
  static_assert(std::is_same_v<I, eos_input_t>, "input must be an eos_input_t");

  bool valid = true;

  if (input == eos_input_rh ||
      input == eos_input_tp ||
      input == eos_input_ps ||
      input == eos_input_ph ||
      input == eos_input_th ||
      input == eos_input_tg ||
      input == eos_input_sh) {
    valid = false;
  }

  return valid;
}

template <typename I, EOSState T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void actual_eos (I input, T& state)
{
    static_assert(std::is_same_v<I, eos_input_t>, "input must be an eos_input_t");

    const amrex::Real R = C::k_B * C::n_A;

    // Calculate mu. This is the only difference between
    // this EOS and gamma_law.
    state.mu = 1.0_rt / state.aux[AuxZero::iinvmu];

    switch (input) {

    case eos_input_rt:
    {

        // dens, temp and xmass are inputs
        amrex::Real cv = R / (state.mu * (breakout_data().gamma_const - 1.0_rt));
        amrex::Real e = cv * state.T;
        if constexpr (has_energy<T>) {
            state.cv = cv;
            state.e = e;
        }
        if constexpr (has_pressure<T>) {
            state.p = (breakout_data().gamma_const - 1.0_rt) * state.rho * e;
        }
        if constexpr (has_pressure<T> && has_energy<T>) {
            state.gam1 = breakout_data().gamma_const;
        }

        break;
    }
    case eos_input_rh:
    {
        // dens, enthalpy, and xmass are inputs
#ifndef AMREX_USE_GPU
        amrex::Error("EOS: eos_input_rh is not supported in this EOS.");
#endif

        break;
    }
    case eos_input_tp:
    {
        // temp, pres, and xmass are inputs
#ifndef AMREX_USE_GPU
        amrex::Error("EOS: eos_input_tp is not supported in this EOS.");
#endif

        break;
    }
    case eos_input_rp:
    {
        // dens, pres, and xmass are inputs

        if constexpr (has_pressure<T>) {
            amrex::Real poverrho = state.p / state.rho;
            state.T = poverrho * state.mu * (1.0_rt / R);
            if constexpr (has_energy<T>) {
                state.e = poverrho * (1.0_rt / (breakout_data().gamma_const - 1.0_rt));
                state.gam1 = breakout_data().gamma_const;
            }
        }

        break;
    }
    case eos_input_re:
    {
        // dens, energy, and xmass are inputs

        if constexpr (has_energy<T>) {
            amrex::Real poverrho = (breakout_data().gamma_const - 1.0_rt) * state.e;
            state.T = poverrho * state.mu * (1.0_rt / R);

            if constexpr (has_pressure<T>) {
                state.p = poverrho * state.rho;
                state.gam1 = breakout_data().gamma_const;

                // sound speed
                state.cs = std::sqrt(breakout_data().gamma_const * poverrho);

                state.dpdr_e = poverrho;
                state.dpde = (breakout_data().gamma_const - 1.0_rt) * state.rho;
            }
        }

        // Try to avoid the expensive log function.  Since we don't need entropy
        // in hydro solver, set it to an invalid but "nice" value for the plotfile.
        if constexpr (has_entropy<T>) {
            state.s = 1.0_rt;
        }

        break;
    }
    case eos_input_ps:
    {
        // pressure entropy, and xmass are inputs

#ifndef AMREX_USE_GPU
        amrex::Error("EOS: eos_input_ps is not supported in this EOS.");
#endif

        break;
    }
    case eos_input_ph:
    {
        // pressure, enthalpy and xmass are inputs
#ifndef AMREX_USE_GPU
        amrex::Error("EOS: eos_input_ph is not supported in this EOS.");
#endif

        break;
    }
    case eos_input_th:
    {
        // temperature, enthalpy and xmass are inputs

        // This system is underconstrained.
#ifndef AMREX_USE_GPU
        amrex::Error("EOS: eos_input_th is not a valid input for the gamma law EOS.");
#endif

        break;
    }
    default:
    {
#ifndef AMREX_USE_GPU
        amrex::Error("EOS: invalid input.");
#endif

        break;
    }

    }
}



inline
void actual_eos_finalize ()
{
}

#endif
