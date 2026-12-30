#ifndef ACTUAL_EOS_H
#define ACTUAL_EOS_H

#include <string>
#include <string_view>
#include <extern_parameters.H>
#include <fundamental_constants.H>
#include <cmath>
#include <eos_data.H>
#include "model.H"

// This is a constant gamma equation of state, using an ideal gas.
//
// The gas may either be completely ionized or completely neutral.
//
constexpr std::string_view eos_name = "gamma_law";
constexpr bool EOS_NEEDS_INVERSION{};

inline
void actual_eos_init() {

    if (!(eos_rp::eos_gamma > 1.0_rt && std::isfinite(eos_rp::eos_gamma))) {
        amrex::Error("gamma_law requires a finite eos_gamma greater than one");
    }
    if (!(eos_rp::eos_entropy_reference_temp > 0.0_rt && std::isfinite(eos_rp::eos_entropy_reference_temp))) {
        amrex::Error("gamma_law requires a finite positive eos_entropy_reference_temp");
    }
    // Relative entropy can have either sign.
    EOSData::mins = -EOSData::maxs;
}

template <typename I>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool is_input_valid (I input)
{
    static_assert(std::is_same_v<I, eos_input_t>, "input must be an eos_input_t");
    return input != eos_input_th;
}

template <typename I, typename T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void actual_eos (I input, T& state)
{
    static_assert(std::is_same_v<I, eos_input_t>, "input must be an eos_input_t");

    // Get the mass of a nucleon from m_u.
    const amrex::Real m_nucleon = C::m_u;

    if constexpr (has_xn<T>) {
        if (eos_rp::eos_assume_neutral) {
            state.mu = state.abar;
        } else {
            amrex::Real sum = 0.0;
            for (int n = 0; n < NumSpec; n++) {
                sum += (zion[n] + 1.0) * state.xn[n] * aion_inv[n];
            }
            state.mu = 1.0 / sum;
        }
    }

    const gamma_law::ideal_gas gas(state.mu * m_nucleon, eos_rp::eos_gamma,
                                   eos_rp::eos_entropy_reference_temp);
    const auto cp_over_R = gas.cv_over_R + 1.0_rt;
    // Retain the exact inverses for the ideal gas. The common evaluation
    // below derives all thermal outputs from the same potential.

    switch (input)
    {

      case eos_input_rt:

          // dens, temp and xmass are inputs

          // We don't need to do anything here
          break;

      case eos_input_rh:
          if constexpr (has_enthalpy<T>) {
              state.T = state.h / (gas.R * cp_over_R);
          }
          break;

      case eos_input_tp:
          if constexpr (has_pressure<T>) {
              state.rho = state.p / (gas.R * state.T);
          }
          break;

      case eos_input_rp:
          if constexpr (has_pressure<T>) {
              state.T = state.p / (gas.R * state.rho);
          }
          break;

      case eos_input_re:
          if constexpr (has_energy<T>) {
              state.T = state.e / (gas.R * gas.cv_over_R);
          }
          break;

      case eos_input_ps:
          if constexpr (has_pressure<T> && has_entropy<T>) {
              // Eliminate rho from s/R = offset + (cv/R) log(T) - log(rho).
              state.T = std::exp((state.s / gas.R - gas.entropy_offset +
                                  std::log(state.p / gas.R)) / cp_over_R);
              state.rho = state.p / (gas.R * state.T);
          }
          break;

      case eos_input_ph:
          if constexpr (has_pressure<T> && has_enthalpy<T>) {
              state.T = state.h / (gas.R * cp_over_R);
              state.rho = state.p / (gas.R * state.T);
          }
          break;

      case eos_input_tg:
          if constexpr (has_gibbs<T>) {
              const auto s_over_R = cp_over_R - state.g / (gas.R * state.T);
              state.rho = std::exp(gas.entropy_offset + gas.cv_over_R * std::log(state.T) - s_over_R);
          }
          break;

      case eos_input_sh:
          if constexpr (has_entropy<T> && has_enthalpy<T>) {
              state.T = state.h / (gas.R * cp_over_R);
              state.rho = std::exp(gas.entropy_offset + gas.cv_over_R * std::log(state.T) - state.s / gas.R);
          }
          break;

      case eos_input_th:

          // temperature, enthalpy and xmass are inputs

          // This system is underconstrained.

  #ifndef AMREX_USE_GPU
          amrex::Error("EOS: eos_input_th is not a valid input for the gamma law EOS.");
  #endif

          break;

      default:

  #ifndef AMREX_USE_GPU
          amrex::Error("EOS: invalid input.");
  #endif

        break;

    }

    const auto energy = free_energy::evaluate(gas, state.rho, state.T);
    free_energy::thermodynamics(energy, state.rho, state.T, state);
    free_energy::finalize(state);

    if constexpr (has_xne_xnp<T>) {
        state.xne = 0.0;
        state.xnp = 0.0;
    }
    if constexpr (has_eta<T>) {
        state.eta = 0.0;
    }
    if constexpr (has_pele_ppos<T>) {
        state.pele = 0.0;
        state.ppos = 0.0;
    }

    if constexpr (has_dpdA<T>) {
        state.dpdA = - state.p * (1.0 / state.abar);
    }
    if constexpr (has_dedA<T>) {
        state.dedA = - state.e * (1.0 / state.abar);
    }

    if (eos_rp::eos_assume_neutral) {
        if constexpr (has_dpdZ<T>) {
            state.dpdZ = 0.0;
        }
        if constexpr (has_dedZ<T>) {
            state.dedZ = 0.0;
        }
    } else {
        if constexpr (has_dpdZ<T>) {
            state.dpdZ = state.p * (1.0 / (1.0 + state.zbar));
        }
        if constexpr (has_dedZ<T>) {
            state.dedZ = state.e * (1.0/(1.0 + state.zbar));
        }
    }
}

inline
void actual_eos_finalize() {

}

#endif
