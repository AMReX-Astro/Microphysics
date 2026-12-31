#ifndef ACTUAL_EOS_H
#define ACTUAL_EOS_H

#include <string>
#include <string_view>
#include <extern_parameters.H>
#include <fundamental_constants.H>
#include <eos_data.H>
#include <cmath>

constexpr std::string_view eos_name = "tillotson";
constexpr bool EOS_NEEDS_INVERSION{};

inline
void actual_eos_init() {

    // Assert that the minimum internal energy should be e_0,
    // since this is intended to be the internal energy at 0 K.
    // (Note that rho_0 is not the minimum density but rather just
    // a reference density.)

    EOSData::set_mine(eos_rp::eos_e_0());

}

template <typename I>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool is_input_valid (I input)
{
  static_assert(std::is_same_v<I, eos_input_t>, "input must be an eos_input_t");

  bool valid = false;

  if (input == eos_input_rt || input == eos_input_re) {
      // This EOS doesn't have a true dependence on T, so
      // eos_input_re is really the only mode that is consistent
      // with the Tillotson formulation; but since eos_input_rt
      // is commonly needed, we need to support that too.

      valid = true;
  }

  return valid;
}

template <typename I, EOSState T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void actual_eos (I input, T& state)
{
    static_assert(std::is_same_v<I, eos_input_t>, "input must be an eos_input_t");

    // First make T and e consistent with each other.
    // We assume a simple relationship between energy and temperature.
    // Although this shouldn't be used for other physics (e.g. chemistry)
    // it is fine for making sure that if we come in with eos_input_rt
    // that we are consistent with eos_input_re.

    if (input == eos_input_re) {
        state.T = amrex::max((state.e - eos_rp::eos_e_0()) / eos_rp::eos_c_v(), EOSData::mintemp());
    }
    else if (input == eos_input_rt) {
        state.e = amrex::max(eos_rp::eos_e_0() + eos_rp::eos_c_v() * state.T, EOSData::mine());
    }

    amrex::Real eta = state.rho / eos_rp::eos_rho_0();
    amrex::Real mu = eta - 1.0_rt;
    amrex::Real omega = state.e / (eos_rp::eos_e_0() * eta * eta) + 1.0_rt;
    amrex::Real z = (1.0_rt / eta - 1.0_rt);

    amrex::Real g_c = eos_rp::eos_la() + eos_rp::eos_lb() / omega;
    amrex::Real g_e = eos_rp::eos_la() + eos_rp::eos_lb() / omega * std::exp(-eos_rp::eos_beta() * z * z);

    amrex::Real P_c = g_c * state.e * state.rho + eos_rp::eos_A() * mu + eos_rp::eos_B() * mu * mu;
    amrex::Real P_e = g_e * state.e * state.rho + eos_rp::eos_A() * mu * std::exp(-eos_rp::eos_alpha() * z - eos_rp::eos_beta() * z * z);

    // Floor the pressure since the above expressions can be negative

    P_c = amrex::max(P_c, EOSData::minp());
    P_e = amrex::max(P_e, EOSData::minp());

    amrex::Real cs_squared_c = (g_c + 2.0_rt * eos_rp::eos_lb() * (omega - 1.0_rt) / (omega * omega)) * state.e +
                        (eos_rp::eos_A() + 2.0_rt * eos_rp::eos_B() * mu) / eos_rp::eos_rho_0();
    amrex::Real cs_squared_e = (g_e + (2.0_rt * eos_rp::eos_lb() / omega) * std::exp(-eos_rp::eos_beta() * z * z) *
                         ((omega - 1.0_rt) / omega + eos_rp::eos_beta() * z / eta)) * state.e +
                        (eos_rp::eos_A() / eos_rp::eos_rho_0()) * std::exp(-eos_rp::eos_alpha() * z - eos_rp::eos_beta() * z * z) *
                        (1.0_rt + mu / (eta * eta) * (eos_rp::eos_alpha() + 2.0_rt * eos_rp::eos_beta() * z));

    // Floor the sound speed as well (and make sure we get the floor dimensionally right)

    cs_squared_c = amrex::max(cs_squared_c, EOSData::minp() / state.rho);
    cs_squared_e = amrex::max(cs_squared_e, EOSData::minp() / state.rho);

    amrex::Real dPde_c = eos_rp::eos_la() * state.rho + eos_rp::eos_lb() * state.rho / (omega * omega);
    amrex::Real dPde_e = eos_rp::eos_la() * state.rho + eos_rp::eos_lb() * state.rho / (omega * omega) * std::exp(-eos_rp::eos_beta() * z * z);

    // At this point we should have valid (rho, e); compute P = P(rho, e).

    amrex::Real pres, dpdr_e, dpde;

    if (state.rho >= eos_rp::eos_rho_0() || (state.rho < eos_rp::eos_rho_0() && state.e < eos_rp::eos_e_s())) {
        // Region I, II (compressed state)

        pres = P_c;
        dpdr_e = cs_squared_c;
        dpde = dPde_c;
    }
    else if (state.rho < eos_rp::eos_rho_0() && state.e > eos_rp::eos_e_s_prime()) {
        // Region IV (expanded state)

        pres = P_e;
        dpdr_e = cs_squared_e;
        dpde = dPde_e;
    }
    else {
        // Region III (interpolate between compressed and expanded state)

        amrex::Real denom = (eos_rp::eos_e_s_prime() - eos_rp::eos_e_s());
        amrex::Real xi_c = (state.e - eos_rp::eos_e_s()) / denom;
        amrex::Real xi_e = (eos_rp::eos_e_s_prime() - state.e) / denom;

        pres = P_c * xi_c + P_e * xi_e;
        dpdr_e = cs_squared_c * xi_c + cs_squared_e * xi_e;
        // Note that the interpolation function depends on e, so this term
        // needs to have the derivatives of xi to be accurate.
        dpde = dPde_c * xi_c + P_c / denom + dPde_e * xi_e - P_e / denom;
    }

    // Pressure and pressure derivatives

    if constexpr (has_pressure<T>) {
        state.p = pres;
        state.dpdr_e = dpdr_e;
        state.dpde = dpde;

        // For this EOS dpdr == dpdr_e

        state.dpdr = state.dpdr_e;

        // Use chain rule to get dp/dT from de/dT
        state.dpdT = state.dpde * eos_rp::eos_c_v();
    }

    // Sound speed

    if constexpr (has_pressure<T>) {
        state.cs = std::sqrt(state.dpdr_e);
    }

    // Compute gamma from sound speed

    if constexpr (has_pressure<T>) {
        state.gam1 = state.cs * state.cs * state.rho / state.p;
    }

    // Fill in heat capacity (c_v from provided data, c_p from c_v)

    state.cv = eos_rp::eos_c_v();

    if constexpr (has_pressure<T>) {
        state.cp = state.gam1 * eos_rp::eos_c_v();
    }

    // de/dT == specific heat at constant volume

    state.dedT = eos_rp::eos_c_v();

    // de/drho is not relevant for this EOS

    state.dedr = 0.0_rt;

    // Usual formula for enthalpy

    if constexpr (has_enthalpy<T>) {
        state.h = state.e + state.p / state.rho;
    }

    // Arbitrary value for entropy

    if constexpr (has_entropy<T>) {
        state.s = 1.0_rt;
    }
}

inline
void actual_eos_finalize() {

}

#endif
