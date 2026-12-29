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

    // The provisional temperature model uses the Tillotson energy
    // scale as a constant offset. See #2171 for the cold curve issue.
    EOSData::mine = eos_rp::eos_e_0;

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

template <typename I, typename T>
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
        state.T = amrex::max((state.e - eos_rp::eos_e_0) / eos_rp::eos_c_v, EOSData::mintemp);
    }
    else if (input == eos_input_rt) {
        state.e = amrex::max(eos_rp::eos_e_0 + eos_rp::eos_c_v * state.T, EOSData::mine);
    }

    amrex::Real eta = state.rho / eos_rp::eos_rho_0;
    amrex::Real mu = eta - 1.0_rt;
    amrex::Real omega = state.e / (eos_rp::eos_e_0 * eta * eta) + 1.0_rt;
    amrex::Real z = (1.0_rt / eta - 1.0_rt);

    amrex::Real g_c = eos_rp::eos_la + eos_rp::eos_lb / omega;
    amrex::Real g_e = eos_rp::eos_la + eos_rp::eos_lb / omega * std::exp(-eos_rp::eos_beta * z * z);

    amrex::Real P_c = g_c * state.e * state.rho + eos_rp::eos_A * mu + eos_rp::eos_B * mu * mu;
    amrex::Real P_e = g_e * state.e * state.rho + eos_rp::eos_A * mu * std::exp(-eos_rp::eos_alpha * z - eos_rp::eos_beta * z * z);

    // Density derivatives at fixed specific energy, before pressure floors.
    amrex::Real dpdr_e_c = (g_c + 2.0_rt * eos_rp::eos_lb * (omega - 1.0_rt) / (omega * omega)) * state.e +
                        (eos_rp::eos_A + 2.0_rt * eos_rp::eos_B * mu) / eos_rp::eos_rho_0;
    amrex::Real dpdr_e_e = (g_e + (2.0_rt * eos_rp::eos_lb / omega) * std::exp(-eos_rp::eos_beta * z * z) *
                         ((omega - 1.0_rt) / omega + eos_rp::eos_beta * z / eta)) * state.e +
                        (eos_rp::eos_A / eos_rp::eos_rho_0) * std::exp(-eos_rp::eos_alpha * z - eos_rp::eos_beta * z * z) *
                        (1.0_rt + mu / (eta * eta) * (eos_rp::eos_alpha + 2.0_rt * eos_rp::eos_beta * z));

    amrex::Real dPde_c = eos_rp::eos_la * state.rho + eos_rp::eos_lb * state.rho / (omega * omega);
    amrex::Real dPde_e = eos_rp::eos_la * state.rho + eos_rp::eos_lb * state.rho / (omega * omega) * std::exp(-eos_rp::eos_beta * z * z);

    // Preserve the branch pressure floors. On a constant-pressure
    // segment both partial derivatives vanish.
    if (P_c <= EOSData::minp) {
        P_c = EOSData::minp;
        dpdr_e_c = 0.0_rt;
        dPde_c = 0.0_rt;
    }
    if (P_e <= EOSData::minp) {
        P_e = EOSData::minp;
        dpdr_e_e = 0.0_rt;
        dPde_e = 0.0_rt;
    }

    amrex::Real pres, dpdr_e, dpde;

    if (state.rho >= eos_rp::eos_rho_0 || (state.rho < eos_rp::eos_rho_0 && state.e < eos_rp::eos_e_s)) {
        // Region I, II (compressed state)

        pres = P_c;
        dpdr_e = dpdr_e_c;
        dpde = dPde_c;
    }
    else if (state.rho < eos_rp::eos_rho_0 && state.e > eos_rp::eos_e_s_prime) {
        // Region IV (expanded state)

        pres = P_e;
        dpdr_e = dpdr_e_e;
        dpde = dPde_e;
    }
    else {
        // Region III (interpolate between compressed and expanded state)

        const amrex::Real denom = eos_rp::eos_e_s_prime - eos_rp::eos_e_s;
        const amrex::Real xi_e = (state.e - eos_rp::eos_e_s) / denom;
        const amrex::Real xi_c = 1.0_rt - xi_e;

        pres = P_c * xi_c + P_e * xi_e;
        dpdr_e = dpdr_e_c * xi_c + dpdr_e_e * xi_e;
        // Include the energy dependence of both weights.
        dpde = dPde_c * xi_c + dPde_e * xi_e + (P_e - P_c) / denom;
    }

    // The current energy offset is independent of density.
    state.cv = eos_rp::eos_c_v;
    state.dedT = state.cv;
    state.dedr = 0.0_rt;

    if constexpr (has_pressure<T>) {
        state.p = pres;
        state.dpdr_e = dpdr_e;
        state.dpde = dpde;
        state.dpdr = dpdr_e + dpde * state.dedr;
        state.dpdT = dpde * state.dedT;

        // Along an adiabat de/drho = p/rho^2. Apply the numerical
        // acoustic floor only after computing the full derivative.
        const amrex::Real p_over_rho = pres / state.rho;
        const amrex::Real work = p_over_rho / state.rho;
        const amrex::Real cs2 = amrex::max(dpdr_e + work * dpde,
                                           EOSData::minp / state.rho);
        state.cs = std::sqrt(cs2);
        state.gam1 = cs2 / p_over_rho;

        // cp = (dh/dT)_p. Use cv as a fallback where the isotherm
        // has no locally stable pressure inversion.
        state.cp = state.cv;
        if (state.dpdr > 0.0_rt) {
            state.cp += (work - state.dedr) * state.dpdT / state.dpdr;
        }

        if constexpr (has_enthalpy<T>) {
            state.h = state.e + p_over_rho;
            state.dhdT = state.dedT + state.dpdT / state.rho;
            state.dhdr = state.dedr + state.dpdr / state.rho - work;
        }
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
