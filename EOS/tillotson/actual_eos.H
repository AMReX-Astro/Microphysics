#ifndef ACTUAL_EOS_H
#define ACTUAL_EOS_H

#include <string_view>
#include <extern_parameters.H>
#include <eos_data.H>
#include <eos_type.H>
#include <tillotson_cold_curve.H>
#include <tillotson_pressure.H>
#include <cmath>
#include <limits>

constexpr std::string_view eos_name = "tillotson";
constexpr bool EOS_NEEDS_INVERSION{};

inline
void actual_eos_init() {

    tillotson::init_cold_curve();
    EOSData::mine = 0.0_rt;
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool is_input_valid (eos_input_t input)
{
    return input == eos_input_rt || input == eos_input_re || input == eos_input_rp;
}

// Defer input conditioning to actual_eos. The generic reset would
// substitute an incoming temperature guess for invalid energy or pressure.
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void reset_inputs (eos_input_t, T&, bool&) {}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void actual_eos (eos_input_t input, T& state)
{
    using namespace eos_rp;
    using amrex::Real;

    // Keep the caller's density for extrapolation. The extra numerical
    // bounds leave room for squared density and inverse density factors.
    const Real limit = std::sqrt(std::sqrt(std::numeric_limits<Real>::max()));
    const Real min_rho = amrex::max(EOSData::mindens, eos_rho_0 / (limit * limit));
    const Real max_rho = amrex::min(EOSData::maxdens, eos_rho_0 * limit);
    const Real rho = std::isfinite(state.rho) ?
        amrex::min(max_rho, amrex::max(min_rho, state.rho)) : min_rho;
    bool valid = rho == state.rho && tillotson::intervals > 0;
    state.rho = rho;

    const auto cold = tillotson::cold_curve(rho);
    const Real emin = cold.e + eos_c_v * EOSData::mintemp;
    const tillotson::PressureLaw pressure(rho);
    // Extrapolations are usable numerical states, not validated material data.
    valid = valid && pressure.eta <= tillotson_cold_curve_max_eta &&
            (eos_B <= eos_A || pressure.eta >= 1.0_rt - eos_A / eos_B);

    // Reserve headroom for p ~ rho*e and dh/drho ~ e/rho.
    const Real emax = amrex::min(EOSData::maxe,
        (std::numeric_limits<Real>::max() / 64.0_rt) * amrex::min(rho, 1.0_rt/rho));
    if (input == eos_input_rt && std::isfinite(state.T)) {
        const Real tmax = amrex::min(EOSData::maxtemp, (emax - cold.e) / eos_c_v);
        const Real temp = amrex::max(EOSData::mintemp, amrex::min(tmax, state.T));
        valid = valid && temp == state.T;
        state.T = temp;
        state.e = cold.e + eos_c_v * temp;
    } else {
        // Always finish the forward evaluation, even if inversion cannot
        // match the target. Unsupported pairs and nonfinite inputs use Tmin.
        Real energy = emin;
        if (input == eos_input_re && std::isfinite(state.e)) {
            energy = state.e;
        } else if constexpr (has_pressure<T>) {
            if (input == eos_input_rp && std::isfinite(state.p) &&
                state.p >= EOSData::minp && state.p <= EOSData::maxp) {
                const bool unique = pressure.invert(state.p, emin, energy);
                valid = valid && unique;
            } else {
                valid = false;
            }
        } else {
            valid = false;
        }
        valid = valid && emin - energy <= tillotson::tol * emin && energy <= emax;
        state.e = amrex::max(emin, amrex::min(energy, emax));
        state.T = state.e == emin ? EOSData::mintemp :
                  amrex::max(EOSData::mintemp, (state.e - cold.e) / eos_c_v);
    }

    state.cv = eos_c_v;
    state.dedT = state.cv;
    state.dedr = cold.dedr;

    if constexpr (has_pressure<T>) {
        const auto [pres, dpdr_e, dpde] = pressure(state.e);
        state.p = pres;
        state.dpdr_e = dpdr_e;
        state.dpde = dpde;
        state.dpdr = dpdr_e + dpde * state.dedr;
        state.dpdT = dpde * state.dedT;

        // Along an adiabat de/drho = p/rho^2. Apply the numerical
        // acoustic floor only after computing the full derivative.
        const amrex::Real p_over_rho = pres / state.rho;
        const amrex::Real work = p_over_rho / state.rho;
        const amrex::Real adiabatic = dpdr_e + work * dpde;
        // A nonpositive stiffness has no physical acoustic speed. Keep
        // the numerical floor consistent with gamma_1 for the hydro solver.
        const bool stable = std::isfinite(adiabatic) && adiabatic >= 0.0_rt;
        valid = valid && stable;
        const Real cs2 = amrex::max(stable ? adiabatic : 0.0_rt, EOSData::minp / rho);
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

    if constexpr (has_converged<T>) {
        state.converged = valid;
    }

    // The approximate temperature model has no entropy closure.
    if constexpr (has_entropy<T>) {
        state.s = 0.0_rt;
        state.dsdT = 0.0_rt;
        state.dsdr = 0.0_rt;
    }
}

// Preserve the status of sub-floor corrections and failed inversions.
// The default direct EOS driver sets converged unconditionally.
template <has_converged T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void eos_driver (eos_input_t input, T& state)
{
    actual_eos(input, state);
}

inline void actual_eos_finalize () {}

#endif
