#ifndef ACTUAL_EOS_H
#define ACTUAL_EOS_H

#include <string_view>
#include <extern_parameters.H>
#include <eos_data.H>
#include <eos_type.H>
#include <tillotson_cold_curve.H>
#include <tillotson_pressure.H>
#include <cmath>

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

namespace tillotson {
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void fail (T& state, const char* message)
{
    if constexpr (has_converged<T>) {
        state.converged = false;
    } else {
        amrex::Abort(message);
    }
}
}

// The generic reset substitutes an incoming temperature guess for an
// invalid energy or pressure. Tillotson must instead use the local cold
// curve for energy and reject unreachable pressure targets.
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void reset_inputs (eos_input_t input, T& state, bool& has_been_reset)
{
    using namespace eos_rp;
    if (!is_input_valid(input)) {
        has_been_reset = true;
        tillotson::fail(state, "Unsupported Tillotson EOS input pair");
        return;
    }
    const auto rho_min = eos_B > eos_A ? eos_rho_0 * (1.0_rt - eos_A / eos_B) : 0.0_rt;
    const auto rho_max = eos_rho_0 * tillotson_cold_curve_max_eta;
    if (!std::isfinite(state.rho) || state.rho < rho_min ||
        state.rho > rho_max || EOSData::mindens > rho_max) {
        has_been_reset = true;
        tillotson::fail(state, "Density outside Tillotson material or cold curve range");
        return;
    }
    state.rho = amrex::max(state.rho, EOSData::mindens);
}

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void actual_eos (eos_input_t input, T& state)
{
    using namespace eos_rp;
    if (!is_input_valid(input)) {
        tillotson::fail(state, "Unsupported Tillotson EOS input pair");
        return;
    }
    const auto cold = tillotson::cold_curve(state.rho);
    const auto emin = cold.e + eos_c_v * EOSData::mintemp;
    const tillotson::PressureLaw pressure(state.rho);

    if constexpr (has_converged<T>) {
        state.converged = true;
    }
    if (input == eos_input_rt) {
        if (!std::isfinite(state.T)) {
            tillotson::fail(state, "Nonfinite Tillotson temperature");
            return;
        }
        state.T = amrex::min(EOSData::maxtemp, amrex::max(EOSData::mintemp, state.T));
        state.e = cold.e + eos_c_v * state.T;
    } else {
        if (input == eos_input_rp) {
            if constexpr (has_pressure<T>) {
                if (!(state.p >= EOSData::minp && state.p <= EOSData::maxp) ||
                    !pressure.invert(state.p, emin, state.e)) {
                    tillotson::fail(state, "Unreachable or ambiguous Tillotson pressure");
                    return;
                }
            } else {
                tillotson::fail(state, "Tillotson pressure input requires a pressure field");
                return;
            }
        }
        if (!std::isfinite(state.e) || state.e > EOSData::maxe) {
            tillotson::fail(state, "Invalid Tillotson energy");
            return;
        }
        if (state.e < emin) {
            if constexpr (has_converged<T>) {
                state.converged = emin - state.e <= tillotson::tol * emin;
            }
            state.e = emin;
        }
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
        if (!std::isfinite(adiabatic) || adiabatic < 0.0_rt) {
            tillotson::fail(state, "Invalid Tillotson adiabatic pressure derivative");
            return;
        }
        const amrex::Real cs2 = amrex::max(adiabatic, EOSData::minp / state.rho);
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
