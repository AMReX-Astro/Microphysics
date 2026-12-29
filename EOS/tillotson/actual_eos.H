#ifndef ACTUAL_EOS_H
#define ACTUAL_EOS_H

// Tillotson EOS for a single strengthless material. The pressure law
// uses the full specific energy. Temperature is estimated from the
// energy above the cold compression curve using a constant c_v.

#include <cmath>
#include <limits>
#include <string_view>
#include <type_traits>

#include <AMReX.H>
#include <AMReX_Algorithm.H>
#include <AMReX_Print.H>
#include <extern_parameters.H>
#include <eos_data.H>
#include <eos_type.H>

constexpr std::string_view eos_name = "tillotson";
constexpr bool EOS_NEEDS_INVERSION{true};

namespace tillotson {

// Tabulate G = E/x^2, where E = e_cold/e_0 and x = rho/rho_0 - 1.
// Factoring out the double zero preserves relative accuracy near x = 0.
struct Node {
    amrex::Real g;
    amrex::Real dg;
};

constexpr int intervals = 512;
inline AMREX_GPU_MANAGED Node nodes[intervals + 1];
inline AMREX_GPU_MANAGED amrex::Real dx;

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void cold_curve (T& state)
{
    const amrex::Real rho = state.rho;
    if (rho <= eos_rp::eos_rho_0 || dx == 0.0_rt) {
        state.e = 0.0_rt;
        state.dedr = 0.0_rt;
        return;
    }

    const amrex::Real x = (rho - eos_rp::eos_rho_0) / eos_rp::eos_rho_0;
    const amrex::Real end = intervals * dx;
    if (x > end) {
        // Tangent continuation preserves energy and slope at the join.
        // Beyond the table it is no longer a solution of the cold ODE.
        const auto last = nodes[intervals];
        const amrex::Real E = end * end * last.g;
        const amrex::Real slope = end * (2.0_rt * last.g + end * last.dg);
        state.e = eos_rp::eos_e_0 * (E + (x - end) * slope);
        state.dedr = eos_rp::eos_e_0 * slope / eos_rp::eos_rho_0;
        return;
    }
    const int i = amrex::min(static_cast<int>(x / dx), intervals - 1);
    const amrex::Real t = (x - i * dx) / dx;

    // Hermite interpolation with slopes in units of the grid spacing.
    const amrex::Real delta = nodes[i+1].g - nodes[i].g;
    const amrex::Real a = dx * nodes[i].dg;
    const amrex::Real b = 3.0_rt * delta - 2.0_rt * a - dx * nodes[i+1].dg;
    const amrex::Real c = a + dx * nodes[i+1].dg - 2.0_rt * delta;
    const amrex::Real g = nodes[i].g + t * (a + t * (b + t * c));
    const amrex::Real dg = (a + t * (2.0_rt * b + 3.0_rt * t * c)) / dx;

    state.e = eos_rp::eos_e_0 * x * x * g;
    state.dedr = eos_rp::eos_e_0 * x * (2.0_rt * g + x * dg) / eos_rp::eos_rho_0;
}

// Both pressure branches have the form
// p = offset + rho e (a + b / omega), with omega = 1 + e / scale.
// The expanded branch has a density-dependent b.
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void branch_pressure (T& state, amrex::Real scale, amrex::Real offset,
                      amrex::Real doffset_drho, amrex::Real b, amrex::Real rho_db_drho)
{
    const amrex::Real inv_omega = scale / (scale + state.e);
    const amrex::Real g = eos_rp::eos_la + b * inv_omega;

    state.p = offset + state.rho * state.e * g;
    state.dpdr_e = doffset_drho + state.e * (g + inv_omega *
                   (rho_db_drho + 2.0_rt * b * (1.0_rt - inv_omega)));
    state.dpde = state.rho * (eos_rp::eos_la + b * inv_omega * inv_omega);

    if (state.p <= EOSData::minp) {
        state.p = EOSData::minp;
        state.dpdr_e = 0.0_rt;
        state.dpde = 0.0_rt;
    }
}


} // namespace tillotson


inline
void actual_eos_init ()
{
    using namespace tillotson;

    const eos_param_t defaults{};
    // Repair invalid coefficients individually, preserving the rest of
    // the requested material. A repaired model is only a numerical fallback.
    auto check = [] (amrex::Real& value, amrex::Real fallback, bool valid, const char* name) {
        if (!std::isfinite(value) || !valid) {
            amrex::Print() << "WARNING: invalid Tillotson " << name << ", using " << fallback << "\n";
            value = fallback;
        }
    };
    check(eos_rp::eos_rho_0, defaults.eos_rho_0, eos_rp::eos_rho_0 > 0, "rho_0");
    check(eos_rp::eos_e_0, defaults.eos_e_0, eos_rp::eos_e_0 > 0, "e_0");
    check(eos_rp::eos_c_v, defaults.eos_c_v, eos_rp::eos_c_v > 0, "c_v");
    check(eos_rp::eos_la, defaults.eos_la, eos_rp::eos_la > 0, "a");
    check(eos_rp::eos_lb, defaults.eos_lb, eos_rp::eos_lb >= 0, "b");
    check(eos_rp::eos_A, defaults.eos_A, eos_rp::eos_A > 0, "A");
    check(eos_rp::eos_B, defaults.eos_B, eos_rp::eos_B >= 0, "B");
    check(eos_rp::eos_alpha, defaults.eos_alpha, eos_rp::eos_alpha >= 0, "alpha");
    check(eos_rp::eos_beta, defaults.eos_beta, eos_rp::eos_beta >= 0, "beta");
    check(eos_rp::tillotson_cold_curve_max_eta, defaults.tillotson_cold_curve_max_eta,
          eos_rp::tillotson_cold_curve_max_eta > 1, "maximum compression");
    if (!(eos_rp::eos_e_s > 0 && eos_rp::eos_e_s_prime > eos_rp::eos_e_s &&
          std::isfinite(eos_rp::eos_e_s_prime))) {
        amrex::Print() << "WARNING: using default Tillotson vaporization energies\n";
        eos_rp::eos_e_s = defaults.eos_e_s;
        eos_rp::eos_e_s_prime = defaults.eos_e_s_prime;
    }

    // Leave room for rho^2 and 1/rho^2 in the pressure and enthalpy
    // derivatives. Set the numerical bounds once, before EOS initialization
    // incorporates the application's density and temperature floors.
    const amrex::Real limit = std::sqrt(std::numeric_limits<amrex::Real>::max());
    EOSData::mindens = eos_rp::eos_rho_0 / limit;
    EOSData::maxdens = eos_rp::eos_rho_0 * std::sqrt(limit);
    EOSData::maxtemp = limit / eos_rp::eos_c_v;
    EOSData::mine = 0.0_rt;

    // Integrate de_cold/drho = P/rho^2 using the unfloored compressed law.
    const amrex::Real C = eos_rp::eos_A / (eos_rp::eos_rho_0 * eos_rp::eos_e_0);
    const amrex::Real D = eos_rp::eos_B / (eos_rp::eos_rho_0 * eos_rp::eos_e_0);
    auto slope = [=] (amrex::Real x, amrex::Real E) {
        const amrex::Real eta = 1.0_rt + x;
        return (eos_rp::eos_la + eos_rp::eos_lb / (1.0_rt + E / (eta * eta))) * E / eta
             + x * (C + D * x) / (eta * eta);
    };

    nodes[0] = {C / 2.0_rt, ((eos_rp::eos_la + eos_rp::eos_lb) * C / 2.0_rt + D - 2.0_rt * C) / 3.0_rt};

    // One fourth-order Runge-Kutta step per interval.
    dx = (eos_rp::tillotson_cold_curve_max_eta - 1.0_rt) / intervals;
    amrex::Real E = 0.0_rt;
    for (int i = 1; i <= intervals; ++i) {
        const amrex::Real x = i * dx;
        const amrex::Real k1 = slope(x - dx, E);
        const amrex::Real k2 = slope(x - dx/2, E + dx*k1/2);
        const amrex::Real k3 = slope(x - dx/2, E + dx*k2/2);
        const amrex::Real k4 = slope(x, E + dx*k3);
        E += dx * (k1 + 2*k2 + 2*k3 + k4) / 6;

        nodes[i].g = E / (x*x);
        nodes[i].dg = (slope(x, E) - 2*E/x) / (x*x);
        if (!std::isfinite(nodes[i].g) || !std::isfinite(nodes[i].dg)) {
            amrex::Print() << "WARNING: nonfinite Tillotson table. Using zero cold energy.\n";
            dx = 0.0_rt;
            return;
        }
    }
}


template <typename I>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool is_input_valid (I input)
{
    static_assert(std::is_same_v<I, eos_input_t>, "input must be an eos_input_t");

    return input == eos_input_rt || input == eos_input_re || input == eos_input_rp;
}


// Supply a starting temperature for the shared EOS inversion. The
// factor-of-two limit on Newton updates makes a good guess important.
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void reset_inputs (eos_input_t input, T& state, bool& has_been_reset)
{
    state.rho = std::isfinite(state.rho) ?
        amrex::Clamp(state.rho, EOSData::mindens, EOSData::maxdens) : EOSData::mindens;

    if (input == eos_input_rt && std::isfinite(state.T)) {
        return;
    }

    if (input == eos_input_re && std::isfinite(state.e)) {
        eos_re_t cold{};
        cold.rho = state.rho;
        tillotson::cold_curve(cold);
        const amrex::Real emin = cold.e + eos_rp::eos_c_v * EOSData::mintemp;
        if (state.e >= emin && state.e <= EOSData::maxe) {
            state.T = amrex::max(EOSData::mintemp, (state.e - cold.e) / eos_rp::eos_c_v);
            return;
        }
    }

    if constexpr (has_pressure<T>) {
        if (input == eos_input_rp && state.p >= EOSData::minp && state.p <= EOSData::maxp) {
            // At high energy p approaches a rho e. For expanded material
            // start on the vaporized side to avoid the pressure plateau.
            amrex::Real e = state.p / state.rho / eos_rp::eos_la;
            if (state.rho < eos_rp::eos_rho_0) {
                e = amrex::max(e, eos_rp::eos_e_s_prime);
            }
            state.T = state.p == EOSData::minp ? EOSData::mintemp : e / eos_rp::eos_c_v;
            return;
        }
    }

    // Unsupported inputs and sub-floor energies get a complete floor state.
    state.T = EOSData::mintemp;
    eos_reset(state, has_been_reset);
}


template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void actual_eos (T& state)
{
    // The cold compression energy and thermal energy together determine
    // the pressure, even when the thermal contribution is very small.
    const amrex::Real rho = state.rho;
    tillotson::cold_curve(state);
    state.dedT = eos_rp::eos_c_v;
    state.T = amrex::Clamp(state.T, EOSData::mintemp, EOSData::maxtemp);
    state.e += state.dedT * state.T;

    if constexpr (has_pressure<T>) {
        const amrex::Real eta = rho / eos_rp::eos_rho_0;
        const amrex::Real mu = (rho - eos_rp::eos_rho_0) / eos_rp::eos_rho_0;
        const amrex::Real scale = eos_rp::eos_e_0 * eta * eta;

        // Compressed branch. Write A*mu + B*mu^2 this way to avoid
        // cancellation when A = B. For B > A, discard the unphysical
        // positive cold pressure that reappears at very low density.
        amrex::Real offset = mu * ((eos_rp::eos_A - eos_rp::eos_B) + eos_rp::eos_B * eta);
        amrex::Real doffset = (eos_rp::eos_A + 2.0_rt * eos_rp::eos_B * mu) / eos_rp::eos_rho_0;
        if (eta < 1.0_rt && offset > 0.0_rt) {
            offset = 0.0_rt;
            doffset = 0.0_rt;
        }
        tillotson::branch_pressure(state, scale, offset, doffset, eos_rp::eos_lb, 0.0_rt);

        if (eta < 1.0_rt && state.e >= eos_rp::eos_e_s) {
            // Expanded branch. Both the elastic pressure and the b term
            // are damped as the material expands.
            const amrex::Real z = -mu / eta;
            const amrex::Real damp = std::exp(-eos_rp::eos_beta * z * z);
            const amrex::Real h = damp * std::exp(-eos_rp::eos_alpha * z);
            const amrex::Real b = eos_rp::eos_lb * damp;
            const amrex::Real rho_db = 2.0_rt * b * eos_rp::eos_beta * z / eta;
            offset = eos_rp::eos_A * mu * h;
            doffset = eos_rp::eos_A / eos_rp::eos_rho_0 *
                (h + mu * h * (eos_rp::eos_alpha + 2.0_rt * eos_rp::eos_beta * z) / eta / eta);

            const auto compressed = state;
            tillotson::branch_pressure(state, scale, offset, doffset, b, rho_db);

            if (state.e <= eos_rp::eos_e_s_prime) {
                // Partial vaporization. Differentiate the weights as well
                // as the two pressures when computing dp/de.
                const amrex::Real width = eos_rp::eos_e_s_prime - eos_rp::eos_e_s;
                const amrex::Real w = (state.e - eos_rp::eos_e_s) / width;
                state.dpde = (1.0_rt - w) * compressed.dpde + w * state.dpde
                           + (state.p - compressed.p) / width;
                state.dpdr_e = (1.0_rt - w) * compressed.dpdr_e + w * state.dpdr_e;
                state.p = EOSData::minp + (1.0_rt - w) * (compressed.p - EOSData::minp)
                        + w * (state.p - EOSData::minp);
            }
        }

        state.dpdr = state.dpdr_e + state.dpde * state.dedr;
        state.dpdT = state.dpde * state.dedT;

        // Newton divides by dp/dT. On a plateau or a decreasing segment
        // of the mixture, use the positive thermal slope to step toward
        // an increasing branch. Restore the physical slope in finalize_state().
        if (state.dpdT <= 0.0_rt) {
            state.dpdT = rho * eos_rp::eos_la * state.dedT;
        }
    }
}


template <typename I, typename T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void finalize_state (I input, T& state, amrex::Real target,
                     amrex::Real /*v1_want*/, amrex::Real /*v2_want*/)
{
    state.cv = state.dedT;
    if constexpr (has_pressure<T>) {
        // If Newton exhausted its iterations, T may already contain the
        // next guess. Keep it consistent with the last evaluated state.
        if (input == eos_input_rp && std::abs(state.p - target) > eos_rp::eos_ttol * target) {
            eos_re_t cold{};
            cold.rho = state.rho;
            tillotson::cold_curve(cold);
            state.T = amrex::max(EOSData::mintemp, (state.e - cold.e) / state.cv);
        }

        state.dpdT = state.dpde * state.dedT;
        if constexpr (has_enthalpy<T>) {
            state.dhdT = state.dedT + state.dpdT / state.rho;
        }

        // Along an adiabat de/drho = p/rho^2. Apply the numerical
        // acoustic floor only after computing the full derivative.
        const amrex::Real p_over_rho = state.p / state.rho;
        const amrex::Real work = p_over_rho / state.rho;
        const amrex::Real adiabatic = state.dpdr_e + work * state.dpde;
        // A nonpositive stiffness has no physical acoustic speed. Keep
        // the numerical floor consistent with gamma_1 for the hydro solver.
        const bool stable = std::isfinite(adiabatic) && adiabatic >= 0.0_rt;
        const amrex::Real cs2 = amrex::max(stable ? adiabatic : 0.0_rt, EOSData::minp / state.rho);
        state.cs = std::sqrt(cs2);
        state.gam1 = cs2 / p_over_rho;

        // cp = (dh/dT)_p. Use cv as a fallback where the isotherm
        // has no locally stable pressure inversion.
        state.cp = state.cv;
        if (state.dpdr > 0.0_rt) {
            state.cp += (work - state.dedr) * state.dpdT / state.dpdr;
        }
    }

    // The approximate temperature model has no entropy closure.
    if constexpr (has_entropy<T>) {
        state.s = 0.0_rt;
        state.dsdT = 0.0_rt;
        state.dsdr = 0.0_rt;
    }
}

inline
void actual_eos_finalize ()
{
}

#endif
