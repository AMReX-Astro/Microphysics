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
#include <microphysics_autodiff.H>

constexpr std::string_view eos_name = "tillotson";
constexpr bool EOS_NEEDS_INVERSION{true};

namespace tillotson {

// Fit G = E/x^2, where E = e_cold/e_0 and x = rho/rho_0 - 1.
// Factoring out the double zero preserves relative accuracy near x = 0.
constexpr int degree = 12;
inline AMREX_GPU_MANAGED amrex::Real coeff[degree + 1];
inline AMREX_GPU_MANAGED amrex::Real shift, scale, xmax, end_energy, end_slope;

AMREX_GPU_HOST_DEVICE AMREX_INLINE
autodiff::dual cold_fit (const autodiff::dual& x)
{
    // Map [0, xmax] to [-1, 1], resolving weak compression more finely.
    const autodiff::dual z = 2.0_rt * scale * x / (x + shift) - 1.0_rt;

    // Clenshaw recurrence for the Chebyshev series.
    autodiff::dual b1 = 0.0_rt;
    autodiff::dual b2 = 0.0_rt;
    for (int k = degree; k > 0; --k) {
        const autodiff::dual b = 2.0_rt * z * b1 - b2 + coeff[k];
        b2 = b1;
        b1 = b;
    }
    return x * x * (z * b1 - b2 + coeff[0]);
}

inline
void init_cold_curve ()
{
    // Integrate de_cold/drho = P/rho^2 using the unfloored compressed law.
    const amrex::Real C = eos_rp::eos_A / (eos_rp::eos_rho_0 * eos_rp::eos_e_0);
    const amrex::Real D = eos_rp::eos_B / (eos_rp::eos_rho_0 * eos_rp::eos_e_0);
    auto slope = [=] (amrex::Real x, amrex::Real E) {
        const amrex::Real eta = 1.0_rt + x;
        return (eos_rp::eos_la + eos_rp::eos_lb / (1.0_rt + E / (eta * eta))) * E / eta
             + x * (C + D * x) / (eta * eta);
    };

    xmax = eos_rp::tillotson_cold_curve_max_eta - 1.0_rt;
    shift = std::sqrt(eos_rp::tillotson_cold_curve_max_eta);
    scale = (xmax + shift) / xmax;

    // Visit the Chebyshev roots in increasing density order so a single
    // integration supplies all the samples for the cosine transform.
    constexpr int n = degree + 1;
    constexpr int steps = 128;
    const amrex::Real pi = std::acos(-1.0_rt);
    amrex::Real x = 0.0_rt;
    amrex::Real E = 0.0_rt;
    for (auto& c : coeff) {
        c = 0.0_rt;
    }
    for (int j = n-1; j >= 0; --j) {
        const amrex::Real theta = pi * (j + 0.5_rt) / n;
        const amrex::Real t = 0.5_rt * (1.0_rt + std::cos(theta));
        const amrex::Real target = shift * t / (scale - t);

        // Fourth-order Runge-Kutta between successive samples.
        const amrex::Real h = (target - x) / steps;
        for (int i = 0; i < steps; ++i) {
            const amrex::Real k1 = slope(x, E);
            const amrex::Real k2 = slope(x + h/2, E + h*k1/2);
            const amrex::Real k3 = slope(x + h/2, E + h*k2/2);
            const amrex::Real k4 = slope(x + h, E + h*k3);
            E += h * (k1 + 2*k2 + 2*k3 + k4) / 6;
            x += h;
        }
        x = target;
        const amrex::Real g = E / (x*x);
        for (int k = 0; k < n; ++k) {
            coeff[k] += 2.0_rt * g * std::cos(k * theta) / n;
        }
    }
    coeff[0] *= 0.5_rt;

    // Match the extrapolation to the fitted curve in both value and slope.
    autodiff::dual end = xmax;
    autodiff::seed(end);
    const autodiff::dual energy = cold_fit(end);
    end_energy = autodiff::val(energy);
    end_slope = autodiff::derivative(energy);
    if (!std::isfinite(end_energy) || !std::isfinite(end_slope)) {
        amrex::Print() << "WARNING: nonfinite Tillotson fit. Using zero cold energy.\n";
        xmax = 0.0_rt;
    }
}

// Use the same energy evaluation for the inversion floor and forward EOS.
AMREX_GPU_HOST_DEVICE AMREX_INLINE
autodiff::dual cold_energy (amrex::Real density)
{
    if (density <= eos_rp::eos_rho_0 || xmax == 0.0_rt) {
        return 0.0_rt;
    }

    autodiff::dual rho = density;
    autodiff::seed(rho);
    const autodiff::dual x = (rho - eos_rp::eos_rho_0) / eos_rp::eos_rho_0;
    if (x > xmax) {
        // The endpoint tangent no longer follows the cold isentrope.
        return eos_rp::eos_e_0 * (end_energy + (x - xmax) * end_slope);
    }
    return eos_rp::eos_e_0 * cold_fit(x);
}

} // namespace tillotson


inline
void actual_eos_init ()
{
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

    tillotson::init_cold_curve();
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
        const amrex::Real e_cold = autodiff::val(tillotson::cold_energy(state.rho));
        const amrex::Real emin = e_cold + eos_rp::eos_c_v * EOSData::mintemp;
        if (state.e >= emin && state.e <= EOSData::maxe) {
            state.T = amrex::max(EOSData::mintemp, (state.e - e_cold) / eos_rp::eos_c_v);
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
    const autodiff::dual e_cold = tillotson::cold_energy(state.rho);

    state.T = amrex::Clamp(state.T, EOSData::mintemp, EOSData::maxtemp);
    state.e = autodiff::val(e_cold) + eos_rp::eos_c_v * state.T;
    state.dedr = autodiff::derivative(e_cold);
    state.dedT = eos_rp::eos_c_v;

    if constexpr (has_pressure<T>) {
        using number_t = autodiff::dual_array<1, 2>;
        // Pressure uses independent rho and e, even on the cold curve.
        number_t density = state.rho;
        number_t e = state.e;
        autodiff::seed_array(density, e);

        const number_t eta = density / eos_rp::eos_rho_0;
        const number_t mu = (density - eos_rp::eos_rho_0) / eos_rp::eos_rho_0;
        const number_t scale = eos_rp::eos_e_0 * eta * eta;
        const number_t inv_omega = scale / (scale + e);

        // Compressed branch. Discard the unphysical positive cold pressure
        // that reappears at very low density for B > A.
        number_t offset = mu * ((eos_rp::eos_A - eos_rp::eos_B) + eos_rp::eos_B * eta);
        if (eta < 1.0_rt && offset > 0.0_rt) {
            offset = 0.0_rt;
        }
        number_t p = offset + density * e * (eos_rp::eos_la + eos_rp::eos_lb * inv_omega);
        if (p <= EOSData::minp) {
            p = EOSData::minp;
        }

        if (eta < 1.0_rt && e >= eos_rp::eos_e_s) {
            // Expanded branch
            const number_t z = -mu / eta;
            const number_t damp = admath::exp(-eos_rp::eos_beta * z * z);
            const number_t h = damp * admath::exp(-eos_rp::eos_alpha * z);
            number_t expanded = eos_rp::eos_A * mu * h +
                density * e * (eos_rp::eos_la + eos_rp::eos_lb * damp * inv_omega);
            if (expanded <= EOSData::minp) {
                expanded = EOSData::minp;
            }

            if (e <= eos_rp::eos_e_s_prime) {
                const number_t w = (e - eos_rp::eos_e_s) / (eos_rp::eos_e_s_prime - eos_rp::eos_e_s);
                p = EOSData::minp + (1.0_rt - w) * (p - EOSData::minp) + w * (expanded - EOSData::minp);
            } else {
                p = expanded;
            }
        }

        state.p = autodiff::val(p);
        state.dpdr_e = p.grad(1);
        state.dpde = p.grad(2);
        state.dpdr = state.dpdr_e + state.dpde * state.dedr;
        state.dpdT = state.dpde * state.dedT;

        // Newton divides by dp/dT. On a plateau or a decreasing segment
        // of the mixture, use the positive thermal slope to step toward
        // an increasing branch. Restore the physical slope in finalize_state().
        if (state.dpdT <= 0.0_rt) {
            state.dpdT = state.rho * eos_rp::eos_la * state.dedT;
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
            const amrex::Real e_cold = autodiff::val(tillotson::cold_energy(state.rho));
            state.T = amrex::max(EOSData::mintemp, (state.e - e_cold) / state.cv);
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
