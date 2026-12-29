#ifndef ACTUAL_EOS_H
#define ACTUAL_EOS_H

// Tillotson EOS for strengthless materials. The pressure law
// uses the full specific energy. Temperature is estimated from the
// energy above the cold compression curve using a constant c_v.

#include <cmath>
#include <limits>
#include <numbers>
#include <string_view>
#include <type_traits>

#include <AMReX.H>
#include <AMReX_Algorithm.H>
#include <AMReX_Print.H>
#include <extern_parameters.H>
#include <network.H>
#include <eos_data.H>
#include <eos_type.H>
#include <microphysics_autodiff.H>

constexpr std::string_view eos_name = "tillotson";
constexpr bool EOS_NEEDS_INVERSION{};

namespace tillotson {

// Fit G = E/x^2, where E = e_cold/e_0 and x = rho/rho_0 - 1.
// Factoring out the double zero preserves relative accuracy near x = 0.
constexpr int degree = 12;
struct material_t {
    amrex::Real rho_0, e_0, e_s, e_s_prime;
    amrex::Real la, lb, A, B, alpha, beta, c_v;
    amrex::Real chebyshev_coeff[degree + 1]{};
    amrex::Real map_shift{}, map_scale{}, xmax{}, end_energy{}, end_slope{};
};

enum material_id { granite, iron, basalt, olivine, ice, water, count };
inline AMREX_GPU_MANAGED material_t materials[count];
inline AMREX_GPU_MANAGED int material_index[NumSpec];

AMREX_GPU_HOST_DEVICE AMREX_INLINE
autodiff::dual cold_fit (const material_t& mat, const autodiff::dual& x)
{
    // Map [0, mat.xmax] to [-1, 1], resolving weak compression more finely.
    const autodiff::dual z = 2.0_rt * mat.map_scale * x / (x + mat.map_shift) - 1.0_rt;

    // Clenshaw recurrence for the Chebyshev series.
    autodiff::dual b1 = 0.0_rt;
    autodiff::dual b2 = 0.0_rt;
    for (int k = degree; k > 0; --k) {
        const autodiff::dual b = 2.0_rt * z * b1 - b2 + mat.chebyshev_coeff[k];
        b2 = b1;
        b1 = b;
    }
    return x * x * (z * b1 - b2 + mat.chebyshev_coeff[0]);
}

AMREX_INLINE
void init_cold_curve (material_t& mat)
{
    // Integrate de_cold/drho = P/rho^2 using the unfloored compressed
    // pressure in actual_eos(), expressed here in terms of x and E.
    const amrex::Real C = mat.A / (mat.rho_0 * mat.e_0);
    const amrex::Real D = mat.B / (mat.rho_0 * mat.e_0);
    auto slope = [&] (amrex::Real x, amrex::Real E) {
        const amrex::Real eta = 1.0_rt + x;
        return (mat.la + mat.lb / (1.0_rt + E / (eta * eta))) * E / eta
             + x * (C + D * x) / (eta * eta);
    };

    mat.xmax = eos_rp::eos_cold_curve_max_eta - 1.0_rt;
    mat.map_shift = std::sqrt(eos_rp::eos_cold_curve_max_eta);
    mat.map_scale = (mat.xmax + mat.map_shift) / mat.xmax;

    // Visit the Chebyshev roots in increasing density order so a single
    // integration supplies all the samples for the cosine transform.
    constexpr int n = degree + 1;
    constexpr int steps = 128;
    constexpr amrex::Real pi = std::numbers::pi_v<amrex::Real>;
    amrex::Real x = 0.0_rt;
    amrex::Real E = 0.0_rt;
    for (auto& c : mat.chebyshev_coeff) {
        c = 0.0_rt;
    }
    for (int j = n-1; j >= 0; --j) {
        const amrex::Real theta = pi * (j + 0.5_rt) / n;
        const amrex::Real t = 0.5_rt * (1.0_rt + std::cos(theta));
        const amrex::Real target = mat.map_shift * t / (mat.map_scale - t);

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
            mat.chebyshev_coeff[k] += 2.0_rt * g * std::cos(k * theta) / n;
        }
    }
    mat.chebyshev_coeff[0] *= 0.5_rt;

    // Match the extrapolation to the fitted curve in both value and slope.
    autodiff::dual end = mat.xmax;
    autodiff::seed(end);
    const autodiff::dual energy = cold_fit(mat, end);
    mat.end_energy = autodiff::val(energy);
    mat.end_slope = autodiff::derivative(energy);
    if (!std::isfinite(mat.end_energy) || !std::isfinite(mat.end_slope)) {
        amrex::Print() << "WARNING: nonfinite Tillotson fit. Using zero cold energy.\n";
        mat.xmax = 0.0_rt;
    }
}

// Differentiate the cold energy with respect to density.
AMREX_GPU_HOST_DEVICE AMREX_INLINE
autodiff::dual cold_energy (const material_t& mat, amrex::Real density)
{
    if (density <= mat.rho_0 || mat.xmax == 0.0_rt) {
        return 0.0_rt;
    }

    autodiff::dual rho = density;
    autodiff::seed(rho);
    const autodiff::dual x = (rho - mat.rho_0) / mat.rho_0;
    if (x > mat.xmax) {
        // The endpoint tangent no longer follows the cold isentrope.
        return mat.e_0 * (mat.end_energy + (x - mat.xmax) * mat.end_slope);
    }
    return mat.e_0 * cold_fit(mat, x);
}

// Join the positive pressure law to a tensile tail with continuous
// first derivatives. At p = width both the value and slope match, even
// when width varies with density and energy. No smoothing in compression.
using pressure_t = autodiff::dual_array<1, 2>;

AMREX_GPU_HOST_DEVICE AMREX_INLINE
pressure_t positive_pressure (const pressure_t& offset, const pressure_t& thermal)
{
    // Numerical regularization, not a material property. Scaling with
    // thermal pressure lets the tail vanish in the dilute limit.
    const pressure_t width = eos_rp::eos_pressure_smoothing * thermal;
    pressure_t p = offset + thermal;
    if (p < width && width > 0.0_rt) {
        p = width * (width / (2.0_rt * width - p));
    }
    if (p <= EOSData::minp) {
        p = EOSData::minp;
    }
    return p;
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
auto pressure (const material_t& mat, amrex::Real rho, amrex::Real energy)
{
    using number_t = pressure_t;
    // Pressure uses independent rho and e, even on the cold curve.
    number_t density = rho;
    number_t e = energy;
    autodiff::seed_array(density, e);

    const number_t eta = density / mat.rho_0;
    const number_t mu = (density - mat.rho_0) / mat.rho_0;
    const number_t scale = mat.e_0 * eta * eta;
    const number_t inv_omega = scale / (scale + e);

    // Compressed branch. Discard the unphysical positive cold pressure
    // that reappears at very low density for B > A.
    number_t offset = mu * ((mat.A - mat.B) + mat.B * eta);
    if (eta < 1.0_rt && offset > 0.0_rt) {
        offset = 0.0_rt;
    }
    number_t p = positive_pressure(offset, density * e * (mat.la + mat.lb * inv_omega));

    if (eta < 1.0_rt && e >= mat.e_s) {
        // Expanded branch
        const number_t z = -mu / eta;
        const number_t damp = admath::exp(-mat.beta * z * z);
        const number_t h = damp * admath::exp(-mat.alpha * z);
        const number_t expanded = positive_pressure(mat.A * mu * h,
            density * e * (mat.la + mat.lb * damp * inv_omega));

        if (e <= mat.e_s_prime) {
            const number_t w = (e - mat.e_s) / (mat.e_s_prime - mat.e_s);
            p = EOSData::minp + (1.0_rt - w) * (p - EOSData::minp) + w * (expanded - EOSData::minp);
        } else {
            p = expanded;
        }
    }

    return p;
}

struct component_t {
    int id;
    amrex::Real x, v, rho, p;
    amrex::Real ec, dec;       // cold energy and its derivative w.r.t. ln(rho)
    amrex::Real bulk, dpdT;    // isothermal bulk modulus and thermal pressure slope
    amrex::Real dv_over_v;
};

// Redistribute volume to equalize pressure. Return the new sum so that
// roundoff in the volume constraint can be removed on the next iteration.
AMREX_GPU_HOST_DEVICE AMREX_INLINE
amrex::Real update_volumes (component_t* part, int nactive, amrex::Real pressure_eq,
                            amrex::Real dpdT, amrex::Real dT)
{
    using amrex::Real;
    // Limit each Newton step to at most a halving of any volume.
    Real damping = 1.0_rt;
    for (int i = 0; i < nactive; ++i) {
        auto& c = part[i];
        c.dv_over_v = (c.p - pressure_eq + (c.dpdT - dpdT) * dT) / c.bulk;
        if (c.dv_over_v < -0.5_rt) {
            damping = amrex::min(damping, -0.5_rt / c.dv_over_v);
        }
    }
    Real volume = 0.0_rt;
    for (int i = 0; i < nactive; ++i) {
        auto& c = part[i];
        c.v *= 1.0_rt + damping * c.dv_over_v;
        volume += c.v;
    }
    return volume;
}

// Equal pressure and auxiliary temperature, additive specific volumes.
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void mixture (eos_input_t input, T& state, const amrex::Real (&x)[count])
{
    using amrex::Real;
    constexpr int max_iter = 32;
    constexpr Real roundoff = 32 * std::numeric_limits<Real>::epsilon();
    constexpr Real tol = amrex::max(1.e-10_rt, roundoff);

    // Start at equal compression rho_i / rho_0,i. Only carry the materials
    // present in this cell through the pressure iteration.
    component_t part[count];
    int nactive = 0;
    Real volume = 0.0_rt;
    Real cv = 0.0_rt;
    for (int i = 0; i < count; ++i) {
        if (x[i] == 0) { continue; }
        auto& c = part[nactive++];
        c.id = i;
        c.x = x[i];
        c.v = c.x / materials[i].rho_0;
        volume += c.v;
        cv += c.x * materials[i].c_v;
    }

    for (int iter = 0; ; ++iter) {
        // Normalize the volume fractions and recover the common temperature
        // from e = sum(X_i e_cold,i) + cv T.
        Real cold = 0.0_rt;
        for (int i = 0; i < nactive; ++i) {
            auto& c = part[i];
            c.v /= volume;
            c.rho = state.rho * c.x / c.v;
            const auto energy = cold_energy(materials[c.id], c.rho);
            c.ec = autodiff::val(energy);
            c.dec = c.rho * autodiff::derivative(energy);
            cold += c.x * c.ec;
        }
        if (input == eos_input_re) {
            state.T = amrex::max(EOSData::mintemp, (state.e - cold) / cv);
        }

        // At fixed bulk density, dP_i = (dP_i/dT) dT - K_i dv_i/v_i.
        // Enforce sum(dv_i) = 0 by weighting with the volume compliance.
        Real compliance = 0.0_rt;
        Real pressure_eq = 0.0_rt;
        Real dpdT = 0.0_rt;
        bool stable = true;
        for (int i = 0; i < nactive; ++i) {
            auto& c = part[i];
            const auto& mat = materials[c.id];
            const auto p = pressure(mat, c.rho, c.ec + mat.c_v * state.T);
            c.p = autodiff::val(p);
            c.dpdT = mat.c_v * p.grad(2);
            c.bulk = c.rho * p.grad(1) + c.dec * p.grad(2);
            if (c.bulk <= 0) {
                // A pressure plateau has no unique volume split.
                stable = false;
                c.bulk = amrex::max(mat.A, 1.0_rt);
            }
            const Real w = c.v / c.bulk;
            compliance += w;
            pressure_eq += w * c.p;
            dpdT += w * c.dpdT;
        }
        pressure_eq /= compliance;
        dpdT /= compliance;

        // Account for the change in compression energy as volumes adjust.
        Real dedp = 0.0_rt;
        Real dedT = cv;
        Real residual = 0.0_rt;
        bool balanced = true;
        for (int i = 0; i < nactive; ++i) {
            const auto& c = part[i];
            // Test each material against its own pressure resolution.
            // A dilute component can resolve pressures far below the
            // cancellation error in a stiff condensed component.
            if (std::abs(c.p - pressure_eq) > tol * std::abs(pressure_eq) + roundoff * c.bulk) {
                balanced = false;
            }
            const Real w = c.x * c.dec / c.bulk;
            dedp += w;
            dedT += w * (dpdT - c.dpdT);
            residual += w * (c.p - pressure_eq);
        }

        if (!balanced && iter < max_iter && dedT > 0) {
            const Real dT = input == eos_input_re && state.T > EOSData::mintemp ? residual / dedT : 0.0_rt;
            volume = update_volumes(part, nactive, pressure_eq, dpdT, dT);
            continue;
        }

        state.e = cold + cv * state.T;
        Real dpdr = 0.0_rt;
        if (balanced && stable && pressure_eq > EOSData::minp && dedT > 0) {
            dpdr = 1.0_rt / (state.rho * compliance);
            state.dedr = dedp * dpdr;
            state.dedT = dedT;
        } else {
            // Freeze the volume split on failed solves.
            pressure_eq = 0.0_rt;
            dpdT = 0.0_rt;
            state.dedr = 0.0_rt;
            state.dedT = cv;
            for (int i = 0; i < nactive; ++i) {
                const auto& c = part[i];
                state.dedr += c.x * c.dec / state.rho;
                pressure_eq += c.v * c.p;
                if (c.p > EOSData::minp) {
                    dpdr += c.v * c.bulk / state.rho;
                    dpdT += c.v * c.dpdT;
                }
            }
        }
        if constexpr (has_pressure<T>) {
            state.p = amrex::max(pressure_eq, EOSData::minp);
            state.dpdr = dpdr;
            state.dpdT = dpdT;
            state.dpde = dpdT / state.dedT;
            state.dpdr_e = dpdr - state.dpde * state.dedr;
        }
        return;
    }
}

} // namespace tillotson


AMREX_INLINE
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
    check(eos_rp::eos_pressure_smoothing, defaults.eos_pressure_smoothing,
          eos_rp::eos_pressure_smoothing > 0 && eos_rp::eos_pressure_smoothing <= 1,
          "pressure smoothing fraction");
    check(eos_rp::eos_cold_curve_max_eta, defaults.eos_cold_curve_max_eta,
          eos_rp::eos_cold_curve_max_eta > 1, "maximum compression");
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

    // Unrecognized species use the runtime material (granite by default).
    using namespace tillotson;
    for (int n = 0; n < NumSpec; ++n) {
        material_index[n] = granite;
    }

    auto add_material = [limit] (material_id id, const char* name, const material_t& mat) {
        const int n = network_spec_index(name);
        if (n >= 0) {
            material_index[n] = id;
        }
        materials[id] = mat;
        init_cold_curve(materials[id]);
        EOSData::maxtemp = amrex::min(EOSData::maxtemp, limit / mat.c_v);
    };

    add_material(granite, "granite", {
        eos_rp::eos_rho_0, eos_rp::eos_e_0, eos_rp::eos_e_s, eos_rp::eos_e_s_prime,
        eos_rp::eos_la, eos_rp::eos_lb, eos_rp::eos_A, eos_rp::eos_B,
        eos_rp::eos_alpha, eos_rp::eos_beta, eos_rp::eos_c_v
    });

    // CGS coefficients from https://academic.oup.com/view-large/63736136
    // rho0, e0, es, es_prime, a, b, A, B, alpha, beta, cv.
    // Only granite and iron have tabulated cv here. The remaining heat
    // capacities are approximate auxiliary temperature scales.
    add_material(iron, "iron", {
        7.86_rt, 9.5e10_rt, 1.42e10_rt, 8.45e10_rt, 0.5_rt, 1.5_rt,
        1.28e12_rt, 1.05e12_rt, 5.0_rt, 5.0_rt, 4.49e6_rt
    });
    add_material(basalt, "basalt", {
        2.7_rt, 4.87e12_rt, 4.72e10_rt, 1.82e11_rt, 0.5_rt, 1.5_rt,
        2.67e11_rt, 2.67e11_rt, 5.0_rt, 5.0_rt, 8.4e6_rt
    });
    add_material(olivine, "olivine", {
        3.5_rt, 5.5e12_rt, 4.5e10_rt, 1.5e11_rt, 0.5_rt, 1.4_rt,
        1.31e12_rt, 4.9e11_rt, 5.0_rt, 5.0_rt, 8.0e6_rt
    });
    add_material(ice, "ice", {
        0.917_rt, 1.e11_rt, 7.73e9_rt, 3.04e10_rt, 0.3_rt, 0.1_rt,
        9.47e10_rt, 9.47e10_rt, 10.0_rt, 5.0_rt, 2.1e7_rt
    });
    add_material(water, "water", {
        1.0_rt, 2.e10_rt, 4.e9_rt, 2.e10_rt, 0.5_rt, 0.9_rt,
        2.e11_rt, 1.e11_rt, 5.0_rt, 5.0_rt, 4.18e7_rt
    });
}


template <typename I>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool is_input_valid (I input)
{
    static_assert(std::is_same_v<I, eos_input_t>, "input must be an eos_input_t");

    return input == eos_input_rt || input == eos_input_re;
}


template <typename I, typename T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void actual_eos (I input, T& state)
{
    static_assert(std::is_same_v<I, eos_input_t>, "input must be an eos_input_t");

    if (!is_input_valid(input)) {
        return;
    }

    using amrex::Real;
    Real x[tillotson::count]{};
    Real sum = 0.0_rt;
    // Ignore trace abundances and combine species sharing a material.
    int single = tillotson::granite;
    int nactive = 0;
    for (int n = 0; n < NumSpec; ++n) {
        const int i = tillotson::material_index[n];
        const Real fraction = amrex::Clamp(state.xn[n], 0.0_rt, 1.0_rt);
        if (fraction > 1.e-14_rt) {
            if (x[i] == 0) {
                single = i;
                ++nactive;
            }
            x[i] += fraction;
            sum += fraction;
        }
    }
    if (nactive <= 1) {
        const auto& mat = tillotson::materials[single];
        const auto cold = tillotson::cold_energy(mat, state.rho);
        const Real ec = autodiff::val(cold);
        state.dedr = autodiff::derivative(cold);
        state.dedT = mat.c_v;
        if (input == eos_input_rt) {
            state.e = ec + state.dedT * state.T;
        } else {
            state.T = amrex::max(EOSData::mintemp, (state.e - ec) / state.dedT);
            state.e = amrex::max(state.e, ec + state.dedT * EOSData::mintemp);
        }
        if constexpr (has_pressure<T>) {
            const auto p = tillotson::pressure(mat, state.rho, state.e);
            state.p = autodiff::val(p);
            state.dpdr_e = p.grad(1);
            state.dpde = p.grad(2);
            state.dpdr = state.dpdr_e + state.dpde * state.dedr;
            state.dpdT = state.dpde * state.dedT;
        }
    } else {
        for (auto& fraction : x) { fraction /= sum; }
        tillotson::mixture(input, state, x);
    }
    state.cv = state.dedT;

    if constexpr (has_pressure<T>) {
        const amrex::Real p_over_rho = state.p / state.rho;
        const amrex::Real work = p_over_rho / state.rho;
        if constexpr (has_enthalpy<T>) {
            state.h = state.e + p_over_rho;
            state.dhdr = state.dedr + state.dpdr / state.rho - work;
            state.dhdT = state.dedT + state.dpdT / state.rho;
        }

        // The approximate temperature model need not satisfy the Maxwell
        // relation rho^2 dedr = p - T dpdT. Compute cs and cp directly
        // from adiabatic work de/drho = p/rho^2 and h = e + p/rho.
        const amrex::Real adiabatic = state.dpdr_e + work * state.dpde;
        // A nonpositive stiffness has no physical acoustic speed. Keep
        // the numerical floor consistent with gamma_1 for the hydro solver.
        const bool stable = std::isfinite(adiabatic) && adiabatic >= 0.0_rt;
        const amrex::Real cs2 = amrex::max(stable ? adiabatic : 0.0_rt, EOSData::minp / state.rho);
        state.cs = std::sqrt(cs2);

        // The pressure floor can underflow in single precision. Select
        // both operands before dividing to avoid a speculative 0/0.
        const amrex::Real denom = p_over_rho > 0.0_rt ? p_over_rho : 1.0_rt;
        state.gam1 = (p_over_rho > 0.0_rt ? cs2 : 1.0_rt) / denom;

        // cp = (dh/dT)_p. Use cv as a fallback where the isotherm
        // has no locally stable pressure inversion.
        state.cp = state.cv;
        if (state.dpdr > 0.0_rt) {
            state.cp += (work - state.dedr) * state.dpdT / state.dpdr;
        }
    }

    // Material labels do not depend on the nuclear A or Z.
    if constexpr (has_dpdA<T>) {
        state.dpdA = 0.0_rt;
    }
    if constexpr (has_dpdZ<T>) {
        state.dpdZ = 0.0_rt;
    }
    if constexpr (has_dedA<T>) {
        state.dedA = 0.0_rt;
    }
    if constexpr (has_dedZ<T>) {
        state.dedZ = 0.0_rt;
    }

    // The approximate temperature model has no entropy closure.
    if constexpr (has_entropy<T>) {
        state.s = 0.0_rt;
        state.dsdT = 0.0_rt;
        state.dsdr = 0.0_rt;
    }
    if constexpr (has_gibbs<T>) {
        state.g = state.h - state.T * state.s;
    }
}

AMREX_INLINE
void actual_eos_finalize ()
{
}

#endif
