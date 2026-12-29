#ifndef TILLOTSON_COLD_CURVE_H
#define TILLOTSON_COLD_CURVE_H

#include <AMReX.H>
#include <AMReX_Algorithm.H>
#include <AMReX_Print.H>
#include <extern_parameters.H>
#include <cmath>

namespace tillotson {
using amrex::Real;

// Tabulate G = E/x^2, where E = e_cold/e_0 and x = rho/rho_0 - 1.
// Factoring out the double zero preserves relative accuracy near x = 0.
struct Node {
    Real g;
    Real dg;
};

constexpr int max_intervals = 1024;
inline AMREX_GPU_MANAGED Node nodes[max_intervals+1];
inline AMREX_GPU_MANAGED int intervals;
inline AMREX_GPU_MANAGED Real dx;

struct ColdState {
    Real e;
    Real dedr;
};

AMREX_GPU_HOST_DEVICE AMREX_INLINE
ColdState cold_curve (Real rho)
{
    using namespace eos_rp;
    if (rho <= eos_rho_0 || intervals == 0) {
        return {0.0_rt, 0.0_rt};
    }

    const Real x = (rho - eos_rho_0) / eos_rho_0;
    const Real end = intervals * dx;
    if (x > end) {
        // Tangent continuation preserves energy and slope at the join.
        // Beyond the table it is no longer a solution of the cold ODE.
        const auto last = nodes[intervals];
        const Real E = end * end * last.g;
        const Real slope = end * (2.0_rt * last.g + end * last.dg);
        return {eos_e_0 * (E + (x-end) * slope), eos_e_0 * slope / eos_rho_0};
    }
    const int i = amrex::min(static_cast<int>(x / dx), intervals - 1);
    const Real t = (x - i * dx) / dx;

    // Hermite interpolation with slopes in units of the grid spacing.
    const Real delta = nodes[i+1].g - nodes[i].g;
    const Real a = dx * nodes[i].dg;
    const Real b = 3.0_rt * delta - 2.0_rt * a - dx * nodes[i+1].dg;
    const Real c = a + dx * nodes[i+1].dg - 2.0_rt * delta;
    const Real g = nodes[i].g + t * (a + t * (b + t * c));
    const Real dg = (a + t * (2.0_rt * b + 3.0_rt * t * c)) / dx;

    return {eos_e_0 * x * x * g, eos_e_0 * x * (2.0_rt * g + x * dg) / eos_rho_0};
}

// Integrate de_cold/drho = P/rho^2 using the unfloored compressed law.
// Only initialization uses the integrator.
inline void init_cold_curve ()
{
    using namespace eos_rp;
    const eos_param_t defaults{};
    auto positive = [] (Real v) { return std::isfinite(v) && v > 0; };
    auto nonnegative = [] (Real v) { return std::isfinite(v) && v >= 0; };
    if (!(positive(eos_rho_0) && positive(eos_e_0) && positive(eos_c_v) &&
          positive(eos_A) && nonnegative(eos_B) && positive(eos_la) && nonnegative(eos_lb) &&
          nonnegative(eos_alpha) && nonnegative(eos_beta) && positive(eos_e_s) &&
          positive(eos_e_s_prime) && eos_e_s_prime > eos_e_s)) {
        // Invalid material data have no physical extrapolation. Avoid mixing
        // coefficients from different materials to repair a singular law.
        amrex::Print() << "WARNING: invalid Tillotson material. Using granite defaults.\n";
        eos_rho_0 = defaults.eos_rho_0;
        eos_e_0 = defaults.eos_e_0;
        eos_c_v = defaults.eos_c_v;
        eos_A = defaults.eos_A;
        eos_B = defaults.eos_B;
        eos_la = defaults.eos_la;
        eos_lb = defaults.eos_lb;
        eos_alpha = defaults.eos_alpha;
        eos_beta = defaults.eos_beta;
        eos_e_s = defaults.eos_e_s;
        eos_e_s_prime = defaults.eos_e_s_prime;
    }
    if (!positive(tillotson_cold_curve_max_eta - 1.0_rt) ||
        !positive(tillotson_cold_curve_rtol) || !positive(tillotson_cold_curve_temp_atol)) {
        amrex::Print() << "WARNING: invalid Tillotson table controls. Using defaults.\n";
        tillotson_cold_curve_max_eta = defaults.tillotson_cold_curve_max_eta;
        tillotson_cold_curve_rtol = defaults.tillotson_cold_curve_rtol;
        tillotson_cold_curve_temp_atol = defaults.tillotson_cold_curve_temp_atol;
    }

    const Real C = eos_A / (eos_rho_0 * eos_e_0);
    const Real D = eos_B / (eos_rho_0 * eos_e_0);
    auto slope = [=] (Real x, Real E) {
        const Real eta = 1.0_rt + x;
        return (eos_la + eos_lb / (1.0_rt + E / (eta * eta))) * E / eta
             + x * (C + D * x) / (eta * eta);
    };

    nodes[0] = {C / 2.0_rt, ((eos_la + eos_lb) * C / 2.0_rt + D - 2.0_rt * C) / 3.0_rt};

    for (intervals = 64; intervals <= max_intervals; intervals *= 2) {
        dx = (tillotson_cold_curve_max_eta - 1.0_rt) / intervals;

        // Build the table, then check energy and slope against a finer
        // integration at the quarter points and endpoints of each cell.
        bool accurate = true;
        for (int pass = 0; pass < 2; ++pass) {
            const int steps = pass == 0 ? 64 : 128;
            const Real h = dx / steps;
            Real E = 0.0_rt;
            for (int j = 1; j <= intervals * steps; ++j) {
                const Real x = j * h;
                const Real k1 = slope(x-h, E);
                const Real k2 = slope(x-h/2, E+h*k1/2);
                const Real k3 = slope(x-h/2, E+h*k2/2);
                const Real k4 = slope(x, E+h*k3);
                E += h * (k1 + 2*k2 + 2*k3 + k4) / 6;
                if (pass == 0 && j % steps == 0) {
                    const Node node{E / (x*x), (slope(x, E) - 2*E/x) / (x*x)};
                    if (!std::isfinite(node.g) || !std::isfinite(node.dg)) {
                        // No usable endpoint for extrapolation. Retain the
                        // thermal energy only, with no claim to accuracy.
                        intervals = 0;
                        amrex::Print() << "WARNING: nonfinite Tillotson table. Using zero cold energy.\n";
                        return;
                    }
                    nodes[j/steps] = node;
                } else if (pass == 1 && j % (steps/4) == 0) {
                    const auto approx = cold_curve(eos_rho_0 * (1.0_rt + x));
                    const Real energy = eos_e_0 * E;
                    const Real derivative = eos_e_0 * slope(x, E) / eos_rho_0;
                    const Real error = std::abs(approx.e - energy);
                    accurate = accurate && error <= tillotson_cold_curve_rtol * energy &&
                        error <= eos_c_v * tillotson_cold_curve_temp_atol &&
                        std::abs(approx.dedr - derivative) <= tillotson_cold_curve_rtol * derivative;
                }
            }
        }
        if (intervals == max_intervals && !accurate) {
            amrex::Print() << "WARNING: Tillotson cold curve missed tolerance. Keeping finest table.\n";
        }
        if (accurate || intervals == max_intervals) {
            amrex::Print() << "Tillotson cold curve: " << intervals << " intervals through rho/rho_0 = "
                           << tillotson_cold_curve_max_eta << "\n";
            return;
        }
    }
}
}
#endif
