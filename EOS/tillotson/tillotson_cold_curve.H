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
    if (rho <= eos_rho_0) {
        return {0.0_rt, 0.0_rt};
    }

    const Real x = (rho - eos_rho_0) / eos_rho_0;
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
    if (!(eos_rho_0 > 0 && eos_e_0 > 0 && eos_c_v > 0 &&
          eos_A > 0 && eos_B >= 0 && eos_la > 0 && eos_lb >= 0 &&
          eos_alpha >= 0 && eos_beta >= 0 && eos_e_s > 0 && eos_e_s_prime > eos_e_s &&
          tillotson_cold_curve_max_eta > 1 && tillotson_cold_curve_rtol > 0 &&
          tillotson_cold_curve_temp_atol > 0)) {
        amrex::Abort("Invalid Tillotson material parameters or cold curve limits");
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
                    nodes[j/steps] = {E / (x*x), (slope(x, E) - 2*E/x) / (x*x)};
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
        if (accurate) {
            amrex::Print() << "Tillotson cold curve: " << intervals << " intervals through rho/rho_0 = "
                           << tillotson_cold_curve_max_eta << "\n";
            return;
        }
    }
    amrex::Abort("Tillotson cold curve failed tolerance checks at maximum table size");
}
}
#endif
