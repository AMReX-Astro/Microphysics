#ifndef ROCKY_SPECIAL_FUNCTIONS_H
#define ROCKY_SPECIAL_FUNCTIONS_H

// Approximations from ANEI3 and ANDEBY. See README.md.
#include <AMReX_REAL.H>
#include <AMReX_GpuQualifiers.H>
#include <array>
#include <cmath>

namespace rocky
{

using amrex::Real;

// The compression branch has 0 < x <= screening < 3.34 for both
// materials. Expand E3 directly, separating the x^2 log(x) term.
// The alternating tail after n=30 is below 1e-19 on this interval.
// Fixed work avoids a host-only exponential integral in the EOS.
AMREX_GPU_HOST_DEVICE inline Real accurate_e3(Real x)
{
    constexpr Real gamma = 0.5772156649015328606;
    constexpr auto coefficients = [] {
        std::array<Real, 31> c{};
        Real factorial = 2;
        for (int n = 3; n <= 30; ++n) {
            factorial *= n;
            c[n] = (n % 2 ? 1 : -1) / ((n - 2) * factorial);
        }
        return c;
    }();
    Real tail = coefficients[30];
    for (int n = 29; n >= 3; --n) {
        tail = coefficients[n] + x * tail;
    }
    return 0.5 + x * (-1 + x * (0.75 - 0.5 * (gamma + std::log(x)) + x * tail));
}

// Evaluate E3 by recurrence from E1, reusing exp(-x) from the cold curve.
AMREX_GPU_HOST_DEVICE inline Real exponential_integral_e3(Real x, Real exp_minus_x)
{
    Real e1 = 0;
    if (x <= 1) {
        constexpr Real coefficients[] = {0.99999193, -0.24991055, 0.05519968, -0.00976004, 0.00107857};
        e1 = -0.57721566 - std::log(x);
        Real power = 1;
        for (Real c : coefficients) {
            power *= x;
            e1 += power * c;
        }
    } else if (x < 100) {
        const Real numerator = (((x + 8.5733287) * x + 18.059017) * x + 8.6347609) * x + 0.26777373;
        const Real denominator = (((x + 9.5733223) * x + 25.632956) * x + 21.099653) * x + 3.9584969;
        e1 = exp_minus_x * (numerator / (x * denominator));
    }
    return 0.5 * (exp_minus_x - x * (exp_minus_x - x * e1));
}

// x = Debye temperature / T. Also return the logarithm in the vibrational
// free energy and the logarithmic temperature derivative of D3.
AMREX_GPU_HOST_DEVICE inline void debye(Real x, Real& d3, Real& log_term, Real& d3_dlnT)
{
    const Real exp_minus_x = std::exp(-x);
    if (x <= 0.1) {
        const Real x2 = x * x;
        d3 = 1 - 0.375 * x + x2 * (0.05 - x2 * 5.952380953e-4);
    } else if (x <= 7.25) {
        d3 = ((((x * 0.0946173 - 4.432582) * x + 85.07724) * x - 800.6087) * x + 3953.632) /
             ((((x + 15.121491) * x + 143.155337) * x + 682.0012) * x + 3953.632);
    } else {
        // Subtract the exponential tail from the integral to infinity.
        Real tail = 0;
        Real weight = 1;
        const int n = static_cast<int>(25 / x);
        for (int i = 1; i <= n; ++i) {
            weight *= exp_minus_x;
            const Real y = i * x;
            tail += weight * (y * (y * (y + 3) + 6) + 6) / (i * i * i * i);
        }
        d3 = (6.493939402 - tail) * 3 / (x * (x * x));
    }
    log_term = std::log(1 - exp_minus_x);
    d3_dlnT = 3 * (d3 - x * (exp_minus_x / (1 - exp_minus_x)));
}

// ROCKY_PHYSICS_CHANGE ANDEBY — resolve D3 and its temperature derivative
// from the same integral. Switching between low-order fits introduced jumps
// in F that contaminated differences near the switch temperatures.
AMREX_GPU_HOST_DEVICE inline Real debye_integral(Real x)
{
    if (x < 2) {
        // Bernoulli series, 3 B_n / ((n + 3) n!) for even n >= 2.
        constexpr Real coeff[] = {
            0.05,
            -0.0005952380952380953,
            1.1022927689594357e-05,
            -2.2546897546897547e-07,
            4.8177131510464845e-09,
            -1.0568380277374986e-10,
            2.3616240936502374e-12,
            -5.352126783667236e-14,
            1.2265802937539779e-15,
            -2.8367852589887764e-17,
            6.610803394032275e-19,
            -1.5504960762013913e-20,
            3.656593489271863e-22,
            -8.664694284229884e-24,
            2.061774956670621e-25,
        };
        Real polynomial = 0;
        for (int i = 14; i >= 0; --i) {
            polynomial = coeff[i] + x * x * polynomial;
        }
        return 1 - 0.375 * x + x * x * polynomial;
    }
    constexpr Real integral = 6.493939402266829; // pi^4 / 15
    const Real decay = std::exp(-x);
    Real weight = decay;
    Real tail = 0;
    for (int n = 1; n <= 32; ++n) {
        const Real y = n * x;
        const Real term = weight * (y * (y * (y + 3) + 6) + 6) / (n * n * n * n);
        tail += term;
        if (term < 1.e-16) {
            break;
        }
        weight *= decay;
    }
    return 3 * (integral - tail) / (x * x * x);
}

} // namespace rocky
#endif
