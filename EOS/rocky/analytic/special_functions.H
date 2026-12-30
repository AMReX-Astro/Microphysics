#ifndef ROCKY_SPECIAL_FUNCTIONS_H
#define ROCKY_SPECIAL_FUNCTIONS_H

// Approximations from ANEI3 and ANDEBY. See license.txt.
#include <AMReX_REAL.H>
#include <cmath>

namespace rocky {

using amrex::Real;

// Evaluate E3 by recurrence from E1, reusing exp(-x) from the cold curve.
inline Real exponential_integral_e3(Real x, Real exp_minus_x)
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
inline void debye(Real x, Real& d3, Real& log_term, Real& d3_dlnT)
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

}
#endif
