#ifndef ROCKY_COLD_H
#define ROCKY_COLD_H

#include "thermodynamics.H"
#include "special_functions.H"
#include <limits>

namespace rocky
{

// ANEOS1 cold curve. At zero temperature the Helmholtz potential is the
// work integral of p/rho^2, with its zero at the uncompressed density.
AMREX_GPU_HOST_DEVICE inline free_energy_t expansion(const material_t& m, Real rho)
{
    const Real eta = rho / m.rho_cold;
    const Real a = m.repulsive_power;
    const Real b = m.attractive_power;
    const Real scale = m.tension_scale / m.rho_cold;
    Real f, p, dpdr;
    if (m.power_law) {
        const Real repulsion = std::pow(eta, a - 1);
        const Real attraction = std::pow(eta, b - 1);
        f = scale * ((repulsion - 1) / (a - 1) - (attraction - 1) / (b - 1));
        p = m.tension_scale * eta * (repulsion - attraction);
        dpdr = scale * (a * repulsion - b * attraction);
    } else {
        const Real root = std::pow(eta, 1.0 / 3);
        const Real strain = 1 - 1 / root;
        const Real repulsion = std::exp(a * strain);
        const Real attraction = std::exp(b * strain);
        f = 3 * scale * ((repulsion - 1) / a - (attraction - 1) / b);
        p = m.tension_scale * (repulsion - attraction) * (eta / root);
        dpdr = p / (rho * 1.5) + scale * (a * repulsion - b * attraction) / (3 * (eta / root));
    }
    return cold_potential(rho, f, p, dpdr);
}

AMREX_GPU_HOST_DEVICE inline free_energy_t compression(const material_t& m, Real rho, bool reference)
{
    const Real eta = rho / m.rho_cold;
    const Real x = std::pow(eta, 1.0 / 3);
    const Real x2 = eta / x;
    const Real u = m.screening / x;
    const Real screened = m.compression_scale * std::exp(-u);
    const Real a = m.compression_0;
    const Real b = m.compression_1;
    const Real c = m.compression_2;
    const Real p = eta * x2 * screened - (a + b * x + c * x2);
    const Real dpdr = (screened * x * (5 * x + m.screening) - (b / x + 2 * c) / x) / (3 * m.rho_cold);
    const auto primitive = [&](Real y, Real y2, Real ratio, Real arg) {
        const Real integral =
            reference ? exponential_integral_e3(arg, std::exp(-arg)) : accurate_e3(arg);
        return 3 * m.compression_scale * y2 * integral + (a + 1.5 * b * y + 3 * c * y2) / ratio;
    };
    // ROCKY_PHYSICS_CHANGE ANEI3 — the rational fit to the energy integral
    // need not differentiate to the fitted pressure. Integrate the screened
    // repulsion accurately and anchor it at the same zero as expansion.
    const Real origin = reference ? m.energy_origin : primitive(1, 1, 1, m.screening);
    const Real f = (primitive(x, x2, eta, u) - origin) / m.rho_cold;
    return cold_potential(rho, f, p, dpdr);
}

// Near the cold minimum, subtracting large primitives loses the
// quadratic strain energy and can even reverse the sign of pressure.
// Expand H = (1-y)^2 p in y = 1 - (rho_cold/rho)^(1/3), so that
// df/dy = 3 H / rho_cold. H(0) vanishes by the zero-pressure fit.
AMREX_GPU_HOST_DEVICE inline free_energy_t cold_series(const material_t& m, Real rho, Real relative_density)
{
    const Real y = -std::expm1(-std::log1p(relative_density) / 3);
    const Real a = m.repulsive_power;
    const Real b = m.attractive_power;
    const Real s = m.screening;
    const bool compressed = relative_density > 0;
    Real repulsion = compressed ? m.compression_scale * std::exp(-s) : m.tension_scale;
    Real attraction = m.tension_scale;
    Real previous = 0;
    Real integral = 0;
    Real H = 0;
    Real derivative = 0;
    Real power = 1;
    // For expansion |y| < 0.011. For compression y < 0.42 and
    // the coefficients grow only quadratically at large order.
    // Stop when even the differentiated term is negligible.
    for (int n = 1; n <= 64; ++n) {
        Real coefficient;
        if (compressed) {
            // Repulsion B = B(0) exp(s y)/(1-y)^3 satisfies
            // (1-y) B' = (s + 3 - s y) B. Attraction is quadratic.
            const Real next = ((s + 2 + n) * repulsion - s * previous) / n;
            previous = repulsion;
            repulsion = next;
            coefficient = next;
            if (n == 1) { coefficient += 2 * m.compression_0 + m.compression_1; }
            if (n == 2) { coefficient -= m.compression_0; }
        } else {
            // Binomial coefficients of (1-y)^(2-3a) or Taylor
            // coefficients of exp(a y), and likewise for b.
            repulsion *= (m.power_law ? 3 * a + n - 3 : a) / n;
            attraction *= (m.power_law ? 3 * b + n - 3 : b) / n;
            coefficient = repulsion - attraction;
        }
        const Real term = n * coefficient * power;
        derivative += term;
        power *= y;
        H += coefficient * power;
        integral += coefficient * power * y / (n + 1);
        if (n >= 8 && std::abs(term) <= std::numeric_limits<Real>::epsilon() * std::abs(derivative)) {
            break;
        }
    }
    const Real z = 1 - y;
    const Real dpdr = z * (z * derivative + 2 * H) / (3 * m.rho_cold);
    return cold_potential(rho, 3 * integral / m.rho_cold, H / (z * z), dpdr);
}

AMREX_GPU_HOST_DEVICE inline free_energy_t cold_energy(const material_t& m, Real rho, bool reference)
{
    const Real delta = (rho - m.rho_cold) / m.rho_cold;
    // Keep a single smooth work integral through the impact grid.
    // Subtracting the screened primitives also loses precision when
    // comparing nearby liquid and solid states on a common tangent.
    if (!reference && delta >= -0.03 && delta <= 4) {
        return cold_series(m, rho, delta);
    }
    return rho <= m.rho_cold ? expansion(m, rho) : compression(m, rho, reference);
}

} // namespace rocky
#endif
