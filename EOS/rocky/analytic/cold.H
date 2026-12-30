#ifndef ROCKY_COLD_H
#define ROCKY_COLD_H

#include "thermodynamics.H"
#include "special_functions.H"

namespace rocky
{

// ANEOS1 cold curve. At zero temperature the Helmholtz potential is the
// work integral of p/rho^2, with its zero at the uncompressed density.
inline free_energy_t expansion(const material_t& m, Real rho)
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

inline free_energy_t compression(const material_t& m, Real rho, bool reference)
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

} // namespace rocky
#endif
