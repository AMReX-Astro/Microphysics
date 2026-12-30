#ifndef ROCKY_THERMAL_H
#define ROCKY_THERMAL_H

#include "thermodynamics.H"
#include "special_functions.H"

namespace rocky
{

// gamma = d ln(theta) / d ln(rho) for the Debye temperature theta.
struct lattice_t {
    Real theta, gamma, dgamma_drho;
};

AMREX_GPU_HOST_DEVICE inline lattice_t lattice(const material_t& m, Real rho)
{
    if (rho <= m.rho_ref) {
        const Real linear = m.gamma_linear;
        const Real quadratic = rho * m.gamma_quadratic;
        const Real exponent = 1 + m.gamma_offset;
        const Real theta =
            -m.debye_scale * std::exp(rho * (linear + 0.5 * quadratic)) * std::pow(rho, exponent);
        return {theta, rho * (linear + quadratic) + exponent, linear + 2 * quadratic};
    }
    const Real x = m.rho_ref / rho;
    const Real strain = 1 - x;
    const Real theta = -m.debye_ref *
                       std::exp(m.gamma_ref * strain - 0.5 * m.gamma_limit * (3 - x * (4 - x))) *
                       std::pow(rho / m.rho_ref, m.gamma_limit);
    return {theta, x * m.gamma_ref + m.gamma_limit * strain * strain,
            x * (2 * m.gamma_limit * strain - m.gamma_ref) / rho};
}

// ANEOS1 diatomic partition function. alpha = -3/2 d ln Z / d ln rho,
// beta = d ln Z / d ln T. All their derivatives below are logarithmic
// in the independent variable, so the crossover can use them directly.
struct molecule_t {
    Real Z = 1;
    Real alpha{}, beta{}, dalpha_dr{}, dalpha_dT{}, dbeta_dT{};
};

AMREX_GPU_HOST_DEVICE inline molecule_t dissociation(const material_t& m, Real rho, Real T, bool reference)
{
    if (m.dissociation == 0) {
        return {};
    }
    const Real bond = m.bond_energy / T;
    const Real vibration = m.vibration_energy / T;
    const Real u = std::exp(-bond);
    const Real v = std::exp(-vibration);
    const Real factor = m.dissociation * std::sqrt(T) * (1 - v) / ((1 - u) * rho);
    const Real y = factor * u;
    // Positive root of w^2 = 2 y (1-w), rationalized for large y.
    Real w = 2 * std::sqrt(y) / (std::sqrt(y + 2) + std::sqrt(y));
    if (reference && y >= 100) {
        const Real z = 1 / y;
        w = 1 - (0.5 - (0.5 - (0.625 - (0.875 - z * 1.3125) * z) * z) * z) * z;
    } else if (reference) {
        w = std::sqrt(y) * (std::sqrt(y + 2) - std::sqrt(y));
    }
    // In the bound limit eliminate w using mass action before it underflows.
    const Real Z = bond > 100 && y < 1.e-30 ? std::pow(2 * factor * std::exp(1 - w), 1.0 / 3)
                                            : std::pow(w, 2.0 / 3) * std::exp((1 - w + bond) / 3);

    const auto curvature = [](Real x, Real decay) {
        return x * (decay - 1 + x) * decay / ((1 - decay) * (1 - decay));
    };
    const Real slope = 0.5 + bond + bond * u / (1 - u) - vibration * v / (1 - v);
    const Real second = -bond + curvature(bond, u) - curvature(vibration, v);
    const Real response = w * (1 - w) / (2 - w);
    return {Z,
            (1 - w) / 2,
            ((1 - w) * slope - bond) / 3,
            response / 2,
            -response * slope / 2,
            ((1 - w) * second - response * slope * slope + bond) / 3};
}

AMREX_GPU_HOST_DEVICE inline free_energy_t vibrations(const material_t& m, Real rho, Real T, const lattice_t& lat,
                                bool reference)
{
    const Real x = lat.theta / T;
    Real D, log_term, dD;
    if (reference) {
        debye(x, D, log_term, dD);
    } else {
        D = debye_integral(x);
        // The occupation x/(exp(x)-1) vanishes in the cold limit.
        // Use only negative exponents so exp(x) cannot overflow.
        const Real decay = std::exp(-x);
        const Real denominator = -std::expm1(-x);
        log_term = x < 1 ? std::log(denominator) : std::log1p(-decay);
        dD = 3 * (D - x * decay / denominator);
    }
    const Real scale = erg_per_ev * m.atoms_per_gram * m.heat_factor;
    const Real f = scale * T * (3 * log_term - D);
    const Real s = scale * (4 * D - 3 * log_term);
    const Real cv = 3 * scale * (D + dD);
    const Real p = 3 * scale * rho * T * lat.gamma * D;
    const Real dpdr = p / rho + 3 * scale * T * (rho * lat.dgamma_drho * D - lat.gamma * lat.gamma * dD);
    return potential(rho, T, f, s, p, cv, dpdr, rho * lat.gamma * cv);
}

// The Stewart decks both use b = 1/2 in F = (3/2) R T log(1 + psi^b)/b.
// Differentiate ln(psi) so molecules and atoms share the same expression.
AMREX_GPU_HOST_DEVICE inline free_energy_t crossover(const material_t& m, Real rho, Real T, const lattice_t& lat,
                               const molecule_t& mol, Real psi)
{
    constexpr Real b = 0.5;
    const Real scale = 1.5 * erg_per_ev * m.atoms_per_gram;
    const Real root = std::sqrt(psi);
    const Real weight = root / (1 + root);
    const Real response = b / (1 + root);
    const Real u = (2.0 / 3) * (1 - mol.alpha) - 2 * lat.gamma;
    const Real v = 1 + mol.beta;
    const Real du_dr = -(2.0 / 3) * mol.dalpha_dr - 2 * rho * lat.dgamma_drho;
    const Real du_dT = -(2.0 / 3) * mol.dalpha_dT;
    const Real f = scale * T * std::log1p(root) / b;
    const Real s = -f / T - scale * weight * v;
    const Real cv = -scale * weight * (v + mol.dbeta_dT + response * v * v);
    const Real p = scale * T * rho * weight * u;
    const Real dpdr = scale * T * weight * (u + du_dr + response * u * u);
    const Real dpdT = scale * rho * weight * (u + du_dT + response * v * u);
    return potential(rho, T, f, s, p, cv, dpdr, dpdT);
}

// The liquid fit adds three power laws to the solid free energy.
// Only the first carries explicit temperature dependence.
AMREX_GPU_HOST_DEVICE inline free_energy_t fusion(const material_t& m, Real rho, Real T)
{
    const Real a = m.melt_sqrt * std::pow(rho, 0.3) * std::sqrt(T);
    const Real b = m.melt_low * std::pow(rho, 0.1);
    const Real c = m.melt_high * std::pow(rho, 0.2);
    return {a + b + c,
            (0.3 * a + 0.1 * b + 0.2 * c) / rho,
            a / (2 * T),
            (-0.21 * a - 0.09 * b - 0.16 * c) / (rho * rho),
            0.15 * a / (rho * T),
            -a / (4 * T * T)};
}
} // namespace rocky
#endif
