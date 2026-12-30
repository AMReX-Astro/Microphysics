#ifndef ROCKY_SINGLE_PHASE_H
#define ROCKY_SINGLE_PHASE_H

#include "cold.H"
#include "thermal.H"
#include "ionization.H"

namespace rocky
{

inline free_energy_t ideal_gas(const material_t& m, Real rho, Real T, const molecule_t& mol)
{
    const Real R = erg_per_ev * m.atoms_per_gram;
    // The molecular partition function enters F through ln Z alone.
    // Its logarithmic derivatives alpha and beta enter the gradient.
    const Real phi = std::log(rho) - 1 + 1.5 * (std::log(mol.Z) - std::log(T / m.thermal_scale));
    const Real density_slope = 1 - mol.alpha;
    return {R * T * phi,
            R * T * density_slope / rho,
            R * (phi + 1.5 * (mol.beta - 1)),
            -R * T * (density_slope + mol.dalpha_dr) / (rho * rho),
            R * (density_slope - mol.dalpha_dT) / rho,
            1.5 * R * (mol.beta - 1 + mol.dbeta_dT) / T};
}

// ROCKY_PHYSICS_CHANGE ANEOS1 — in a cold solid the classical crossover
// contributes +O(T^1.5) to F, overwhelming the Debye -O(T^4) term and
// eventually making cv negative. Restore the Debye limit with a C2 weight
// that falls as (T/theta)^3. The onset is a modeling choice outside the
// ambient calibration points of both materials.
inline free_energy_t quantum_weight(const lattice_t& lat, Real rho, Real T)
{
    constexpr Real onset = 4.5;
    constexpr Real width = 3;
    const Real x = lat.theta / (width * T);
    if (x <= onset / width) { return {1, 0, 0, 0, 0, 0}; }
    const Real u = x - onset / width;
    const Real w = 1 / (1 + u * u * u);
    // First and second derivatives with respect to ln(T/theta).
    const Real d = 3 * x * u * u * w * w;
    const Real dd = 2 * d * d / w - 3 * x * u * (2 * x + u) * w * w;
    const Real g = lat.gamma;
    return {w, -g * d / rho, d / T,
            (g * g * dd + (g - rho * lat.dgamma_drho) * d) / (rho * rho),
            -g * dd / (rho * T), (dd - d) / (T * T)};
}

inline free_energy_t single_energy(const material_t& m, Real rho, Real T, Model model, bool solid)
{
    const bool reference = model == Model::upstream;
    const auto mol = dissociation(m, rho, T, reference);
    const auto lat = lattice(m, rho);
    const Real ratio = std::pow(rho, 1.0 / 3) / lat.theta;
    const Real psi = m.thermal_scale * T * (ratio * ratio) * mol.Z;
    free_energy_t energy{};
    // ROCKY_PHYSICS_CHANGE ANEOS1 — avoid switching abruptly to an ideal
    // gas at a fixed value of psi. The original branches need not agree in
    // value or slope, particularly when the lattice heat factor exceeds one.
    if (reference && rho <= m.dilute_limit) {
        energy = ideal_gas(m, rho, T, mol);
        energy.f += m.cohesive_energy;
    } else {
        energy = rho <= m.rho_cold ? expansion(m, rho) : compression(m, rho, reference);
        if (reference && psi > 1.e5 && T >= lat.theta * 1.e-5) {
            energy = energy + ideal_gas(m, rho, T, mol);
        } else {
            const auto transition = crossover(m, rho, T, lat, mol, psi);
            energy = energy + vibrations(m, rho, T, lat, reference);
            energy = energy + (reference ? transition : quantum_weight(lat, rho, T) * transition);
        }
    }
    if (!solid) {
        energy = energy + fusion(m, rho, T);
    }
    // ROCKY_PHYSICS_CHANGE ANEOS1 — the fitted molecular crossover can
    // give negative cv in cold, rarefied forsterite vapor. Continue F to
    // the dissociating ideal gas with the same dissociation and cohesive
    // energies. The transition is an extrapolation below the impact grid.
    // A quintic in log density matches both derivatives at each end.
    constexpr Real gas_density = 1.e-12;
    constexpr Real fit_density = 1.e-6;
    if (!reference && m.dissociation > 0 && rho < fit_density) {
        auto gas = ideal_gas(m, rho, T, mol);
        gas.f += m.cohesive_energy;
        const Real width = std::log(fit_density / gas_density);
        const Real u = std::min(1.0, std::log(fit_density / rho) / width);
        const Real w = u * u * u * (10 + u * (6 * u - 15));
        const Real dw = -30 * u * u * (1 - u) * (1 - u) / width;
        const Real d2w = 60 * u * (1 - u) * (1 - 2 * u) / (width * width);
        const free_energy_t weight{w, dw / rho, 0, (d2w - dw) / (rho * rho), 0, 0};
        energy = energy + weight * (gas + (-1 * energy));
    }
    return energy + electronic(m, rho, T, model);
}

} // namespace rocky
#endif
