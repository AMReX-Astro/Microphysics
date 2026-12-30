#ifndef ROCKY_SINGLE_PHASE_H
#define ROCKY_SINGLE_PHASE_H

#include "cold.H"
#include "thermal.H"
#include "ionization.H"

namespace rocky
{

AMREX_GPU_HOST_DEVICE inline free_energy_t ideal_gas(const material_t& m, Real rho, Real T, const molecule_t& mol)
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
AMREX_GPU_HOST_DEVICE inline free_energy_t quantum_weight(const lattice_t& lat, Real rho, Real T)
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

AMREX_GPU_HOST_DEVICE inline contributions_t nuclear_terms(const material_t& m, Real rho, Real T, Model model, bool solid)
{
    using C = contributions_t;
    contributions_t terms{};
    auto& a = terms.term;
    const bool reference = model == Model::upstream;
    const auto mol = dissociation(m, rho, T, reference);
    // ROCKY_PHYSICS_CHANGE ANEOS1 — the lattice must disappear in
    // dilute vapor. Keep the cohesive offset out of the gas derivatives.
    if (rho <= (reference ? m.dilute_limit : m.gas_density)) {
        a[C::cold].f = m.cohesive_energy;
        a[C::gas] = ideal_gas(m, rho, T, mol);
        if (reference && !solid) { a[C::fusion] = fusion(m, rho, T); }
        return terms;
    }
    const auto lat = lattice(m, rho);
    const Real ratio = std::pow(rho, 1.0 / 3) / lat.theta;
    const Real psi = m.thermal_scale * T * (ratio * ratio) * mol.Z;
    a[C::cold] = cold_energy(m, rho, reference);
    if (reference && psi > 1.e5 && T >= lat.theta * 1.e-5) {
        a[C::gas] = ideal_gas(m, rho, T, mol);
    } else {
        a[C::lattice] = vibrations(m, rho, T, lat, reference);
        const auto transition = crossover(m, rho, T, lat, mol, psi);
        a[C::crossover] = reference ? transition : quantum_weight(lat, rho, T) * transition;
    }
    if (!solid) { a[C::fusion] = fusion(m, rho, T); }
    // Interpolate F in log density with a quintic whose first two
    // derivatives vanish at both endpoints. The product rule contributes
    // to the pressure and stiffness throughout the transition.
    if (!reference && rho < m.fit_density) {
        const Real width = std::log(m.fit_density / m.gas_density);
        const Real u = std::log(m.fit_density / rho) / width;
        const Real w = u * u * u * (10 + u * (6 * u - 15));
        const Real dw = -30 * u * u * (1 - u) * (1 - u) / width;
        const Real d2w = 60 * u * (1 - u) * (1 - 2 * u) / (width * width);
        const free_energy_t weight{w, dw / rho, 0, (d2w - dw) / (rho * rho), 0, 0};
        free_energy_t offset{};
        offset.f = m.cohesive_energy;
        a[C::cold] = a[C::cold] + weight * (offset + (-1 * a[C::cold]));
        const auto dense = free_energy_t{1,0,0,0,0,0} + (-1 * weight);
        a[C::lattice] = dense * a[C::lattice];
        a[C::crossover] = dense * a[C::crossover];
        a[C::fusion] = dense * a[C::fusion];
        a[C::gas] = weight * ideal_gas(m, rho, T, mol);
    }
    return terms;
}

AMREX_GPU_HOST_DEVICE inline free_energy_t nuclear_energy(const material_t& m, Real rho, Real T, Model model, bool solid)
{
    return nuclear_terms(m, rho, T, model, solid).total();
}

AMREX_GPU_HOST_DEVICE inline contributions_t single_terms(const material_t& m, Real rho, Real T, Model model, bool solid)
{
    auto terms = nuclear_terms(m, rho, T, model, solid);
    terms.term[contributions_t::electronic] = electronic(m, rho, T, model);
    return terms;
}

AMREX_GPU_HOST_DEVICE inline free_energy_t single_energy(const material_t& m, Real rho, Real T, Model model, bool solid)
{
    return single_terms(m, rho, T, model, solid).total();
}

} // namespace rocky
#endif
