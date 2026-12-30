#ifndef ROCKY_IONIZATION_H
#define ROCKY_IONIZATION_H

#include "thermodynamics.H"
#include <algorithm>
#include <array>
#include <limits>

namespace rocky
{

struct charge_terms_t {
    Real energy, entropy, cv;
};

// ROCKY_PHYSICS_CHANGE ANION2 — charge-state free energy.
// The electron translation term alone omits the entropy of partially
// occupied charge states. Require stationarity of F at the charge q
// returned by the existing solver. With temperature in eV this gives
// U'(q) - T H'(q) = L, where L = T log(A / mean_charge).
// Keep the charge law (hence pressure) fixed. Add the missing terms to
// energy, entropy and heat capacity together, including during phase setup.
AMREX_GPU_HOST_DEVICE inline charge_terms_t charge_correction(Real q, int nuclear_charge, const Real* levels, Real L,
                                        Real dq_dT)
{
    const Real x = std::min(q, nuclear_charge - q);
    if (x <= 0.5) {
        // At either endpoint the charge law is a two-state population.
        // The existing linear ionization energy is already correct here.
        if (x > 0) {
            return {0, -x * std::log(x) - (1 - x) * std::log1p(-x), 0};
        }
        return {};
    }

    // Between half-integers L is linear in q with no explicit T dependence.
    // H is constant by stationarity and matches the endpoint value log(2).
    // Integrating L rounds the piecewise-linear U near each integer charge.
    const int j = static_cast<int>(q + 0.5);
    const Real gap = levels[j] - levels[j - 1];
    const Real distance = 0.5 - std::abs(q - j);
    return {0.5 * gap * distance * distance, std::log(2.0), (L - levels[static_cast<int>(q)]) * dq_dT};
}

// ANION2 solves z = sum_i X_i q_i(z), where X is the number fraction.
// Store the charge response at fixed mean charge separately from dq/dz.
struct charge_state_t {
    int Z;
    const Real* levels;
    Real first, last;
    Real sqrt_first;
    Real dq_dz, dq_dT;

    AMREX_GPU_HOST_DEVICE
    Real solve(Real z, Real L, Real T, bool reference)
    {
        // q = K / (K + z). Divide numerator and denominator by
        // sqrt(K) when K itself may underflow but q is representable.
        Real neutral_end;
        if (reference) {
            neutral_end = first / (first + z);
        } else if (sqrt_first < z) {
            const Real ratio = (sqrt_first / z) * sqrt_first;
            neutral_end = ratio / (1 + ratio);
        } else {
            neutral_end = sqrt_first / (sqrt_first + z / sqrt_first);
        }
        if (neutral_end <= 0.5) {
            if (neutral_end == 0 || (reference && neutral_end < 1.e-12)) {
                dq_dz = 0;
                dq_dT = 0;
                return 0;
            }
            dq_dz = reference ? -(neutral_end * neutral_end) / first
                              : -neutral_end * (1 - neutral_end) / z;
            dq_dT = -z * dq_dz * ((levels[0] / T + 1.5) / T);
            return neutral_end;
        }

        const Real stripped_end = Z - z / (z + last);
        if (stripped_end >= Z - 0.5) {
            dq_dz = -last / ((last + z) * (last + z));
            dq_dT = -z * dq_dz * ((levels[Z - 1] / T + 1.5) / T);
            return stripped_end;
        }

        // In the interior interpolate between the half-integer charges
        // whose ionization thresholds bracket the electron potential L.
        // The last level is the upper endpoint even if L rounds past it.
        const auto upper = std::lower_bound(levels + 1, levels + Z - 1, L);
        const int j = static_cast<int>(upper - levels);
        const Real slope = 1 / (levels[j] - levels[j - 1]);
        dq_dz = -T * slope / z;
        dq_dT = (L / T + 1.5) * slope;
        return (levels[j] * (j - 0.5) - levels[j - 1] * (j + 0.5) + L) * slope;
    }
};

AMREX_GPU_HOST_DEVICE inline free_energy_t electronic(const material_t& m, Real rho, Real T, Model model)
{
    const bool reference = model == Model::upstream;
    if (reference && T <= 0.07) {
        return {};
    }
    const Real invT = 1 / T;
    const Real A = T * std::sqrt(T) * 6.e21 / (rho * m.atoms_per_gram);
    const auto count = m.species.size();
    constexpr auto max_species = std::max(std::size(data::core), std::size(data::mantle));
    std::array<charge_state_t, max_species> ions{};
    std::array<Real, max_species> charge{};
    if (count > max_species) {
        fail<std::invalid_argument>("too many rocky elements");
    }
    Real estimate = 0;
    const Real sqrt_A = std::sqrt(A);
    for (std::size_t i = 0; i < count; ++i) {
        auto& ion = ions[i];
        ion.Z = static_cast<int>(m.species[i].ionization.size());
        ion.levels = m.species[i].ionization.data();
        const Real x = m.species[i].number_fraction;
        if (reference) {
            ion.first = A * std::exp(-std::min(705.0, invT * ion.levels[0]));
            ion.last = A * std::exp(-std::min(705.0, invT * ion.levels[ion.Z - 1]));
            estimate += ion.first * x;
        } else {
            // ROCKY_PHYSICS_CHANGE ANION2 — clipping I/T to 705
            // creates a spurious low-temperature charge population whose
            // temperature derivative disagrees with the potential.
            // In the neutral limit z² = sum_i X_i K_i. Accumulate its
            // square root without squaring the small Boltzmann factors.
            ion.sqrt_first = sqrt_A * std::exp(-0.5 * invT * ion.levels[0]);
            ion.last = A * std::exp(-invT * ion.levels[ion.Z - 1]);
            estimate = std::hypot(estimate, std::sqrt(x) * ion.sqrt_first);
        }
    }
    const Real root = reference ? std::sqrt(estimate) : estimate;
    if (estimate > 1) {
        const Real limit = A * 2 * rho / (T + invT * (invT * invT) * 4.e3);
        estimate = std::max(0.95, std::min(root, limit));
    } else {
        estimate = root - 0.4 * (reference ? estimate : root * root);
    }

    // ROCKY_PHYSICS_CHANGE ANION2 — the neutral cutoff made the entropy
    // discontinuous. Retain small populations and converge the charge before
    // differentiating the stationary potential.
    if (estimate < std::numeric_limits<Real>::min()) {
        return {};
    }
    Real lower = reference ? 5.e-8 : 0;
    Real upper = m.mean_Z;
    Real z = std::clamp(estimate, lower, upper * 0.999999);
    Real L = 0;
    Real response = 0;
    for (int iteration = 0; iteration <= 200; ++iteration) {
        L = reference ? T * std::log(A / z) : T * (std::log(A) - std::log(z));
        Real mean = 0;
        response = 0;
        for (std::size_t i = 0; i < count; ++i) {
            charge[i] = ions[i].solve(z, L, T, reference);
            mean += charge[i] * m.species[i].number_fraction;
            response += ions[i].dq_dz * m.species[i].number_fraction;
        }
        const Real step = (z - mean) / (response - 1);
        const Real trial = z + step;
        const Real tolerance = reference ? 1.e-8 : 2.e-14;
        if (std::abs(step) <= (trial + z) * tolerance) {
            break;
        }
        if (iteration == 200) {
            fail<std::runtime_error>("rocky charge solve did not converge");
        }
        if (step > 0) {
            lower = std::max(lower, z);
        } else {
            upper = std::min(upper, z);
            if (reference && upper <= 1.e-7) {
                // Below the upstream neutral cutoff, drop free electrons.
                return {};
            }
        }
        z = trial > lower && trial < upper ? trial : (lower + upper) * 0.5;
    }

    // Implicit differentiation of the mean charge equation supplies the
    // factor 1/(1-response) for both temperature and density changes.
    Real thermal = 0;
    Real compression = 0;
    for (std::size_t i = 0; i < count; ++i) {
        const Real x = m.species[i].number_fraction;
        thermal += ions[i].dq_dT * x;
        compression += z * ions[i].dq_dz * x;
    }
    const Real dz_dT = thermal / (1 - response);
    const Real pressure = z * rho * T;
    const Real dpdT = rho * (z + T * dz_dT);
    const Real dpdr = T * (z + compression / (1 - response));

    // Translational free energy per nucleus plus the cost of removing
    // bound electrons. Energies in eV, entropies in units of k_B.
    Real f = -z * (L + T);
    Real s = z * (L * invT + 2.5);
    Real cv = 1.5 * (z + T * dz_dT);
    for (std::size_t i = 0; i < count; ++i) {
        const auto& ion = ions[i];
        const Real x = m.species[i].number_fraction;
        const Real dq_dT = ion.dq_dT + ion.dq_dz * dz_dT;
        const int filled = static_cast<int>(charge[i]);
        for (int j = 0; j < filled; ++j) {
            f += x * ion.levels[j];
        }
        if (filled < ion.Z) {
            f += x * (charge[i] - filled) * ion.levels[filled];
            cv += x * ion.levels[filled] * dq_dT;
        }
        if (model == Model::equilibrium) {
            const auto correction = charge_correction(charge[i], ion.Z, ion.levels, L, dq_dT);
            f += x * (correction.energy - T * correction.entropy);
            s += x * correction.entropy;
            cv += x * correction.cv;
        }
    }
    return (erg_per_ev * m.atoms_per_gram) * potential(rho, T, f, s, pressure, cv, dpdr, dpdT);
}

} // namespace rocky
#endif
