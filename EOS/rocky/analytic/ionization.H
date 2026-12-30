#ifndef ROCKY_IONIZATION_H
#define ROCKY_IONIZATION_H
// Adapted from M-ANEOS ANION2. See license.txt and README.md.

namespace rocky {
// ROCKY_PHYSICS_CHANGE ANION2 — charge-state free energy.
// The electron translation term alone omits the entropy of partially
// occupied charge states. Require stationarity of F at the charge q
// returned by the existing solver. With temperature in eV this gives
// U'(q) - T H'(q) = L, where L = T log(A / mean_charge).
// Keep the charge law (hence pressure) fixed. Add the missing terms to
// energy, entropy and heat capacity together, including during phase setup.
inline void add_charge_state_terms(Workspace& w, int species, Real q, int nuclear_charge,
                                   const Real* levels, Real L, Real dq_dT)
{
    const Real scale = w.anes.bolts * w.anes.fni[species];
    const Real x = std::min(q, nuclear_charge - q);
    if (x <= 0.5) {
        // At either endpoint the charge law is a two-state population.
        // The existing linear ionization energy is already correct here.
        if (x > 0) {
            w.aneel.se -= scale * (x * std::log(x) + (1 - x) * std::log1p(-x));
        }
        return;
    }

    // Between half-integers L is linear in q with no explicit T dependence.
    // H is constant by stationarity and matches the endpoint value log(2).
    // Integrating L rounds the piecewise-linear U near each integer charge.
    const int j = static_cast<int>(q + 0.5);
    const Real gap = levels[j] - levels[j - 1];
    const Real distance = 0.5 - std::abs(q - j);
    w.aneel.se += scale * std::log(2.0);
    w.aneel.ee += 0.5 * scale * gap * distance * distance;
    w.aneel.cve += scale * (L - levels[static_cast<int>(q)]) * dq_dT;
}

// ANION2 solves z = sum_i X_i q_i(z), where X is the number fraction.
// Store the charge response at fixed mean charge separately from dq/dz.
struct charge_state_t {
    int Z;
    const Real* levels;
    Real first, last;
    Real dq_dz, dq_dT;

    Real solve(Real z, Real L, Real T)
    {
        const Real neutral_end = first / (first + z);
        if (neutral_end <= 0.5) {
            if (neutral_end < 1.e-12) {
                dq_dz = 0;
                dq_dT = 0;
                return 0;
            }
            dq_dz = -(neutral_end * neutral_end) / first;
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

inline void Engine::ionization_eos()
{
    auto& electrons = state.aneel;
    const auto& atoms = state.anes;
    auto& z = state.ane2.zbar;
    auto& charge = state.anzb.zb;
    const int offset = electrons.iizx - 1;
    const int count = electrons.nmatsx;
    const Real T = electrons.tevx;
    const Real invT = 1 / T;
    const Real rho = electrons.rhox;
    const Real A = electrons.t32x * 6.e21 / (rho * electrons.fnx);

    charge_state_t ions[92];
    Real estimate = 0;
    for (int i = 0; i < count; ++i) {
        auto& ion = ions[i];
        ion.Z = static_cast<int>(std::round(atoms.zzs[offset + i]));
        ion.levels = atoms.eip + ion.Z * (ion.Z + 1) / 2;
        ion.first = A * std::exp(-std::min(705.0, invT * ion.levels[0]));
        ion.last = A * std::exp(-std::min(705.0, invT * ion.levels[ion.Z - 1]));
        estimate += ion.first * atoms.cot[offset + i];
    }
    if (estimate > 1) {
        const Real limit = A * 2 * rho / (T + invT * (invT * invT) * 4.e3);
        estimate = std::max(0.95, std::min(std::sqrt(estimate), limit));
    } else {
        estimate = std::sqrt(estimate) - estimate * 0.4;
    }

    Real lower = 5.e-8;
    Real upper = electrons.zbarm;
    z = std::clamp(estimate, lower, upper * 0.999999);
    Real L = 0;
    Real response = 0;
    for (int iteration = 0; iteration <= 200; ++iteration) {
        L = T * std::log(A / z);
        Real mean = 0;
        response = 0;
        for (int i = 0; i < count; ++i) {
            charge[i] = ions[i].solve(z, L, T);
            mean += charge[i] * atoms.cot[offset + i];
            response += ions[i].dq_dz * atoms.cot[offset + i];
        }
        const Real step = (z - mean) / (response - 1);
        const Real trial = z + step;
        if (std::abs(step) <= (trial + z) * 1.e-8) { break; }
        if (step > 0) {
            lower = std::max(lower, z);
        } else {
            upper = std::min(upper, z);
            if (upper <= 1.e-7) {
                // Below the upstream neutral cutoff, drop free electrons.
                z = 0;
                electrons.pe = electrons.ee = electrons.se = 0;
                electrons.cve = electrons.dpte = electrons.dpre = 0;
                std::fill_n(charge, count, 0);
                return;
            }
        }
        z = trial > lower && trial < upper ? trial : (lower + upper) * 0.5;
    }

    // Implicit differentiation of the mean charge equation supplies the
    // factor 1/(1-response) for both temperature and density changes.
    Real thermal = 0;
    Real compression = 0;
    Real energy_T = 0;
    Real energy_z = 0;
    Real binding = 0;
    for (int i = 0; i < count; ++i) {
        const auto& ion = ions[i];
        const Real number = atoms.fni[offset + i];
        thermal += ion.dq_dT * atoms.cot[offset + i];
        compression += z * ion.dq_dz * atoms.cot[offset + i];
        const int filled = static_cast<int>(charge[i]);
        for (int j = 0; j < filled; ++j) {
            binding += number * ion.levels[j];
        }
        if (filled < ion.Z) {
            const Real threshold = ion.levels[filled];
            binding += number * (charge[i] - filled) * threshold;
            energy_T += ion.dq_dT * number * threshold;
            energy_z += ion.dq_dz * number * threshold;
        }
    }

    const Real dz_dT = thermal / (1 - response);
    const Real scale = electrons.fnx * atoms.bolts;
    const Real dpdT_over_rho = scale * (z + T * dz_dT);
    electrons.pe = scale * z * rho * T;
    electrons.dpte = rho * dpdT_over_rho;
    electrons.dpre = scale * T * (z + compression / (1 - response));
    electrons.cve = 1.5 * dpdT_over_rho + (energy_T + dz_dT * energy_z) * atoms.bolts;
    electrons.ee = z * 1.5 * scale * T + binding * atoms.bolts;
    electrons.se = z * scale * (L * invT + 2.5);
    if (ionization == Ionization::free_energy) {
        for (int i = 0; i < count; ++i) {
            const auto& ion = ions[i];
            add_charge_state_terms(state, offset + i, charge[i], ion.Z, ion.levels, L,
                                   ion.dq_dT + ion.dq_dz * dz_dT);
        }
    }
}
} // namespace rocky
#endif
