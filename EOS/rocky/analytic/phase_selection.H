#ifndef ROCKY_PHASE_SELECTION_H
#define ROCKY_PHASE_SELECTION_H

#include "coexistence.H"
#include "calibration.H"
#include <optional>

namespace rocky
{

// For the corrected single-phase potential. Solve p_rho = p_rhorho = 0
// for the critical point and p_melt = p_vapor for the triple temperature.
// These differ slightly from the reference knots because the lattice and
// ionization contributions have changed. Units are eV and g/cm^3.
struct phase_limits_t {
    Real critical_T, critical_rho, triple_T;
    Real amplitude, diameter;
};

inline constexpr phase_limits_t mantle_limits{0.520744952771701, 0.570534828127, 0.18637489883912903,
                                              5.627669, 20.561};
inline constexpr phase_limits_t core_limits{0.6272256417423713, 0.857132286639, 0.13786400292298281,
                                            2.779689, 3.1213};

AMREX_GPU_HOST_DEVICE inline tie_line_t vapor_boundary(const material_t& m, const phase_limits_t& limits, Real T)
{
    // ROCKY_PHYSICS_CHANGE ANE2PH — use the tabulated dome only for
    // starting guesses. Interpolating each density independently generally
    // violates both equal pressure and equal specific Gibbs energy.
    const auto curve = m.saturation;
    const auto cold = std::lower_bound(curve.begin() + 1, curve.end(), T,
                                       [](const saturation_t& knot, Real t) { return knot.T > t; });
    const auto hot = cold - 1;
    const bool solid = T < limits.triple_T;
    Real rd, rv;
    if (hot == curve.begin()) {
        // As the endpoints merge the Newton Jacobian becomes singular.
        // Use the local common-tangent expansion rho_c + a dT +/- b sqrt(dT)
        // where the next term is smaller than the iteration tolerance.
        // Optimized builds can hoist the square roots above the
        // subcritical branch when floating-point traps are enabled.
        const Real delta = std::max(Real(0), limits.critical_T - T);
        if (delta < 1.e-9) {
            const Real center = limits.critical_rho + limits.diameter * delta;
            const Real half = limits.amplitude * std::sqrt(delta);
            return {endpoint(m, center - half, T, Phase::fluid),
                    endpoint(m, center + half, T, Phase::fluid)};
        }
        const Real fraction = std::sqrt(delta / (limits.critical_T - cold->T));
        rd = limits.critical_rho + (cold->condensed - limits.critical_rho) * fraction;
        rv = limits.critical_rho + (cold->vapor - limits.critical_rho) * fraction;
    } else {
        const Real fraction = (T - cold->T) / (hot->T - cold->T);
        const Real upper = solid && hot->T == m.triple_T ? m.solid_ref : hot->condensed;
        rd = std::lerp(cold->condensed, upper, fraction);
        // A Clausius-Clapeyron estimate avoids taking log(0) at the cold
        // end of the curve. The fitted scale is only a Newton seed.
        rv = T < 0.11 ? std::pow(10., 2 - 25000 / (kelvin_per_ev * T))
                      : std::exp(std::lerp(std::log(cold->vapor), std::log(hot->vapor), fraction));
    }
    return common_tangent(m, T, rv, rd, solid ? Transition::sublimation : Transition::vaporization);
}

struct boundary_seeds {
    struct pair { Real low, high; };
    std::optional<pair> vapor, melt;
};

// An isotherm owns its coexistence endpoints. It can be reused for a whole
// row of a table in arbitrary density order without mutable global state.
struct isotherm_t {
    const material_t& material;
    Real T;
    const phase_limits_t& bounds;
    std::optional<coexistence_t> vapor;
    std::optional<coexistence_t> melt;

    AMREX_GPU_HOST_DEVICE
    isotherm_t(const material_t& m, const phase_limits_t& limits, Real temperature,
               const boundary_seeds& seeds = {})
        : material(m), T(temperature), bounds(limits)
    {
        if (T < limits.critical_T - 1.e-14) {
            const auto kind = T < limits.triple_T ? Transition::sublimation : Transition::vaporization;
            const auto line = seeds.vapor ? common_tangent(m, T, seeds.vapor->low, seeds.vapor->high, kind)
                                          : vapor_boundary(m, limits, T);
            vapor.emplace(line, T);
        }
        if (T >= limits.triple_T && T < m.melt_max_T) {
            const auto line = seeds.melt ? common_tangent(m, T, seeds.melt->low, seeds.melt->high, Transition::melting)
                                         : melt_boundary(m, T, melt_crossing(m, T));
            melt.emplace(line, T);
        }
    }

    // A compressed state lies at or above the saturation pressure.
    AMREX_GPU_HOST_DEVICE
    Real dense_pressure_floor(Real rho) const
    {
        return vapor && rho >= vapor->high.rho ? vapor->pressure : 0;
    }

    // Apply the eV-to-kelvin chain rule only after phase selection.
    template <typename Electrons>
    AMREX_GPU_HOST_DEVICE
    phase_energy_t evaluate_terms(Real rho, contributions_t* terms, const Electrons& electrons) const
    {
        if (terms) { *terms = {}; }
        auto state = free_energy(rho, terms, electrons);
        if (terms && !state.flat) {
            for (auto& a : terms->term) {
                a.dfdT /= kelvin_per_ev;
                a.d2fdrdT /= kelvin_per_ev;
                a.d2fdT2 /= kelvin_per_ev * kelvin_per_ev;
            }
        }
        state.energy.dfdT /= kelvin_per_ev;
        state.energy.d2fdrdT /= kelvin_per_ev;
        state.energy.d2fdT2 /= kelvin_per_ev * kelvin_per_ev;
        return state;
    }

    // Select the lower convex envelope in specific volume. The saturated
    // vapor coexists with solid below the triple point and liquid above it.
    template <typename Electrons>
    AMREX_GPU_HOST_DEVICE
    phase_energy_t free_energy(Real rho, contributions_t* terms, const Electrons& electrons) const
    {
        const auto single = [&](Phase phase) -> phase_energy_t {
            auto parts = nuclear_terms(material, rho, T, Model::equilibrium, phase == Phase::solid);
            parts.term[contributions_t::electronic] = electrons(*this, rho);
            if (terms) { *terms = parts; }
            return {parts.total(), phase};
        };
        if (vapor) {
            if (rho <= vapor->low.rho) {
                return single(Phase::fluid);
            }
            if (rho < vapor->high.rho) {
                return vapor->mixture(rho, T, Phase::condensed_vapor);
            }
            if (vapor->dense_phase == Phase::solid) {
                return single(Phase::solid);
            }
        }
        if (melt && rho > melt->low.rho) {
            if (rho < melt->high.rho) {
                return melt->mixture(rho, T, Phase::melting);
            }
            return single(Phase::solid);
        }
        auto fluid = single(Phase::fluid);
        // The inflection has exactly zero isothermal stiffness. Impose
        // that limit only within the roundoff neighborhood of the root.
        if (std::abs(T - bounds.critical_T) <= 1.e-14 && std::abs(rho - bounds.critical_rho) < 1.e-6) {
            fluid.energy.d2fdr2 = -2 * fluid.energy.dfdr / rho;
            fluid.flat = true;
        }
        return fluid;
    }
};
} // namespace rocky
#endif
