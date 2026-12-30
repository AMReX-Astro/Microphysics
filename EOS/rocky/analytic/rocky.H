#ifndef ROCKY_ANALYTIC_H
#define ROCKY_ANALYTIC_H

#include "phase_selection.H"
#include "reference.H"

namespace rocky
{

static_assert(sizeof(Real) == 8, "The rocky analytic implementation requires double precision");

inline Result equilibrium_result(const phase_energy_t& state, Real rho, Real T)
{
    auto q = properties(state.energy, rho, T, state.phase);
    if (state.flat) {
        q.dpdr = 0;
    }
    const Real cs2 = free_energy::sound_speed_squared(rho, T, q);
    // ROCKY_PHYSICS_CHANGE ANEOSV — a floor on the sound speed can
    // conceal a spinodal or negative heat capacity. Reject such states.
    if (!(q.cv > 0 && q.dpdr >= 0 && cs2 >= 0 && std::isfinite(cs2) && std::isfinite(q.cv) &&
          std::isfinite(q.e) && std::isfinite(q.s) && std::isfinite(q.p))) {
        throw std::domain_error("unstable rocky equilibrium state");
    }
    q.cs = std::sqrt(cs2);
    return q;
}

// Immutable at fixed temperature. Reuse an isotherm when generating a
// table so each common tangent is solved just once per temperature.
class Isotherm
{
  public:
    Isotherm(Material id, Real temperature, Model model, const boundary_seeds& seeds = {})
        : material(id == Material::forsterite ? data::mantle_fit : data::core_fit), T(temperature)
    {
        if ((id != Material::forsterite && id != Material::Fe85Si15) ||
            (model != Model::upstream && model != Model::equilibrium)) {
            throw std::invalid_argument("unknown rocky material or model");
        }
        if (!(T > 0 && std::isfinite(T))) {
            throw std::invalid_argument("rocky requires a positive, finite temperature");
        }
        if (model == Model::equilibrium) {
            const auto& limits = id == Material::forsterite ? mantle_limits : core_limits;
            equilibrium.emplace(material, limits, T / kelvin_per_ev, seeds);
        }
    }

    [[nodiscard]] phase_energy_t helmholtz_free_energy(Real rho, contributions_t* terms = nullptr) const
    {
        return evaluate_terms(rho, terms, [](const isotherm_t& row, Real r) {
            return electronic(row.material, r, row.T, Model::equilibrium);
        });
    }

    template <typename Electrons>
    [[nodiscard]] phase_energy_t evaluate_terms(Real rho, contributions_t* terms, const Electrons& electrons) const
    {
        if (!(rho > 0 && std::isfinite(rho))) {
            throw std::invalid_argument("rocky requires a positive, finite density");
        }
        if (terms) { *terms = {}; }
        if (!equilibrium) {
            const auto q = reference::evaluate(material, rho, T / driver_kelvin_per_ev);
            const Real f = q.helmholtz_free_energy(T / driver_kelvin_per_ev);
            return {potential(rho, T, f, q.s / driver_kelvin_per_ev, q.p,
                              q.cv / driver_kelvin_per_ev, q.dpdr, q.dpdT / driver_kelvin_per_ev),
                    q.phase, q.dpdr == 0};
        }
        auto state = equilibrium->free_energy(rho, terms, electrons);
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

    [[nodiscard]] Result evaluate(Real rho) const
    {
        const auto state = helmholtz_free_energy(rho);
        if (equilibrium) { return equilibrium_result(state, rho, T); }
        auto q = properties(state.energy, rho, T, state.phase);
        if (state.flat) {
            q.dpdr = 0;
        }
        const Real cs2 = free_energy::sound_speed_squared(rho, T, q);
        q.cs = std::sqrt(std::max(Real(1.e-20), cs2));
        return q;
    }

  private:
    const material_t& material;
    Real T;
    std::optional<isotherm_t> equilibrium;
};

class Analytic
{
  public:
    explicit Analytic(Material id, Model model = Model::equilibrium) : material(id), prescription(model)
    {
        if (id != Material::forsterite && id != Material::Fe85Si15) {
            throw std::invalid_argument("unknown rocky material");
        }
    }

    [[nodiscard]] Isotherm isotherm(Real T) const { return {material, T, prescription}; }

    [[nodiscard]] free_energy_t helmholtz_free_energy(Real rho, Real T) const
    {
        return isotherm(T).helmholtz_free_energy(rho).energy;
    }

    [[nodiscard]] Result evaluate(Real rho, Real T) const { return isotherm(T).evaluate(rho); }

  private:
    Material material;
    Model prescription;
};

} // namespace rocky
#endif
