#ifndef ROCKY_TABULATED_H
#define ROCKY_TABULATED_H

#include "../analytic/rocky.H"
#include "free_energy_table.H"

namespace rocky {

// Fixed material, equilibrium prescription. Preserve the exact
// coexistence solution whenever interpolation is inadmissible.
class Tabulated {
    Analytic model;
    free_energy::table data;

public:
    Tabulated(Material id, free_energy::grid bounds)
        : model(id), data(bounds, [this](Real T) {
            return [row = model.isotherm(T)](Real rho) {
                contributions_t parts{};
                const auto s = row.helmholtz_free_energy(rho, &parts);
                return free_energy::sample{parts, s.phase, s.flat};
            };
        }) {}

    [[nodiscard]] free_energy::table_view view() const & { return data.view(); }
    free_energy::table_view view() const && = delete;

    // A volume solve visits many densities at fixed T. Only construct
    // an analytic isotherm on the first miss and then reuse its tangents.
    struct Row {
        const Tabulated& table;
        Real T;
        std::optional<Isotherm> fallback;

        [[nodiscard]] phase_energy_t helmholtz_free_energy(Real rho, contributions_t* terms = nullptr)
        {
            free_energy::sample s{};
            if (table.view().lookup(rho, T, s)) {
                if (terms) { *terms = s.parts; }
                return {s.parts.total(), static_cast<Phase>(s.phase)};
            }
            if (!fallback) { fallback.emplace(table.model.isotherm(T)); }
            return fallback->helmholtz_free_energy(rho, terms);
        }
    };

    [[nodiscard]] Row isotherm(Real T) const & { return {*this, T, {}}; }
    Row isotherm(Real) const && = delete;

    [[nodiscard]] free_energy_t helmholtz_free_energy(Real rho, Real T) const
    {
        return isotherm(T).helmholtz_free_energy(rho).energy;
    }

    [[nodiscard]] Result evaluate(Real rho, Real T) const
    {
        const auto a = isotherm(T).helmholtz_free_energy(rho);
        return equilibrium_result(a, rho, T);
    }
};
} // namespace rocky
#endif
