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

    [[nodiscard]] phase_energy_t helmholtz_free_energy(Real rho, Real T) const
    {
        free_energy::sample s{};
        if (view().lookup(rho, T, s)) {
            return {s.parts.total(), static_cast<Phase>(s.phase)};
        }
        return model.isotherm(T).helmholtz_free_energy(rho);
    }

    [[nodiscard]] Result evaluate(Real rho, Real T) const
    {
        const auto a = helmholtz_free_energy(rho, T);
        return equilibrium_result(a, rho, T);
    }
};
} // namespace rocky
#endif
