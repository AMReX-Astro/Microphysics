#ifndef ROCKY_HYBRID_H
#define ROCKY_HYBRID_H

#include "../analytic/rocky.H"
#include "free_energy_table.H"

namespace rocky {

// Uniform log-temperature grids are separate on either side of the
// triple point. Keep a buffer at the critical point where the common
// tangent degenerates. These are starting densities, never a substitute
// for equality of pressure and Gibbs energy.
struct boundary_curve {
    static constexpr int count = 257;
    std::array<boundary_seeds::pair, count> values{};

    AMREX_GPU_HOST_DEVICE
    static std::pair<Real,Real> range(const material_t& m, const phase_limits_t& limits, Transition kind)
    {
        if (kind == Transition::sublimation) {
            return {250/kelvin_per_ev, limits.triple_T*(1-1.e-10)};
        }
        return {limits.triple_T, kind == Transition::melting ?
                m.melt_max_T*(1-1.e-6) : limits.critical_T*0.98};
    }

    void generate(const material_t& m, const phase_limits_t& limits, Transition kind)
    {
        const auto [lo,hi] = range(m,limits,kind);
        for (int i = 0; i < count; ++i) {
            const Real t = lo*std::pow(hi/lo, Real(i)/(count-1));
            const auto line = kind == Transition::melting ? melt_boundary(m,t,melt_crossing(m,t))
                                                         : vapor_boundary(m,limits,t);
            values[i] = {std::log(line.low.rho), std::log(line.high.rho)};
        }
    }

    AMREX_GPU_HOST_DEVICE
    std::optional<boundary_seeds::pair> lookup(const material_t& m, const phase_limits_t& limits,
                                                Transition kind, Real t) const
    {
        const auto [lo,hi] = range(m,limits,kind);
        if (!(t >= lo && t <= hi)) { return {}; }
        const Real x = (count-1)*std::log(t/lo)/std::log(hi/lo);
        const int i = std::min(int(x),count-2);
        return boundary_seeds::pair{
            std::exp(std::lerp(values[i].low, values[i+1].low, x-i)),
            std::exp(std::lerp(values[i].high, values[i+1].high, x-i))};
    }
};

// Each electronic lookup touches only four nodes. The nine stored
// quantities are F and its scaled derivatives in log(rho), log(T).
struct electronic_node {
    free_energy::detail::derivatives d{};
    bool usable{};
};

struct electronic_view {
    const electronic_node* nodes;
    // T is in eV here, before the common conversion to kelvin.
    static constexpr free_energy::grid grid{1.e-6, 20, 1000/kelvin_per_ev, 45000/kelvin_per_ev, 129, 193};
    Real dx, dy;

    AMREX_GPU_HOST_DEVICE
    bool lookup(Real r, Real t, free_energy_t& f) const
    {
        if (!(r >= grid.rho_min && r <= grid.rho_max && t >= grid.T_min && t <= grid.T_max)) {
            return false;
        }
        const Real x = std::log(r/grid.rho_min)/dx;
        const Real y = std::log(t/grid.T_min)/dy;
        const int i = x >= grid.nrho-1 ? grid.nrho-2 : int(x);
        const int j = y >= grid.nT-1 ? grid.nT-2 : int(y);
        const auto* n = nodes + j*grid.nrho + i;
        if (!n->usable) { return false; }
        f = free_energy::detail::interpolate(n[0].d, n[1].d, n[grid.nrho].d, n[grid.nrho+1].d,
                                             false, x-i, y-j, dx, dy, r, t);
        return f.d2fdT2 < 0 && 2*f.dfdr+r*f.d2fdr2 > 0;
    }
};

class Hybrid {
    Material id;

public:
    static constexpr auto grid = electronic_view::grid;
    boundary_curve sublimation, vaporization, melting;
    std::vector<electronic_node> nodes;

    explicit Hybrid(Material material) : id(material), nodes(grid.nrho*grid.nT) {}

    void generate()
    {
        const auto& m = id == Material::forsterite ? data::mantle_fit : data::core_fit;
        const auto& limits = id == Material::forsterite ? mantle_limits : core_limits;
        sublimation.generate(m,limits,Transition::sublimation);
        vaporization.generate(m,limits,Transition::vaporization);
        melting.generate(m,limits,Transition::melting);
        // Reuse the offline derivative builder and interior checks.
        // Only retain the electronic field and the cell acceptance mask.
        const free_energy::table source(grid, [&](Real t) {
            return [&,t](Real r) {
                free_energy::sample s{};
                s.parts.term[contributions_t::electronic] = electronic(m,r,t,Model::equilibrium);
                return s;
            };
        });
        const auto* src = source.view().nodes;
        for (std::size_t k = 0; k < nodes.size(); ++k) {
            const auto& d = src[k].d[contributions_t::electronic];
            for (int i = 0; i < 3; ++i) {
                for (int j = 0; j < 3; ++j) { nodes[k].d[i][j] = d[i][j]; }
            }
            nodes[k].usable = src[k].cell_ok;
        }
    }

    electronic_view electrons() const
    {
        return {nodes.data(), std::log(grid.rho_max/grid.rho_min)/(grid.nrho-1),
                std::log(grid.T_max/grid.T_min)/(grid.nT-1)};
    }

    struct Row {
        isotherm_t row;
        electronic_view view;

        AMREX_GPU_HOST_DEVICE
        Real reference_density() const { return row.material.rho_ref; }

        AMREX_GPU_HOST_DEVICE
        const coexistence_t* vapor_line() const
        {
            return row.vapor ? &*row.vapor : nullptr;
        }

        // Keep the full phase calculation out of each volume iteration call site.
        AMREX_GPU_HOST_DEVICE AMREX_NO_INLINE
        phase_energy_t helmholtz_free_energy(Real rho, contributions_t* terms = nullptr) const
        {
            if (!(rho > 0 && std::isfinite(rho))) {
                fail<std::invalid_argument>("rocky requires a positive, finite density");
            }
            return row.evaluate_terms(rho,terms,[&](const isotherm_t& iso, Real r) {
                // Match the exact common tangent at both ends. Keep one
                // density interval around each endpoint and the critical
                // region analytic, where the stiffness can approach zero.
                const auto near = [&](Real endpoint) {
                    return std::abs(r-endpoint) <= std::max(r,endpoint)*view.dx;
                };
                const auto adjacent = [&](const auto& line) {
                    return line && (near(line->low.rho) || near(line->high.rho));
                };
                const bool critical = near(iso.bounds.critical_rho) &&
                    std::abs(iso.T-iso.bounds.critical_T) <= view.dy*iso.bounds.critical_T;
                free_energy_t f{};
                if (view.nodes && !critical && !adjacent(iso.vapor) && !adjacent(iso.melt) &&
                    view.lookup(r,iso.T,f)) { return f; }
                return electronic(iso.material,r,iso.T,Model::equilibrium);
            });
        }
    };

    // No owning containers in a kernel. Null table pointers select
    // fully analytic equilibrium with the same mixture and inverse solves.
    struct View {
        const material_t* fit;
        const phase_limits_t* bounds;
        const boundary_curve *sublimation, *vaporization, *melting;
        electronic_view electrons;

        AMREX_GPU_HOST_DEVICE
        Row isotherm(Real T) const
        {
            if (!(T > 0 && std::isfinite(T))) {
                fail<std::invalid_argument>("rocky requires a positive, finite temperature");
            }
            const auto& material = *fit;
            const auto& limits = *bounds;
            const Real t = T/kelvin_per_ev;
            boundary_seeds seeds;
            if (electrons.nodes) {
                seeds.vapor = t < limits.triple_T ?
                    sublimation->lookup(material,limits,Transition::sublimation,t) :
                    vaporization->lookup(material,limits,Transition::vaporization,t);
                seeds.melt = melting->lookup(material,limits,Transition::melting,t);
            }
            return {isotherm_t(material,limits,t,seeds), electrons};
        }
    };

    Row isotherm(Real T) const
    {
        const auto& m = id == Material::forsterite ? data::mantle_fit : data::core_fit;
        const auto& limits = id == Material::forsterite ? mantle_limits : core_limits;
        return View{&m,&limits,&sublimation,&vaporization,&melting,electrons()}.isotherm(T);
    }

    Result evaluate(Real rho, Real T) const
    {
        return equilibrium_result(isotherm(T).helmholtz_free_energy(rho),rho,T);
    }
};

} // namespace rocky
#endif
