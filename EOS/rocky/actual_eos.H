#ifndef ACTUAL_EOS_H
#define ACTUAL_EOS_H

#include <eos_data.H>
#include <eos_type.H>
#include <extern_parameters.H>
#include <network.H>
#include "inversion.H"
#include "tabular/tabulated.H"
#include <optional>
#include <string_view>

#ifdef AMREX_USE_GPU
#error "The rocky equilibrium EOS currently requires a CPU build"
#endif

constexpr std::string_view eos_name = "rocky";
constexpr bool EOS_NEEDS_INVERSION = false;

namespace rocky {
inline int mantle_index, core_index;

template <typename Backend>
struct materials {
    Backend mantle, core;
};

inline const materials<Analytic> analytic{Analytic(Material::forsterite), Analytic(Material::Fe85Si15)};
inline std::optional<materials<Tabulated>> tables;

// Both backends return the same specific potential and derivatives.
// Apply the phase constraints before deriving the hydro response.
template <typename State>
inline void fill_state(const solution_t& q, bool mixed, State& state)
{
    const auto rho = state.rho;
    state.T = q.T;
    rocky::free_energy::thermodynamics(q.state.energy, rho, state.T, state);
    if (!(state.cv > 0 && std::isfinite(state.cv) && std::isfinite(state.e))) {
        amrex::Error("rocky: invalid equilibrium energy or heat capacity");
    }
    if constexpr (has_pressure<State>) {
        if (q.state.flat) {
            state.dpdr = 0;
            if constexpr (has_enthalpy<State>) {
                state.dhdr = -state.T*q.state.energy.d2fdrdT;
            }
        }
        if (!(state.dpdr >= 0 && std::isfinite(state.dpdr) &&
              std::isfinite(state.p) && std::isfinite(state.dpdT))) {
            amrex::Error("rocky: unstable equilibrium pressure");
        }
    }
    rocky::free_energy::finalize(state);
    if (q.latent) {
        // In the interior of the latent heat interval p and T are
        // constant in (rho,e). A (rho,T) Jacobian is not defined.
        using limits = std::numeric_limits<amrex::Real>;
        state.cv = state.dedT = limits::infinity();
        state.dedr = limits::quiet_NaN();
        if constexpr (has_pressure<State>) {
            state.dpdT = limits::quiet_NaN();
            state.dpde = state.dpdr_e = state.cs = state.gam1 = 0;
            state.cp = limits::infinity();
        }
        if constexpr (has_entropy<State>) {
            state.dsdT = limits::infinity();
            state.dsdr = limits::quiet_NaN();
        }
        if constexpr (has_enthalpy<State>) {
            state.dhdT = limits::infinity();
            state.dhdr = limits::quiet_NaN();
        }
    }
    state.mu = state.abar;
    if constexpr (has_dpdA<State> || has_dedA<State>) {
        // The two tracers provide one independent composition coordinate.
        // 1/abar = x/A1 + (1-x)/A2 at normalized composition.
        amrex::Real dxdA = 0;
        if (mixed) {
            dxdA = -1/(state.abar*state.abar*(aion_inv[rocky::mantle_index]-aion_inv[rocky::core_index]));
        }
        if constexpr (has_dpdA<State>) { state.dpdA = q.state.dpdx*dxdA; }
        if constexpr (has_dedA<State>) { state.dedA = q.latent ? std::numeric_limits<amrex::Real>::quiet_NaN() : q.state.dedx*dxdA; }
    }
    if constexpr (has_dpdZ<State>) { state.dpdZ = 0; }
    if constexpr (has_dedZ<State>) { state.dedZ = 0; }
    if constexpr (has_xne_xnp<State>) { state.xne = state.xnp = 0; }
    if constexpr (has_pele_ppos<State>) { state.pele = state.ppos = 0; }
    if constexpr (has_eta<State>) { state.eta = 0; }
}

}

inline void actual_eos_init()
{
    rocky::mantle_index = network_spec_index("forsterite");
    rocky::core_index = network_spec_index("fe85si15");
    if (rocky::mantle_index >= 0 && rocky::core_index >= 0 &&
        aion[rocky::mantle_index] == aion[rocky::core_index]) {
        amrex::Error("rocky requires distinct mean atomic masses for the two tracers");
    }
    if (NumSpec != (rocky::mantle_index >= 0) + (rocky::core_index >= 0)) {
        amrex::Error("rocky requires forsterite and/or fe85si15 material tracers");
    }
    if (!(eos_rp::eos_ttol > 0 && std::isfinite(eos_rp::eos_ttol))) {
        amrex::Error("rocky requires a finite positive eos_ttol");
    }
    // Limit the dispatch to the domain covered by the equilibrium audit.
    EOSData::mintemp = 250;
    EOSData::maxtemp = 45000;
    EOSData::mindens = 1.e-6_rt;
    EOSData::maxdens = 15;
    EOSData::mine = -EOSData::maxe;
    EOSData::mins = -EOSData::maxs;
    EOSData::minh = -EOSData::maxh;
    rocky::tables.reset();
    if (eos_rp::rocky_use_tables) {
        const rocky::free_energy::grid grid{EOSData::mindens, EOSData::maxdens,
            EOSData::mintemp, EOSData::maxtemp, eos_rp::rocky_nrho, eos_rp::rocky_ntemp};
        rocky::tables.emplace(rocky::Tabulated(rocky::Material::forsterite, grid),
                              rocky::Tabulated(rocky::Material::Fe85Si15, grid));
    }
}

inline bool is_input_valid(eos_input_t input)
{
    return input == eos_input_rt || input == eos_input_re || input == eos_input_rp;
}

template <typename State>
inline void actual_eos(eos_input_t input, State& state)
{
    if (!is_input_valid(input)) { amrex::Error("rocky requires rho,T, rho,e or rho,p"); }
    if (EOSData::mintemp > EOSData::maxtemp || EOSData::mindens > EOSData::maxdens) {
        amrex::Error("rocky: application floors exceed the material domain");
    }
    const auto x = rocky::mantle_index >= 0 ? state.xn[rocky::mantle_index] : 0;
    const auto y = rocky::core_index >= 0 ? state.xn[rocky::core_index] : 0;
    if (!(x >= 0 && y >= 0 && x+y > 0 && std::isfinite(x+y))) {
        amrex::Error("rocky: invalid material mass fractions");
    }
    const auto rho = state.rho;
    amrex::Real target = input == eos_input_re ? state.e : 0;
    if (input == eos_input_rp) {
        if constexpr (has_pressure<State>) {
            target = state.p;
        } else {
            amrex::Error("rocky requires pressure storage for rho,p");
        }
    }
    const auto solve = [&](const auto& backend) {
        const rocky::mixture model{x/(x+y), y/(x+y), backend.mantle, backend.core};
        if (input == eos_input_rt) {
            return rocky::solution_t{state.T, model.evaluate(rho, state.T)};
        }
        return rocky::invert(model, input, rho, target, state.T,
                             EOSData::mintemp, EOSData::maxtemp, eos_rp::eos_ttol);
    };
    const auto q = rocky::tables ? solve(*rocky::tables) : solve(rocky::analytic);
    rocky::fill_state(q, x > 0 && y > 0, state);
}

inline void actual_eos_finalize() { rocky::tables.reset(); }
#endif
