#ifndef ACTUAL_EOS_H
#define ACTUAL_EOS_H

#include <eos_data.H>
#include <eos_type.H>
#include <extern_parameters.H>
#include <network.H>
#include "inversion.H"
#include <actual_eos_data.H>
#include <string_view>

constexpr std::string_view eos_name = "rocky";
constexpr bool EOS_NEEDS_INVERSION = false;

namespace rocky {

// Both backends return the same specific potential and derivatives.
// Apply the phase constraints before deriving the hydro response.
template <typename State>
AMREX_GPU_HOST_DEVICE AMREX_INLINE void fill_state(const solution_t& q, bool mixed, State& state)
{
    const auto rho = state.rho;
    state.T = q.T;
    rocky::free_energy::thermodynamics(q.state.energy, rho, state.T, state);
    if (!(state.cv > 0 && std::isfinite(state.cv) && std::isfinite(state.e))) {
        fail<std::domain_error>("rocky: invalid equilibrium energy or heat capacity");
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
            fail<std::domain_error>("rocky: unstable equilibrium pressure");
        }
    }
    // Add R T log(rho / rho0) to the specific free energy of the
    // equilibrated mixture, with rho0 = 1 g/cm^3. Its internal energy
    // vanishes exactly. Keep its derivatives separate from the flat
    // phase contribution to avoid cancellation near coexistence.
    const Real R = eos_rp::rocky_regularization();
    const Real stiffness = R * state.T;
    if (R > 0) {
        if constexpr (has_pressure<State>) {
            state.p += rho * stiffness;
            state.dpdr += stiffness;
            state.dpdT += rho * R;
        }
        if constexpr (has_entropy<State>) {
            state.s -= R * std::log(rho);
            state.dsdr -= R / rho;
        }
        if constexpr (has_enthalpy<State>) {
            state.h += stiffness;
            state.dhdT += R;
        }
        if constexpr (requires { state.g; }) {
            state.g += stiffness * (1 + std::log(rho));
        }
    }
    rocky::free_energy::finalize(state);
    if (q.latent) {
        // Inside a latent interval only the optional bulk term changes
        // pressure at fixed energy. A (rho,T) Jacobian is not defined.
        using limits = std::numeric_limits<amrex::Real>;
        state.cv = state.dedT = limits::infinity();
        state.dedr = limits::quiet_NaN();
        if constexpr (has_pressure<State>) {
            state.dpdT = limits::quiet_NaN();
            state.dpde = 0;
            state.dpdr_e = stiffness;
            state.cs = std::sqrt(stiffness);
            state.gam1 = R > 0 ? rho * stiffness / state.p : 0;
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
            const auto& data = rocky::model_data_view();
            dxdA = -1/(state.abar*state.abar*(aion_inv[data.mantle_index]-aion_inv[data.core_index]));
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

AMREX_INLINE void actual_eos_init()
{
    const int mantle_index = network_spec_index("forsterite");
    const int core_index = network_spec_index("fe85si15");
    if (mantle_index >= 0 && core_index >= 0 &&
        aion[mantle_index] == aion[core_index]) {
        amrex::Error("rocky requires distinct mean atomic masses for the two tracers");
    }
    if (NumSpec != (mantle_index >= 0) + (core_index >= 0)) {
        amrex::Error("rocky requires forsterite and/or fe85si15 material tracers");
    }
    if (!(eos_rp::eos_ttol() > 0 && std::isfinite(eos_rp::eos_ttol()))) {
        amrex::Error("rocky requires a finite positive eos_ttol");
    }
    if (!(eos_rp::rocky_regularization() >= 0 && std::isfinite(eos_rp::rocky_regularization()))) {
        amrex::Error("rocky_regularization must be finite and nonnegative");
    }
    // Limit the dispatch to the domain covered by the equilibrium audit.
    EOSData::set_mintemp(250);
    EOSData::set_maxtemp(45000);
    EOSData::set_mindens(1.e-6_rt);
    EOSData::set_maxdens(15);
    EOSData::set_mine(-EOSData::maxe());
    EOSData::set_mins(-EOSData::maxs());
    EOSData::set_minh(-EOSData::maxh());
    rocky::initialize_models(mantle_index, core_index);
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE bool is_input_valid(eos_input_t input)
{
    return input == eos_input_rt || input == eos_input_re || input == eos_input_rp;
}

template <typename State>
AMREX_GPU_HOST_DEVICE AMREX_INLINE void actual_eos(eos_input_t input, State& state)
{
    if (!is_input_valid(input)) { rocky::fail<std::invalid_argument>("rocky requires rho,T, rho,e or rho,p"); }
    if (EOSData::mintemp() > EOSData::maxtemp() || EOSData::mindens() > EOSData::maxdens()) {
        rocky::fail<std::invalid_argument>("rocky: application floors exceed the material domain");
    }
    const auto& data = rocky::model_data_view();
    const auto x = data.mantle_index >= 0 ? state.xn[data.mantle_index] : 0;
    const auto y = data.core_index >= 0 ? state.xn[data.core_index] : 0;
    if (!(x >= 0 && y >= 0 && x+y > 0 && std::isfinite(x+y))) {
        rocky::fail<std::invalid_argument>("rocky: invalid material mass fractions");
    }
    const auto rho = state.rho;
    amrex::Real target = input == eos_input_re ? state.e : 0;
    if (input == eos_input_rp) {
        if constexpr (has_pressure<State>) {
            target = state.p;
        } else {
            rocky::fail<std::invalid_argument>("rocky requires pressure storage for rho,p");
        }
    }
    const auto& backend = data.models;
    const rocky::mixture<rocky::Hybrid::View> model{x/(x+y), y/(x+y), backend.mantle, backend.core};
    const auto q = input == eos_input_rt ?
        rocky::solution_t{state.T, model.evaluate(rho, state.T)} :
        rocky::invert(model, input, rho, target, state.T,
                      EOSData::mintemp(), EOSData::maxtemp(), eos_rp::eos_ttol(),
                      eos_rp::rocky_regularization());
    rocky::fill_state(q, x > 0 && y > 0, state);
}

AMREX_INLINE void actual_eos_finalize()
{
}
#endif
