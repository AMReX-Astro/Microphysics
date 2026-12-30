#ifndef ROCKY_FREE_ENERGY_H
#define ROCKY_FREE_ENERGY_H

#include <AMReX_REAL.H>
#include <AMReX_GpuQualifiers.H>
#include <cmath>
#include <limits>

namespace rocky {

// Specific Helmholtz free energy in erg/g and derivatives at fixed composition.
struct free_energy_t {
    amrex::Real f, dfdr, dfdT, d2fdr2, d2fdrdT, d2fdT2;

    AMREX_GPU_HOST_DEVICE
    free_energy_t operator+ (const free_energy_t& b) const {
        return {f + b.f, dfdr + b.dfdr, dfdT + b.dfdT,
                d2fdr2 + b.d2fdr2, d2fdrdT + b.d2fdrdT, d2fdT2 + b.d2fdT2};
    }

    AMREX_GPU_HOST_DEVICE
    friend free_energy_t operator* (const free_energy_t& a, const free_energy_t& b) {
        // Second-order product rule for density- and temperature-dependent weights.
        return {a.f * b.f,
                a.dfdr * b.f + a.f * b.dfdr,
                a.dfdT * b.f + a.f * b.dfdT,
                a.d2fdr2 * b.f + 2 * a.dfdr * b.dfdr + a.f * b.d2fdr2,
                a.d2fdrdT * b.f + a.dfdr * b.dfdT + a.dfdT * b.dfdr + a.f * b.d2fdrdT,
                a.d2fdT2 * b.f + 2 * a.dfdT * b.dfdT + a.f * b.d2fdT2};
    }

    AMREX_GPU_HOST_DEVICE
    friend free_energy_t operator* (amrex::Real x, const free_energy_t& a) {
        return {x*a.f, x*a.dfdr, x*a.dfdT, x*a.d2fdr2, x*a.d2fdrdT, x*a.d2fdT2};
    }
};

// Each homogeneous contribution carries its own gradient and Hessian.
// The molecular partition function enters the gas and crossover terms.
struct contributions_t {
    enum index { cold, lattice, crossover, gas, fusion, electronic, count };
    free_energy_t term[count]{};

    AMREX_GPU_HOST_DEVICE
    free_energy_t total() const {
        free_energy_t sum{};
        for (const auto& a : term) { sum = sum + a; }
        return sum;
    }
};

namespace free_energy {

// Fixed-composition identities from df = p d(rho)/rho^2 - s dT.
// Density and temperature must use the same coordinates as the input
// derivatives. This step is also valid on metastable trial branches.
template <typename State>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void thermodynamics (const free_energy_t& a, amrex::Real rho, amrex::Real T, State& state)
{
    const auto rho2 = rho * rho;
    state.e = a.f - T * a.dfdT;
    state.cv = -T * a.d2fdT2;
    if constexpr (requires { state.dedT; }) {
        state.dedT = state.cv;
        state.dedr = a.dfdr - T * a.d2fdrdT;
    }
    if constexpr (requires { state.p; }) {
        state.p = rho2 * a.dfdr;
        state.dpdT = rho2 * a.d2fdrdT;
        state.dpdr = rho2 * a.d2fdr2 + 2 * rho * a.dfdr;
    }
    if constexpr (requires { state.s; }) {
        state.s = -a.dfdT;
    }
    if constexpr (requires { state.dsdr; }) {
        state.dsdr = -a.d2fdrdT;
        state.dsdT = -a.d2fdT2;
    }
    if constexpr (requires { state.h; }) {
        state.h = state.e + rho * a.dfdr;
        state.dhdr = state.dpdr / rho - T * a.d2fdrdT;
        state.dhdT = state.cv + rho * a.d2fdrdT;
    }
    if constexpr (requires { state.g; }) {
        state.g = a.f + rho * a.dfdr;
    }
}

// Evaluate only after phase selection. A tie line has dpdr = 0 but
// finite sound speed. This form avoids divisions by pressure and dpdr.
template <typename State>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
amrex::Real sound_speed_squared (amrex::Real rho, amrex::Real T, const State& state)
{
    const auto slope = state.dpdT / rho;
    return state.dpdr + T * slope * slope / state.cv;
}

// Complete a stable state after inversion. At zero isothermal stiffness
// cp is singular. Gamma_1 is undefined at zero pressure. Neither is
// needed to obtain the adiabatic sound speed.
template <typename State>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void finalize (State& state)
{
    if constexpr (requires { state.p; }) {
        const auto cs2 = sound_speed_squared(state.rho, state.T, state);
        state.cs = std::sqrt(cs2);
        state.dpde = state.dpdT / state.cv;
        state.dpdr_e = state.dpdr - state.dpde * state.dedr;
        using limits = std::numeric_limits<amrex::Real>;
        state.gam1 = state.p != 0 ? state.rho * cs2 / state.p : limits::quiet_NaN();
        state.cp = state.dpdr != 0 ? state.cv * cs2 / state.dpdr :
                   (state.dpdT != 0 ? limits::infinity() : limits::quiet_NaN());
    }
}

} // namespace free_energy

} // namespace rocky
#endif
