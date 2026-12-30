#ifndef MICROPHYSICS_FREE_ENERGY_H
#define MICROPHYSICS_FREE_ENERGY_H

#include <AMReX_REAL.H>
#include <AMReX_GpuQualifiers.H>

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

} // namespace free_energy

#endif
