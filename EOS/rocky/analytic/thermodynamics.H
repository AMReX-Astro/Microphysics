#ifndef ROCKY_THERMODYNAMICS_H
#define ROCKY_THERMODYNAMICS_H

#include "../free_energy.H"
#include "materials.H"
#include <cmath>
#include <stdexcept>
#include <AMReX_GpuPrint.H>
#include <AMReX_Extension.H>

namespace rocky
{

// Preserve host exceptions for the standalone audit. A failed device
// solve must stop the kernel before it can return an invalid state.
template <typename Exception>
[[noreturn]] AMREX_GPU_HOST_DEVICE inline void fail(const char* message)
{
    AMREX_IF_ON_HOST((throw Exception(message);))
    // AMReX device assertions can be disabled in release builds.
    AMREX_IF_ON_DEVICE((AMREX_DEVICE_PRINTF("rocky: %s\n", message);))
#ifdef AMREX_USE_CUDA
    AMREX_IF_ON_DEVICE((__trap(); __builtin_unreachable();))
#else
    AMREX_IF_ON_DEVICE((__builtin_trap();))
#endif
}

// A tie line has zero isothermal stiffness by construction. Carry that
// information through the change of coordinates to avoid cancellation
// between the two terms in dp/drho.
struct phase_energy_t {
    free_energy_t energy;
    Phase phase;
    bool flat = false;
};

AMREX_GPU_HOST_DEVICE inline free_energy_t cold_potential(Real rho, Real f, Real p, Real dpdr)
{
    const Real rho2 = rho * rho;
    return {f, p / rho2, 0, (dpdr - 2 * p / rho) / rho2, 0, 0};
}

// Analytic components naturally supply pressure and its derivatives.
// Store their contribution in the same (rho,T) basis as a tabulated F.
AMREX_GPU_HOST_DEVICE inline free_energy_t potential(Real rho, Real T, Real f, Real s, Real p, Real cv, Real dpdr, Real dpdT)
{
    const Real rho2 = rho * rho;
    return {f, p / rho2, -s, (dpdr - 2 * p / rho) / rho2, dpdT / rho2, -cv / T};
}

AMREX_GPU_HOST_DEVICE inline Result properties(const free_energy_t& a, Real rho, Real T, Phase phase)
{
    Result state{};
    state.phase = phase;
    free_energy::thermodynamics(a, rho, T, state);
    return state;
}

} // namespace rocky
#endif
