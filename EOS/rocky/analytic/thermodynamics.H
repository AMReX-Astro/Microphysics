#ifndef ROCKY_THERMODYNAMICS_H
#define ROCKY_THERMODYNAMICS_H

#include <free_energy.H>
#include "materials.H"
#include <cmath>
#include <stdexcept>

namespace rocky
{

// A tie line has zero isothermal stiffness by construction. Carry that
// information through the change of coordinates to avoid cancellation
// between the two terms in dp/drho.
struct phase_energy_t {
    free_energy_t energy;
    Phase phase;
    bool flat = false;
};

inline free_energy_t cold_potential(Real rho, Real f, Real p, Real dpdr)
{
    const Real rho2 = rho * rho;
    return {f, p / rho2, 0, (dpdr - 2 * p / rho) / rho2, 0, 0};
}

// Analytic components naturally supply pressure and its derivatives.
// Store their contribution in the same (rho,T) basis as a tabulated F.
inline free_energy_t potential(Real rho, Real T, Real f, Real s, Real p, Real cv, Real dpdr, Real dpdT)
{
    const Real rho2 = rho * rho;
    return {f, p / rho2, -s, (dpdr - 2 * p / rho) / rho2, dpdT / rho2, -cv / T};
}

inline Result properties(const free_energy_t& a, Real rho, Real T, Phase phase)
{
    const Real rho2 = rho * rho;
    return {.p = rho2 * a.dfdr,
            .e = a.f - T * a.dfdT,
            .s = -a.dfdT,
            .cv = -T * a.d2fdT2,
            .dpdT = rho2 * a.d2fdrdT,
            .dpdr = rho2 * a.d2fdr2 + 2 * rho * a.dfdr,
            .cs = 0,
            .phase = phase};
}

} // namespace rocky
#endif
