#ifndef ROCKY_COEXISTENCE_H
#define ROCKY_COEXISTENCE_H

#include "single_phase.H"
#include <limits>
#include <utility>

namespace rocky
{

struct endpoint_t {
    Real rho, f;
    Result q;

    AMREX_GPU_HOST_DEVICE
    Real gibbs() const { return f + q.p / rho; }
};

struct tie_line_t {
    endpoint_t low, high;
};

// At fixed T the pressure, Clapeyron slope and endpoint responses are
// constant along a tie line. Compute them once for the volume solve.
struct coexistence_t {
    struct branch_t {
        Real rho, entropy, capacity;
    };
    branch_t low, high;
    Real pressure, dpdT, dense_f;
    Phase dense_phase;

    AMREX_GPU_HOST_DEVICE
    coexistence_t(const tie_line_t& line, Real T)
    {
        const auto& a = line.low;
        const auto& b = line.high;
        pressure = a.q.p;
        dense_f = b.f;
        dense_phase = b.q.phase;
        dpdT = (a.q.s - b.q.s) * a.rho * (b.rho / (b.rho - a.rho));

        // Differentiate the lever rule at fixed specific volume. Combining
        // the latent heat with ds_i/drho = -p_T/rho^2 leaves a square.
        // This avoids cancellation for exponentially small vapor densities.
        const auto branch = [&](const endpoint_t& point) {
            const auto& q = point.q;
            const Real shift = (dpdT - q.dpdT) / point.rho;
            return branch_t{point.rho, q.s, q.cv + T * shift * shift / q.dpdr};
        };
        low = branch(a);
        high = branch(b);
    }

    // ROCKY_PHYSICS_CHANGE ANE2PH — the common tangent is affine in
    // specific volume. Its pressure is constant across the tie line.
    AMREX_GPU_HOST_DEVICE
    phase_energy_t mixture(Real rho, Real T, Phase phase) const
    {
        const Real gap = high.rho - low.rho;
        const Real x = high.rho * (rho - low.rho) / (rho * gap);
        const Real y = low.rho * (high.rho - rho) / (rho * gap);
        const Real entropy = x * high.entropy + y * low.entropy;
        const Real cv = x * high.capacity + y * low.capacity;
        // Anchor the tangent at the dense phase and use the same pressure
        // as df/dv = -p. Interpolating the two rounded endpoint energies
        // instead can give a different slope on narrow melting intervals.
        const Real f = dense_f - (pressure / rho) * ((high.rho - rho) / high.rho);
        return {potential(rho, T, f, entropy, pressure, cv, 0, dpdT), phase, true};
    }
};

// Keep the full single-phase calculation out of each Newton call
// site and each quadrature point in the critical residual.
AMREX_GPU_HOST_DEVICE AMREX_NO_INLINE inline endpoint_t endpoint(const material_t& m, Real rho, Real T, Phase phase)
{
    const auto a = single_energy(m, rho, T, Model::equilibrium, phase == Phase::solid);
    return {rho, a.f, properties(a, rho, T, phase)};
}

// Near the critical point the two Gibbs energies agree to almost
// machine precision even before the iteration converges. Evaluate
// delta(p) - r_i delta(g) by integrating (r_i/r - 1) dp/dr along
// the same isotherm. Both endpoints are on the fluid branch here.
AMREX_GPU_HOST_DEVICE inline std::pair<Real, Real> critical_residual(const material_t& m, Real T, Real rl, Real rh)
{
    constexpr Real nodes[] = {0.1834346424956498, 0.5255324099163290, 0.7966664774136267,
                              0.9602898564975363};
    constexpr Real weights[] = {0.3626837833783620, 0.3137066458778873, 0.2223810344533745,
                                0.1012285362903763};
    Real low = 0, high = 0;
    const Real half_width = (rh - rl) / 2;
    for (int i = 0; i < 4; ++i) {
        for (Real sign : {-1., 1.}) {
            const Real r = (rh + rl) / 2 + sign * nodes[i] * half_width;
            const Real scale = weights[i] * endpoint(m, r, T, Phase::fluid).q.dpdr / r;
            low += (rh - r) * scale;
            high += (rl - r) * scale;
        }
    }
    return {half_width * low, half_width * high};
}

enum class Transition { sublimation, vaporization, melting };

// Newton iteration in ln(rho). At fixed T, dg/d ln(rho) = dp/drho.
// Eliminate the pressure increment before dividing by the density gap,
// so the dilute endpoint never needs to resolve the dense pressure to
// relative accuracy at the exponentially small saturation pressure.
AMREX_GPU_HOST_DEVICE inline tie_line_t common_tangent(const material_t& m, Real T, Real rl, Real rh, Transition transition)
{
    const Phase dense = transition == Transition::vaporization ? Phase::fluid : Phase::solid;
    for (int iteration = 0; iteration < 60; ++iteration) {
        const auto low = endpoint(m, rl, T, Phase::fluid);
        const auto high = endpoint(m, rh, T, dense);
        if (!(low.q.dpdr > 0 && high.q.dpdr > 0 && rh > rl)) {
            fail<std::runtime_error>("rocky phase endpoints outside stable branches");
        }
        const Real dp = low.q.p - high.q.p;
        const Real dg = low.gibbs() - high.gibbs();
        const bool near_critical = dense == Phase::fluid && rh - rl < 0.15;
        const auto [left, right] = near_critical
                                       ? critical_residual(m, T, rl, rh)
                                       : std::pair<Real, Real>{dp - rh * dg, dp - rl * dg};
        const Real dl = left / ((rh - rl) * low.q.dpdr);
        const Real dh = right / ((rh - rl) * high.q.dpdr);
        if (std::max(std::abs(dl), std::abs(dh)) < 2.e-10) {
            // Near criticality, the density updates are limited by noise
            // in the stiffness integral as the two endpoints merge.
            if (near_critical) {
                return {low, high};
            }
            // A tiny relative density update can still change the pressure
            // by more than the entire saturation pressure near the triple
            // point. Apply the final Newton correction before returning.
            const auto corrected_low = endpoint(m, rl + rl * dl, T, Phase::fluid);
            Real corrected_rh = rh + rh * dh;
            if (transition == Transition::sublimation && low.q.p < 1.e-8 * rh * high.q.dpdr) {
                // Saturation pressure can be smaller than the change in
                // solid pressure over one density ulp. Bracket it from above.
                corrected_rh += 8 * std::numeric_limits<Real>::epsilon() * rh;
            }
            return {corrected_low, endpoint(m, corrected_rh, T, dense)};
        }
        rl *= std::exp(std::clamp(dl, -10.0, 1.0));
        rh *= std::exp(std::clamp(dh, -0.1, 0.1));
    }
    fail<std::runtime_error>("rocky common tangent did not converge");
}

// The free energy difference between liquid and solid is quadratic
// after dividing by rho^0.1. Its first zero lies between the two
// equilibrium densities. Estimate their separation from the bulk moduli.
AMREX_GPU_HOST_DEVICE inline Real melt_crossing(const material_t& m, Real T)
{
    const Real discriminant = m.melt_high * m.melt_high - 4 * m.melt_sqrt * std::sqrt(T) * m.melt_low;
    if (discriminant <= 0) {
        fail<std::domain_error>("no real melting density");
    }
    // Keep speculative square roots safe above the melt interval.
    // The domain check still rejects a nonpositive discriminant.
    return std::pow(-2 * m.melt_low / (m.melt_high + std::sqrt(std::abs(discriminant))), 10);
}

AMREX_GPU_HOST_DEVICE inline tie_line_t melt_boundary(const material_t& m, Real T, Real crossing)
{
    const auto solid = endpoint(m, crossing, T, Phase::solid);
    const auto liquid = endpoint(m, crossing, T, Phase::fluid);
    const Real width = (liquid.q.p - solid.q.p) / (liquid.q.dpdr + solid.q.dpdr);
    return common_tangent(m, T, crossing - width, crossing + width, Transition::melting);
}

} // namespace rocky
#endif
