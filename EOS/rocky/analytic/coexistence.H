#ifndef ROCKY_COEXISTENCE_H
#define ROCKY_COEXISTENCE_H

// Thermodynamics shared by ANELSM and ANE2PH. See README.md.
namespace rocky {

// Specific energy derivative along a phase boundary rho(T).
inline Real boundary_heat_capacity(const Result& q, Real T, Real rho, Real drho_dT)
{
    return q.cv + (q.p - T * q.dpdT) * drho_dT / (rho * rho);
}

// At fixed T, the lever rule applies to specific volumes. Differentiating
// the resulting mass fractions at fixed total density supplies the latent
// heat contribution to cv.
inline Result melt_mixture(Real rho, Real T, Real rs, Real rl,
                           const Result& solid, const Result& liquid)
{
    const Real gap = rs - rl;
    const Real denominator = rho * gap;
    const Real xs = rs * (rho - rl) / denominator;
    const Real xl = rl * (rs - rho) / denominator;

    // ROCKY_PHYSICS_CHANGE ANE2PH_MELT — use the local Clapeyron slope.
    // The table path used a saved DPDTM from an earlier equilibrium solve.
    // Both boundaries must track the same saturation pressure at this T
    // for the latent heat to be independent of evaluation order.
    const Real slope = (liquid.s - solid.s) * (rs * rl / gap);
    const Real drl_dT = (slope - liquid.dpdT) / liquid.dpdr;
    const Real drs_dT = (slope - solid.dpdT) / solid.dpdr;
    const Real dxs_dT = -rho * (rl * (rho - rl) * drs_dT + rs * (rs - rho) * drl_dT) /
                        (denominator * denominator);

    Result q{};
    q.phase = Phase::melting;
    q.p = xs * solid.p + xl * liquid.p;
    q.e = xs * solid.e + xl * liquid.e;
    q.s = xs * solid.s + xl * liquid.s;
    q.dpdT = slope;
    q.dpdr = 0;
    q.cv = dxs_dT * (solid.e - liquid.e) +
           xs * boundary_heat_capacity(solid, T, rs, drs_dT) +
           xl * boundary_heat_capacity(liquid, T, rl, drl_dT);
    return q;
}

inline Result Engine::single_phase(Real rho, Real T, int offset, Phase phase)
{
    Result q{};
    q.phase = phase;
    if (phase == Phase::solid) { state.fnes.cmlt7 = -1; }
    aneos1(&T, &rho, &q.p, &q.e, &q.s, &q.cv, &q.dpdT, &q.dpdr, &offset);
    if (phase == Phase::solid) { state.fnes.cmlt7 = 0; }
    return q;
}

inline Phase Engine::melt_region(Real rho, Real T, int offset) const
{
    const auto* a = state.anes.ack + offset;
    if (T > a[17]) {
        if (rho <= a[46] || T >= a[47]) { return Phase::fluid; }
    } else {
        if (rho >= state.fnes.ack46) { return Phase::solid; }
        if (rho < a[22]) { return Phase::fluid; }
        if (T < a[48]) { return Phase::solid; }
    }
    return Phase::undetermined; // Need the actual coexistence densities.
}

// The melt table is ordered by increasing temperature.
inline Result Engine::tabulated_melt(Real rho, Real T, int offset)
{
    Result q{};
    q.phase = melt_region(rho, T, offset);
    if (q.phase != Phase::undetermined) { return q; }

    const auto& table = state.melttrans;
    const int last = table.numtmc[0] - 1;
    if (last < 1) { throw std::runtime_error("rocky needs two melt table entries"); }
    if (T <= table.tmc[0]) { return Result{.phase = Phase::solid}; }
    if (T >= table.tmc[last] || rho <= table.rlmc[0]) { return Result{.phase = Phase::fluid}; }
    if (rho >= table.rsmc[last]) { return Result{.phase = Phase::solid}; }

    const auto hi = std::lower_bound(table.tmc, table.tmc + last + 1, T) - table.tmc;
    const auto lo = hi - 1;
    const auto interpolate = [&](const auto& values) {
        return ((T - table.tmc[lo]) * values[hi] + (table.tmc[hi] - T) * values[lo]) /
               (table.tmc[hi] - table.tmc[lo]);
    };
    const Real rs = interpolate(table.rsmc);
    const Real rl = interpolate(table.rlmc);
    if (rho >= rs) { return Result{.phase = Phase::solid}; }
    if (rho <= rl) { return Result{.phase = Phase::fluid}; }
    const auto solid = single_phase(rs, T, offset, Phase::solid);
    const auto liquid = single_phase(rl, T, offset, Phase::fluid);
    return melt_mixture(rho, T, rs, rl, solid, liquid);
}

}
#endif
