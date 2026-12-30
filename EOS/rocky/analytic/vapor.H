#ifndef ROCKY_VAPOR_H
#define ROCKY_VAPOR_H

// Condensed matter and vapor coexistence, adapted from ANE2PH. See README.md.
namespace rocky {

struct saturation_point_t {
    Real rho;
    Real drho_dT;
};

// The saturation table starts at the critical point and descends in T.
// In the first interval the density gap closes as (Tc - T)^(1/3).
inline saturation_point_t saturation_point(Real T, Real hot, Real cold,
                                           Real rho_hot, Real rho_cold, bool critical)
{
    const Real width = hot - cold;
    if (critical) {
        const Real weight = std::pow((hot - T) / width, 1.0 / 3.0);
        return {rho_hot + (rho_cold - rho_hot) * weight,
                (rho_hot - rho_cold) * weight / ((hot - T) * 3)};
    }
    return {((T - cold) * rho_hot + (hot - T) * rho_cold) / width,
            (rho_hot - rho_cold) / width};
}

inline Result Engine::vapor_mixture(Real rho, Real T, int offset)
{
    const auto& table = state.anes;
    const int first = table.lockp[0] - 1;
    int hot = first;
    int cold = table.lockpl[0] - 1;
    while (cold - hot > 1) {
        const int mid = (hot + cold) / 2;
        if (T > table.ttwo[mid]) {
            cold = mid;
        } else {
            hot = mid;
        }
    }
    const auto boundary = [&](const auto& densities) {
        return saturation_point(T, table.ttwo[hot], table.ttwo[cold],
                                densities[hot], densities[cold], hot == first);
    };
    const auto dense = boundary(table.rsol);
    const auto gas = boundary(table.rvap);
    const Real rd = dense.rho;
    const Real rv = gas.rho;
    if (rho >= 1.03 * rd || rho <= rv) { return {}; }

    const auto vapor = single_phase(rv, T, offset, Phase::fluid);
    const Real gap = rd - rv;
    if (rho > rd) {
        // The interpolated boundary can leave a narrow region of negative
        // pressure mismatch. Continue the vapor pressure until the dense
        // branch reaches it, retaining the local caloric properties.
        auto q = single_phase(rho, T, offset, Phase::condensed_vapor);
        if (q.p >= vapor.p) { return {}; }
        const auto edge = single_phase(rd, T, offset, Phase::single);
        q.p = vapor.p;
        q.dpdr = 0;
        q.dpdT = (vapor.s - edge.s) * (rd * rv) / gap;
        return q;
    }

    // Only the interval touching the triple point needs a melt solve.
    Result condensed{};
    const Real melt_T = table.ack[offset + 17];
    if (state.fnes.ack46 > 0 && table.ttwo[hot] == melt_T) {
        condensed = solve_melt(rd, T, offset).state;
    } else {
        condensed.phase = state.fnes.ack46 > 0 && table.ttwo[hot] < melt_T ? Phase::solid : Phase::fluid;
    }
    if (condensed.phase != Phase::melting) {
        condensed = single_phase(rd, T, offset, condensed.phase);
    }

    const Real vapor_volume = (rd - rho) / gap;
    const Real dense_volume = (rho - rv) / gap;
    const Real xd = rd * dense_volume / rho;
    const Real xv = rv * vapor_volume / rho;
    Result q{};
    q.phase = Phase::condensed_vapor;
    q.e = xd * condensed.e + xv * vapor.e;
    q.s = xd * condensed.s + xv * vapor.s;
    q.p = vapor.p;
    q.dpdT = (vapor.s - condensed.s) * rd * rv / gap;

    // Preserve the source's pressure ramp over the densest 0.5% of the
    // interval when the two interpolated endpoints disagree in pressure.
    const Real start = rd * 0.995 + rv * (1 - 0.995);
    if (condensed.p > vapor.p && rho > start) {
        q.p = (condensed.p * (rho - start) + vapor.p * (rd - rho)) / (rd - start);
        q.dpdr = (condensed.p - vapor.p) / (rd - start);
    }

    const Real dxd_dT = -(rd * vapor_volume * gas.drho_dT + rv * dense_volume * dense.drho_dT) /
                        (rho * gap);
    q.cv = dxd_dT * (condensed.e - vapor.e) +
           xd * boundary_heat_capacity(condensed, T, rd, dense.drho_dT) +
           xv * boundary_heat_capacity(vapor, T, rv, gas.drho_dT);
    return q;
}

}
#endif
