#ifndef ROCKY_REFERENCE_H
#define ROCKY_REFERENCE_H

#include "single_phase.H"

// Regression path only. Match the discretization and phase decisions of
// the Stewart decks so model changes can be distinguished from port errors.
namespace rocky::reference
{

inline Result single(const material_t& m, Real rho, Real T, Phase phase)
{
    auto a = single_energy(m, rho, T, Model::upstream, phase == Phase::solid);
    return properties(a, rho, T, phase);
}

// Specific energy derivative along a phase boundary rho(T).
inline Real boundary_heat_capacity(const Result& q, Real T, Real rho, Real drho_dT)
{
    return q.cv + (q.p - T * q.dpdT) * drho_dT / (rho * rho);
}

// At fixed T, the lever rule applies to specific volumes. Differentiating
// the resulting mass fractions at fixed total density supplies the latent
// heat contribution to cv.
inline Result melt_mixture(Real rho, Real T, Real rs, Real rl, const Result& solid, const Result& liquid)
{
    const Real gap = rs - rl;
    const Real denominator = rho * gap;
    const Real xs = rs * (rho - rl) / denominator;
    const Real xl = rl * (rs - rho) / denominator;

    const Real slope = (liquid.s - solid.s) * (rs * rl / gap);
    const Real drl_dT = (slope - liquid.dpdT) / liquid.dpdr;
    const Real drs_dT = (slope - solid.dpdT) / solid.dpdr;
    const Real dxs_dT =
        -rho * (rl * (rho - rl) * drs_dT + rs * (rs - rho) * drl_dT) / (denominator * denominator);

    Result q{};
    q.phase = Phase::melting;
    q.p = xs * solid.p + xl * liquid.p;
    q.e = xs * solid.e + xl * liquid.e;
    q.s = xs * solid.s + xl * liquid.s;
    q.dpdT = slope;
    q.dpdr = 0;
    q.cv = dxs_dT * (solid.e - liquid.e) + xs * boundary_heat_capacity(solid, T, rs, drs_dT) +
           xl * boundary_heat_capacity(liquid, T, rl, drl_dT);
    return q;
}

inline Phase melt_region(const material_t& m, Real rho, Real T)
{
    if (T > m.triple_T) {
        if (rho <= m.liquid_ref || T >= m.melt_max_T) {
            return Phase::fluid;
        }
    } else {
        if (rho >= m.solid_ref) {
            return Phase::solid;
        }
        if (rho < m.melt_min_rho) {
            return Phase::fluid;
        }
        if (T < m.melt_min_T) {
            return Phase::solid;
        }
    }
    return Phase::undetermined; // Need the actual coexistence densities.
}

inline Result melt(const material_t& m, Real rho, Real T)
{
    const auto phase = melt_region(m, rho, T);
    if (phase != Phase::undetermined) {
        return single(m, rho, T, phase);
    }
    Real rl, rs;
    // Start with the reference melt densities or their high-T extrapolation.
    // Retry once with a smaller fractional Newton step if the solve fails.
    for (Real limit : {0.02, 0.01}) {
        rl = m.liquid_ref;
        rs = m.solid_ref;
        if (T > m.triple_T) {
            rl += (T - m.triple_T) / m.liquid_slope;
            if (rho <= rl) {
                return single(m, rho, T, Phase::fluid);
            }
            rs = rl * m.solid_ref / m.liquid_ref;
            if (T <= m.solid_limit_T && T < m.triple_T + m.solid_slope * (rho - m.rho_ref)) {
                return single(m, rho, T, Phase::solid);
            }
            if (rho > rs) {
                limit = 0.05;
                rl = rho * 0.99;
                rs = rho * 1.01;
            }
        }

        for (int iteration = 1; iteration <= 500; ++iteration) {
            // Disable melting to evaluate the solid branch alone.
            const auto solid = single(m, rs, T, Phase::solid);
            if (solid.dpdr <= 0) {
                break;
            }
            const auto liquid = single(m, rl, T, Phase::fluid);
            if (liquid.dpdr <= 0) {
                break;
            }

            // Solve p_l = p_s and g_l = g_s together. At fixed temperature
            // dg = dp/rho, so the Jacobian needs only the two compressibilities.
            const Real dp = liquid.p - solid.p;
            const Real gl = liquid.e - T * liquid.s + liquid.p / rl;
            const Real gs = solid.e - T * solid.s + solid.p / rs;
            const Real denominator = solid.dpdr * (1 / rs - 1 / rl);
            if (denominator == 0) {
                break;
            }
            Real drs = (gl - gs - dp / rl) / denominator;
            Real drl = (drs * solid.dpdr - dp) / liquid.dpdr;
            if (rho > rs * 1.04 && drl < 0 && drs < 0) {
                return single(m, rho, T, Phase::solid);
            }
            if (rho * 1.04 < rl && drl > 0 && drs > 0) {
                return single(m, rho, T, Phase::fluid);
            }
            if (std::abs(drl) <= rl * 1.e-7) {
                if (rho <= rl) {
                    return single(m, rho, T, Phase::fluid);
                }
                if (rho >= rs) {
                    return single(m, rho, T, Phase::solid);
                }
                return melt_mixture(rho, T, rs, rl, solid, liquid);
            }
            if (iteration == 500) {
                break;
            }
            if (iteration >= 400) {
                drs *= 0.1;
                drl *= 0.1;
            }
            rs += std::clamp(drs, -limit * rs, limit * rs);
            rl += std::clamp(drl, -limit * rl, limit * rl);
            if (rs <= rl) {
                rs = rl * 1.00001;
            }
        }
    }
    throw std::runtime_error("rocky reference melt solve failed");
}

struct saturation_point_t {
    Real rho;
    Real drho_dT;
};

// The saturation table starts at the critical point and descends in T.
// In the first interval the density gap closes as (Tc - T)^(1/3).
inline saturation_point_t saturation_point(Real T, Real hot, Real cold, Real rho_hot, Real rho_cold,
                                           bool critical)
{
    const Real width = hot - cold;
    if (critical) {
        const Real weight = std::pow((hot - T) / width, 1.0 / 3.0);
        return {rho_hot + (rho_cold - rho_hot) * weight,
                (rho_hot - rho_cold) * weight / ((hot - T) * 3)};
    }
    return {((T - cold) * rho_hot + (hot - T) * rho_cold) / width, (rho_hot - rho_cold) / width};
}

inline Result vapor_mixture(const material_t& m, Real rho, Real T)
{
    const auto curve = m.saturation;
    std::size_t hot = 0;
    std::size_t cold = curve.size() - 1;
    while (cold - hot > 1) {
        const auto mid = (hot + cold) / 2;
        if (T > curve[mid].T) {
            cold = mid;
        } else {
            hot = mid;
        }
    }
    const auto& a = curve[hot];
    const auto& b = curve[cold];
    const auto dense = saturation_point(T, a.T, b.T, a.condensed, b.condensed, hot == 0);
    const auto gas = saturation_point(T, a.T, b.T, a.vapor, b.vapor, hot == 0);
    const Real rd = dense.rho;
    const Real rv = gas.rho;
    if (rho >= 1.03 * rd || rho <= rv) {
        return {};
    }

    const auto vapor = single(m, rv, T, Phase::fluid);
    const Real gap = rd - rv;
    if (rho > rd) {
        // The interpolated boundary can leave a narrow region of negative
        // pressure mismatch. Continue the vapor pressure until the dense
        // branch reaches it, retaining the local caloric properties.
        auto q = single(m, rho, T, Phase::condensed_vapor);
        if (q.p >= vapor.p) {
            return {};
        }
        const auto edge = single(m, rd, T, Phase::single);
        q.p = vapor.p;
        q.dpdr = 0;
        q.dpdT = (vapor.s - edge.s) * (rd * rv) / gap;
        return q;
    }

    // Only the interval touching the triple point needs a melt solve.
    const auto condensed = a.T == m.triple_T
                               ? melt(m, rd, T)
                               : single(m, rd, T, a.T < m.triple_T ? Phase::solid : Phase::fluid);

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

    const Real dxd_dT =
        -(rd * vapor_volume * gas.drho_dT + rv * dense_volume * dense.drho_dT) / (rho * gap);
    q.cv = dxd_dT * (condensed.e - vapor.e) +
           xd * boundary_heat_capacity(condensed, T, rd, dense.drho_dT) +
           xv * boundary_heat_capacity(vapor, T, rv, gas.drho_dT);
    return q;
}

inline Result evaluate(const material_t& m, Real rho, Real T)
{
    if (rho < m.liquid_ref && T < m.saturation.front().T && (T > m.triple_T || rho < m.melt_min_rho)) {
        const auto q = vapor_mixture(m, rho, T);
        if (q.phase == Phase::condensed_vapor) {
            return q;
        }
    }
    return melt(m, rho, T);
}

} // namespace rocky::reference
#endif
