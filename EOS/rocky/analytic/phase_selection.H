#ifndef ROCKY_PHASE_SELECTION_H
#define ROCKY_PHASE_SELECTION_H
// Scalar ANEOSV for the two type-4 material definitions. See README.md.

namespace rocky {

inline Result Engine::select_phase(Real rho, Real temp)
{
    const int loc = state.anes.locsv[0];
    const auto* a = state.anes.ack + loc;
    state.anesqt.ipsqts = 1;
    state.anesqt.sqts[0] = std::sqrt(std::max(Real(1.e-10), temp));
    state.fnes.cmlt7 = a[70];
    state.fnes.ack46 = a[45];
    state.ane2.fkros = 1.e10;
    state.ane2.crhs2p = rho;
    state.ane2.crls2p = rho;
    Result q{};

    // Check the vapor dome first. ANE2PH may call the condensed-phase solver.
    if (rho < a[46] && temp < state.anes.tct[0] &&
        (temp > a[17] || rho < a[22])) {
        q = vapor_mixture(rho, temp, loc);
    }
    if (q.phase != Phase::condensed_vapor) {
        q.phase = Phase::single;
        if (state.melttrans.melt_curve_table == 1) {
            q = tabulated_melt(rho, temp, loc);
        } else if (state.fnes.ack46 > 0) {
            q = solve_melt(rho, temp, loc).state;
        }
        if (q.phase != Phase::melting) {
            q = single_phase(rho, temp, loc, q.phase);
        }
    }
    const Real cs2 = q.dpdr + temp * (q.dpdT*q.dpdT) / (q.cv * (rho*rho));
    q.cs = std::sqrt(std::max(Real(1.e-20), cs2));
    q.e += a[63];
    q.s += a[64];
    return q;
}
}
#endif
