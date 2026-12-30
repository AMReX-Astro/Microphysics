#ifndef ROCKY_ANEOSV_H
#define ROCKY_ANEOSV_H
// Scalar ANEOSV for the two type-4 material definitions. See license.txt.


namespace rocky {

inline Result Engine::aneosv(Real rho, Real temp)
{
    int index = 1;
    int loc = state.anes.locsv[0];
    auto& a = state.anes.ack;
    state.anesqt.ipsqts = 1;
    state.anesqt.sqts[0] = std::sqrt(std::max(Real(1.e-10), temp));
    state.fnes.cmlt7 = a[loc+70];
    state.fnes.ack46 = a[loc+45];
    state.ane2.fkros = 1.e10;
    state.ane2.crhs2p = rho;
    state.ane2.crls2p = rho;
    Result q{};
    q.phase = 1;

    // Check the vapor dome first. ANE2PH may call the condensed-phase solver.
    if (rho < a[loc+46] && temp < state.anes.tct[0] &&
        (temp > a[loc+17] || rho < a[loc+22])) {
        ane2ph(&temp, &rho, &index, &q.p, &q.e, &q.s, &q.cv, &q.dpdT, &q.dpdr, &loc, &q.phase);
    }
    if (q.phase != 2) {
        if (state.melttrans.melt_curve_table == 1) {
            ane2ph_melt(&temp, &rho, &index, &q.p, &q.e, &q.s, &q.cv, &q.dpdT, &q.dpdr, &loc, &q.phase);
        } else if (state.fnes.ack46 > 0) {
            int phase = 0;
            anelsm(&temp, &rho, &q.dpdT, &q.dpdr, &loc, &phase);
            q.phase = phase < 2 ? 4 : (phase == 2 ? 5 : 6);
            if (q.phase == 5) {
                const auto& mix = state.bnes;
                q.p = mix.pm;
                q.e = mix.em;
                q.s = mix.sm;
                q.cv = mix.cvm;
                q.dpdT = mix.dpdtm;
                q.dpdr = mix.dpdrm;
            }
        }
        if (q.phase != 5) {
            if (q.phase == 4) { state.fnes.cmlt7 = -1; }
            aneos1(&temp, &rho, &q.p, &q.e, &q.s, &q.cv, &q.dpdT, &q.dpdr, &loc);
            if (q.phase == 4) { state.fnes.cmlt7 = 0; }
        }
    }
    const Real cs2 = q.dpdr + temp * (q.dpdT*q.dpdT) / (q.cv * (rho*rho));
    q.cs = std::sqrt(std::max(Real(1.e-20), cs2));
    q.e += a[loc+63];
    q.s += a[loc+64];
    return q;
}
}
#endif
