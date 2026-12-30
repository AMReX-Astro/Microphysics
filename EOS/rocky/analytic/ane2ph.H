#ifndef ROCKY_ANE2PH_H
#define ROCKY_ANE2PH_H
// M-ANEOS mechanical port. See license.txt and README.md.

namespace rocky {
inline void Engine::ane2ph(Real *t, Real *r, int *mat, Real *p, Real *e, Real *s, Real *cv, Real *dpdt,
                    Real *dpdr, int *loc, int *kpa)
{
    constexpr Real constant_4 = .33333333333333331;
    int i_tmp1{};
    Real d_tmp1{};
    Real e1{}, e2{};
    int k1{};
    Real p1{}, p2{}, r1{}, r2{}, s2{}, s1{};
    int k9{};
    Real x1{}, x2{}, x3{}, x4{}, x5{};
    int kj{}, kk{};
    Real dt{}, tl{}, tu{}, fk1{}, fk2{}, cv1{}, cv2{}, r1p{}, r2p{}, dpdr1{}, dpdr2{}, dpdt1{}, dpdt2{};
    k1 = state.anes.lockp[*mat - 1];
    kj = state.anes.lockpl[*mat - 1];
L10:
    kk = (k1 + kj) / 2;
    if (k1 != kk) {
        if (*t > state.anes.ttwo[kk - 1]) {
            kj = kk;
        } else {
            k1 = kk;
        }
        goto L10;
    }
    tl = state.anes.ttwo[kj - 1];
    tu = state.anes.ttwo[kk - 1];
    if (kk > state.anes.lockp[*mat - 1]) {
        goto L30;
    }
    d_tmp1 = (tu - *t) / (tu - tl);
    x1 = std::pow(d_tmp1, constant_4);
    r1 = state.anes.rsol[kk - 1] + (state.anes.rsol[kj - 1] - state.anes.rsol[kk - 1]) * x1;
    if (*r >= r1 * 1.03) {
        goto L40;
    }
    r2 = state.anes.rvap[kk - 1] - (state.anes.rvap[kk - 1] - state.anes.rvap[kj - 1]) * x1;
    if (*r <= r2) {
        goto L40;
    }
    r1p = (state.anes.rsol[kk - 1] - state.anes.rsol[kj - 1]) * x1 / ((tu - *t) * 3.);
    r2p = (state.anes.rvap[kk - 1] - state.anes.rvap[kj - 1]) * x1 / ((tu - *t) * 3.);
    goto L50;
L30:
    dt = tu - tl;
    r1 = ((*t - tl) * state.anes.rsol[kk - 1] + (tu - *t) * state.anes.rsol[kj - 1]) / dt;
    if (*r >= r1 * 1.03) {
        goto L40;
    }
    r2 = ((*t - tl) * state.anes.rvap[kk - 1] + (tu - *t) * state.anes.rvap[kj - 1]) / dt;
    if (*r > r2) {
        goto L50;
    }
L40:
    *kpa = 1;
    goto L180;
L50:
    *kpa = 2;
    aneos1(t, &r2, &p2, &e2, &s2, &cv2, &dpdt2, &dpdr2, loc);
    fk2 = state.ane2.fkros;
    state.ane2.crhs2p = state.ane2.zbar;
    if (*r <= r1) {
        goto L60;
    }
    aneos1(t, r, p, e, s, cv, dpdt, dpdr, loc);
    if (*p >= p2) {
        goto L40;
    }
    aneos1(t, &r1, &p1, &e1, &s1, &cv1, &dpdt1, &dpdr1, loc);
    *p = p2;
    *dpdr = 0.;
    *dpdt = (s2 - s1) * (r1 * r2) / (r1 - r2);
    r1 = *r;
    goto L170;
L60:
    if (state.fnes.ack46 <= 0.) {
        goto L110;
    } else {
        goto L70;
    }
L70:
    if ((d_tmp1 = tu - state.anes.ack[*loc + 17]) < 0.) {
        goto L80;
    } else if (d_tmp1 == 0) {
        goto L90;
    } else {
        goto L110;
    }
L80:
    state.fnes.cmlt7 = -1.;
    aneos1(t, &r1, &p1, &e1, &s1, &cv1, &dpdt1, &dpdr1, loc);
    fk1 = state.ane2.fkros;
    state.fnes.cmlt7 = 0.;
    goto L120;
L90:
    k9 = 0;
    anelsm(t, &r1, &x1, &x2, loc, &k9);
    if ((i_tmp1 = k9 - 2) < 0) {
        goto L80;
    } else if (i_tmp1 == 0) {
        goto L100;
    } else {
        goto L110;
    }
L100:
    p1 = state.bnes.pm;
    e1 = state.bnes.em;
    s1 = state.bnes.sm;
    cv1 = state.bnes.cvm;
    dpdt1 = state.bnes.dpdtm;
    dpdr1 = state.bnes.dpdrm;
    fk1 = state.ane2.fkros;
    goto L120;
L110:
    aneos1(t, &r1, &p1, &e1, &s1, &cv1, &dpdt1, &dpdr1, loc);
    fk1 = state.ane2.fkros;
L120:
    x3 = r1 - r2;
    x1 = (r1 - *r) / x3;
    x2 = (*r - r2) / x3;
    state.mix.fm1 = r1 * x2 / *r;
    state.mix.fm2 = r2 * x1 / *r;
    *e = state.mix.fm1 * e1 + state.mix.fm2 * e2;
    *s = state.mix.fm1 * s1 + state.mix.fm2 * s2;
    state.ane2.fkros = state.mix.fm1 * fk1 + state.mix.fm2 * fk2;
    state.ane2.zbar = state.mix.fm1 * state.ane2.crhs2p + state.mix.fm2 * state.ane2.zbar;
    if (p1 <= p2) {
        goto L130;
    }
    *dpdr = r1 * .995 + r2 * .0050000000000000044;
    if (*r <= *dpdr) {
        goto L130;
    }
    x4 = r1 - *dpdr;
    *p = (p1 * (*r - *dpdr) + p2 * (r1 - *r)) / x4;
    *dpdr = (p1 - p2) / x4;
    goto L140;
L130:
    *p = p2;
    *dpdr = 0.;
L140:
    *dpdt = (s2 - s1) * r1 * r2 / x3;
    if (kk != state.anes.lockp[*mat - 1]) {
        x4 = (state.anes.rvap[kk - 1] - state.anes.rvap[kj - 1]) / dt;
        x5 = (state.anes.rsol[kk - 1] - state.anes.rsol[kj - 1]) / dt;
    } else {
        x4 = r2p;
        x5 = r1p;
    }
    x3 = -(r1 * x1 * x4 + r2 * x2 * x5) / (*r * x3);
    d_tmp1 = r1;
    x1 = cv1 + (p1 - *t * dpdt1) * x5 / (d_tmp1 * d_tmp1);
    d_tmp1 = r2;
    x2 = cv2 + (p2 - *t * dpdt2) * x4 / (d_tmp1 * d_tmp1);
    *cv = x3 * (e1 - e2) + state.mix.fm1 * x1 + state.mix.fm2 * x2;
L170:
    state.ane2.crhs2p = r1;
    state.ane2.crls2p = r2;
L180:
    return;
}
inline void Engine::ane2ph_melt(Real *t, Real *rho, int *mat, Real *p, Real *e, Real *s, Real *cv, Real *dpdt,
                         Real *dpdr, int *loc, int *kpa)
{

    Real d_tmp1{}, d_tmp2{};
    int k1{};
    Real x1{}, x2{}, el{};
    int kj{}, kk{};
    Real dt{}, es{}, pl{}, rl{}, sl{}, tl{}, ps{}, rs{}, ss{}, tu{}, fkl{}, fks{}, cvl{}, cvs{}, drs{}, drl{}, dpdrl{}, dpdtl{}, drldt{}, dpdrs{}, dpdts{}, drsdt{};
    if (*t <= state.anes.ack[*loc + 17]) {
        if (*rho >= state.fnes.ack46) {
            *kpa = 4;
            return;
        } else if (*rho < state.anes.ack[*loc + 22]) {
            *kpa = 6;
            return;
        } else if (*t < state.anes.ack[*loc + 48]) {
            *kpa = 4;
            return;
        }
    } else {
        if (*rho <= state.anes.ack[*loc + 46] || *t >= state.anes.ack[*loc + 47]) {
            *kpa = 6;
            return;
        }
    }
    k1 = (*mat - 1) * 1000 + 1;
    kj = k1 + state.melttrans.numtmc[*mat - 1] - 1;
    if (*t <= state.melttrans.tmc[k1 - 1]) {
        *kpa = 4;
        return;
    } else if (*t >= state.melttrans.tmc[kj - 1]) {
        *kpa = 6;
        return;
    } else if (*rho <= state.melttrans.rlmc[k1 - 1]) {
        *kpa = 6;
        return;
    } else if (*rho >= state.melttrans.rsmc[kj - 1]) {
        *kpa = 4;
        return;
    }
    kk = (k1 + kj) / 2;
    while (k1 != kk) {
        if (*t > state.melttrans.tmc[kk - 1]) {
            k1 = kk;
        } else {
            kj = kk;
        }
        kk = (k1 + kj) / 2;
    }
    tl = state.melttrans.tmc[kk - 1];
    tu = state.melttrans.tmc[kj - 1];
    dt = tu - tl;
    rs = ((*t - tl) * state.melttrans.rsmc[kj - 1] + (tu - *t) * state.melttrans.rsmc[kk - 1]) / dt;
    rl = ((*t - tl) * state.melttrans.rlmc[kj - 1] + (tu - *t) * state.melttrans.rlmc[kk - 1]) / dt;
    if (*rho >= rs) {
        *kpa = 4;
        return;
    } else if (*rho <= rl) {
        *kpa = 6;
        return;
    }
    *kpa = 5;
    state.fnes.cmlt7 = -1.;
    aneos1(t, &rs, &ps, &es, &ss, &cvs, &dpdts, &dpdrs, loc);
    fks = state.ane2.fkros;
    state.fnes.cmlt7 = 0.;
    aneos1(t, &rl, &pl, &el, &sl, &cvl, &dpdtl, &dpdrl, loc);
    fkl = state.ane2.fkros;
    x2 = *rho * (rs - rl);
    drs = rs * (*rho - rl) / x2;
    drl = rl * (rs - *rho) / x2;
    *dpdt = (sl - ss) * (rs * rl / (rs - rl));
    drldt = (state.bnes.dpdtm - dpdtl) / dpdrl;
    drsdt = (state.bnes.dpdtm - dpdts) / dpdrs;
    d_tmp1 = x2;
    x1 = -(*rho) * (rl * (*rho - rl) * drsdt + rs * (rs - *rho) * drldt) / (d_tmp1 * d_tmp1);
    *e = drs * es + drl * el;
    *s = drs * ss + drl * sl;
    state.ane2.fkros = drs * fks + drl * fkl;
    d_tmp1 = rs;
    d_tmp2 = rl;
    *cv = x1 * (es - el) + drs * (cvs + (ps - *t * dpdts) * drsdt / (d_tmp1 * d_tmp1)) +
          drl * (cvl + (pl - *t * dpdtl) * drldt / (d_tmp2 * d_tmp2));
    *dpdr = 0.;
    *p = drs * ps + drl * pl;
    state.ane2.crhs2p = rs;
    state.ane2.crls2p = rl;
    return;
}
} // namespace rocky
#endif
