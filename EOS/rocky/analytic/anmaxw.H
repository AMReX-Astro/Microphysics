#ifndef ROCKY_ANMAXW_H
#define ROCKY_ANMAXW_H
// M-ANEOS mechanical port. See license.txt and README.md.

namespace rocky {
inline void Engine::anmaxw(Real *t, Real *rl, Real *rv, int *l, int *mat, int *ierr)
{
    constexpr Real constant_3 = 1.5;
    Real d_tmp1{}, d_tmp2{};
    int n{};
    Real d1{}, d2{}, al{}, sg{};
    Real sp{}, dp1{}, dp2{}, cm7{}, drl{}, rlo{}, rlm{}, drv{}, rvo{};
    state.anesqt.sqts[0] = sqrt(*t);
    n = 0;
    cm7 = state.fnes.cmlt7;
    if (*rv < 0.) {
        goto L230;
    }
    rlo = state.anes.rct[*mat - 1];
    rvo = state.anes.rct[*mat - 1];
    *rv = state.anes.ack[*l + 14] * 3. - 1. -
          state.anes.ack[*l + 9] / (state.anes.ack[*l + 26] * state.anes.bolts * *t);
    d_tmp1 = state.anes.ack[*l + 24];
    d_tmp2 = state.anes.ack[*l + 12] * *t;
    *rv = d_tmp1 * (d_tmp1 * d_tmp1) * exp(*rv) / std::pow(d_tmp2, constant_3);
    if (*rv < 0.) {
        *rv = -(*rv);
    }
    if (*rl < 0.) {
        goto L10;
    } else if (*rl == 0) {
        goto L20;
    } else {
        goto L30;
    }
L10:
    *rl = -(*rl);
    al = 0.;
    goto L40;
L20:
    *rl = state.anes.ack[*l + 18];
L30:
    al = 1.;
L40:
    rlm = *rl;
    dp2 = *rl * .001;
    d_tmp1 = 1e-100, d_tmp2 = min(dp2, *rv);
    *rv = max(d_tmp1, d_tmp2);
L50:
    *ierr = 0;
L60:
    aneos1(t, rv, &state.cnes.p2, &state.cnes.e2, &state.cnes.s2, &d1, &d2, &dp2, l);
    if (dp2 > 0.) {
        goto L80;
    }
    rvo = *rv;
    *rv *= .99;
    if (*ierr > 30) {
        *rv *= .5;
    }
    ++(*ierr);
    if (*ierr - 900 <= 0) {
        goto L60;
    } else {
        goto L70;
    }
L70:
    *ierr = -1;
    goto L220;
L80:
    state.cnes.g2 = state.cnes.e2 - *t * state.cnes.s2 + state.cnes.p2 / *rv;
    state.cnes.psi2 = state.anedis.psi;
    *ierr = 0;
L90:
    if (*t < state.anes.ack[*l + 17]) {
        state.fnes.cmlt7 = -1.;
    }
    aneos1(t, rl, &state.cnes.p1, &state.cnes.e1, &state.cnes.s1, &d1, &d2, &dp1, l);
    state.fnes.cmlt7 = cm7;
    if (dp1 > 0.) {
        goto L110;
    }
    rlo = *rl;
    *rl *= 1.005;
    ++(*ierr);
    if (*ierr - 900 <= 0) {
        goto L90;
    } else {
        goto L100;
    }
L100:
    *ierr = -2;
    goto L220;
L110:
    state.cnes.g1 = state.cnes.e1 - *t * state.cnes.s1 + state.cnes.p1 / *rl;
    state.cnes.psi1 = state.anedis.psi;
    sp = state.cnes.p1 - state.cnes.p2;
    sg = state.cnes.g1 - state.cnes.g2;
    drl = al * *rl * (sp - *rv * sg) / (dp1 * (*rv - *rl));
    drv = *rv * (sp - *rl * sg) / (dp2 * (*rv - *rl));
    if (abs(drl) > *rl * 1e-6) {
        goto L120;
    }
    if (abs(drv) <= *rv * 1e-6) {
        goto L200;
    }
L120:
    if (n > 40) {
        drl *= .5;
    }
    if (n < 60) {
        goto L130;
    }
    drl *= .05;
    if (abs(sp) > (state.cnes.p1 + state.cnes.p2 + 1e4) * .01) {
        goto L130;
    }
    if (abs(sg) <= (abs(state.cnes.g1) + abs(state.cnes.g2)) * .01) {
        goto L200;
    }
L130:
    sp = *rl + drl;
    if (sp > rlo) {
        goto L150;
    }
L140:
    drl *= .5;
    goto L130;
L150:
    if (drl > *rl * .1) {
        goto L140;
    }
L160:
    sg = *rv + drv;
    if (sg > 0.) {
        goto L180;
    }
L170:
    drv *= .5;
    goto L160;
L180:
    if (sg >= rvo) {
        goto L170;
    }
    *rv = sg;
    *rl = sp;
    ++n;
    if (n - 500 <= 0) {
        goto L50;
    } else {
        goto L190;
    }
L190:
    *ierr = -3;
    goto L210;
L200:
    *ierr = n;
    if (*rl <= rlm) {
        return;
    }
    return;
L210:
    if (*rv < 1e-100) {
        goto L230;
    }
L220:
    return;
L230:
    rlm = state.anes.ack[*l + 18];
    *rl = rlm;
    n = 0;
    if (*t < state.anes.ack[*l + 17]) {
        state.fnes.cmlt7 = -1.;
    }
    state.cnes.p2 = *rl * .5;
    state.cnes.e2 = *rl;
L240:
    aneos1(t, rl, &state.cnes.p1, &state.cnes.e1, &state.cnes.s1, &d1, &d2, &dp1, l);
    state.cnes.psi1 = state.anedis.psi;
    if (state.cnes.p1 < 0. && n < 800) {
        goto L250;
    }
    if (abs(state.cnes.p1) <= .001) {
        goto L300;
    }
    if (state.cnes.e2 - state.cnes.p2 <= 1e-9) {
        goto L300;
    }
L250:
    if (state.cnes.p1 < 0.) {
        goto L260;
    } else if (state.cnes.p1 == 0) {
        goto L300;
    } else {
        goto L270;
    }
L260:
    state.cnes.p2 = *rl;
    goto L280;
L270:
    state.cnes.e2 = *rl;
L280:
    *rl = (state.cnes.e2 + state.cnes.p2) * .5;
    ++n;
    if (n - 900 <= 0) {
        goto L240;
    } else {
        goto L290;
    }
L290:
    *ierr = -4;
    goto L220;
L300:
    *rv = 1e-100;
    state.fnes.cmlt7 = cm7;
    aneos1(t, rv, &state.cnes.p2, &state.cnes.e2, &state.cnes.s2, &d1, &d2, &dp1, l);
    state.cnes.psi2 = state.anedis.psi;
    goto L200;
    return;
}
} // namespace rocky
#endif
