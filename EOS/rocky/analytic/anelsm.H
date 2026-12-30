#ifndef ROCKY_ANELSM_H
#define ROCKY_ANELSM_H
// M-ANEOS mechanical port. See license.txt and README.md.

namespace rocky {
inline void Engine::anelsm(Real *t, Real *rho, Real *rl, Real *rs, int *l, int *ierr)
{

    Real d_tmp1{}, d_tmp2{};
    Real x1{}, x2{}, el{}, gl{}, es{}, gs{}, pl{};
    int np{};
    Real sl{}, ps{}, ss{}, drl{}, fks{}, cvl{}, cvs{}, drs{}, ss46{}, gsx{}, qci4{}, adrl{}, adrs{};
    bool fast{};
    int loop{};
    Real dpdrl{}, dpdtl{}, drldt{}, dpdrs{}, dpdts{}, drsdt{};
    int ierr_in__{};
    qci4 = .02;
    ierr_in__ = *ierr;
L10:
    np = 0;
    fast = true;
    if (state.anes.ack[*l + 71] != 0.) {
        fast = false;
    }
    if (fast || *ierr <= 0) {
        if (*t > state.anes.ack[*l + 17]) {
            if (*rho <= state.anes.ack[*l + 46] || *t >= state.anes.ack[*l + 47]) {
                goto L260;
            }
            goto L90;
        }
        if (*rho >= state.fnes.ack46) {
            goto L250;
        }
        if (*rho < state.anes.ack[*l + 22]) {
            goto L260;
        }
        if (*t < state.anes.ack[*l + 48]) {
            goto L250;
        }
    } else {
        if (*ierr <= 3) {
            np = *ierr;
        }
        if (*ierr == 2 && *t > state.anes.ack[*l + 17]) {
            goto L90;
        }
    }
    *rl = state.anes.ack[*l + 46];
    *rs = state.fnes.ack46;
    goto L120;
L90:
    *rl = state.anes.ack[*l + 46] + (*t - state.anes.ack[*l + 17]) / state.anes.ack[*l + 49];
    if (*rho <= *rl) {
        goto L260;
    }
    *rs = *rl * state.fnes.ack46 / state.anes.ack[*l + 46];
    if (fast) {
        if (*t <= state.anes.ack[*l + 51]) {
            ss46 = state.anes.ack[*l + 17] + state.anes.ack[*l + 50] * (*rho - state.anes.ack[*l + 10]);
            if (*t < ss46) {
                goto L250;
            }
        }
        if (*rho <= *rs) {
            goto L120;
        }
        gsx = .05;
        *rl = *rho * .99;
        *rs = *rho * 1.01;
        goto L130;
    }
L120:
    gsx = qci4;
L130:
    ss46 = state.anes.ack[*l + 45];
    for (loop = 1; loop <= 500; ++loop) {
        state.fnes.ack46 = 0.;
        aneos1(t, rs, &ps, &es, &ss, &cvs, &dpdts, &dpdrs, l);
        if (dpdrs <= 0.) {
            goto L300;
        }
        fks = state.ane2.fkros;
        state.fnes.ack46 = ss46;
        aneos1(t, rl, &pl, &el, &sl, &cvl, &dpdtl, &dpdrl, l);
        if (dpdrl <= 0.) {
            goto L300;
        }
        x1 = pl - ps;
        gl = el - *t * sl + pl / *rl;
        gs = es - *t * ss + ps / *rs;
        x2 = gl - gs;
        drl = dpdrs * (1. / *rs - 1. / *rl);
        if (drl == 0.) {
            goto L270;
        }
        drs = (x2 - x1 / *rl) / drl;
        drl = (drs * dpdrs - x1) / dpdrl;
        if (fast) {
            if (*rho > *rs * 1.04 && drl < 0. && drs < 0.) {
                goto L250;
            }
            if (*rho * 1.04 < *rl && drl > 0. && drs > 0.) {
                goto L260;
            }
        }
        adrs = abs(drs);
        adrl = abs(drl);
        if (adrl <= *rl * 1e-7) {
            goto L9876;
        }
        if (loop >= 400) {
            drs *= .1;
            drl *= .1;
            if (loop == 500) {
                goto L280;
            }
        }
        gl = gsx * *rs;
        if (adrs > gl) {
            drs = std::copysign(gl, drs);
        }
        gl = gsx * *rl;
        if (adrl > gl) {
            drl = std::copysign(gl, drl);
        }
        *rs += drs;
        *rl += drl;
        if (*rs <= *rl) {
            *rs = *rl * 1.00001;
        }
    }
L9876:
    if (*rho <= *rl) {
        goto L260;
    }
    if (*rho >= *rs) {
        goto L250;
    }
    *ierr = 2;
    x2 = *rho * (*rs - *rl);
    drs = *rs * (*rho - *rl) / x2;
    drl = *rl * (*rs - *rho) / x2;
    state.bnes.dpdtm = (sl - ss) * (*rs * *rl / (*rs - *rl));
    drldt = (state.bnes.dpdtm - dpdtl) / dpdrl;
    drsdt = (state.bnes.dpdtm - dpdts) / dpdrs;
    d_tmp1 = x2;
    x1 = -(*rho) * (*rl * (*rho - *rl) * drsdt + *rs * (*rs - *rho) * drldt) / (d_tmp1 * d_tmp1);
    state.bnes.em = drs * es + drl * el;
    state.bnes.sm = drs * ss + drl * sl;
    state.ane2.fkros = drs * fks + drl * state.ane2.fkros;
    d_tmp1 = *rs;
    d_tmp2 = *rl;
    state.bnes.cvm = x1 * (es - el) + drs * (cvs + (ps - *t * dpdts) * drsdt / (d_tmp1 * d_tmp1)) +
                     drl * (cvl + (pl - *t * dpdtl) * drldt / (d_tmp2 * d_tmp2));
    state.bnes.dpdrm = 0.;
    state.bnes.pm = drs * ps + drl * pl;
    state.ane2.crhs2p = *rs;
    state.ane2.crls2p = *rl;
    goto L320;
L250:
    *ierr = 1;
    goto L320;
L260:
    *ierr = 3;
    goto L320;
L320:
    if (np == 2) {
        *ierr = loop;
    }
    return;
L270:
    *ierr = -1;
    goto L290;
L280:
    *ierr = -2;
    goto L290;
L300:
    *ierr = -4;
    if (np == 3) {
        *ierr = -3;
    }
L290:
    if (qci4 > .01) {
        qci4 = .01;
        *ierr = ierr_in__;
        goto L10;
    }
    if (*ierr == -3) {
        return;
    }
    if (np == 0) {
        throw std::runtime_error("M-ANEOS ANELSM failed");
    }
    return;
    return;
}
} // namespace rocky
#endif
