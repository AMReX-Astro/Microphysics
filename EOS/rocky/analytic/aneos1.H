#ifndef ROCKY_ANEOS1_H
#define ROCKY_ANEOS1_H
// M-ANEOS mechanical port. See license.txt and README.md.

namespace rocky {
inline void Engine::aneos1(Real *t, Real *rho, Real *p, Real *e, Real *s, Real *cv, Real *dpdt, Real *dpdr,
                    int *l)
{
    constexpr Real constant_3 = .33333333333333331;
    constexpr Real constant_6 = .66666666666666663;
    int i_tmp1{};
    Real d_tmp1{}, d_tmp2{};
    Real g{};
    int i{};
    Real z{}, d2{}, x1{}, x2{}, x3{}, x4{}, x5{}, x6{}, x7{}, x8{}, x9{}, bb{}, ds{}, ft{}, arg{}, fcv{}, ftt{}, psi{}, xxa[3]{}, sqy{}, tvt{}, qcc1{}, qcc6{}, afac{}, efac{}, exeb{}, gamp{}, vdof{}, atom{}, dydr{}, dydt{}, psib{}, rhoo{}, extv{}, rpwr{}, tpwr{};
    Real zbar2{}, dydt2{};
    bool molec{};
    Real dfunc{}, exxeb{}, dzvib{}, rhooo{};
    int ntype{};
    Real exxtv{};
    Real d2zvib{};
    Real cuberty{};
    state.angelx.rho0 = state.anes.ack[*l + 10];
    state.angelx.rho00 = state.anes.ack[*l + 18];
    ntype = std::round(state.anes.ack[*l + 29]);
    ft = state.anes.bolts * state.anes.ack[*l + 26];
    qcc1 = 1e-10;
    qcc6 = 1e5;
    fcv = 1.;
    if (state.anes.ack[*l + 88] > 0.) {
        qcc1 = state.anes.ack[*l + 88];
    }
    if (state.anes.ack[*l + 89] > 0.) {
        qcc6 = state.anes.ack[*l + 89];
    }
    if (state.anes.ack[*l + 87] > 0.) {
        fcv = state.anes.ack[*l + 87];
    }
    state.angelx.pm = 0.;
    state.angelx.pn = 0.;
    state.angelx.pmlt = 0.;
    state.aneel.pe = 0.;
    state.angelx.en = 0.;
    state.angelx.em = 0.;
    state.angelx.emlt = 0.;
    state.aneel.ee = 0.;
    state.angelx.pc = 0.;
    state.angelx.ec = 0.;
    state.angelx.sn = 0.;
    state.angelx.sm = 0.;
    state.aneel.se = 0.;
    state.angelx.smlt = 0.;
    state.angelx.cvn = 0.;
    state.angelx.cvm = 0.;
    state.angelx.cvmlt = 0.;
    state.aneel.cve = 0.;
    state.angelx.zz = 1.;
    atom = state.anes.ack[*l + 85];
    molec = atom == 2. || atom == 3.;
    if (molec) {
        state.angelx.et = state.anes.ack[*l + 79] / *t;
        tvt = state.anes.ack[*l + 84] / *t;
        vdof = state.anes.ack[*l + 83];
        tpwr = state.anes.ack[*l + 80];
        rpwr = state.anes.ack[*l + 86];
        state.angelx.zvib = 1.;
        dzvib = 0.;
        d2zvib = 0.;
        if (vdof != 0.) {
            if (state.angelx.et > 100.) {
                exeb = 1.;
                exxeb = 0.;
            } else {
                exeb = 1. - exp(-state.angelx.et);
                exxeb = exp(-state.angelx.et);
            }
            if (tvt > 100.) {
                extv = 1.;
                exxtv = 0.;
            } else {
                extv = 1. - exp(-tvt);
                exxtv = exp(-tvt);
            }
            d_tmp1 = exeb / extv;
            state.angelx.zvib = std::pow(d_tmp1, vdof);
            dzvib = vdof * (state.angelx.et * exxeb / exeb - tvt * exxtv / extv);
            d_tmp1 = exeb;
            d_tmp2 = extv;
            d2zvib = vdof * (state.angelx.et * (exxeb - 1. + state.angelx.et) * exxeb / (d_tmp1 * d_tmp1) -
                             tvt * (exxtv - 1. + tvt) * exxtv / (d_tmp2 * d_tmp2));
        }
        arg = state.anes.ack[*l + 78] * std::pow(*t, tpwr) / (state.angelx.zvib * std::pow(*rho, rpwr));
        if (state.angelx.et > 100.) {
            state.angelx.y = 0.;
        } else {
            state.angelx.y = arg * exp(-state.angelx.et);
        }
        if (atom == 2.) {
            afac = 2.;
            sqy = sqrt(state.angelx.y);
            if (state.angelx.y < 100.) {
                state.angelx.w = sqy * (sqrt(state.angelx.y + 2.) - sqy);
            } else {
                z = 1. / state.angelx.y;
                state.angelx.w =
                    1. - (.5 - (.5 - (.625 - (.875 - z * 1.3125) * z) * z) * z) * z;
            }
        }
        if (atom == 3.) {
            afac = 6.75;
            cuberty = std::pow(state.angelx.y, constant_3);
            if (state.angelx.y < 100.) {
                g = sqrt(state.angelx.y + 1.);
                d_tmp1 = g + 1.;
                d_tmp2 = g - 1.;
                state.angelx.w = cuberty * 1.5 * (std::pow(d_tmp1, constant_3) - std::pow(d_tmp2, constant_3));
            } else {
                z = 1. / state.angelx.y;
                state.angelx.w =
                    ((((.026494 - z * .01948246) * z - .039018442) * z + .0658436214) * z -
                     .148148148) *
                        z +
                    1.;
            }
        }
        efac = .66666666666666663 / atom;
        if (state.angelx.et > 100.) {
            d_tmp1 = afac * arg * exp(rpwr * (1. - state.angelx.w));
            state.angelx.zz = std::pow(d_tmp1, efac);
        } else {
            state.angelx.zz = std::pow(state.angelx.w, constant_6) *
                              exp(efac * (rpwr * (1. - state.angelx.w) + state.angelx.et));
        }
        dydr = -rpwr;
        dydt = tpwr + state.angelx.et + dzvib;
        dydt2 = -state.angelx.et + d2zvib;
        state.angelx.h1 = efac * (1. - state.angelx.w);
        state.angelx.h2 = -state.angelx.w / (rpwr * (1. - state.angelx.w) + 1.);
        state.angelx.alfa = state.angelx.h1 * -1.5 * dydr;
        state.angelx.beta = state.angelx.h1 * dydt - efac * state.angelx.et;
        d_tmp1 = dydt;
        state.angelx.dbdt =
            state.angelx.h1 * (state.angelx.h2 * (d_tmp1 * d_tmp1) + dydt2) + efac * state.angelx.et;
        state.angelx.dadt = state.angelx.h1 * -1.5 * state.angelx.h2 * dydt * dydr;
        d_tmp1 = dydr;
        state.angelx.dadr = state.angelx.h1 * -1.5 * state.angelx.h2 * (d_tmp1 * d_tmp1);
    }
    if (ntype == 2) {
        *dpdr = ft * *t;
        *e = *dpdr * 1.5;
        *p = *dpdr * *rho;
        *cv = ft * 1.5;
        *dpdt = *rho * ft;
        *s = ft * (log(*t / state.anes.ack[*l + 12]) * 1.5 - log(*rho) + 2.5);
        goto L170;
    } else if (*rho <= qcc1) {
        state.angelx.pn = *rho * ft * *t;
        state.angelx.en = state.anes.ack[*l + 9] + ft * 1.5 * *t;
        state.angelx.cvn = ft * 1.5;
        *dpdt = *rho * ft;
        *dpdr = ft * *t;
        state.angelx.sn = ft * (log(*t / state.anes.ack[*l + 12]) * 1.5 - log(*rho) + 2.5);
        state.anedis.psi = 1e100;
        if (molec) {
            state.angelx.pm = -state.angelx.pn * state.angelx.alfa;
            state.angelx.em = ft * -1.5 * *t * state.angelx.beta;
            state.angelx.sm = ft * -1.5 * (log(state.angelx.zz) + state.angelx.beta);
            state.angelx.cvm = -state.angelx.cvn * (state.angelx.beta + state.angelx.dbdt);
            *dpdt *= 1. - state.angelx.alfa - state.angelx.dadt;
            *dpdr *= 1. - state.angelx.alfa - state.angelx.dadr;
        }
        *p = state.angelx.pn + state.angelx.pm;
        *e = state.angelx.en + state.angelx.em;
        *s = state.angelx.sn + state.angelx.sm;
        *cv = state.angelx.cvn + state.angelx.cvm;
        goto L130;
    }
    ftt = ft * *t;
    rhoo = state.anes.ack[*l + 10];
    rhooo = state.anes.ack[*l + 18];
    if (*rho <= rhoo) {
        x2 = *rho * state.anes.ack[*l + 15];
        x3 = state.anes.ack[*l + 60] + 1.;
        state.anedis.gamma = *rho * (state.anes.ack[*l + 16] + x2) + x3;
        gamp = state.anes.ack[*l + 16] + x2 * 2.;
        state.anedis.theta = state.anes.ack[*l + 13] * exp(*rho * (state.anes.ack[*l + 16] + x2 * .5)) *
                             std::pow(*rho, x3);
    } else {
        x3 = rhoo / *rho;
        x4 = 1. - x3;
        x6 = 1. - state.anes.ack[*l + 59];
        x2 = state.anes.ack[*l + 59] * state.anes.ack[*l + 14];
        x1 = state.anes.ack[*l + 23] - x2;
        d_tmp1 = x4;
        state.anedis.gamma = x6 * x3 * state.anes.ack[*l + 14] + x2 + x1 * (d_tmp1 * d_tmp1);
        gamp = x3 * (-x6 * state.anes.ack[*l + 14] + x1 * 2. * x4) / *rho;
        d_tmp1 = *rho / rhoo;
        state.anedis.theta = state.anes.ack[*l + 24] *
                             exp(x6 * x4 * state.anes.ack[*l + 14] - x1 * .5 * (3. - x3 * (4. - x3))) *
                             std::pow(d_tmp1, state.anes.ack[*l + 23]);
    }
    x1 = std::pow(*rho, constant_3);
    x2 = *rho / rhooo;
    x3 = std::pow(x2, constant_3);
    x4 = x2 / x3;
    x6 = 1. / x3;
    d_tmp1 = x1 / state.anedis.theta;
    psi = state.anes.ack[*l + 12] * *t * (d_tmp1 * d_tmp1);
    state.anedis.psi = psi * state.angelx.zz;
    if (x2 <= 1.) {
        if (state.anes.ack[*l + 81] == 0.) {
            x5 = 1. - x6;
            x7 = exp(state.anes.ack[*l + 4] * x5);
            x8 = exp(state.anes.ack[*l + 5] * x5);
            state.angelx.pc = state.anes.ack[*l + 3] * (x7 - x8) * x4;
            *dpdr = state.angelx.pc / (*rho * 1.5) +
                    state.anes.ack[*l + 3] *
                        (state.anes.ack[*l + 4] * x7 - state.anes.ack[*l + 5] * x8) / (x4 * 3. * rhooo);
            state.angelx.ec = state.anes.ack[*l + 3] * 3. *
                              ((x7 - 1.) / state.anes.ack[*l + 4] - (x8 - 1.) / state.anes.ack[*l + 5]) /
                              rhooo;
        } else {
            state.angelx.pc = state.anes.ack[*l + 3] * (std::pow(x2, state.anes.ack[*l + 4]) -
                                                        std::pow(x2, state.anes.ack[*l + 5]));
            x7 = state.anes.ack[*l + 4] - 1.;
            x8 = state.anes.ack[*l + 5] - 1.;
            state.angelx.ec = state.anes.ack[*l + 3] *
                              ((std::pow(x2, x7) - 1.) / x7 - (std::pow(x2, x8) - 1.) / x8) / rhooo;
            *dpdr =
                state.anes.ack[*l + 3] *
                (state.anes.ack[*l + 4] * std::pow(x2, x7) - state.anes.ack[*l + 5] * std::pow(x2, x8)) /
                rhooo;
        }
        if (state.anes.ack[*l + 52] != 0. && x2 < state.anes.ack[*l + 53]) {
            x3 = x2 / state.anes.ack[*l + 53];
            x4 = 1. - x3;
            d_tmp1 = x4;
            x5 = d_tmp1 * d_tmp1;
            x6 = state.anes.ack[*l + 52] * x2 * x5 / (rhooo * 5.);
            state.angelx.ec -= x6 * x5;
            d_tmp1 = x2;
            state.angelx.pc += state.anes.ack[*l + 52] * (x3 - .2) * x4 * x5 * (d_tmp1 * d_tmp1);
            *dpdr -= x6 * (x3 * (x3 * 30. - 20.) + 2.);
        }
    } else {
        x8 = state.anes.ack[*l + 32] * x6;
        x5 = exp(-x8);
        x7 = x5 * state.anes.ack[*l + 31];
        if (state.anes.ack[*l] < 1. || x2 <= state.anes.ack[*l]) {
            state.angelx.pc = x2 * x4 * x7 - (state.anes.ack[*l + 33] + state.anes.ack[*l + 34] * x3 +
                                              state.anes.ack[*l + 35] * x4);
            *dpdr = (x7 * x3 * (x3 * 5. + state.anes.ack[*l + 32]) -
                     x6 * (state.anes.ack[*l + 34] * x6 + state.anes.ack[*l + 35] * 2.)) /
                    (rhooo * 3.);
            x9 = exponential_integral_e3(x8, x5);
            state.angelx.ec = (state.anes.ack[*l + 31] * 3. * x4 * x9 +
                               (state.anes.ack[*l + 33] + state.anes.ack[*l + 34] * 1.5 * x3 +
                                state.anes.ack[*l + 35] * 3. * x4) /
                                   x2 -
                               state.anes.ack[*l + 36]) /
                              rhooo;
        } else if (x2 <= state.anes.ack[*l + 1]) {
            state.angelx.pc = state.anes.ack[*l + 6];
            *dpdr = 0.;
            state.angelx.ec = state.anes.ack[*l + 7] + state.angelx.pc * (x2 - state.anes.ack[*l]) /
                                                           (rhooo * x2 * state.anes.ack[*l]);
            state.ane2.crls2p = rhooo * state.anes.ack[*l];
            state.ane2.crhs2p = rhooo * state.anes.ack[*l + 1];
        } else {
            state.angelx.pc = x2 * x4 * x7 - (state.anes.ack[*l + 37] + state.anes.ack[*l + 38] * x3 +
                                              state.anes.ack[*l + 39] * x4);
            *dpdr = (x7 * x3 * (x3 * 5. + state.anes.ack[*l + 32]) -
                     x6 * (state.anes.ack[*l + 38] * x6 + state.anes.ack[*l + 39] * 2.)) /
                    (rhooo * 3.);
            x9 = exponential_integral_e3(x8, x5);
            state.angelx.ec =
                state.anes.ack[*l + 8] + (state.anes.ack[*l + 31] * 3. * x4 * x9 +
                                          (state.anes.ack[*l + 37] + state.anes.ack[*l + 38] * 1.5 * x3 +
                                           state.anes.ack[*l + 39] * 3. * x4) /
                                              x2) /
                                             rhooo;
        }
    }
    if (*t >= abs(state.anedis.theta) * 1e-5 && state.anedis.psi > qcc6) {
        state.angelx.pn = *rho * ftt;
        state.angelx.en = ftt * 1.5;
        state.angelx.sn = ft * (log(*t / state.anes.ack[*l + 12]) * 1.5 - log(*rho) + 2.5);
        state.angelx.cvn = ft * 1.5;
        *dpdt = *rho * ft;
        *dpdr += ftt;
        if (molec) {
            state.angelx.pm = -state.angelx.alfa * *rho * ftt;
            state.angelx.em = ft * -1.5 * *t * state.angelx.beta;
            state.angelx.sm = ft * -1.5 * (log(state.angelx.zz) + state.angelx.beta);
            state.angelx.cvm = -state.angelx.cvn * (state.angelx.beta + state.angelx.dbdt);
            *dpdt *= 1. - state.angelx.alfa - state.angelx.dadt;
            *dpdr *= 1. - state.angelx.alfa - state.angelx.dadr;
        }
    } else {
        bb = 1. - state.anes.ack[*l + 61];
        if (bb == 0.) {
            bb = 1.;
        }
        psib = std::pow(state.anedis.psi, bb);
        x1 = state.anedis.gamma * 3.;
        x2 = 1. / (psib + 1.);
        x3 = psib * x2;
        x4 = psib + 2.;
        x5 = state.anedis.gamma * 3. + psib;
        x6 = 1. - state.anedis.gamma * 3.;
        if (state.anedis.theta >= 0.) {
            state.angelx.pn = fcv * 3. * *rho * ftt * state.anedis.gamma +
                              ftt * *rho * x3 * (1. - state.anedis.gamma * 3.);
            state.angelx.en = fcv * 3. * ftt - ftt * 1.5 * x3;
            state.angelx.sn =
                ft * (fcv * 4. - fcv * 3. * log(state.anedis.theta / *t) + (log(x2) / bb - x3) * 1.5);
            state.angelx.cvn = state.angelx.en / *t - ft * 1.5 * bb * (x3 - x3 * x3);
            *dpdt =
                state.angelx.pn / *t + bb * ft * *rho * (1. - state.anedis.gamma * 3.) * (x3 - x3 * x3);
            *dpdr = *dpdr + state.angelx.pn / *rho + fcv * 3. * ftt * *rho * gamp -
                    ftt * *rho * x3 * 3. * gamp + bb * 2. * ftt * x6 * x6 * x3 * (1. - x3) / 3.;
        } else {
            d_tmp1 = -state.anedis.theta;
            debye(d_tmp1 / *t, dfunc, d2, ds);
            state.angelx.pn = fcv * 3. * *rho * ftt * state.anedis.gamma * dfunc +
                              ftt * *rho * x3 * (1. - state.anedis.gamma * 3.);
            state.angelx.en = fcv * 3. * ftt * dfunc - ftt * 1.5 * x3;
            state.angelx.sn = ft * (fcv * 4. * dfunc - fcv * 3. * d2 + (log(x2) / bb - x3) * 1.5);
            state.angelx.cvn =
                state.angelx.en / *t + fcv * 3. * ft * ds - ft * 1.5 * bb * x3 * (1. - x3);
            *dpdt = state.angelx.pn / *t + fcv * 3. * ft * *rho * state.anedis.gamma * ds +
                    bb * ft * *rho * (1. - state.anedis.gamma * 3.) * (x3 - x3 * x3);
            *dpdr = state.angelx.pn / *rho + fcv * 3. * ftt * *rho * gamp * dfunc -
                    fcv * 3. * ftt * state.anedis.gamma * state.anedis.gamma * ds -
                    ftt * *rho * x3 * 3. * gamp + bb * 2. * ftt * x6 * x6 * x3 * (1. - x3) / 3. + *dpdr;
        }
        if (molec) {
            state.angelx.pm = -(*rho) * ftt * x3 * state.angelx.alfa;
            state.angelx.em = ftt * -1.5 * x3 * state.angelx.beta;
            state.angelx.sm = ft * -1.5 * x3 * state.angelx.beta;
            state.angelx.cvm =
                ft * -1.5 * x3 *
                (state.angelx.beta * (bb * (state.angelx.beta + 2.) * x2 + 1.) + state.angelx.dbdt);
            *dpdt -= *rho * ft * x3 *
                     (state.angelx.alfa +
                      bb * (state.angelx.alfa * (state.angelx.beta + 1.) - state.angelx.beta * x6) * x2 +
                      state.angelx.dadt);
            *dpdr -= ftt * x3 *
                     (state.angelx.alfa *
                          (bb * 2. * .33333333333333331 * (x6 * 2. - state.angelx.alfa) * x2 + 1.) +
                      state.angelx.dadr);
        }
    }
    *e = state.angelx.ec + state.angelx.en + state.angelx.em;
    *p = state.angelx.pc + state.angelx.pn + state.angelx.pm;
    *s = state.angelx.sn + state.angelx.sm;
    *cv = state.angelx.cvn + state.angelx.cvm;
L130:
    if (state.fnes.ack46 <= 0.) {
        goto L170;
    }
    if (state.fnes.cmlt7 < 0.) {
        goto L170;
    } else if (state.fnes.cmlt7 == 0) {
        goto L160;
    } else {
        goto L150;
    }
L150:
    if (*t >= state.anes.ack[*l + 17]) {
        goto L160;
    }
    if (*rho >= state.fnes.ack46 || *t < state.anes.ack[*l + 48]) {
        goto L170;
    }
L160:
    for (i = 1; i <= 3; ++i) {
        xxa[i - 1] = std::pow(*rho, state.anes.ack[i + *l + 55]) * state.anes.ack[i + *l + 41];
    }
    x6 = xxa[0] / (state.anesqt.sqts[state.anesqt.ipsqts - 1] * 2.);
    xxa[0] = state.anesqt.sqts[state.anesqt.ipsqts - 1] * xxa[0];
    state.angelx.smlt = -x6;
    *dpdt += state.anes.ack[*l + 56] * x6 * *rho;
    state.angelx.cvmlt = x6 * .5;
    state.angelx.emlt = xxa[0] * -.5;
    state.angelx.pmlt = 0.;
    for (i = 1; i <= 3; ++i) {
        state.angelx.emlt += xxa[i - 1];
        state.angelx.pmlt += state.anes.ack[i + *l + 55] * xxa[i - 1] * *rho;
        *dpdr += state.anes.ack[i + *l + 55] * (state.anes.ack[i + *l + 55] + 1.) * xxa[i - 1];
    }
    *e += state.angelx.emlt;
    *p += state.angelx.pmlt;
    *s += state.angelx.smlt;
    *cv += state.angelx.cvmlt;
    goto L170;
L170:
    if (ntype <= 0 || ntype == 3) {
        goto L270;
    }

    if (state.anes.ack[*l + 62] < 0.) {
        goto L180;
    }
    if (*t <= .07) {
        state.ane2.zbar = 0.;
        goto L215;
    }
    state.aneel.tevx = *t;
    state.aneel.rhox = *rho;
    state.aneel.t32x = *t * state.anesqt.sqts[state.anesqt.ipsqts - 1];
    state.aneel.zbarm = state.anes.ack[*l + 25];
    state.aneel.fnx = state.anes.ack[*l + 26];
    state.aneel.nmatsx = std::round(state.anes.ack[*l + 27]);
    if (state.aneel.nmatsx == 1) {
        throw std::runtime_error("M-ANEOS ANEOS1 failed");
        if (state.ane2.zbar <= 0.) {
            goto L215;
        }
        d_tmp1 = state.ane2.zbar;
        zbar2 = d_tmp1 * d_tmp1;
    } else {
        state.aneel.iizx = std::round(state.anes.ack[*l + 30]);
        ionization_eos();
        if (state.ane2.zbar <= 0.) {
            goto L215;
        }
        zbar2 = 0.;
        i_tmp1 = state.aneel.nmatsx;
        for (i = 1; i <= i_tmp1; ++i) {
            d_tmp1 = state.anzb.zb[i - 1];
            zbar2 += state.anes.cot[i + state.aneel.iizx - 2] * (d_tmp1 * d_tmp1);
        }
    }
    goto L182;
L180:
    state.aneel.tevx = *t;
    state.aneel.rhox = *rho;
    state.aneel.zbarm = state.anes.ack[*l + 25];
    state.aneel.abarx = state.anes.ack[*l + 28];
    throw std::runtime_error("M-ANEOS ANEOS1 failed");
    d_tmp1 = state.ane2.zbar;
    zbar2 = d_tmp1 * d_tmp1;
    state.aneel.t32x = *t * state.anesqt.sqts[state.anesqt.ipsqts - 1];
L182:
    *p += state.aneel.pe;
    *e += state.aneel.ee;
    *s += state.aneel.se;
    *cv += state.aneel.cve;
    *dpdt += state.aneel.dpte;
    *dpdr += state.aneel.dpre;
    if (state.anes.notrad == 0) {
        return;
    }
    state.ane2.fkros =
        (*rho * 5e10 * state.ane2.zbar * zbar2 / (state.anes.ack[*l + 28] * state.aneel.t32x * *t * *t) +
         state.anes.ack[*l + 25] * .4) /
        state.anes.ack[*l + 28];
    goto L220;
L215:
    if (state.anes.notrad == 0) {
        return;
    }
    state.ane2.fkros = state.anes.ack[*l + 25] * .4 / state.anes.ack[*l + 28];
L220:
    d_tmp1 = *rho * state.anes.ack[*l + 26];
    x4 = state.anesqt.sqts[state.anesqt.ipsqts - 1] * 6.18e7 / std::pow(d_tmp1, constant_3);
    if (x4 <= 1.41421356) {
        x4 = .34657359;
    } else {
        x4 = log(x4);
    }
    d_tmp1 = state.ane2.zbar, d_tmp2 = state.anes.ack[*l + 41];
    x4 = max(d_tmp1, d_tmp2) * 416. * x4 * state.anesqt.sqts[state.anesqt.ipsqts - 1] / *rho;
    state.ane2.fkros = state.ane2.fkros * x4 / (x4 + state.ane2.fkros);
    return;
L270:
    state.ane2.fkros = 1e8;
    state.ane2.zbar = 0.;
    return;
}
} // namespace rocky
#endif
