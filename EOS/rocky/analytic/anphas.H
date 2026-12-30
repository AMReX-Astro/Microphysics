#ifndef ROCKY_ANPHAS_H
#define ROCKY_ANPHAS_H
// M-ANEOS mechanical port. See license.txt and README.md.

namespace rocky {
inline void Engine::anphas(int *mat, int *it, int *ikpn)
{

    int i_tmp1{}, i_tmp2{};
    Real d_tmp1{};
    int i{};
    Real t{}, d1{}, d2{}, d3{}, d4{}, d5{}, d6{}, r1{}, s3{}, t1{}, t2{}, r2{};
    int ik{}, kk{}, kn{};
    Real dr1{}, dr2{};
    int ikj{};
    int jjj{};
    int kly{}, nty{};
    int jjjj{};
    int kway{};
    Real dconv{};
    Real tconv{};
    tconv = 11605.64;
    dconv = 1e3;
    if (std::round(state.anes.ack[*it + 29]) <= 2 || std::round(state.anes.ack[*it + 29]) == 5) {
        return;
    }
    kway = 0;
L5:
    nty = 0;
    kly = 0;
    state.fnes.cmlt7 = 0.;
L10:
    ++kly;
    if (kly == 1) {
        state.anes.rct[*mat - 1] = state.anes.ack[*it + 18] * .3;
        state.anes.tct[*mat - 1] = 2.;
    } else {
        state.anes.rct[*mat - 1] = state.anes.ack[*it + 18];
        state.anes.tct[*mat - 1] = .05;
    }
    s3 = .001;
L50:
    r1 = s3 * state.anes.rct[*mat - 1];
    t1 = s3 * state.anes.tct[*mat - 1];
    kk = -2;
    for (i = 1; i <= 9; ++i) {
        if ((i - 1) / 3 * 3 != i - 1) {
            goto L60;
        }
        ++kk;
        kn = -2;
    L60:
        ++kn;
        t2 = (Real)kk;
        t2 = state.anes.tct[*mat - 1] * (s3 * .5 * t2 + 1.);
        r2 = (Real)kn;
        r2 = state.anes.rct[*mat - 1] * (s3 * .5 * r2 + 1.);
        state.anesqt.sqts[0] = sqrt(t2);
        if (kway != 1) {
            aneos1(&t2, &r2, &state.cnes.p1, &state.cnes.e1, &state.cnes.s1, &d1, &d2,
                   &state.anes.rsol[*ikpn + i - 1], it);
        } else {
            anndpr(&t2, &r2, &state.cnes.p1, &state.cnes.e1, &state.cnes.s1, &d1, &d2,
                   &state.anes.rsol[*ikpn + i - 1], it);
        }
        if (i != 5) {
            goto L70;
        }
        state.anes.rsol[*ikpn + 9] = state.cnes.p1;
        state.anes.rsol[*ikpn + 10] = state.cnes.e1;
        state.anes.rsol[*ikpn + 11] = state.cnes.s1;
    L70:;
    }
    d1 = state.anes.rsol[*ikpn + 4];
    d2 = (state.anes.rsol[*ikpn + 5] - state.anes.rsol[*ikpn + 3]) / r1;
    d3 = (state.anes.rsol[*ikpn + 7] - state.anes.rsol[*ikpn + 1]) / t1;
    d_tmp1 = r1;
    d4 = (state.anes.rsol[*ikpn + 5] - state.anes.rsol[*ikpn + 4] * 2. + state.anes.rsol[*ikpn + 3]) *
         4. / (d_tmp1 * d_tmp1);
    d5 = (state.anes.rsol[*ikpn + 8] - state.anes.rsol[*ikpn + 6] - state.anes.rsol[*ikpn + 2] +
          state.anes.rsol[*ikpn]) /
         (r1 * t1);
    dr2 = d3 * d4 - d2 * d5;
    dr1 = (d2 * d2 - d1 * d4) / dr2;
    dr2 = (d1 * d5 - d2 * d3) / dr2;
    if (abs(dr1) > state.anes.tct[*mat - 1] * 1e-6) {
        goto L80;
    }
    if (abs(dr2) <= state.anes.rct[*mat - 1] * 1e-6) {
        goto L130;
    }
L80:
    if (abs(dr1) <= state.anes.tct[*mat - 1] * .1) {
        goto L90;
    }
    d_tmp1 = state.anes.tct[*mat - 1] * .1;
    dr1 = std::copysign(d_tmp1, dr1);
L90:
    if (abs(dr2) <= state.anes.rct[*mat - 1] * .1) {
        goto L100;
    }
    d_tmp1 = state.anes.rct[*mat - 1] * .1;
    dr2 = std::copysign(d_tmp1, dr2);
L100:
    state.anes.rct[*mat - 1] += dr2;
    state.anes.tct[*mat - 1] += dr1;
    if (s3 == 1e-4) {
        goto L110;
    }
    if (abs(dr1) > state.anes.tct[*mat - 1] * .001) {
        goto L110;
    }
    if (abs(dr2) > state.anes.rct[*mat - 1] * .001) {
        goto L110;
    }
    s3 = 1e-4;
L110:
    ++nty;
    if ((i_tmp1 = nty - 100) < 0) {
        goto L50;
    } else if (i_tmp1 == 0) {
        goto L10;
    } else {
        goto L120;
    }
L120:
    if (nty - 200 >= 0) {
        goto L140;
    } else {
        goto L50;
    }
L130:
    if (state.anes.rsol[*ikpn + 9] > 0.) {
        d4 = state.anes.tct[*mat - 1] * 1.001;
        state.anesqt.sqts[0] = sqrt(d4);
        for (ikj = 1; ikj <= 9; ++ikj) {
            r1 = (Real)(ikj - 5) * .05;
            r1 = state.anes.rct[*mat - 1] * (1. - r1);
            aneos1(&d4, &r1, &state.cnes.p1, &state.cnes.e1, &state.cnes.s1, &d1, &d2, &d3, it);
            if (d3 < 0.) {
                goto L140;
            }
        }
        goto L260;
    }
L140:
    r1 = state.anes.ack[*it + 18];
    d6 = r1;
    d5 = 0.;
    nty = 200;
L150:
    kly = 0;
    t1 = -9.999;
    t2 = 10.;
L160:
    d4 = (t1 + t2) * .5;
    state.anesqt.sqts[0] = sqrt(d4);
    if (kway != 1) {
        aneos1(&d4, &r1, &state.cnes.p1, &state.cnes.e1, &state.cnes.s1, &d1, &d2, &d3, it);
    } else {
        anndpr(&d4, &r1, &state.cnes.p1, &state.cnes.e1, &state.cnes.s1, &d1, &d2, &d3, it);
    }
    ++kly;
    if (kly > 9900) {
        goto L240;
    }
    if (t2 - t1 <= d4 * 1e-6) {
        goto L210;
    }
    if (d3 < 0.) {
        goto L170;
    } else if (d3 == 0) {
        goto L210;
    } else {
        goto L180;
    }
L170:
    t1 = d4;
    goto L160;
L180:
    if (t1 <= 0.) {
        goto L220;
    } else {
        goto L190;
    }
L190:
    t2 = d4;
    goto L160;
L210:
    if (d5 < d4) {
        d5 = d4;
        d6 = r1;
    }
    if (d4 < d5 * .8) {
        goto L230;
    }
L220:
    ++nty;
    d_tmp1 = r1 * .005;
    r2 = max(d_tmp1, 1e-4);
    r1 -= r2;
    if (r1 <= 0.) {
        goto L240;
    } else {
        goto L150;
    }
L230:
    state.anes.tct[*mat - 1] = d5;
    state.anes.rct[*mat - 1] = d6;
    state.anesqt.sqts[0] = sqrt(d5);
    if (kway != 1) {
        aneos1(&state.anes.tct[*mat - 1], &state.anes.rct[*mat - 1], &state.anes.rsol[*ikpn + 9],
               &state.anes.rsol[*ikpn + 10], &state.anes.rsol[*ikpn + 11], &d1, &d2, &d3, it);
    } else {
        anndpr(&state.anes.tct[*mat - 1], &state.anes.rct[*mat - 1], &state.anes.rsol[*ikpn + 9],
               &state.anes.rsol[*ikpn + 10], &state.anes.rsol[*ikpn + 11], &d1, &d2, &d3, it);
    }
    goto L260;
L240:
    if (kway <= 1) {
        ++kway;
        goto L5;
    }
L250:
    state.anes.ack[*it + 29] += -3.;
    state.kexarp.kexprt = 1;
    return;
L260:
    kn = *ikpn + 10;
    kk = kn + 2;
    if (state.anes.rsol[kn - 1] <= 0. && kway <= 1) {
        goto L240;
    }
    state.tables.rcrit[*mat - 1] = state.anes.rct[*mat - 1] * dconv;
    state.tables.tcrit[*mat - 1] = state.anes.tct[*mat - 1] * tconv;
    state.tables.rnorm[*mat - 1] = state.anes.ack[*it + 10] * dconv;
    state.tables.tnorm[*mat - 1] = state.anes.ack[*it + 11] * tconv;
    state.tables.rzero[*mat - 1] = state.anes.ack[*it + 18] * dconv;
    state.anes.ack[*it + 72] = state.anes.tct[*mat - 1];
    state.anes.ack[*it + 73] = state.anes.rct[*mat - 1];
    if (state.anes.rsol[kn - 1] <= 0.) {
        goto L240;
    }
    if (state.anes.tct[*mat - 1] > state.anes.ack[*it + 17]) {
        goto L270;
    }
    goto L250;
L270:
    kk = 60;
    kn = 20;
    if (state.anes.ack[*it + 17] > .15) {
        kn = 30;
    }
    if (state.anes.ack[*it + 17] > .25) {
        kn = 40;
    }
    kly = 0;
    state.anes.rvap[*ikpn - 1] = state.anes.rct[*mat - 1];
    state.anes.rsol[*ikpn - 1] = state.anes.rct[*mat - 1];
    state.anes.ttwo[*ikpn - 1] = state.anes.tct[*mat - 1];
    ik = *ikpn + 1;
    d5 = (Real)kk;
    d5 = (state.anes.tct[*mat - 1] - state.anes.ack[*it + 17]) / d5;
    d6 = (Real)kn;
    d6 = state.anes.ack[*it + 17] / d6;
    s3 = .95;
    for (jjj = 1; jjj <= 2; ++jjj) {
        d4 = d5;
        jjjj = kk + 10;
        t = state.anes.tct[*mat - 1];
        d1 = 0.;
        if (state.fnes.ack46 > 0.) {
            d1 = state.anes.ack[*it + 46];
        }
        if (jjj == 1) {
            goto L280;
        }
        d4 = d6;
        jjjj = kn;
        t = state.anes.ack[*it + 17];
        if (state.fnes.ack46 <= 0.) {
            goto L280;
        }
        jjjj = kn + 1;
        t = t * .99 + d4;
        d1 = 0.;
    L280:
        i_tmp1 = jjjj;
        for (i = 1; i <= i_tmp1; ++i) {
            if (i == kk - 9) {
                d4 *= .5;
            }
            t -= d4;
            if (jjj == 1) {
                if (t - d4 * .5 < state.anes.ack[*it + 17]) {
                    t = state.anes.ack[*it + 17];
                }
            } else {
                if (t >= state.anes.ttwo[ik - 2]) {
                    goto L390;
                }
            }
            if (t < .015) {
                goto L400;
            }
            nty = 0;
            if (t > s3 * state.anes.tct[*mat - 1]) {
                nty = -1;
            }
            r2 = 0.;
            r1 = d1;
            if (state.fnes.ack46 > 0. && t == state.anes.ack[*it + 17]) {
                r1 = -r1;
            }
            if (state.anes.rvap[ik - 2] <= 1e-100) {
                r2 = -1.;
            }
            if (ik > *ikpn + 1) {
                goto L290;
            }
            if (kly >= 12) {
                goto L290;
            }
            nty = -1;
        L290:
            anmaxw(&t, &r1, &r2, it, mat, &nty);
            if (nty >= 0) {
                goto L340;
            } else {
                goto L300;
            }
        L300:
            ++kly;
            if (t > s3 * state.anes.tct[*mat - 1]) {
                kly = 0;
            }
            if (ik == *ikpn + 1) {
                goto L330;
            }
            if (kly - 2 >= 0) {
                goto L320;
            } else {
                goto L310;
            }
        L310:
            if (t == state.anes.ack[*it + 17]) {
                goto L320;
            }
            if (t > s3 * state.anes.tct[*mat - 1]) {
                goto L390;
            }
            goto L390;
        L320:
            goto L250;
        L330:
            if ((i_tmp2 = kly - 13) < 0) {
                goto L390;
            } else if (i_tmp2 == 0) {
                goto L310;
            } else {
                goto L320;
            }
        L340:
            state.anes.rsol[ik - 1] = r1;
            state.anes.rvap[ik - 1] = r2;
            state.anes.ttwo[ik - 1] = t;
            i_tmp2 = ik + 1;
            ik = min(i_tmp2, 1000);
            kly = 0;
        L390:
            if (t == state.anes.ack[*it + 17]) {
                goto L392;
            }
        }
    L392:;
    }
L400:
    state.anes.rsol[ik - 1] = state.anes.ack[*it + 18];
    state.anes.rvap[ik - 1] = 0.;
    state.anes.ttwo[ik - 1] = 0.;
    *ikpn = ik + 1;
    return;
}
} // namespace rocky
#endif
