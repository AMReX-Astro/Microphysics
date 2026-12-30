#ifndef ROCKY_ANION2_H
#define ROCKY_ANION2_H
// M-ANEOS mechanical port. See license.txt and README.md.

namespace rocky {
inline void Engine::anion2()
{

    int i_tmp1{}, i_tmp2{};
    Real d_tmp1{}, d_tmp2{}, d_tmp3{}, d_tmp4{}, d_tmp5{};
    int i{}, j{}, n{}, i1{}, k1{}, k2{};
    Real bi[92]{}, ai[92]{};
    int kk{};
    Real zc[6]{};
    int it{}, iz{}, kz[92]{};
    Real rt{}, xx{};
    int ki1[92]{};
    Real zc1{}, del{};
    int jki{}, isk{};
    Real s1fk[184]{}, trm1[92]{}, trm2[92]{}, zbmn{}, zbmx{}, flxx{}, zbarc{};

    it = 0;
    rt = 1. / state.aneel.tevx;
    isk = state.aneel.iizx - 1;
    xx = state.aneel.t32x * 6e21 / (state.aneel.rhox * state.aneel.fnx);
    i_tmp1 = state.aneel.nmatsx;
    for (jki = 1; jki <= i_tmp1; ++jki) {
        iz = std::round(state.anes.zzs[isk + jki - 1]);
        i1 = iz * (iz + 1) / 2 + 1;
        trm1[jki - 1] = (state.anes.eip[i1 - 1] * rt + 1.5) * rt;
        trm2[jki - 1] = (state.anes.eip[i1 + iz - 2] * rt + 1.5) * rt;
        ki1[jki - 1] = i1;
        kz[jki - 1] = iz;
        d_tmp1 = 705., d_tmp2 = rt * state.anes.eip[i1 - 1];
        s1fk[jki - 1] = -min(d_tmp1, d_tmp2);
        d_tmp1 = 705., d_tmp2 = rt * state.anes.eip[i1 + iz - 2];
        s1fk[jki + state.aneel.nmatsx - 1] = -min(d_tmp1, d_tmp2);
    }
    i_tmp1 = state.aneel.nmatsx << 1;
    for (jki = 1; jki <= i_tmp1; ++jki) {
        s1fk[jki - 1] = xx * exp(s1fk[jki - 1]);
    }
    zbmn = 5e-8;
    zbmx = state.aneel.zbarm;
    del = 0.;
    i_tmp1 = state.aneel.nmatsx;
    for (jki = 1; jki <= i_tmp1; ++jki) {
        del += s1fk[jki - 1] * state.anes.cot[isk + jki - 1];
    }
    if (del > 1.) {
        d_tmp5 = rt;
        d_tmp3 = sqrt(del),
        d_tmp4 = xx * 2. * state.aneel.rhox / (state.aneel.tevx + d_tmp5 * (d_tmp5 * d_tmp5) * 4e3);
        d_tmp1 = .95, d_tmp2 = min(d_tmp3, d_tmp4);
        del = max(d_tmp1, d_tmp2);
    } else {
        del = sqrt(del) - del * .4;
    }
    d_tmp1 = max(5e-8, del), d_tmp2 = state.aneel.zbarm * .999999;
    state.ane2.zbar = min(d_tmp1, d_tmp2);
L19:
    flxx = state.aneel.tevx * log(xx / state.ane2.zbar);
    i_tmp1 = state.aneel.nmatsx;
    for (jki = 1; jki <= i_tmp1; ++jki) {
        state.anzb.zb[jki - 1] = s1fk[jki - 1] / (s1fk[jki - 1] + state.ane2.zbar);
        if (state.anzb.zb[jki - 1] <= .5) {
            if (state.anzb.zb[jki - 1] < 1e-12) {
                state.anzb.zb[jki - 1] = 0.;
                bi[jki - 1] = 0.;
            } else {
                d_tmp1 = state.anzb.zb[jki - 1];
                bi[jki - 1] = -(d_tmp1 * d_tmp1) / s1fk[jki - 1];
            }
            goto L20;
        }
        state.anzb.zb[jki - 1] =
            state.anes.zzs[isk + jki - 1] -
            state.ane2.zbar / (state.ane2.zbar + s1fk[state.aneel.nmatsx + jki - 1]);
        if (state.anzb.zb[jki - 1] >= state.anes.zzs[isk + jki - 1] - .5) {
            d_tmp1 = s1fk[state.aneel.nmatsx + jki - 1] + state.ane2.zbar;
            bi[jki - 1] = -s1fk[state.aneel.nmatsx + jki - 1] / (d_tmp1 * d_tmp1);
            goto L20;
        }
        i1 = ki1[jki - 1];
        n = kz[jki - 1];
        k1 = 0;
        k2 = 1;
    L243:
        if (state.anes.eip[i1 + k2 - 1] >= flxx) {
            n = k2;
        } else {
            k1 = k2;
        }
        k2 = (k1 + n) / 2;
        if (k2 != k1) {
            goto L243;
        }
        ai[jki - 1] = 1. / (state.anes.eip[i1 + n - 1] - state.anes.eip[i1 + n - 2]);
        state.anzb.zb[jki - 1] = (state.anes.eip[i1 + n - 1] * ((Real)n - .5) -
                                  state.anes.eip[i1 + n - 2] * ((Real)n + .5) + flxx) *
                                 ai[jki - 1];
        bi[jki - 1] = -state.aneel.tevx * ai[jki - 1] / state.ane2.zbar;
    L20:;
    }
    for (jki = 1; jki <= 2; ++jki) {
        zc[jki - 1] = 0.;
    }
    i_tmp1 = state.aneel.nmatsx;
    for (jki = 1; jki <= i_tmp1; ++jki) {
        zc[0] += state.anzb.zb[jki - 1] * state.anes.cot[isk + jki - 1];
        zc[1] += bi[jki - 1] * state.anes.cot[isk + jki - 1];
    }
    del = (state.ane2.zbar - zc[0]) / (zc[1] - 1.);
    zbarc = state.ane2.zbar + del;
    if (abs(del) <= (zbarc + state.ane2.zbar) * 1e-8) {
        goto L90;
    }
    if (del > 0.) {
        zbmn = max(zbmn, state.ane2.zbar);
        if (zbarc >= zbmx) {
            zbarc = (zbmn + zbmx) * .5;
        }
    } else {
        zbmx = min(zbmx, state.ane2.zbar);
        if (zbmx <= 1e-7) {
            goto L40;
        }
        if (zbarc <= zbmn) {
            zbarc = (zbmn + zbmx) * .5;
        }
    }
    state.ane2.zbar = zbarc;
    ++it;
    if ((i_tmp1 = it - 180) < 0) {
        goto L19;
    } else if (i_tmp1 == 0) {
        goto L11;
    } else {
        goto L13;
    }
L11:
L13:
    if (it - 200 <= 0) {
        goto L19;
    } else {
        goto L90;
    }
L90:
    i_tmp1 = state.aneel.nmatsx;
    for (jki = 1; jki <= i_tmp1; ++jki) {
        s1fk[jki - 1] = state.ane2.zbar * bi[jki - 1];
    }
    i_tmp1 = state.aneel.nmatsx;
    for (jki = 1; jki <= i_tmp1; ++jki) {
        if (state.anzb.zb[jki - 1] == 0.) {
            ai[jki - 1] = 0.;
        } else if (state.anzb.zb[jki - 1] <= .5) {
            ai[jki - 1] = -s1fk[jki - 1] * trm1[jki - 1];
        } else if (state.anzb.zb[jki - 1] >= state.anes.zzs[isk + jki - 1] - .5) {
            ai[jki - 1] = -s1fk[jki - 1] * trm2[jki - 1];
        } else {
            ai[jki - 1] = (flxx * rt + 1.5) * ai[jki - 1];
        }
    }
    for (jki = 3; jki <= 6; ++jki) {
        zc[jki - 1] = 0.;
    }
    i_tmp1 = state.aneel.nmatsx;
    for (jki = 1; jki <= i_tmp1; ++jki) {
        zc[2] += ai[jki - 1] * state.anes.cot[isk + jki - 1];
        zc[3] += s1fk[jki - 1] * state.anes.cot[isk + jki - 1];
        i1 = ki1[jki - 1] + (int)state.anzb.zb[jki - 1];
        zc[4] += ai[jki - 1] * state.anes.fni[isk + jki - 1] * state.anes.eip[i1 - 1];
        zc[5] += bi[jki - 1] * state.anes.fni[isk + jki - 1] * state.anes.eip[i1 - 1];
    }
    state.aneel.ee = zc[2] / (1. - zc[1]);
    zc1 = state.aneel.fnx * state.anes.bolts;
    state.aneel.pe = zc1 * state.ane2.zbar * state.aneel.rhox * state.aneel.tevx;
    state.aneel.dpte = zc1 * (state.ane2.zbar + state.aneel.tevx * state.aneel.ee);
    state.aneel.cve = state.aneel.dpte * 1.5 + (zc[4] + state.aneel.ee * zc[5]) * state.anes.bolts;
    state.aneel.dpte = state.aneel.rhox * state.aneel.dpte;
    state.aneel.dpre = zc1 * state.aneel.tevx * (state.ane2.zbar + zc[3] / (1. - zc[1]));
    state.aneel.ee = 0.;
    i_tmp1 = state.aneel.nmatsx;
    for (i = 1; i <= i_tmp1; ++i) {
        i1 = ki1[i - 1] - 1;
        kk = (int)state.anzb.zb[i - 1];
        if (kk > 0) {
            i_tmp2 = kk;
            for (j = 1; j <= i_tmp2; ++j) {
                state.aneel.ee += state.anes.fni[isk + i - 1] * state.anes.eip[i1 + j - 1];
            }
        }
        state.aneel.ee += state.anes.fni[isk + i - 1] * (state.anzb.zb[i - 1] - (Real)kk) *
                          state.anes.eip[i1 + kk];
    }
    state.aneel.ee = state.ane2.zbar * 1.5 * zc1 * state.aneel.tevx + state.aneel.ee * state.anes.bolts;
    state.aneel.se = state.ane2.zbar * zc1 * (flxx * rt + 2.5);
    goto L380;
L40:
    state.ane2.zbar = 0.;
    state.aneel.pe = state.aneel.ee = state.aneel.se = state.aneel.cve = state.aneel.dpte =
            state.aneel.dpre = 0.;
    i_tmp1 = state.aneel.nmatsx;
    for (i = 1; i <= i_tmp1; ++i) {
        state.anzb.zb[i - 1] = 0.;
    }
L380:
    return;
}
} // namespace rocky
#endif
