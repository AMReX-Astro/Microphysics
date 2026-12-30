#ifndef ROCKY_ANPHTR_H
#define ROCKY_ANPHTR_H
// M-ANEOS mechanical port. See license.txt and README.md.

namespace rocky {
inline void Engine::anphtr(Real *c, Real *tgam)
{
    constexpr Real constant_5 = .33333333333333331;
    Real d_tmp1{}, d_tmp2{};
    Real c8{}, c9{}, r1{}, r2{}, s1{}, s3{}, s4{}, s5{}, s6{}, s7{}, s8{}, s2{}, c40{}, c34{}, c35{}, c36{}, c37{}, c38{}, c39{}, dp1{}, dp2{}, dp3{}, dp4{}, en2{}, ptr{}, eta1{}, eta2{};
    if (c[30 - 1] == 2.) {
        goto L175;
    }
    if (c[1 - 1] > c[19 - 1]) {
        goto L20;
    }
L10:
    c[1 - 1] = 1e100;
    c[40 - 1] = 0.;
    c[39 - 1] = 0.;
    c[38 - 1] = 0.;
    c[9 - 1] = 0.;
    c[8 - 1] = 0.;
    c[7 - 1] = 0.;
    c[2 - 1] = 0.;
    goto L175;
L20:
    s3 = c[15 - 1] + *tgam / 3.;
    r1 = s3 - 25.;
    r2 = s3 + 25.;
    s4 = exp(-c[33 - 1]) * c[32 - 1];
    d_tmp1 = c[33 - 1];
    s5 = (c[33 - 1] * 7. + 15. + d_tmp1 * d_tmp1) * s4;
    d_tmp1 = c[33 - 1];
    s6 = (c[33 - 1] * 4. + 10. + d_tmp1 * d_tmp1 * .5) * s4;
    d_tmp1 = c[33 - 1];
    s4 = (c[33 - 1] * 3. + 6. + d_tmp1 * d_tmp1 * .5) * s4;
    eta1 = c[1 - 1] / c[19 - 1];
    s7 = std::pow(eta1, constant_5);
    d_tmp1 = s7;
    s8 = c[32 - 1] * eta1 * (d_tmp1 * d_tmp1) * exp(-c[33 - 1] / s7);
L30:
    c34 = s4 - s3 * 9. * c[3 - 1];
    c35 = c[3 - 1] * 3. * (s3 * 6. + 1.) - s5;
    c36 = s6 - c[3 - 1] * 3. * (s3 * 3. + 1.);
    d_tmp1 = s7;
    ptr = s8 - (c34 + c35 * s7 + c36 * (d_tmp1 * d_tmp1));
    if (c[7 - 1] == 0.) {
        goto L70;
    }
    if ((d_tmp1 = ptr - c[7 - 1], abs(d_tmp1)) <= (ptr + c[7 - 1]) * 1e-4) {
        goto L70;
    }
    if (r2 - r1 < 1e-7) {
        goto L70;
    }
    if ((d_tmp1 = ptr - c[7 - 1]) < 0.) {
        goto L50;
    } else if (d_tmp1 == 0) {
        goto L70;
    } else {
        goto L40;
    }
L40:
    r2 = s3;
    goto L60;
L50:
    r1 = s3;
L60:
    s3 = (r1 + r2) * .5;
    goto L30;
L70:
    if (c[2 - 1] < c[1 - 1]) {
        c[2 - 1] = c[1 - 1];
    }
    eta2 = c[2 - 1] / c[19 - 1];
    c37 = c[37 - 1] - c[34 - 1] + c34 - (c[35 - 1] - c35) * 1.5 - (c[36 - 1] - c36) * 3.;
    s1 = c[33 - 1] / s7;
    s2 = exp(-s1);
    s4 = exponential_integral_e3(s1, s2);
    d_tmp1 = s7;
    c8 = (c[32 - 1] * 3. * s4 * (d_tmp1 * d_tmp1) + c34 / eta1 + c35 * 1.5 * s7 / eta1 + c36 * 3. / s7 -
          c37) /
         c[19 - 1];
    dp1 = c[32 - 1] * s7 * (s7 * 5. + c[33 - 1]) * exp(-c[33 - 1] / s7) / 3. -
          (c35 / s7 + c36 * 2.) / (s7 * 3.);
    d_tmp1 = c[33 - 1];
    dp2 = c[32 - 1] * ((c[33 - 1] * 6. / s7 + 10.) / s7 + d_tmp1 * d_tmp1 / eta1) *
              exp(-c[33 - 1] / s7) / 9. +
          (c35 / s7 + c36) * 2. / (eta1 * 9. * s7);
    if (c[39 - 1] < 0.) {
        goto L80;
    } else if (c[39 - 1] == 0) {
        goto L90;
    } else {
        goto L100;
    }
L80:
    dp3 = -dp1 * c[39 - 1];
    goto L110;
L90:
    dp3 = dp1 * eta2 / eta1;
    goto L110;
L100:
    dp3 = c[39 - 1];
L110:
    if (c[40 - 1] < 0.) {
        goto L120;
    } else if (c[40 - 1] == 0) {
        goto L130;
    } else {
        goto L140;
    }
L120:
    dp4 = -dp2 * c[40 - 1];
    goto L150;
L130:
    d_tmp1 = eta2 / eta1;
    dp4 = dp2 * (d_tmp1 * d_tmp1);
    goto L150;
L140:
    dp4 = c[40 - 1];
L150:
    s1 = std::pow(eta2, constant_5);
    s2 = exp(-c[33 - 1] / s1);
    s4 = c[32 - 1] * s1 * (s1 * 5. + c[33 - 1]) * s2 - dp3 * 3.;
    d_tmp1 = s1;
    d_tmp2 = c[33 - 1];
    s5 = eta2 * 9. * dp4 - c[32 - 1] * (d_tmp1 * d_tmp1 * 10. + c[33 - 1] * 6. * s1 + d_tmp2 * d_tmp2) * s2;
    c39 = s1 * s1 * (s5 - s4);
    c40 = s1 * (s4 - s5 * .5);
    d_tmp1 = s1;
    c38 = c[32 - 1] * (d_tmp1 * d_tmp1) * eta2 * s2 - ptr - (c39 + c40 * s1) * s1;
    en2 = c8 + ptr * (eta2 - eta1) / (c[19 - 1] * eta1 * eta2);
    s4 = c[33 - 1] / s1;
    s5 = exponential_integral_e3(s4, s2);
    d_tmp1 = s1;
    c9 = en2 - (c[32 - 1] * 3. * s5 * (d_tmp1 * d_tmp1) + c38 / eta2 + (c39 * 1.5 / s1 + c40 * 3.) / s1) /
                   c[19 - 1];
    s4 = (s3 - c[15 - 1]) * 3.;
    if (c[7 - 1] > 0.) {
        goto L160;
    }
    if (eta2 > eta1) {
        goto L170;
    }
    if (c[39 - 1] != 0.) {
        goto L170;
    }
    if (c[40 - 1] != 0.) {
        goto L170;
    }
    goto L10;
L160:
    if ((d_tmp1 = ptr - c[7 - 1], abs(d_tmp1)) <= (ptr + c[7 - 1]) * .001) {
        goto L170;
    }
L170:
    c[1 - 1] = eta1;
    c[2 - 1] = eta2;
    c[7 - 1] = ptr;
    c[8 - 1] = c8;
    c[9 - 1] = c9;
    c[34 - 1] = c34;
    c[35 - 1] = c35;
    c[36 - 1] = c36;
    c[37 - 1] = c37;
    c[38 - 1] = c38;
    c[39 - 1] = c39;
    c[40 - 1] = c40;
L175:
    return;
}
} // namespace rocky
#endif
