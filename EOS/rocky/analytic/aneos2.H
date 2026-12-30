#ifndef ROCKY_ANEOS2_H
#define ROCKY_ANEOS2_H
// M-ANEOS mechanical port. See README.md.

namespace rocky {
inline void Engine::aneos2(int *igk, int *num, int *izetl)
{
    constexpr Real constant_42 = .1;
    constexpr Real constant_44 = 1.5;
    constexpr Real constant_45 = 1.6666666666666667;
    constexpr Real constant_53 = .33333333333333331;
    constexpr Real constant_62 = -.33333333333333331;
    constexpr Real constant_66 = .66666666666666663;
    constexpr Real constant_68 = 1.0471975512;

    constexpr Real constant_150 = .0011111111111111111;
    Real bigzas[10] = {237.122, 239.127, 241.132, 243.137, 245.143,
                       246.146, 253.164, 255.17,  256.174, 253.};
    int iz = 1;
    int ikpn = 1;
    int it = 0;
    int iexprt = 1;
    int i_tmp1{}, i_tmp2{}, i_tmp3{};
    Real d_tmp1{}, d_tmp2{}, d_tmp3{}, d_tmp4{};
    int i{};
    Real s{}, c1{}, c2{}, d1{}, d2{};
    int i1{}, i2{}, j1{}, i3{}, i4{};
    Real s1{}, s2{}, s3{}, s4{}, s5{}, s6{}, s7{}, s8{}, s9{}, dg{}, gh{}, gl{};
    int jj{}, iq{};
    Real ui[48]{}, gam{}, sc23[23]{}, din[48]{};
    int ise{}, mat{}, izi{}, ikk{}, ikj{};
    Real sz23[23]{}, cxx{}, pth{}, sps{}, bth{}, phi{}, dfb1{}, dfb2{}, dfn1{}, dfn2{}, pcp1{}, pco1{}, pco2{}, pcp2{};
    Real tgam{}, boot{}, teip{}, tpwr{}, rpwr{};
    Real evap{}, gmin{};
    int iter{};
    Real test{};
    int itls1{}, itls2{};
    Real alpha{}, sfact{}, etaot{};
    int izetc[10]{};
    Real gstar{}, tconv{};
    int kuway{};
    int iambad{};
    Real gamhat{};
    int isetab{};
    Real aljexp{}, dpdrth{};
    Real emover{};
    Real georat{}, smover{}, dtbelow{};
    state.melttrans.melt_curve_table = 0;
    state.hpptrans.numphase = 1;
    tconv = 11605.64;
    for (iq = 1; iq <= 10; ++iq) {
        state.tpmeos.nporfe[iq - 1] = 0;
    }
    state.anesqt.ipsqts = 1;
    if (*igk == 4) {
        throw std::runtime_error("M-ANEOS ANEOS2 failed");
        goto L2323;
    } else if (*igk == 1) {
        state.anes.notrad = 1;
    }
    state.anzb.zrat = 4.5e-5;
    state.mixcon.ipeos = 1;
    switch (*igk) {
    case 1:
        goto L10;
    case 2:
        goto L1240;
    case 3:
        goto L1250;
    }
L10:
    iambad = 0;
    tgam = 0.;
    if (*num > 10) {
        throw std::runtime_error("M-ANEOS ANEOS2 failed");
    }
    i_tmp1 = *num;
    for (iq = 1; iq <= i_tmp1; ++iq) {
        i_tmp2 = 0, i_tmp3 = izetl[iq - 1];
        izetc[iq - 1] = min(i_tmp2, i_tmp3);
    }
    for (i = 1; i <= 92; ++i) {
        s = (Real)i;
        state.anes.saver[i - 1] = log(s + .5);
    }
    i_tmp1 = *num;
    for (iq = 1; iq <= i_tmp1; ++iq) {
        kuway = 0;
        if (izetl[iq - 1] >= 0) {
            goto L1220;
        }
        state.kexarp.kexprt = iexprt;
        state.anest.noeosu = izetl[iq - 1];
        state.anes.zzs[iz - 1] = 0.;
        for (jj = 1; jj <= 48; ++jj) {
            ui[jj - 1] = 0.;
        }
        load_material(ui, sz23, sc23);
        ise = -1;
        isetab = 0;
        izi = 0;
        if (ise >= 0) {
            goto L30;
        }
        if (ise < -10) {
            goto L30;
        }
        i_tmp2 = *num;
        for (jj = 1; jj <= i_tmp2; ++jj) {
            if (izetc[jj - 1] == ise) {
                mat = izetc[jj - 1];
                izetc[jj - 1] = abs(mat);
                state.anest.noeosu = mat;
                goto L40;
            }
        }
    L30:
        iambad = 1;
        goto L1220;
    L40:
        mat = -mat;
        state.anes.locsv[mat - 1] = it;
        state.anes.lockp[mat - 1] = ikpn;
        if (isetab != 0) {
            throw std::runtime_error("M-ANEOS ANEOS2 failed");
        }
    L50:
        for (i = 1; i <= 48; ++i) {
            din[i - 1] = 0.;
        }
        if (ui[3] <= 0.) {
            ui[3] = 298.;
        }
        din[27] = ui[0];
        din[29] = ui[1];
        din[10] = ui[2];
        din[11] = ui[3] / tconv;
        din[19] = ui[4];
        din[14] = ui[6];
        din[24] = ui[7] / tconv;
        din[23] = ui[9] / 3.;
        din[9] = ui[10];
        din[17] = ui[11];
        if (ui[11] > 0.) {
            din[17] = ui[11] / tconv;
        }
        din[22] = ui[16];
        din[0] = ui[17];
        din[1] = ui[18];
        din[6] = ui[19];
        din[38] = ui[20];
        din[39] = ui[21];
        state.anes.ack[it + 53] = 0.;
        state.anes.ack[it + 45] = 0.;
        state.fnes.ack46 = state.anes.ack[it + 45];
        for (i = 1; i <= 16; ++i) {
            state.anes.ack[it + i + 53] = ui[i + 23];
        }
        emover = ui[33];
        smover = ui[34];
        state.anes.ack[it + 63] = 0.;
        state.anes.ack[it + 64] = 0.;
        for (i = 71; i <= 99; ++i) {
            state.anes.ack[it + i - 1] = 0.;
        }
        if (ui[5] < 0.) {
            goto L90;
        } else if (ui[5] == 0) {
            goto L70;
        } else {
            goto L80;
        }
    L70:
        d_tmp1 = abs(din[29]);
        if (std::round(d_tmp1) == 2 || std::round(din[29]) == -4) {
            goto L110;
        }
        iambad = 36;
        ui[5] = 5e11;
    L80:
        din[20] = ui[5];
        tgam = ui[8];
        boot = 0.;
        goto L100;
    L90:
        boot = -ui[5];
        gam = ui[8];
    L100:
        if (ui[12] == 0.) {
            goto L110;
        }
        s = ui[13];
        if (s <= 0. || s > .95) {
            s = .95;
        }
        state.anes.ack[it + 53] = s;
    L110:
        state.anes.ack[it + 52] = ui[12];
        state.anes.ack[it + 42] = ui[22];
        state.anes.ack[it + 43] = ui[23];
        state.anes.ack[it + 45] = 0.;
        state.fnes.ack46 = state.anes.ack[it + 45];
        if (std::round(din[29]) == 5) {
            ++state.hpptrans.numphase;
        }
        if (isetab == 0 || std::round(din[29]) == 2 || izi < 0 || izi > 4 || din[29] < 0.) {
            goto L120;
        }
        din[29] = (Real)izi;
    L120:
        din[30] = (Real)iz;
        if (std::round(din[29]) >= -4) {
            goto L140;
        }
    L130:
        iambad = 38;
        din[29] = 0.;
        goto L160;
    L140:
        if (std::round(din[29]) > 5) {
            goto L130;
        }
        if (std::round(din[29]) >= 0 && std::round(din[29]) != 2) {
            if (state.anes.ack[it + 56] == 0. || state.anes.ack[it + 57] == 0. ||
                state.anes.ack[it + 58] == 0.) {
                state.anes.ack[it + 56] = .3;
                state.anes.ack[it + 57] = .1;
                state.anes.ack[it + 58] = .2;
            }
            state.anes.ack[it + 70] = 1.;
            state.fnes.cmlt7 = state.anes.ack[it + 70];
            state.anes.ack[it + 71] = 0.;
            if (ui[17] > 0. && state.anes.ack[it + 42] != 0.) {
                state.melttrans.melt_curve_table = 1;
            }
        }
        if (std::round(din[29]) == 1 || std::round(din[29]) == 2 || std::round(din[29]) == 4 ||
            std::round(din[29]) == 5) {
            if (state.anes.ack[it + 62] == 0.) {
                state.anes.ack[it + 62] = 1.;
            } else {
                state.anes.ack[it + 62] = -1.;
            }
        }
        if (din[22] <= 0. && (i_tmp2 = std::round(din[29]), abs(i_tmp2)) != 2) {
            din[22] = din[10] * .8;
        }
        if (din[24] == 0. && (i_tmp2 = std::round(din[29]), abs(i_tmp2)) != 2) {
            din[24] = .025;
        }
        if (state.anes.notrad == 0) {
            goto L150;
        }
        state.anes.ack[it + 40] = ui[15];
        if (ui[14] <= 0.) {
            goto L150;
        }
        din[21] = 5.48e12 / ui[14];
        d_tmp3 = din[21] / 144.;
        d_tmp1 = 1e-4, d_tmp2 = min(d_tmp3, .1);
        state.anes.ack[it + 41] = max(d_tmp1, d_tmp2);
        goto L160;
    L150:
        din[21] = 0.;
        state.anes.ack[it + 41] = .1;
    L160:
        i2 = 0;
        for (j1 = 1; j1 <= 48; ++j1) {
            if (ui[j1 - 1] != 0.) {
                i2 = j1;
            }
        }
        i2 = (max(i2, 24) + 2) / 3;
        i_tmp2 = i2;
        if (din[10] <= 0.) {
            iambad = 38;
            din[10] = 1.;
        }
        if (din[27] <= 0.) {
            iambad = 39;
            din[27] = 1.;
        }
        j1 = (int)din[27];
        s = 0.;
        izi = iz + j1 - 1;
        if (state.anes.zzs[iz - 1] == 0.) {
            i_tmp2 = izi;
            for (i = iz; i <= i_tmp2; ++i) {
                state.anes.zzs[i - 1] = sz23[i - iz];
                state.anes.cot[i - 1] = sc23[i - iz];
            }
        }
        i_tmp2 = izi;
        for (i = iz; i <= i_tmp2; ++i) {
            if (state.anes.cot[i - 1] > 0.) {
                goto L180;
            }
            ikk = (int)state.anes.zzs[i - 1];
            ikk = ikk * (ikk + 1) / 2;
            state.anes.cot[i - 1] = -state.anes.cot[i - 1] / state.anes.eip[ikk - 1];
        L180:
            s += state.anes.cot[i - 1];
        }
        din[28] = 0.;
        din[25] = 0.;
        s1 = 0.;
        i_tmp2 = izi;
        for (i = iz; i <= i_tmp2; ++i) {
            state.anes.cot[i - 1] /= s;
            din[25] += state.anes.zzs[i - 1] * state.anes.cot[i - 1];
            ikk = (int)state.anes.zzs[i - 1];
            ikj = ikk + ikk * (ikk + 1) / 2;
            if (ikk >= 1 && ikk <= 92) {
                goto L190;
            }
            if (state.anes.ack[it + 62] < 0. && ikk <= 102) {
                teip = bigzas[ikk - 93];
                goto L191;
            }
            iambad = 3;
            goto L1220;
        L190:
            teip = state.anes.eip[ikj - ikk - 1];
        L191:
            din[28] += state.anes.cot[i - 1] * teip;
            s1 += state.anes.cot[i - 1] * teip * 1.66026e-24;
        }
        din[26] = 0.;
        i_tmp2 = izi;
        for (i = iz; i <= i_tmp2; ++i) {
            state.anes.fni[i - 1] = state.anes.cot[i - 1] / s1;
            din[26] += state.anes.fni[i - 1];
        }
        i1 = iz;
        i2 = (int)din[27];
        i_tmp2 = i2;
        for (i = 1; i <= i_tmp2; ++i) {
            ++i1;
        }
        if (iambad != 0) {
            goto L1220;
        }
        for (i = 26; i <= 31; ++i) {
            state.anes.ack[it + i - 1] = din[i - 1];
        }
        if (din[14] <= 0.) {
            if (std::round(din[29]) != 2) {
                iambad = 15;
                din[14] = 1.;
            }
        }
        if (std::round(din[29]) <= -1) {
            throw std::runtime_error("unsupported EOS type");
        }
        if (std::round(din[29]) == 2) {
            goto L240;
        }
        if (state.anes.ack[it + 60] <= -1.) {
            iambad = 31;
            state.anes.ack[it + 60] = 0.;
        }
        if (din[23] < 0.) {
            iambad = 33;
            din[23] = 0.;
        }
        if (din[9] < 0.) {
            din[9] = -din[9] * din[26] * state.anes.bolts;
        }
        if (boot <= 0.) {
            goto L240;
        }
        d_tmp1 = din[14];
        s1 = din[26] * 3. * state.anes.bolts * din[11] * (d_tmp1 * d_tmp1);
        d_tmp1 = boot;
        din[20] = din[10] * (d_tmp1 * d_tmp1 - s1);
        d_tmp1 = boot;
        s2 = din[10] * (d_tmp1 * d_tmp1) / din[20];
        s2 *= gam * 2. - 1. - (din[14] - 2.) * (.5 - .5 / s2);
        s3 = s1 * din[10] / din[14];
        s4 = s3 * (s2 * 2. + 1.) + din[20];
        d_tmp1 = s4;
        d_tmp2 = s3;
        s5 = d_tmp1 * d_tmp1 - s2 * 8. * (d_tmp2 * d_tmp2);
        if (s5 > 0.) {
            s6 = (s4 + sqrt(s5)) * .5;
            d_tmp1 = s6 - s3;
            s6 = din[20] * s6 / (d_tmp1 * d_tmp1);
            s5 = 1. - s6;
            if (abs(s5) > .1) {
                s6 = 1. - std::copysign(constant_42, s5);
            }
        } else {
            s6 = 1.;
        }
        tgam = (s6 * s2 - din[14]) * 3.;
    L240:
        s1 = 0.;
        i_tmp2 = izi;
        for (i = iz; i <= i_tmp2; ++i) {
            ikk = (int)state.anes.zzs[i - 1];
            ikk = ikk * (ikk + 1) / 2;
            s = state.anes.eip[ikk - 1] * 1.66026e-24;
            d_tmp1 = din[26] * s;
            s1 += log(state.anes.fni[i - 1] / (din[26] * std::pow(d_tmp1, constant_44))) *
                  state.anes.fni[i - 1] / din[26];
        }
        din[12] = std::pow(din[26], constant_45) * 4.3605e-42 * exp(s1 * 2. / 3.);
        tpwr = 0.;
        if (ui[35] == 2.) {
            tpwr = (3. - ui[37]) * .5;
            d_tmp1 = din[28] * 1.195e18;
            cxx = std::pow(d_tmp1, tpwr) / (din[26] * 15.74960995);
            rpwr = 1.;
        } else if (ui[35] == 3.) {
            tpwr = 3. - ui[37] * .5;
            d_tmp1 = din[28] * 1.595e18;
            d_tmp2 = din[26];
            cxx = std::pow(d_tmp1, tpwr) / (d_tmp2 * d_tmp2 * 1145.695);
            rpwr = 2.;
        }
        if (ui[37] * ui[38] != 0.) {
            cxx /= std::pow(ui[38], ui[37]);
        }
        state.anes.ack[it + 78] = cxx;
        state.anes.ack[it + 79] = ui[36];
        state.anes.ack[it + 80] = tpwr;
        state.anes.ack[it + 83] = ui[39];
        state.anes.ack[it + 84] = ui[40] / tconv;
        state.anes.ack[it + 85] = ui[35];
        state.anes.ack[it + 86] = rpwr;
        state.anes.ack[it + 82] = ui[42];
        if (ui[41] == 1.) {
            state.anes.ack[it + 81] = 1.;
        }
        state.anes.ack[it + 87] = ui[43];
        state.anes.ack[it + 88] = ui[44];
        state.anes.ack[it + 89] = ui[45];
        ikk = 0;
        gam = din[14] + tgam / 3.;
        if (std::round(din[29]) == 2) {
            goto L410;
        }
        if (std::round(din[29]) >= 0) {
            s3 = state.anes.ack[it + 60] + 1.;
            din[13] = din[24] * exp(s3 * 1.5 - (2. - state.anes.ack[it + 59] * .5) * din[14]) /
                      std::pow(din[10], s3);
            d_tmp1 = din[10];
            din[15] = (s3 - (2. - state.anes.ack[it + 59]) * din[14]) / (d_tmp1 * d_tmp1);
            din[16] = ((3. - state.anes.ack[it + 59]) * din[14] - s3 * 2.) / din[10];
            if (abs(din[15]) > 1e-9) {
                s = -din[16] / (din[15] * 2.);
                if (s >= 0.) {
                    s1 = s3 - din[16] * din[16] / (din[15] * 4.);
                    if (s1 <= 0.) {
                        iambad = 32;
                    }
                }
            }
        }
        if (state.anes.ack[it + 81] == 1.) {
            goto L555;
        }
        i = 0;
        s3 = gam;
        sps = 1e6;
    L260:
        d_tmp1 = gam;
        s = 1. - din[20] / (din[10] * din[9] * (d_tmp1 * d_tmp1));
        if (s <= 0.) {
            goto L280;
        }
        s = sqrt(s);
        s1 = din[20] / (sps * 200. * gam * s);
        s1 = log(s1);
        s2 = gam * 27. * (1. - s);
        if (s2 >= s1) {
            goto L280;
        }
        ++i;
        if (i > 400) {
            goto L270;
        }
        gam *= .99;
        goto L260;
    L270:
        gam = s3;
    L280:
        dfb1 = gam;
    L290:
        d_tmp1 = std::pow(din[10], constant_53) / din[24];
        s = din[12] * din[11] * (d_tmp1 * d_tmp1);
        sps = s;
        i = 0;
        s1 = din[19] - din[10] * ((din[14] * 3. + s) / (s + 1.)) * din[26] * din[11] * state.anes.bolts;
        ++ikk;
        if (ikk == 2) {
            goto L310;
        }
        if (din[14] == 1.) {
            goto L300;
        }
        d_tmp1 = din[14] * 2. - 1.;
        s = (d_tmp1 * d_tmp1 - 2.) * s1 / din[20] + 1.;
        d_tmp1 = s;
        d_tmp2 = 1. - s1 * 2. / din[20];
        din[2] = d_tmp1 * d_tmp1 + din[14] * 4. * (din[14] - 1.) * (d_tmp2 * d_tmp2);
        din[2] = din[20] * (sqrt(din[2]) - s) * .5 / (din[14] - 1.);
        goto L320;
    L300:
        d_tmp1 = din[20] - s1 * 2.;
        din[2] = d_tmp1 * d_tmp1 / (din[20] - s1);
        goto L320;
    L310:
        state.anesqt.sqts[0] = sqrt(din[11]);
        aneos1(&din[11], &din[10], &s, &s2, &s3, &s4, &s5, &s6, &it);
        d_tmp3 = 1.1, d_tmp4 = din[20] / (din[10] * s6);
        d_tmp1 = .9, d_tmp2 = min(d_tmp3, d_tmp4);
        s6 = max(d_tmp1, d_tmp2);
        din[2] = s6 * din[2];
    L320:
        gam = dfb1;
    L330:
        d_tmp1 = gam;
        s2 = din[2] / (din[10] * din[9] * (d_tmp1 * d_tmp1));
        if (s2 <= 0.) {
            iambad = 7;
            goto L1220;
        }
        if (state.anes.ack[it + 54] <= 0.) {
            state.anes.ack[it + 54] = 1.;
        }
        d_tmp3 = state.anes.ack[it + 54];
        d_tmp1 = 1e-5, d_tmp2 = min(d_tmp3, .99999899999999997);
        state.anes.ack[it + 54] = max(d_tmp1, d_tmp2);
        d_tmp3 = state.anes.ack[it + 55];
        d_tmp1 = state.anes.ack[it + 54] * .5, d_tmp2 = max(d_tmp3, 1e-6);
        state.anes.ack[it + 55] = min(d_tmp1, d_tmp2);
        if (s2 <= state.anes.ack[it + 54] && s2 >= state.anes.ack[it + 55]) {
            goto L350;
        }
        s3 = gam * sqrt(s2 * 1.00001 / state.anes.ack[it + 54]);
        s4 = gam * sqrt(s2 / state.anes.ack[it + 55]);
        d_tmp1 = s3, d_tmp2 = min(s4, gam);
        gam = max(d_tmp1, d_tmp2);
        if (i > 15) {
            gam *= 1.005;
        }
        ++i;
        if (i > 40) {
            iambad = 8;
            goto L1220;
        }
        if (ikk >= 2) {
            goto L330;
        }
        s1 = din[19] -
             din[10] * ((din[14] * 3. + sps) / (sps + 1.)) * din[26] * din[11] * state.anes.bolts;
        if (gam == 1.) {
            goto L340;
        }
        d_tmp1 = gam * 2. - 1.;
        s = (d_tmp1 * d_tmp1 - 2.) * s1 / din[20] + 1.;
        d_tmp1 = s;
        d_tmp2 = 1. - s1 * 2. / din[20];
        din[2] = d_tmp1 * d_tmp1 + gam * 4. * (gam - 1.) * (d_tmp2 * d_tmp2);
        din[2] = din[20] * (sqrt(din[2]) - s) * .5 / (gam - 1.);
        goto L330;
    L340:
        d_tmp1 = din[20] - s1 * 2.;
        din[2] = d_tmp1 * d_tmp1 / (din[20] - s1);
        goto L330;
    L350:
        s3 = 1.;
        s4 = .8;
    L360:
        s5 = (s3 + s4) * .5;
        s6 = sqrt(1. - s2 * s5);
        din[4] = gam * 3. * (s6 + 1.);
        din[5] = gam * 3. * (1. - s6);
        s6 = gam * 6. * s6;
        din[3] = std::pow(s5, constant_62);
        if (s3 - s4 <= 1e-9) {
            goto L390;
        }
        s6 = din[4] * (1. - din[3]);
        pcp1 = din[5] * (1. - din[3]);
        d_tmp1 = din[3];
        s6 = 1. - din[2] * 3. * (exp(s6) - exp(pcp1)) / (d_tmp1 * d_tmp1 * s1 * s6);
        if (s6 < 0.) {
            goto L370;
        } else if (s6 == 0) {
            goto L390;
        } else {
            goto L380;
        }
    L370:
        s4 = s5;
        goto L360;
    L380:
        s3 = s5;
        goto L360;
    L390:
        din[18] = din[10] / s5;
        s3 = din[4] * (1. - din[3]);
        s4 = din[5] * (1. - din[3]);
        din[3] = s1 / (std::pow(s5, constant_66) * (exp(s3) - exp(s4)));
    L400:
        d_tmp1 = din[18] * din[25] * din[26];
        din[31] = std::pow(constant_68, constant_53) * 2.3008975312081423e-27 * std::pow(d_tmp1, constant_45);
        d_tmp1 = din[25] * 118.43525281384188;
        d_tmp2 = din[18] * 2. * din[26];
        din[32] = (std::pow(din[25], constant_53) * 18. / 5. + 11. / std::pow(d_tmp1, constant_53)) *
                  16709172.530518098 / std::pow(d_tmp2, constant_53);
        s2 = din[32];
        s = din[31] * exp(-s2);
        gamhat = din[14] + tgam / 3.;
        d_tmp1 = din[32];
        din[33] = s * (din[32] * 3. + 6. + d_tmp1 * d_tmp1 * .5) - din[2] * 9. * gamhat;
        d_tmp1 = din[32];
        din[34] = din[2] * 3. * (gamhat * 6. + 1.) - s * (din[32] * 7. + 15. + d_tmp1 * d_tmp1);
        d_tmp1 = din[32];
        din[35] = s * (din[32] * 4. + 10. + d_tmp1 * d_tmp1 * .5) - din[2] * 3. * (gamhat * 3. + 1.);
        s1 = exp(-s2);
        s = exponential_integral_e3(s2, s1);
        din[36] = din[31] * 3. * s + din[33] + din[34] * 1.5 + din[35] * 3.;
    L410:
        for (i = 1; i <= 40; ++i) {
            state.anes.ack[it + i - 1] = din[i - 1];
        }
        if ((i_tmp2 = ikk - 1) < 0) {
            goto L540;
        } else if (i_tmp2 == 0) {
            goto L290;
        } else {
            goto L440;
        }
    L440:
        ikk = 0;
        s1 = din[10] / din[18];
        s2 = din[2];
        dfb1 = state.anes.ack[it + 3];
        dfb2 = state.anes.ack[it + 52];
        state.anes.ack[it + 52] = 0.;
        state.anes.ack[it + 3] = 0.;
        state.anesqt.sqts[0] = sqrt(din[11]);
        aneos1(&din[11], &din[10], &s9, &s3, &s4, &s5, &s6, &s8, &it);
        s8 *= din[10];
        state.anes.ack[it + 3] = dfb1;
        state.anes.ack[it + 52] = dfb2;
    L450:
        --ikk;
        if (ikk < -9990) {
            if (ikk < -10000) {
                goto L538;
            }
        }
        s = -1.;
        boot = s2 * .9999;
        etaot = s1;
        goto L500;
    L460:
        pco1 = s3;
        pcp1 = s7;
        boot = s2;
        etaot = s1 * .9999;
        s = 0.;
        goto L500;
    L470:
        pco2 = s3;
        pcp2 = s7;
        etaot = s1;
        s = 1.;
        goto L500;
    L480:
        dfb1 = (s3 - pco1) * 1e4 / s2;
        dfb2 = (s7 - pcp1) * 1e4 / s2;
        dfn1 = (s3 - pco2) * 1e4 / s1;
        d_tmp1 = s1;
        dfn2 = (s7 - pcp2) * 1e4 / s1 + (din[20] - s8) / (d_tmp1 * d_tmp1);
        s3 = s3 + s9 - din[19];
        s7 -= (din[20] - s8) / s1;
        s = dfn1 * dfb2 - dfn2 * dfb1;
        if (s == 0.) {
            goto L538;
        }
        dfb1 = (s7 * dfb1 - s3 * dfb2) / s;
        dfb2 = (s3 * dfn2 - s7 * dfn1) / s;
        if (abs(dfb1) > s1 * .002) {
            d_tmp1 = s1 * .002;
            dfb1 = std::copysign(d_tmp1, dfb1);
        }
        if (abs(dfb2) > s2 * .002) {
            d_tmp1 = s2 * .002;
            dfb2 = std::copysign(d_tmp1, dfb2);
        }
        if (s3 < 0. && ikk > -200) {
            goto L490;
        }
        if (abs(dfb1) > s1 * 1e-10) {
            goto L490;
        }
        if (abs(dfb2) <= s2 * 1e-10) {
            goto L530;
        }
    L490:
        s1 += dfb1;
        s2 += dfb2;
        if (s1 <= 0. || s2 <= 0.) {
            goto L538;
        }
        goto L450;
    L500:
        d_tmp1 = gam;
        s4 = boot * etaot / (din[10] * din[9] * (d_tmp1 * d_tmp1));
        if (ikk > -100) {
            s5 = state.anes.ack[it + 54];
            s6 = state.anes.ack[it + 55];
        } else {
            s5 = .99999899999999997;
            s6 = 1e-6;
        }
        if (s4 > s5) {
            gam = sqrt(boot * etaot / (din[10] * din[9] * s5));
            d_tmp3 = gam;
            d_tmp1 = .99999899999999997, d_tmp2 = boot * etaot / (din[10] * din[9] * (d_tmp3 * d_tmp3));
            s4 = min(d_tmp1, d_tmp2);
        } else if (s4 < s6) {
            gam = sqrt(boot * etaot / (din[10] * din[9] * s6));
            d_tmp3 = gam;
            d_tmp1 = .99999899999999997, d_tmp2 = boot * etaot / (din[10] * din[9] * (d_tmp3 * d_tmp3));
            s4 = min(d_tmp1, d_tmp2);
        }
        s4 = sqrt(1. - s4);
        s5 = gam * 3. * (s4 + 1.);
        s6 = gam * 3. * (1. - s4);
        s4 = boot / (gam * 2. * s4);
        dfn1 = std::pow(etaot, constant_53);
        dfn2 = exp(s5 * (1. - 1. / dfn1));
        dfb1 = exp(s6 * (1. - 1. / dfn1));
        d_tmp1 = dfn1;
        dfb2 = d_tmp1 * d_tmp1;
        s3 = s4 * (dfn2 - dfb1) * (etaot / dfn1);
        s7 = s4 * ((dfn1 * 2. + s5) * dfn2 - (dfn1 * 2. + s6) * dfb1) / (dfb2 * 3.);
        if (s < 0.) {
            goto L460;
        } else if (s == 0) {
            goto L470;
        } else {
            goto L480;
        }
    L530:
        din[2] = s2;
        din[18] = din[10] / s1;
        din[3] = s4;
        din[4] = s5;
        din[5] = s6;
        goto L400;
    L538:
        iambad = 6;
    L540:
        if (std::round(din[29]) == 2) {
            goto L550;
        }
        state.anes.ack[it + 74] = tgam;
        state.anes.ack[it + 75] = tgam;
        if (gam != 0.) {
            d_tmp1 = (state.anes.ack[it + 4] - state.anes.ack[it + 5]) / (gam * 6.);
            state.anes.ack[it + 76] = 1. - d_tmp1 * d_tmp1;
        }
        if ((d_tmp1 = din[14] + tgam / 3. - gam, abs(d_tmp1)) < 1e-4) {
            goto L550;
        }
        state.anes.ack[it + 74] = (gam - din[14]) * 3.;
        goto L550;
    L555:
        for (i = 1; i <= 40; ++i) {
            state.anes.ack[it + i - 1] = din[i - 1];
        }
        state.anes.ack[it + 18] = state.anes.ack[it + 10] * 1.1;
        dfb1 = state.anes.ack[it + 3];
        dfb2 = state.anes.ack[it + 52];
        state.anes.ack[it + 52] = 0.;
        state.anes.ack[it + 3] = 0.;
        aneos1(&din[11], &din[10], &pth, &s3, &s4, &s5, &s6, &dpdrth, &it);
        state.anes.ack[it + 3] = dfb1;
        state.anes.ack[it + 52] = dfb2;
        bth = dpdrth * din[10];
        c1 = state.anes.ack[it + 19] - pth;
        c2 = state.anes.ack[it + 20] - bth;
        aljexp = state.anes.ack[it + 82];
        evap = state.anes.ack[it + 9];
        if (c1 > 0.) {
            throw std::runtime_error("M-ANEOS ANEOS2 failed");
        }
        d1 = -aljexp * c1 / c2;
        d2 = (c2 - aljexp * c1) / (state.anes.ack[it + 10] * evap * (aljexp - 1.));
        gmin = (aljexp - 1.) / d2;
        alpha = d1 * d2 / ((d1 + 1.) * aljexp);
        gstar = alpha + 1.;
        gl = gmin;
        gh = 100.;
        iter = 0;
    L556:
        test = (gstar - gmin) * log(gstar) - gstar * log(alpha * (gstar - gmin) + 1.);
        ++iter;
        if (test < 0.) {
            gl = gstar;
        } else {
            gh = gstar;
        }
        dg = (gh - gl) * .5;
        if (abs(dg) <= 1e-12) {
            goto L557;
        }
        if (iter > 100) {
            throw std::runtime_error("M-ANEOS ANEOS2 failed");
        }
        gstar = gl + dg;
        goto L556;
    L557:
        sfact = gstar * d2;
        if (sfact + 1. < aljexp) {
            throw std::runtime_error("M-ANEOS ANEOS2 failed");
        }
        d_tmp1 = 1. / sfact;
        din[18] = state.anes.ack[it + 10] * std::pow(gstar, d_tmp1);
        din[2] = din[18] * evap * (aljexp - 1.) * sfact;
        din[3] = din[2] / (sfact + 1. - aljexp);
        din[4] = sfact + 1.;
        din[5] = state.anes.ack[it + 82];
        d_tmp1 = din[18] * din[25] * din[26];
        din[31] = std::pow(constant_68, constant_53) * 2.3008975312081423e-27 * std::pow(d_tmp1, constant_45);
        d_tmp1 = din[25] * 118.43525281384188;
        d_tmp2 = din[18] * 2. * din[26];
        din[32] = (std::pow(din[25], constant_53) * 18. / 5. + 11. / std::pow(d_tmp1, constant_53)) *
                  16709172.530518098 / std::pow(d_tmp2, constant_53);
        s2 = din[32];
        s = din[31] * exp(-s2);
        gamhat = din[14] + tgam / 3.;
        d_tmp1 = din[32];
        din[33] = s * (din[32] * 3. + 6. + d_tmp1 * d_tmp1 * .5) - din[2] * 9. * gamhat;
        d_tmp1 = din[32];
        din[34] = din[2] * 3. * (gamhat * 6. + 1.) - s * (din[32] * 7. + 15. + d_tmp1 * d_tmp1);
        d_tmp1 = din[32];
        din[35] = s * (din[32] * 4. + 10. + d_tmp1 * d_tmp1 * .5) - din[2] * 3. * (gamhat * 3. + 1.);
        s1 = exp(-s2);
        s = exponential_integral_e3(s2, s1);
        din[36] = din[31] * 3. * s + din[33] + din[34] * 1.5 + din[35] * 3.;
    L550:
        anphtr(din, &tgam);
        for (i = 1; i <= 40; ++i) {
            state.anes.ack[it + i - 1] = din[i - 1];
        }
        if (din[17] > 0.) {
            goto L630;
        }
        if ((i_tmp2 = std::round(din[29]), abs(i_tmp2)) == 2) {
            goto L630;
        }
        s7 = 1.;
    L570:
        sps = din[11];
        s = din[10];
        state.anesqt.sqts[0] = sqrt(din[11]);
        aneos1(&sps, &s, &s1, &s2, &s3, &s4, &s5, &s6, &it);
        s9 = s7 * s2 - din[17];
        if (s9 >= 0.) {
            goto L580;
        } else {
            goto L610;
        }
    L580:
        sps += .01;
        s8 = s2;
        if (sps > 1.) {
            goto L610;
        }
        jj = 0;
    L590:
        ++jj;
        if (jj > 1000) {
            goto L610;
        }
        state.anesqt.sqts[0] = sqrt(sps);
        aneos1(&sps, &s, &s1, &s2, &s3, &s4, &s5, &s6, &it);
        if (abs(s1) <= 10.) {
            goto L600;
        }
        s5 = s1 / s6;
        if (abs(s5) > s * .01) {
            d_tmp1 = s * .01;
            s5 = std::copysign(d_tmp1, s5);
        }
        s -= s5;
        goto L590;
    L600:
        if (s2 - s9 >= 0.) {
            goto L620;
        } else {
            goto L580;
        }
    L610:
        iambad = 4;
        goto L1220;
    L620:
        din[17] = ((s9 - s8) * sps + (s2 - s9) * (sps - .01)) / (s2 - s8);
        state.anes.ack[it + 17] = din[17];
    L630:
        if (std::round(state.anes.ack[it + 29]) == 2) {
            state.anes.ack[it + 42] = 0.;
        }
        if ((d_tmp1 = state.anes.ack[it + 42]) < 0.) {
            goto L640;
        } else if (d_tmp1 == 0) {
            goto L830;
        } else {
            goto L650;
        }
    L640:
        state.anes.ack[it + 42] = state.anes.ack[it + 17] * 1.117e12 / state.anes.ack[it + 28];
    L650:
        if (state.anes.ack[it + 43] == 0.) {
            state.anes.ack[it + 43] = .95;
        }
    L660:
        i1 = 0;
        state.anes.ack[it + 48] = 0.;
        s2 = 0.;
        s1 = 0.;
        state.anes.ack[it + 46] = 1e50;
        if (std::round(state.anes.ack[it + 29]) < 2) {
            s2 = -1.;
        }
        if (std::round(state.anes.ack[it + 29]) == 5) {
            s2 = -1.;
        }
        s = state.anes.ack[it + 17];
        gam = state.anes.ack[it + 42];
        state.anes.rct[mat - 1] = state.anes.ack[it + 18] * .2;
        anmaxw(&s, &s1, &s2, &it, &mat, &i1);
        if (state.anes.ack[it + 42] == 0.) {
            goto L850;
        }
        pco2 = state.anes.ack[it + 71];
        state.anes.ack[it + 71] = 1.;
        if (i1 >= 0) {
            goto L680;
        }
    L670:
        state.anes.ack[it + 71] = pco2;
        ikk = 0;
        state.anes.ack[it + 42] = 0.;
        state.anes.ack[it + 45] = 0.;
        state.fnes.ack46 = state.anes.ack[it + 45];
        s2 = -1.;
        anmaxw(&s, &s1, &s2, &it, &mat, &ikk);
        if (ikk < 0) {
            goto L830;
        }
        state.anesqt.sqts[0] = sqrt(s);
        aneos1(&s, &s1, &s4, &s5, &s6, &s7, &s8, &s9, &it);
        din[17] = -s5 - gam;
        s7 = 0.;
        goto L570;
    L680:
        if (state.anes.ack[it + 43] < 0.) {
            state.anes.ack[it + 43] = -state.anes.ack[it + 43] / s1;
        }
        if (state.anes.ack[it + 43] > 1.) {
            state.anes.ack[it + 43] = 1. / (s1 * (state.anes.ack[it + 43] - 1.) + 1.);
        }
        s2 = state.anes.ack[it + 43] * s1;
        if (s2 < s1) {
            goto L690;
        }
        goto L670;
    L690:
        state.anesqt.sqts[0] = sqrt(s);
        aneos1(&s, &s1, &s4, &s5, &s6, &s7, &s8, &s9, &it);
        aneos1(&s, &s2, &dfb1, &dfb2, &boot, &s7, &s8, &s9, &it);
        s5 = state.anes.ack[it + 42] + s5 - dfb2;
        s6 = s6 - boot + (state.anes.ack[it + 42] + s4 * (1. / s2 - 1. / s1)) / s;
        s4 -= dfb1;
        state.anes.ack[it + 45] = s1;
        state.fnes.ack46 = state.anes.ack[it + 45];
        state.anes.ack[it + 46] = s2;
        s1 = s4 / s2;
        s8 = s6 * s;
        s9 = (s1 + (state.anes.ack[it + 56] * 2. - state.anes.ack[it + 57]) * s8 -
              state.anes.ack[it + 57] * s5) /
             (state.anes.ack[it + 58] - state.anes.ack[it + 57]);
        s8 = s5 + s8 - s9;
        state.anes.ack[it + 42] = sqrt(s) * -2. * s6 / std::pow(s2, state.anes.ack[it + 56]);
        state.anes.ack[it + 43] = s8 / std::pow(s2, state.anes.ack[it + 57]);
        state.anes.ack[it + 44] = s9 / std::pow(s2, state.anes.ack[it + 58]);
        state.anes.ack[it + 47] = 1e50;
        state.anes.ack[it + 49] = 1e50;
        state.anes.ack[it + 50] = 1e50;
        dfn1 = 0.;
        etaot = 0.;
        state.anes.ack[it + 51] = 0.;
        d_tmp1 = s * 10.;
        pco1 = min(d_tmp1, .8);
        s3 = s;
        phi = s2;
        i2 = 0;
        for (i1 = 1; i1 <= 501; ++i1) {
            s3 *= 1.02;
            ikk = 1;
            state.anesqt.sqts[0] = sqrt(s3);
            {
                const auto melt = solve_melt(phi, s3, it, ikk);
                s1 = melt.liquid_density;
                boot = melt.solid_density;
                ikk = melt.status;
            }
            if (ikk < 0) {
                if (state.melttrans.melt_curve_table == 1) {
                    ++i2;
                    goto L9876;
                } else {
                    goto L670;
                }
            }
            phi = s1;
            dfn2 = (s3 - s) / (s1 - s2);
            if (dfn2 > dfn1) {
                dfn1 = dfn2;
            }
            if (s3 <= pco1 && boot > state.anes.ack[it + 10]) {
                s7 = (s3 - s) / (boot - state.anes.ack[it + 10]);
                if (s7 < state.anes.ack[it + 50]) {
                    state.anes.ack[it + 50] = s7;
                }
                etaot = s3;
            }
            if (boot / s1 - 1. <= 5e-5 || s1 > state.anes.ack[it + 10] * 100.) {
                state.anes.ack[it + 47] = s3;
                goto L750;
            }
        L9876:;
        }
        goto L670;
    L750:
        state.anes.ack[it + 49] = dfn1 * 1.05;
        if (etaot > 0.) {
            state.anes.ack[it + 51] = etaot;
            state.anes.ack[it + 50] *= .9999;
        }
        s1 = 1e50;
        s3 = s;
        for (i1 = 1; i1 <= 501; ++i1) {
            s3 *= .99;
            ikk = 1;
            s8 = s1;
            if (s8 < state.anes.ack[it + 46]) {
                ikk = 3;
            }
            state.anesqt.sqts[0] = sqrt(s3);
            {
                const auto melt = solve_melt(s2, s3, it, ikk);
                boot = melt.liquid_density;
                s1 = melt.solid_density;
                ikk = melt.status;
            }
            if (ikk < 0) {
                goto L790;
            }
            if (s1 > state.anes.ack[it + 22]) {
                dfn1 = s3;
                goto L9877;
            }
        L780:
            state.anes.ack[it + 48] = s3;
            goto L820;
        L790:
            if (ikk != -3) {
                goto L670;
            }
            state.anes.ack[it + 22] = s8;
            s3 = dfn1;
            goto L780;
        L9877:;
        }
        goto L670;
    L820:
        state.anes.ack[it + 71] = pco2;
        goto L870;
    L830:
        for (i = 43; i <= 52; ++i) {
            state.anes.ack[it + i - 1] = 0.;
        }
        if (std::round(state.anes.ack[it + 29]) - 2 <= 0) {
            goto L870;
        } else {
            goto L660;
        }
    L850:
        if (i1 < 0) {
            goto L860;
        }
        state.anes.ack[it + 46] = s1;
        goto L870;
    L860:
        state.anes.ack[it + 46] = state.anes.ack[it + 10];
    L870:
        // Construct the liquid-vapor coexistence curve.
        sps = state.anes.ack[it + 29];
        if (kuway == 1) {
            goto L920;
        }
        anphas(&mat, &it, &ikpn);
        if (sps - state.anes.ack[it + 29] != 0.) {
            goto L910;
        } else {
            goto L912;
        }
    L910:
        if (state.anes.ack[it + 45] <= 0.) {
            goto L920;
        }
        ui[1] = state.anes.ack[it + 29];
        goto L50;
    L912:
        if (state.anes.tct[mat - 1] <= 0.) {
            goto L920;
        }
        boot = state.anes.tct[mat - 1] * 1.01;
        pco2 = state.anes.ack[it + 10];
        pco1 = pco2 * .01;
        state.anesqt.sqts[0] = sqrt(boot);
        for (i1 = 1; i1 <= 99; ++i1) {
            aneos1(&boot, &pco2, &s1, &s2, &s3, &s4, &s5, &s6, &it);
            if (s6 < 0.) {
                goto L916;
            }
            pco2 -= pco1;
        }
        goto L920;
    L916:
    L920:
        state.anes.lockpl[mat - 1] = ikpn - 1;
        if (state.anes.ack[it + 29] >= 0.) {
            state.anes.ack[it + 77] =
                state.anes.ack[it + 9] / (state.anes.ack[it + 26] * state.anes.bolts);
        }
        state.anes.ack[it + 63] = emover;
        state.anes.ack[it + 64] = smover;
        i2 = 0;
        for (i = 1; i <= 99; ++i) {
            if (state.anes.ack[it + i - 1] != 0.) {
                i2 = i;
            }
        }
        i2 = (max(i2, 10) + 2) / 3;
        j1 = i2 * 3;
        i_tmp2 = i2;
        if (kuway == 1) {
            goto L1210;
        }
        state.anes.ack[it + 63] = 0.;
        state.anes.ack[it + 64] = 0.;
        if (state.anes.ack[it + 45] <= 0.) {
            goto L1190;
        }
        if (state.melttrans.melt_curve_table == 1) {
            i1 = 0;
            state.anes.ack[it + 70] = 0.;
            state.fnes.cmlt7 = state.anes.ack[it + 70];
            state.anes.ack[it + 71] = 1.;
            boot = state.anes.ack[it + 48];
            dtbelow = (state.anes.ack[it + 17] - state.anes.ack[it + 48]) / 99.;
            d_tmp1 = state.anes.ack[it + 47] / state.anes.ack[it + 17];
            georat = std::pow(d_tmp1, constant_150);
            i3 = 0;
            i4 = 0;
            s7 = state.anes.ack[it + 22];
            while (boot < state.anes.ack[it + 47]) {
                ++i3;
                i2 = 2;
                state.anesqt.sqts[0] = sqrt(boot);
                {
                    const auto melt = solve_melt(s7, boot, it, i2);
                    s1 = melt.liquid_density;
                    s2 = melt.solid_density;
                    i2 = melt.status;
                }
                s7 = s2;
                if (s2 <= state.anes.ack[it] * state.anes.ack[it + 18]) {
                    itls1 = i3;
                }
                if (s1 < state.anes.ack[it + 1] * state.anes.ack[it + 18]) {
                    itls2 = i3 + 1;
                }
                if (i2 >= 0) {
                    ++i4;
                    state.melttrans.tmc[it + i4 - 1] = boot;
                    state.melttrans.rsmc[it + i4 - 1] = s2;
                    state.melttrans.rlmc[it + i4 - 1] = s1;
                } else {
                    ++i1;
                }
                if (i3 < 100) {
                    boot += dtbelow;
                } else if (i3 > 100) {
                    i_tmp2 = i3 - 100;
                    boot = state.anes.ack[it + 17] * std::pow(georat, i_tmp2);
                } else {
                    boot = state.anes.ack[it + 17];
                }
            }
            state.melttrans.numtmc[it] = i4 - 1;
            if (i1 >= 1) {
                i1 = 1;
            }
            if (state.anes.ack[it] > 0.) {
                i_tmp2 = itls2;
                for (i3 = itls1; i3 <= i_tmp2; ++i3) {
                    phi = (state.melttrans.tmc[it + i3 - 1] - state.melttrans.tmc[it + itls1 - 1]) /
                          (state.melttrans.tmc[it + itls2 - 1] - state.melttrans.tmc[it + itls1 - 1]);
                    state.melttrans.rsmc[it + i3 - 1] = state.melttrans.rsmc[it + itls1 - 1] +
                                                        phi * (state.melttrans.rsmc[it + itls2 - 1] -
                                                               state.melttrans.rsmc[it + itls1 - 1]);
                    state.melttrans.rlmc[it + i3 - 1] = state.melttrans.rlmc[it + itls1 - 1] +
                                                        phi * (state.melttrans.rlmc[it + itls2 - 1] -
                                                               state.melttrans.rlmc[it + itls1 - 1]);
                }
            }
        }
        // Restore the melt terms even though the diagnostic listing is omitted.
        state.anes.ack[it + 70] = 0.;
        if (state.melttrans.melt_curve_table == 0) {
            state.anes.ack[it + 71] = 0.;
        }
    L1190:
    L1210:
        it += 99;
        iz = izi + 1;
        state.anes.ack[it + 70] = 0.;
        state.fnes.cmlt7 = state.anes.ack[it + 70];

        if (emover != 0. || smover != 0.) {
            state.anes.ack[it - 36] = emover;
            state.anes.ack[it - 35] = smover;
        }
    L1220:;
    }
    if (iambad != 0) {
        throw std::runtime_error("M-ANEOS ANEOS2 failed");
    }
    if (iz > 300 || it > 990 || ikpn > 1000) {
        goto L1230;
    }
    goto L2323;
L1230:
    throw std::runtime_error("M-ANEOS ANEOS2 failed");
L1240:
    throw std::runtime_error("M-ANEOS ANEOS2 failed");
L1250:
    throw std::runtime_error("M-ANEOS ANEOS2 failed");
L2323:
    return;
}
} // namespace rocky
#endif
