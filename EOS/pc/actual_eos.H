#ifndef actual_eos_H
#define actual_eos_H

#include <cmath>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdlib.h>

#include <AMReX.H>
#include <AMReX_REAL.H>

#include <eos_type.H>
#include <eos_data.H>
#include <extern_parameters.H>

// Equation of state for fully ionized electron-ion plasmas (EOS EIP)
// A.Y.Potekhin & G.Chabrier, Contrib. Plasma Phys., 50 (2010) 82,
//       and references therein, with ion fits from Baiko & Chugunov,
//       MNRAS, 510, 2628 (2022), as implemented in eos26.f.
// Please communicate comments/suggestions to Alexander Potekhin:
//                                            palex@astro.ioffe.ru
// Previously distributed versions (obsolete):
//   eos2000, eos2002, eos2004, eos2006, eos2007, eos2009, eos10, eos11,
//     eos13, and eos14.
// Reference updates since 2008 are listed below.
////   L I S T   O F   S U B R O U T I N E S :
//  MELANGE9 - for arbitrary ionic mixture, renders total (ion+electron)
//          pressure, internal energy, entropy, heat capacity (all
//          normalized to the ionic ideal-gas values), logarithmic
//          derivatives of pressure over temperature and density.
//  EOSFI22 - nonideal (ion-ion + ion-electron + electron-electron)
//          contributions to the free and internal energies, pressure,
//          entropy, heat capacity, derivatives of pressure over
//          logarithm of temperature and over logarithm of density (all
//          normalized to the ionic ideal-gas values) for one ionic
//          component in a mixture.
//  FITION9 - ion-ion interaction contributions to the free and internal
//          energies, pressure, entropy, heat capacity, derivatives of
//          pressure over logarithms of temperature and density.
//  LIQUBC - quantum corrections to the classical OCP liquid.
//  FSCRliq8 - ion-electron (screening) contributions to the free and
//          internal energies, pressure, entropy, heat capacity,
//          derivatives of pressure over logarithms of temperature and
//          density in the liquid phase for one ionic component in a
//          mixture.
//  FSCRsol8 - ion-electron (screening) contributions to the free and
//          internal energies, pressure, entropy, heat capacity,
//          derivatives of pressure over logarithms of temperature and
//          density for monoionic solid.
//  FHARM12 - harmonic (including static-lattice and zero-point)
//          contributions to the free and internal energies, pressure,
//          entropy, heat capacity, derivatives of pressure over
//          logarithms of temperature and density for solid OCP.
//  HLfit12 - the same as FHARM12, but only for thermal contributions
//  ANHBC - anharmonic contributions to the free and internal energies,
//          pressure, entropy, heat capacity, derivatives of pressure
//          over logarithms of temperature and density for solid OCP.
//  CORMIX - correction to the linear mixing rule for the Coulomb
//          contributions to the thermodynamic functions in the liquid.
//  ELECT11 - for an ideal electron gas of arbitrary degeneracy and
//          relativity at given temperature and electron chemical
//          potential, renders number density (in atomic units), free
//          energy, pressure, internal energy, entropy, heat capacity
//          (normalized to the electron ideal-gas values), logarithmic
//          derivatives of pressure over temperature and density.
//  EXCOR7 - electron-electron (exchange-correlation) contributions to
//          the free and internal energies, pressure, entropy, heat
//          capacity, derivatives of pressure over logarithm of
//          temperature and over logarithm of density (all normalized
//          to the classical electron ideal-gas values).
//  FERINV7 - inverse non-relativistic Fermi integrals of orders -1/2,
//          1/2, 3/2, 5/2, and their first and second derivatives.
//  BLIN9 - relativistic Fermi-Dirac integrals of orders 1/2, 3/2, 5/2,
//          and their first, second, and some third derivatives.
//  CHEMFIT7 - electron chemical potential at given density and
//          temperature, and its first derivatives over density and
//          temperature and the second derivative over temperature.
////   I M P R O V E M E N T S   S I N C E   2 0 0 8 :
//  FHARM8 uses a fit HLfit8 to the thermal free energy of the harmonic
//   Coulomb lattice, which is more accurate than its predecessor FHARM7.
//   Resulting corrections amount up to 20% for the ion heat capacity.
//   Accordingly, S/R D3fit and FthCHA7 deleted (not used anymore).
//  BLIN7 upgraded to BLIN8:
//      - cleaned (a never-reached if-else branch deleted);
//      - Sommerfeld (high-\chi) expansion improved;
//      - some third derivatives added.
//  CORMIX added (and MELANGE7 upgraded to MELANGE8 accordingly).
//  ANHARM7 upgraded to ANHARM8, more consistent with Wigner-Kirkwood.
//  Since the T- and rho-dependences of individual Z values in a mixture
//    are not considered, the corresponding inputs (AYLR, AYLT) are
//    excluded from MELANGE8 (and EOSFI7 changed to EOSFI8 accordingly).
//  ELECT7 upgraded to ELECT9 (high-degeneracy behaviour is improved)
////   P O S T - P U B L I C A T I O N    (2 0 1 0 +)   IMPROVEMENTS :
//  ELECT9 upgraded (smooth match of two fits at chi >> 1)
//  BLIN8 replaced by BLIN9 - smooth fit interfaces at chi=0.6 and 14.
//  MELANGE8 replaced by MELANGE9 - slightly modified input/output
// 08.08.11 - corrected mistake (unlikely to have an effect) in CHEMFIT7
// 16.11.11 - ELECT9 upgraded to ELECT11 (additional output)
// 20.04.12 - FHARM8 and HLfit8 upgraded to FHARM12 and HLfit12:
//   output of HLfit12 does not include zero-point vibr., but provides U1
// 22.12.12 - MELANGE9 now includes a correction to the linear mixing
//   rule (LMR) for the Madelung energy in the random bcc multi-ion
//   lattice.
// 14.05.13 - an accidental error in programming the newly introduced
//   correction to the LMR is fixed.
// 20.05.13 - calculation of the Wigner-Kirkwood quantum diffraction term
//   for the liquid plasma is moved from EOSFI8 into MELANGE9.
// 10.12.14 - slight cleaning of the text (no effect on the results)
// 28.05.15 - an accidental error in Wigner-Kirkwood entropy correction
//   is fixed (it was in the line "Stot=Stot+FWK*DENSI" since 20.05.13)
// 29.08.15 - eliminated underflow of exp(-THETA) in CHEMFIT7
// 10.08.16 - modified criteria to avoid accuracy loss (round-off errors)
// 07.02.17 - included possibility to switch off the WK (Wigner) terms
// 27.05.17 - safeguard against Zion < 1 is added in FSCRsol8;
//   safeguard against huge (-CHI) values is added in ELECT11.
// 27.01.19 - safeguard against X1=0 in CORMIX.
// 18.04.20 - corrected Wigner-Kirkwood term for heat capacity.
// 04.03.21 - corrected SUBFERMJ: defined parameter EPS (was undefined).
// 09.06.22 - added LIQUBC and ANHBC in EOSFI22 and removed quantum melting.
// 26.11.26 - corrected the liquid screening density derivative.

const std::string eos_name = "pc";
constexpr bool EOS_NEEDS_INVERSION{true};

// Density limits from the reference MELANGE implementation.
constexpr amrex::Real pc_min_density = 1.e-19_rt;
constexpr amrex::Real pc_max_density = 1.e15_rt;

// Inverse Fermi integral with q=1/2
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void ferinv7 (amrex::Real F, amrex::Real& X)
{
    // Version 24.05.07
    // X_q(f)=F^{-1}_q(f) : H.M.Antia 93 ApJS 84, 101
    // Input: F
    // Output: X = X_q
    // Relative error:
    //        for X:    4.2e-9

    const amrex::Real A[6] = { 1.999266880833e4_rt,  5.702479099336e3_rt,  6.610132843877e2_rt,
                        3.818838129486e1_rt,  1.0_rt,               0.0_rt};
    const amrex::Real B[7] = { 1.771804140488e4_rt, -2.014785161019e3_rt,  9.130355392717e1_rt,
                       -1.670718177489e0_rt,  0.0_rt,               0.0_rt,
                        0.0_rt};
    const amrex::Real C[7] = {-1.277060388085e-2_rt,  7.187946804945e-2_rt, -4.262314235106e-1_rt,
                        4.997559426872e-1_rt, -1.285579118012e0_rt, -3.930805454272e-1_rt,
                        1.0_rt};
    const amrex::Real D[7] = {-9.745794806288e-3_rt,  5.485432756838e-2_rt, -3.29946624326e-1_rt,
                        4.077841975923e-1_rt, -1.145531476975e0_rt,  -6.067091689181e-2_rt,
                        0.0_rt};
    const int LA = 4;
    const int LB = 3;
    const int LD = 5;

    const int N = 1;

    if (F <= 0.0_rt) {
        printf("ferinv7: Non-positive argument\n");
        exit(1);
    }
    if (F < 4.0_rt) {
        amrex::Real T = F;
        amrex::Real UP = 0.0_rt;
        amrex::Real DOWN = 0.0_rt;
        for (int i = LA; i >= 0; --i) {
            UP = UP * T + A[i];
        }
        for (int i = LB; i >= 0; --i) {
            DOWN = DOWN * T + B[i];
        }
        X = std::log(T * UP / DOWN);
    }
    else {
        amrex::Real P = -1.0_rt / (0.5_rt + (amrex::Real) N); // = -1/(1+\nu) = power index
        amrex::Real T = std::pow(F, P); // t  - argument of the rational fraction
        amrex::Real UP = 0.0_rt;
        amrex::Real DOWN = 0.0_rt;
        for (int i = 6; i >= 0; --i) {
            UP = UP * T + C[i];
        }
        for (int i = LD; i >= 0; --i) {
            DOWN = DOWN * T + D[i];
        }
        amrex::Real R = UP / DOWN;
        X = R / T;
    }
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void chemfit (amrex::Real DENS, amrex::Real TEMP, amrex::Real& CHI)
{
    // Version 29.08.15
    // Fit to the chemical potential of free electron gas described in:
    //     G.Chabrier & A.Y.Potekhin, Phys.Rev.E 58, 4941 (1998)
    // Stems from CHEMFIT v.10.10.96. The main difference - derivatives.
    // Input:  DENS - electron density [a.u.=6.7483346e24 cm^{-3}],
    // TEMP - temperature [a.u.=2Ryd=3.1577e5 K]
    // Output: CHI = CMU1 / TEMR, where CMU1 = \mu-1 - chem.pot.w/o rest-energy

    const amrex::Real C13 = 1.0_rt / 3.0_rt;
    const amrex::Real PARA = 1.612_rt;
    const amrex::Real PARB = 6.192_rt;
    const amrex::Real PARC = 0.0944_rt;
    const amrex::Real PARF = 5.535_rt;
    const amrex::Real PARG = 0.698_rt;
    const amrex::Real XEPST = 228.0_rt; // the largest argument of e^{-X}

    amrex::Real DENR = DENS / 2.5733806e6_rt; // n_e in rel.un.=\lambda_{Compton}^{-3}
    amrex::Real TEMR = TEMP / 1.8778865e4_rt; // T in rel.un.=(mc^2/k)=5.93e9 K

    amrex::Real PF0 = std::pow(29.6088132_rt * DENR, C13); // Classical Fermi momentum
    amrex::Real TF;
    if (PF0 > 1.e-4_rt) {
        TF = std::sqrt(1.0_rt + PF0 * PF0) - 1.0_rt; // Fermi temperature
    }
    else {
        TF = 0.5_rt * PF0 * PF0;
    }

    amrex::Real THETA = TEMR / TF;
    amrex::Real THETA32 = THETA * std::sqrt(THETA);
    amrex::Real Q2 = 12.0_rt + 8.0_rt / THETA32;
    amrex::Real T1 = 0.0_rt;
    if (THETA < XEPST) {
        T1 = std::exp(-THETA);
    }
    amrex::Real U3 = T1 * T1 + PARA;
    amrex::Real THETAC = std::pow(THETA, PARC);
    amrex::Real THETAG = std::pow(THETA, PARG);
    amrex::Real D3 = PARB * THETAC * T1 * T1 + PARF * THETAG;
    amrex::Real Q3 = 1.365568127_rt - U3 / D3; // 1.365...=2/\pi^{1/3}
    amrex::Real Q1;
    if (THETA > 1.e-5_rt) {
        Q1 = 1.5_rt * T1 / (1.0_rt - T1);
    }
    else {
        Q1 = 1.5 / THETA;
    }
    amrex::Real SQT = std::sqrt(TEMR);
    amrex::Real G = (1.0_rt + Q2 * TEMR * Q3 + Q1 * SQT) * TEMR;
    amrex::Real H = (1.0_rt + 0.5 * TEMR / THETA) * (1.0_rt + Q2 * TEMR);
    amrex::Real CT = 1.0_rt + G / H;
    amrex::Real F = 2.0_rt * C13 / THETA32;
    amrex::Real X;
    ferinv7(F, X);
    CHI = X                      // Non-relativistic result
        - 1.5_rt * std::log(CT); // Relativistic fit
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void blin9a (amrex::Real TEMP, amrex::Real CHI,
             amrex::Real& W0, amrex::Real& W0DX, amrex::Real& W0DT, amrex::Real& W0DXX,
             amrex::Real& W0DTT, amrex::Real& W0DXT,
             amrex::Real& W1, amrex::Real& W1DX, amrex::Real& W1DT, amrex::Real& W1DXX,
             amrex::Real& W1DTT, amrex::Real& W1DXT,
             amrex::Real& W2, amrex::Real& W2DX, amrex::Real& W2DT, amrex::Real& W2DXX,
             amrex::Real& W2DTT, amrex::Real& W2DXT,
             amrex::Real& W0XXX, amrex::Real& W0XTT, amrex::Real& W0XXT)
{
    // Version 19.01.10
    // First part of blin9: small CHI. Stems from blin9 v.24.12.08
    const amrex::Real AC[3][5] = {{0.37045057_rt,  0.41258437_rt,
                            9.777982e-2_rt, 5.3734153e-3_rt, 3.8746281e-5_rt},  // c_i^0
                           {0.39603109_rt,  0.69468795_rt,
                            0.22322760_rt,  1.5262934e-2_rt, 1.3081939e-4_rt},  // c_i^1
                           {0.76934619_rt,  1.7891437_rt,
                            0.70754974_rt,  5.6755672e-2_rt, 5.5571480e-4_rt}}; // c_i^2

    const amrex::Real AU[3][5] = {{0.43139881_rt,  1.7597537_rt,
                            4.10446540_rt,  7.7467038_rt, 13.457678_rt},  // \chi_i^0
                           {0.81763176_rt,  2.4723339_rt,
                            5.11600610_rt,  9.0441465_rt, 15.049882_rt},  // \chi_i^1
                           {1.25584610_rt,  3.2070406_rt,
                            6.12390820_rt, 10.3161260_rt, 16.597079_rt}}; // \chi_i^2

    const amrex::Real AA[3][5] = {{std::exp(-AU[0][0]), std::exp(-AU[0][1]),
                            std::exp(-AU[0][2]), std::exp(-AU[0][3]), std::exp(-AU[0][4])},  // \chi_i^0
                           {std::exp(-AU[1][0]), std::exp(-AU[1][1]),
                            std::exp(-AU[1][2]), std::exp(-AU[1][3]), std::exp(-AU[1][4])},  // \chi_i^1
                           {std::exp(-AU[2][0]), std::exp(-AU[2][1]),
                            std::exp(-AU[2][2]), std::exp(-AU[2][3]), std::exp(-AU[2][4])}}; // \chi_i^2

    for (int k = 0; k <= 2; ++k) {
        amrex::Real W = 0.0;
        amrex::Real WDX = 0.0;
        amrex::Real WDT = 0.0;
        amrex::Real WDXX = 0.0;
        amrex::Real WDTT = 0.0;
        amrex::Real WDXT = 0.0;
        amrex::Real WDXXX = 0.0;
        amrex::Real WDXTT = 0.0;
        amrex::Real WDXXT = 0.0;
        amrex::Real ECHI = std::exp(-CHI);

        for (int i = 0; i <= 4; ++i) {
            amrex::Real SQ = std::sqrt(1.0_rt + AU[k][i] * TEMP / 2.0_rt);
            amrex::Real DN = AA[k][i] + ECHI; // e^{-\chi_i}+e^{-\chi})

            W = W + AC[k][i] * SQ / DN;
            WDX = WDX + AC[k][i] * SQ / (DN * DN);
            WDT = WDT + AC[k][i] * AU[k][i] / (SQ * DN);
            WDXX = WDXX + AC[k][i] * SQ * (ECHI - AA[k][i]) / (DN * DN * DN);
            WDTT = WDTT - AC[k][i] * AU[k][i] * AU[k][i] / (DN * SQ * SQ * SQ);
            WDXT = WDXT + AC[k][i] * AU[k][i] / (SQ * DN * DN);
            WDXXX = WDXXX + AC[k][i] * SQ *
                    (ECHI * ECHI - 4.0_rt * ECHI * AA[k][i] + AA[k][i] * AA[k][i]) /
                    (DN * DN * DN * DN);
            WDXTT = WDXTT - AC[k][i] * AU[k][i] * AU[k][i] / (DN * DN * SQ * SQ * SQ);
            WDXXT = WDXXT + AC[k][i] * AU[k][i] * (ECHI - AA[k][i]) / (SQ * DN * DN * DN);
        }

        WDX = WDX * ECHI;
        WDT = WDT / 4.0_rt;
        WDXX = WDXX * ECHI;
        WDTT = WDTT / 16.0_rt;
        WDXT = WDXT / 4.0_rt * ECHI;
        WDXXX = WDXXX * ECHI;
        WDXTT = WDXTT * ECHI / 16.0_rt;
        WDXXT = WDXXT / 4.0_rt * ECHI;

        if (k == 0) {
            W0 = W;
            W0DX = WDX;
            W0DT = WDT;
            W0DXX = WDXX;
            W0DTT = WDTT;
            W0DXT = WDXT;
            W0XXX = WDXXX;
            W0XTT = WDXTT;
            W0XXT = WDXXT;
        }
        else if (k == 1) {
            W1 = W;
            W1DX = WDX;
            W1DT = WDT;
            W1DXX = WDXX;
            W1DTT = WDTT;
            W1DXT = WDXT;
        }
        else {
            W2 = W;
            W2DX = WDX;
            W2DT = WDT;
            W2DXX = WDXX;
            W2DTT = WDTT;
            W2DXT = WDXT;
        }
    }
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void blin9b(amrex::Real TEMP, amrex::Real CHI,
            amrex::Real& W0, amrex::Real& W0DX, amrex::Real& W0DT, amrex::Real& W0DXX,
            amrex::Real& W0DTT, amrex::Real& W0DXT,
            amrex::Real& W1, amrex::Real& W1DX, amrex::Real& W1DT, amrex::Real& W1DXX,
            amrex::Real& W1DTT, amrex::Real& W1DXT,
            amrex::Real& W2, amrex::Real& W2DX, amrex::Real& W2DT, amrex::Real& W2DXX,
            amrex::Real& W2DTT, amrex::Real& W2DXT,
            amrex::Real& W0XXX, amrex::Real& W0XTT, amrex::Real& W0XXT)
{
    // Version 19.01.10
    // Small syntax fix 15.03.13
    // Second part of BILN9: intermediate CHI. Stems from BLIN8 v.24.12.08
    const amrex::Real EPS = 1.e-3;

    const amrex::Real AX[5]  = {7.265351e-2_rt,  0.2694608_rt,
                         0.533122_rt,     0.7868801_rt,    0.9569313_rt}; // x_i
    const amrex::Real AXI[5] = {0.26356032_rt,   1.4134031_rt,
                         3.59642580_rt,   7.0858100_rt,   12.640801_rt}; // \xi_i
    const amrex::Real AH[5]  = {3.818735e-2_rt,  0.1256732_rt,
                         0.1986308_rt,    0.1976334_rt,    0.1065420_rt}; // H_i
    const amrex::Real AV[5]  = {0.29505869_rt,   0.32064856_rt,
                         7.3915570e-2_rt, 3.6087389e-3_rt, 2.3369894e-5_rt}; // \bar{V}_i

    if (CHI < EPS) {
        printf("BLIN9b: CHI is too small\n");
        exit(1);
    }

    for (int k = 0; k <= 2; ++k) {
        amrex::Real W = 0.0;
        amrex::Real WDX = 0.0;
        amrex::Real WDT = 0.0;
        amrex::Real WDXX = 0.0;
        amrex::Real WDTT = 0.0;
        amrex::Real WDXT = 0.0;
        amrex::Real WDXXX = 0.0;
        amrex::Real WDXTT = 0.0;
        amrex::Real WDXXT = 0.0;
        amrex::Real SQCHI = std::sqrt(CHI);

        for (int i = 0; i <= 4; ++i) {
            amrex::Real CE = AX[i] - 1.0_rt;
            amrex::Real ECHI = std::exp(CE * CHI);
            amrex::Real DE = 1.0_rt + ECHI;
            amrex::Real D = 1.0_rt + AX[i] * CHI * TEMP / 2.0_rt;
            amrex::Real H = std::pow(CHI, k + 1) * SQCHI * std::sqrt(D) / DE;
            amrex::Real HX = (k + 1.5_rt) / CHI + 0.25_rt * AX[i] * TEMP / D - ECHI * CE / DE;
            amrex::Real HDX = H * HX;
            amrex::Real HXX = (k + 1.5_rt) / (CHI * CHI) + 0.125_rt * (AX[i] * TEMP / D) * (AX[i] * TEMP / D) +
                       ECHI * (CE / DE) * (CE / DE);
            amrex::Real HDXX = HDX * HX - H * HXX;
            amrex::Real HT = 0.25_rt * AX[i] * CHI / D;
            amrex::Real HDT = H * HT;
            amrex::Real HDTT = -H * HT * HT;
            amrex::Real HTX = 1.0_rt / CHI - 0.5_rt * AX[i] * TEMP / D;
            amrex::Real HDXT = HDX * HT + HDT * HTX;
            amrex::Real HDXXT = HDXX * HT + HDX * HT * HTX + HDXT * HTX +
                         HDT * (0.25_rt * (AX[i] * TEMP / D) * (AX[i] * TEMP / D) -
                                1.0_rt / (CHI * CHI));
            amrex::Real HDXTT = HDXT * HT - HDX * 0.125_rt * (AX[i] * CHI / D) * (AX[i] * CHI / D) + HDTT * HTX +
                         HDT * 0.5_rt * AX[i] * (TEMP * 0.5_rt * AX[i] * CHI / (D * D) - 1.0_rt / D);
            amrex::Real HXXX = (2 * k + 3) / (CHI * CHI * CHI) + 0.125_rt * (AX[i] * TEMP / D) * (AX[i] * TEMP / D) *
                        (AX[i] * TEMP / D) - ECHI * (1.0_rt - ECHI) * (CE / DE) * (CE / DE) * (CE / DE);
            amrex::Real HDXXX = HDXX * HX - 2.0_rt * HDX * HXX + H * HXXX;
            amrex::Real XICHI = AXI[i] + CHI;
            amrex::Real DXI = 1.0_rt + XICHI * TEMP / 2.0_rt;
            amrex::Real V = std::pow(XICHI, k) * std::sqrt(XICHI * DXI);
            amrex::Real VX= (k + 0.5_rt) / XICHI + 0.25_rt * TEMP / DXI;
            amrex::Real VDX = V * VX;
            amrex::Real VT = 0.25_rt * XICHI / DXI;
            amrex::Real VDT = V * VT;
            amrex::Real VXX = (k + 0.5_rt) / (XICHI * XICHI) + 0.125_rt * (TEMP / DXI) * (TEMP / DXI);
            amrex::Real VDXX = VDX * VX - V * VXX;
            amrex::Real VDXXX = VDXX * VX - 2.0_rt * VDX * VXX +
                         V * ((2 * k + 1) / (XICHI * XICHI * XICHI) +
                              0.125_rt * (TEMP / DXI) * (TEMP / DXI) * (TEMP / DXI));
            amrex::Real VXXT = (1.0_rt - 0.5_rt * TEMP * XICHI / DXI) / DXI;
            amrex::Real VDTT = -V * VT * VT;
            amrex::Real VXT = 1.0_rt / XICHI - 0.5_rt * TEMP / DXI;
            amrex::Real VDXT = VDT * VXT + VDX * VT;
            amrex::Real VDXXT = VDXT * VX + VDX * 0.25_rt * VXXT - VDT * VXX - V * 0.25_rt * TEMP / DXI * VXXT;
            amrex::Real VDXTT = VDTT * VXT - VDT * 0.5_rt * VXXT + VDXT * VT -
                         VDX * 0.125_rt * (XICHI / DXI) * (XICHI / DXI);
            W = W + AH[i] * std::pow(AX[i], k) * H + AV[i] * V;
            WDX = WDX + AH[i] * std::pow(AX[i], k) * HDX + AV[i] * VDX;
            WDT = WDT + AH[i] * std::pow(AX[i], k) * HDT + AV[i] * VDT;
            WDXX = WDXX + AH[i] * std::pow(AX[i], k) * HDXX + AV[i] * VDXX;
            WDTT = WDTT + AH[i] * std::pow(AX[i], k) * HDTT + AV[i] * VDTT;
            WDXT = WDXT + AH[i] * std::pow(AX[i], k) * HDXT + AV[i] * VDXT;
            WDXXX = WDXXX + AH[i] * std::pow(AX[i], k) * HDXXX + AV[i] * VDXXX;
            WDXTT = WDXTT + AH[i] * std::pow(AX[i], k) * HDXTT + AV[i] * VDXTT;
            WDXXT = WDXXT + AH[i] * std::pow(AX[i], k) * HDXXT + AV[i] * VDXXT;
        }

        if (k == 0) {
            W0 = W;
            W0DX = WDX;
            W0DT = WDT;
            W0DXX = WDXX;
            W0DTT = WDTT;
            W0DXT = WDXT;
            W0XXX = WDXXX;
            W0XTT = WDXTT;
            W0XXT = WDXXT;
        }
        else if (k == 1) {
            W1 = W;
            W1DX = WDX;
            W1DT = WDT;
            W1DXX = WDXX;
            W1DTT = WDTT;
            W1DXT = WDXT;
        }
        else {
            W2 = W;
            W2DX = WDX;
            W2DT = WDT;
            W2DXX = WDXX;
            W2DTT = WDTT;
            W2DXT = WDXT;
        }
    }
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void blin9c (amrex::Real TEMP, amrex::Real CHI,
             amrex::Real& W0, amrex::Real& W0DX, amrex::Real& W0DT, amrex::Real& W0DXX, amrex::Real& W0DTT, amrex::Real& W0DXT,
             amrex::Real& W1, amrex::Real& W1DX, amrex::Real& W1DT, amrex::Real& W1DXX, amrex::Real& W1DTT, amrex::Real& W1DXT,
             amrex::Real& W2, amrex::Real& W2DX, amrex::Real& W2DT, amrex::Real& W2DXX, amrex::Real& W2DTT, amrex::Real& W2DXT,
             amrex::Real& W0XXX, amrex::Real& W0XTT, amrex::Real& W0XXT)
{
    // Version 19.01.10
    // Third part of BILN9: large CHI. Stems from BLIN8 v.24.12.08
    const amrex::Real PI = 3.141592653_rt;
    const amrex::Real PI26 = PI * PI / 6.0;

    amrex::Real AM[3], AMDX[3], AMDT[3], AMDXX[3], AMDTT[3], AMDXT[3];

    if (CHI * TEMP < 0.1_rt) {

        for (int k = 0; k <= 2; ++k) {
            amrex::Real W = 0.0_rt;
            amrex::Real WDX = 0.0_rt;
            amrex::Real WDT = 0.0_rt;
            amrex::Real WDXX = 0.0_rt;
            amrex::Real WDTT = 0.0_rt;
            amrex::Real WDXT = 0.0_rt;
            amrex::Real WDXXX = 0.0_rt;
            amrex::Real WDXTT = 0.0_rt;
            amrex::Real WDXXT = 0.0_rt;

            amrex::Real C;

            for (int j = 0; j <= 4; ++j) { // for nonrel.Fermi integrals from k+1/2 to k+4.5
                amrex::Real CNU = k + j + 0.5_rt; // nonrelativistic Fermi integral index \nu
                amrex::Real CHINU = std::pow(CHI, k + j) * std::sqrt(CHI); // \chi^\nu
                amrex::Real F = CHINU * (CHI / (CNU + 1.0_rt) + PI26 * CNU / CHI + // nonrel.Fermi
                                  0.7_rt * PI26 * PI26 * CNU * (CNU - 1.0_rt) *
                                  (CNU - 2.0_rt) / (CHI * CHI * CHI));
                amrex::Real FDX = CHINU * (1.0_rt + PI26 * CNU * (CNU - 1.0_rt) / (CHI * CHI) +
                                    0.7_rt * PI26 * PI26 * CNU * (CNU - 1.0_rt) * (CNU - 2.0_rt)
                                    * (CNU - 3.0_rt) / (CHI * CHI * CHI * CHI));
                amrex::Real FDXX = CHINU / CHI * CNU *
                            (1.0_rt + PI26 * (CNU - 1.0_rt) *
                             (CNU - 2.0_rt) / (CHI * CHI) +
                             0.7_rt * PI26 * PI26 * (CNU - 1.0_rt) * (CNU - 2.0_rt) *
                             (CNU - 3.0_rt) * (CNU - 4.0_rt) / (CHI * CHI * CHI * CHI));
                amrex::Real FDXXX = CHINU / (CHI * CHI) * CNU * (CNU - 1.0_rt) *
                             (1.0_rt + PI26 * (CNU - 2.0_rt) * (CNU - 3.0_rt) / (CHI * CHI) +
                              0.7_rt * PI26 * PI26 * (CNU - 2.0_rt) * (CNU - 3.0_rt) *
                              (CNU - 4.0_rt) * (CNU - 5.0_rt) / (CHI * CHI * CHI * CHI));

                if (j == 0) {
                    W = F;
                    WDX = FDX;
                    WDXX = FDXX;
                    WDXXX = FDXXX;
                }
                else if (j == 1) {
                    C = 0.25_rt * TEMP;
                    W = W + C * F; // Fermi-Dirac, expressed through Fermi
                    WDX = WDX + C * FDX;
                    WDXX = WDXX + C * FDXX;
                    WDT = F / 4.0_rt;
                    WDXT = FDX / 4.0_rt;
                    WDTT = 0.0_rt;
                    WDXXX = WDXXX + C * FDXXX;
                    WDXXT = FDXX / 4.0_rt;
                    WDXTT = 0.0_rt;
                }
                else {
                    C = -C / j * (2 * j - 3) / 4.0_rt * TEMP;
                    W = W + C * F;
                    WDX = WDX + C * FDX;
                    WDT = WDT + C * j / TEMP * F;
                    WDXX = WDXX + C * FDXX;
                    WDTT = WDTT + C * j * (j - 1) / (TEMP * TEMP) * F;
                    WDXT = WDXT + C * j / TEMP * FDX;
                    WDXXX = WDXXX + C * FDXXX;
                    WDXTT = WDXTT + C * j * (j - 1) / (TEMP * TEMP) * FDX;
                    WDXXT = WDXXT + C * j / TEMP * FDXX;
                }
            }

            if (k == 0) {
                W0 = W;
                W0DX = WDX;
                W0DT = WDT;
                W0DXX = WDXX;
                W0DTT = WDTT;
                W0DXT = WDXT;
                W0XXX = WDXXX;
                W0XTT = WDXTT;
                W0XXT = WDXXT;
            }
            else if (k == 1) {
                W1 = W;
                W1DX = WDX;
                W1DT = WDT;
                W1DXX = WDXX;
                W1DTT = WDTT;
                W1DXT = WDXT;
            }
            else {
                W2 = W;
                W2DX = WDX;
                W2DT = WDT;
                W2DXX = WDXX;
                W2DTT = WDTT;
                W2DXT = WDXT;
            }
        }

    }
    else { // CHI > 14, CHI * TEMP > 0.1: general high-\chi expansion

        amrex::Real D = 1.0_rt + CHI * TEMP / 2.0_rt;
        amrex::Real R = std::sqrt(CHI * D);
        amrex::Real RX = 0.5_rt / CHI + 0.25_rt * TEMP / D;
        amrex::Real RDX = R * RX;
        amrex::Real RDT = 0.25_rt * CHI * CHI / R;
        amrex::Real RXX = -0.5_rt / (CHI * CHI) - 0.125_rt * (TEMP / D) * (TEMP / D);
        amrex::Real RDXX = RDX * RX + R * RXX;
        amrex::Real RDTT = -0.25_rt * RDT * CHI / D;
        amrex::Real RXT = 0.25_rt / D - 0.125_rt * CHI * TEMP / (D * D);
        amrex::Real RDXT = RDT * RX + R * RXT;
        amrex::Real RXXX = 1.0_rt / (CHI * CHI * CHI) + 0.125_rt * (TEMP / D) * (TEMP / D) * (TEMP / D);
        amrex::Real RDXXX = RDXX * RX + 2.0_rt * RDX * RXX + R * RXXX;
        amrex::Real RXTT = -0.25_rt / (D * D) * CHI + 0.125_rt * CHI * CHI * TEMP / (D * D * D);
        amrex::Real RDXTT = RDTT * RX + 2.0_rt * RDT * RXT + R * RXTT;
        amrex::Real RXXT = -RXT * TEMP / D;
        amrex::Real RDXXT = RDXT * RX + RDX * RXT + RDT * RXX + R * RXXT;

        amrex::Real AMDXXX, AMDXTT, AMDXXT;

        for (int k = 0; k <= 2; ++k) {
            amrex::Real DM = k + 0.5_rt + (k + 1.0_rt) * CHI * TEMP / 2.0_rt;
            AM[k] = std::pow(CHI, k) * DM / R;
            amrex::Real FMX1 = 0.5_rt * (k + 1.0_rt) * TEMP / DM;
            amrex::Real FMX2 = 0.25_rt * TEMP / D;
            amrex::Real FMX = (k - 0.5_rt) / CHI + FMX1 - FMX2;
            AMDX[k] = AM[k] * FMX;
            amrex::Real CkM = 0.5_rt * (k + 1.0_rt) / DM;
            amrex::Real FMT1 = CkM * CHI;
            amrex::Real FMT2 = 0.25_rt * CHI / D;
            amrex::Real FMT = FMT1 - FMT2;
            AMDT[k] = AM[k] * FMT;
            amrex::Real FMXX = -(k - 0.5_rt) / (CHI * CHI) - FMX1 * FMX1 + 2.0_rt * FMX2 * FMX2;
            AMDXX[k] = AMDX[k] * FMX + AM[k] * FMXX;
            amrex::Real FMTT = 2.0_rt * FMT2 * FMT2 - FMT1 * FMT1;
            AMDTT[k] = AMDT[k] * FMT + AM[k] * FMTT;
            AMDXT[k] = AMDX[k] * FMT + AM[k] * (CkM * (1.0_rt - CkM * CHI * TEMP) -
                                                0.25_rt / D + 0.125_rt * CHI * TEMP / (D * D));

            if (k == 0) {
                amrex::Real FMXXX = (2 * k - 1) / (CHI * CHI * CHI) + 2.0_rt * FMX1 * FMX1 * FMX1 -
                             8.0_rt * FMX2 * FMX2 * FMX2;
                AMDXXX = AMDXX[k] * FMX + 2.0_rt * AMDX[k] * FMXX + AM[k] * FMXXX;
                amrex::Real FMT1DX = CkM - TEMP * CHI * CkM * CkM;
                amrex::Real FMT2DX = (0.25_rt - CHI * TEMP * 0.125_rt / D) / D;
                amrex::Real FMXT = FMT1DX - FMT2DX;
                amrex::Real FMTTX = 4.0_rt * FMT2 * FMT2DX - 2.0_rt * FMT1 * FMT1DX;
                AMDXTT = AMDXT[k] * FMT + AMDT[k] * FMXT + AMDX[k] * FMTT + AM[k] * FMTTX;
                amrex::Real FMX1DT = CkM - CHI * TEMP * CkM * CkM;
                amrex::Real FMX2DT = 0.25_rt / D * (1.0_rt - 0.5_rt * CHI * TEMP / D);
                amrex::Real FMXXT = 4.0_rt * FMX2 * FMX2DT - 2.0_rt * FMX1 * FMX1DT;
                AMDXXT = AMDXT[k] * FMX + AMDX[k] * FMXT + AMDT[k] * FMXX + AM[k] * FMXXT;
            }
        }

        amrex::Real SQ2T = std::sqrt(2.0_rt * TEMP);
        amrex::Real A = 1.0_rt + CHI * TEMP + SQ2T * R;
        amrex::Real ADX = TEMP + SQ2T * RDX;
        amrex::Real ADT = CHI + R / SQ2T + SQ2T * RDT;
        amrex::Real ADXX = SQ2T * RDXX;
        amrex::Real ADTT = -R / (SQ2T * SQ2T * SQ2T) + 2.0_rt / SQ2T * RDT + SQ2T * RDTT;
        amrex::Real ADXT = 1.0_rt + RDX / SQ2T + SQ2T * RDXT;
        amrex::Real ADXTT = -RDX / (SQ2T * SQ2T * SQ2T) + 2.0_rt / SQ2T * RDXT + SQ2T * RDXTT;
        amrex::Real ADXXT = RDXX / SQ2T + SQ2T * RDXXT;
        amrex::Real XT1 = CHI + 1.0_rt / TEMP;
        amrex::Real Aln = std::log(A);
        amrex::Real FJ0 = 0.5_rt * XT1 * R - Aln / (SQ2T * SQ2T * SQ2T);
        amrex::Real ASQ3 = A * SQ2T * SQ2T * SQ2T;
        amrex::Real ASQ3DX = ADX * SQ2T * SQ2T * SQ2T;
        amrex::Real FJ0DX = 0.5_rt * (R + XT1 * RDX) - ADX / ASQ3;
        amrex::Real FJ0DT = 0.5_rt * (XT1 * RDT - R / (TEMP * TEMP)) - ADT / ASQ3 +
                     0.75_rt / (TEMP * TEMP * SQ2T) * Aln;
        amrex::Real FJ0DXX = RDX + 0.5_rt * XT1 * RDXX + (ADX / A) * (ADX / A) / (SQ2T * SQ2T * SQ2T) - ADXX / ASQ3;
        amrex::Real FJ0DTT = R / (TEMP * TEMP * TEMP) - RDT / (TEMP * TEMP) + 0.5_rt * XT1 * RDTT +
                      3.0_rt / (ASQ3 * TEMP) * ADT +
                      (ADT / A) * (ADT / A) / (SQ2T * SQ2T * SQ2T) - ADTT / ASQ3 -
                      1.875_rt / (TEMP * TEMP * TEMP * SQ2T) * Aln;
        amrex::Real BXT = 1.5_rt / TEMP * ADX + ADX * ADT / A - ADXT;
        amrex::Real BXXT = 1.5_rt / TEMP * ADXX + (ADXX * ADT + ADX * ADXT) / A -
                    (ADX / A) * (ADX / A) * ADT - ADXXT;
        amrex::Real FJ0DXT = 0.5_rt * (RDT - RDX / (TEMP * TEMP) + XT1 * RDXT) + BXT / ASQ3;
        amrex::Real FJ0XXX = RDXX * 1.5_rt + 0.5_rt * XT1 * RDXXX +
                      (2.0_rt * ADX * (ADXX / A - (ADX / A) * (ADX / A)) -
                      SQ2T * RDXXX + ADXX / ASQ3 * ASQ3DX) / ASQ3;
        amrex::Real FJ0XTT = RDX / (TEMP * TEMP * TEMP) - RDXT / (TEMP * TEMP) + 0.5_rt * (RDTT + XT1 * RDXTT) +
                      3.0_rt / TEMP * (ADXT - ADT / ASQ3 * ASQ3DX) / ASQ3 +
                      (2.0_rt * ADT * (ADXT / A - ADT * ADX / (A * A)) -
                       ADXTT + ADTT * ASQ3DX / ASQ3) / ASQ3 - 1.875_rt / (TEMP * TEMP * TEMP * SQ2T) * ADX / A;
        amrex::Real FJ0XXT = 0.5_rt * (RDXT - RDXX / (TEMP * TEMP) + RDXT + XT1 * RDXXT) +
                      (BXXT - BXT * ASQ3DX / ASQ3) / ASQ3;

        W0 = FJ0 + PI26 * AM[0];
        W0DX = FJ0DX + PI26 * AMDX[0];
        W0DT = FJ0DT + PI26 * AMDT[0];
        W0DXX = FJ0DXX + PI26 * AMDXX[0];
        W0DTT = FJ0DTT + PI26 * AMDTT[0];
        W0DXT = FJ0DXT + PI26 * AMDXT[0];
        W0XXX = FJ0XXX + PI26 * AMDXXX;
        W0XTT = FJ0XTT + PI26 * AMDXTT;
        W0XXT = FJ0XXT + PI26 * AMDXXT;

        amrex::Real FJ1 = (R * R * R / 1.5_rt - FJ0) / TEMP;
        amrex::Real FJ1DX = (2.0_rt * R * R * RDX - FJ0DX) / TEMP;
        amrex::Real FJ1DT = (2.0_rt * R * R * RDT - FJ0DT - FJ1) / TEMP;
        amrex::Real FJ1DXX = (4.0_rt * R * RDX * RDX + 2.0_rt * R * R * RDXX - FJ0DXX) / TEMP;
        amrex::Real FJ1DTT = (4.0_rt * R * RDT * RDT + 2.0_rt * R * R * RDTT - FJ0DTT - 2.0_rt * FJ1DT) / TEMP;
        amrex::Real FJ1DXT = (4.0_rt * R * RDX * RDT + 2.0_rt * R * R * RDXT - FJ0DXT - FJ1DX) / TEMP;

        W1 = FJ1 + PI26 * AM[1];
        W1DX = FJ1DX + PI26 * AMDX[1];
        W1DT = FJ1DT + PI26 * AMDT[1];
        W1DXX = FJ1DXX + PI26 * AMDXX[1];
        W1DTT = FJ1DTT + PI26 * AMDTT[1];
        W1DXT = FJ1DXT + PI26 * AMDXT[1];

        amrex::Real FJ2 = (0.5_rt * CHI * R * R * R - 1.25_rt * FJ1) / TEMP;
        amrex::Real FJ2DX = (0.5_rt * R * R * R + 1.5_rt * CHI * R * R * RDX - 1.25_rt * FJ1DX) / TEMP;
        amrex::Real FJ2DT = (1.5_rt * CHI * R * R * RDT - 1.25_rt * FJ1DT - FJ2) / TEMP;
        amrex::Real FJ2DXX = (3.0_rt * R * RDX * (R + CHI * RDX) + 1.5_rt * CHI * R * R * RDXX -
                      1.25_rt * FJ1DXX) / TEMP;
        amrex::Real FJ2DTT = (3.0_rt * CHI * R * (RDT * RDT + 0.5_rt * R * RDTT) -
                      1.25_rt * FJ1DTT - 2.0_rt * FJ2DT) / TEMP;
        amrex::Real FJ2DXT = (1.5_rt * R * RDT * (R + 2.0_rt * CHI * RDX) + 1.5_rt * CHI * R * R * RDXT -
                       1.25_rt * FJ1DXT - FJ2DX) / TEMP;

        W2 = FJ2 + PI26 * AM[2];
        W2DX = FJ2DX + PI26 * AMDX[2];
        W2DT = FJ2DT + PI26 * AMDT[2];
        W2DXX = FJ2DXX + PI26 * AMDXX[2];
        W2DTT = FJ2DTT + PI26 * AMDTT[2];
        W2DXT = FJ2DXT + PI26 * AMDXT[2];
    }

}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void fermi10 (amrex::Real X, amrex::Real XMAX, amrex::Real& FP, amrex::Real& FM)
{
    // Version 20.01.10
    // Fermi distribution function and its 3 derivatives
    // Input: X - argument f(x)
    //        XMAX - max|X| where it is assumed that 0 < f(x) < 1.
    // Output: FP = f(x)
    //         FM = 1-f(x)
    if (X > XMAX) {
        FP = 0.0_rt;
        FM = 1.0_rt;
    }
    else if (X < -XMAX) {
        FP = 1.0_rt;
        FM = 0.0_rt;
    }
    else {
        FP = 1.0 / (std::exp(X) + 1.0_rt);
        FM = 1.0 - FP;
    }
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void blin9 (amrex::Real TEMP, amrex::Real CHI,
            amrex::Real& W0, amrex::Real& W0DX, amrex::Real& W0DT, amrex::Real& W0DXX, amrex::Real& W0DTT, amrex::Real& W0DXT,
            amrex::Real& W1, amrex::Real& W1DX, amrex::Real& W1DT, amrex::Real& W1DXX, amrex::Real& W1DTT, amrex::Real& W1DXT,
            amrex::Real& W2, amrex::Real& W2DX, amrex::Real& W2DT, amrex::Real& W2DXX, amrex::Real& W2DTT, amrex::Real& W2DXT,
            amrex::Real& W0XXX, amrex::Real& W0XTT, amrex::Real& W0XXT)
{
    // Version 21.01.10
    // Stems from BLIN8 v.24.12.08
    // Difference - smooth matching of different CHI ranges
    // Input: TEMP=T/mc^2; CHI=(\mu-mc^2)/T
    // Output: Wk - Fermi-Dirac integral of the order k+1/2
    //         WkDX=dWk/dCHI, WkDT = dWk/dT, WkDXX=d^2 Wk / d CHI^2,
    //         WkDTT=d^2 Wk / d T^2, WkDXT=d^2 Wk /dCHIdT,
    //         W0XXX=d^3 W0 / d CHI^3, W0XTT=d^3 W0 /(d CHI d^2 T),
    //         W0XXT=d^3 W0 /dCHI^2 dT

    const amrex::Real CHI1 = 0.6_rt;
    const amrex::Real CHI2 = 14.0_rt;
    const amrex::Real XMAX = 30.0_rt;
    const amrex::Real DCHI1 = 0.1_rt;
    const amrex::Real DCHI2 = CHI2 - CHI1 - DCHI1;
    const amrex::Real XSCAL1 = XMAX / DCHI1;
    const amrex::Real XSCAL2 = XMAX / DCHI2;

    amrex::Real X1 = (CHI - CHI1) * XSCAL1;
    amrex::Real X2 = (CHI - CHI2) * XSCAL2;

    if (X1 < - XMAX) {

        blin9a(TEMP, CHI,
               W0, W0DX, W0DT, W0DXX, W0DTT, W0DXT,
               W1, W1DX, W1DT, W1DXX, W1DTT, W1DXT,
               W2, W2DX, W2DT, W2DXX, W2DTT, W2DXT,
               W0XXX, W0XTT, W0XXT);

    }
    else if (X2 < XMAX) { // match two fits

        amrex::Real W0a, W0DXa, W0DTa, W0DXXa, W0DTTa, W0DXTa,
             W1a, W1DXa, W1DTa, W1DXXa, W1DTTa, W1DXTa,
             W2a, W2DXa, W2DTa, W2DXXa, W2DTTa, W2DXTa,
             W0XXXa, W0XTTa, W0XXTa;

        amrex::Real W0b, W0DXb, W0DTb, W0DXXb, W0DTTb, W0DXTb,
             W1b, W1DXb, W1DTb, W1DXXb, W1DTTb, W1DXTb,
             W2b, W2DXb, W2DTb, W2DXXb, W2DTTb, W2DXTb,
             W0XXXb, W0XTTb, W0XXTb;

        amrex::Real FP, FM;

        if (X1 < XMAX) { // match fits "a" and "b"

            fermi10(X1, XMAX, FP, FM);
            blin9a(TEMP, CHI,
                   W0a, W0DXa, W0DTa, W0DXXa, W0DTTa, W0DXTa,
                   W1a, W1DXa, W1DTa, W1DXXa, W1DTTa, W1DXTa,
                   W2a, W2DXa, W2DTa, W2DXXa, W2DTTa, W2DXTa,
                   W0XXXa, W0XTTa, W0XXTa);
            blin9b(TEMP, CHI,
                   W0b, W0DXb, W0DTb, W0DXXb, W0DTTb, W0DXTb,
                   W1b, W1DXb, W1DTb, W1DXXb, W1DTTb, W1DXTb,
                   W2b, W2DXb, W2DTb, W2DXXb, W2DTTb, W2DXTb,
                   W0XXXb, W0XTTb, W0XXTb);

        }
        else { // match fits "b" and "c"

            fermi10(X2, XMAX, FP, FM);
            blin9b(TEMP, CHI,
                   W0a, W0DXa, W0DTa, W0DXXa, W0DTTa, W0DXTa,
                   W1a, W1DXa, W1DTa, W1DXXa, W1DTTa, W1DXTa,
                   W2a, W2DXa, W2DTa, W2DXXa, W2DTTa, W2DXTa,
                   W0XXXa, W0XTTa, W0XXTa);
            blin9c(TEMP, CHI,
                   W0b, W0DXb, W0DTb, W0DXXb, W0DTTb, W0DXTb,
                   W1b, W1DXb, W1DTb, W1DXXb, W1DTTb, W1DXTb,
                   W2b, W2DXb, W2DTb, W2DXXb, W2DTTb, W2DXTb,
                   W0XXXb, W0XTTb, W0XXTb);

        }

        W0 = W0a * FP + W0b * FM;
        W0DX = W0DXa * FP + W0DXb * FM;
        W0DT = W0DTa * FP + W0DTb * FM;
        W0DXX = W0DXXa * FP + W0DXXb * FM;
        W0DTT = W0DTTa * FP + W0DTTb * FM;
        W0DXT = W0DXTa * FP + W0DXTb * FM;
        W0XXX = W0XXXa * FP + W0XXXb * FM;
        W0XTT = W0XTTa * FP + W0XTTb * FM;
        W0XXT = W0XXTa * FP + W0XXTb * FM;
        W1 = W1a * FP + W1b * FM;
        W1DX = W1DXa * FP + W1DXb * FM;
        W1DT = W1DTa * FP + W1DTb * FM;
        W1DXX = W1DXXa * FP + W1DXXb * FM;
        W1DTT = W1DTTa * FP + W1DTTb * FM;
        W1DXT = W1DXTa * FP + W1DXTb * FM;
        W2 = W2a * FP + W2b * FM;
        W2DX = W2DXa * FP + W2DXb * FM;
        W2DT = W2DTa * FP + W2DTb * FM;
        W2DXX = W2DXXa * FP + W2DXXb * FM;
        W2DTT = W2DTTa * FP + W2DTTb * FM;
        W2DXT = W2DXTa * FP + W2DXTb * FM;

    }
    else {

        blin9c(TEMP, CHI,
               W0, W0DX, W0DT, W0DXX, W0DTT, W0DXT,
               W1, W1DX, W1DT, W1DXX, W1DTT, W1DXT,
               W2, W2DX, W2DT, W2DXX, W2DTT, W2DXT,
               W0XXX, W0XTT, W0XXT);

    }
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void excor7 (double RS, double GAME,
             double& FXC, double& UXC, double& PXC,
             double& CVXC, double& SXC, double& PDTXC,
             double& PDRXC)
{
    // Version 09.06.07
    // Accuracy-loss cut-off modified on 10.08.16
    // Exchange-correlation contribution for the electron gas
    // Stems from TANAKA1 v.03.03.96. Added derivatives.
    // Input: RS - electron density parameter =electron-sphere radius in a.u.
    //        GAME - electron Coulomb coupling parameter
    // Output: FXC - excess free energy of e-liquid per kT per one electron
    //               according to Tanaka & Ichimaru 85-87 and Ichimaru 93
    //         UXC - internal energy contr.[per 1 electron, kT]
    //         PXC - pressure contribution divided by (n_e kT)
    //         CVXC - heat capacity divided by N_e k
    //         SXC - entropy divided by N_e k
    //         PDTXC,PDRXC = PXC + d PXC / d ln(T,\rho)
    const amrex::Real EPS = 1.e-8_rt; // 10.08.16

    amrex::Real THETA = 0.543_rt * RS / GAME; // non-relativistic degeneracy parameter
    amrex::Real SQTH = std::sqrt(THETA);
    amrex::Real THETA2 = THETA * THETA;
    amrex::Real THETA3 = THETA2 * THETA;
    amrex::Real THETA4 = THETA3 * THETA;

    amrex::Real T1, T1DH, T1DHH, T2, T2DH, T2DHH;

    if (THETA > .005_rt) {
        amrex::Real CHT1 = std::cosh(1.0_rt / THETA);
        amrex::Real SHT1 = std::sinh(1.0_rt / THETA);
        amrex::Real CHT2 = std::cosh(1.0_rt / SQTH);
        amrex::Real SHT2 = std::sinh(1.0_rt / SQTH);
        T1 = SHT1 / CHT1; // tanh(1.0_rt / THETA)
        T2 = SHT2 / CHT2; // tanh(1.0_rt / sqrt(THETA))
        T1DH = -1.0_rt / ((THETA * CHT1) * (THETA * CHT1)); // d T1 / d\theta
        T1DHH = 2.0_rt / ((THETA * CHT1) * (THETA * CHT1) * (THETA * CHT1)) *
                (CHT1 - SHT1 / THETA);
        T2DH =  -0.5_rt * SQTH / ((THETA * CHT2) * (THETA * CHT2));
        T2DHH = (0.75_rt * SQTH * CHT2 - 0.5_rt * SHT2) /
                ((THETA * CHT2) * (THETA * CHT2) * (THETA * CHT2));
    }
    else {
        T1 = 1.0_rt;
        T2 = 1.0_rt;
        T1DH = 0.0_rt;
        T2DH = 0.0_rt;
        T1DHH = 0.0_rt;
        T2DHH = 0.0_rt;
    }

    amrex::Real A0 = 0.75_rt + 3.04363_rt * THETA2 - 0.09227_rt * THETA3 + 1.7035_rt * THETA4;
    amrex::Real A0DH = 6.08726_rt * THETA - 0.27681_rt * THETA2 + 6.814_rt * THETA3;
    amrex::Real A0DHH = 6.08726_rt - 0.55362_rt * THETA + 20.442_rt * THETA2;
    amrex::Real A1 = 1.0_rt + 8.31051_rt * THETA2 + 5.1105_rt * THETA4;
    amrex::Real A1DH = 16.62102_rt * THETA + 20.442_rt * THETA3;
    amrex::Real A1DHH = 16.62102_rt + 61.326_rt * THETA2;
    amrex::Real A = 0.610887_rt * A0 / A1 * T1; // HF fit of Perrot and Dharma - wardana
    amrex::Real AH = A0DH / A0 - A1DH / A1 + T1DH / T1;
    amrex::Real ADH = A * AH;
    amrex::Real ADHH = ADH * AH + A * (A0DHH / A0 - (A0DH / A0) * (A0DH / A0) -
                                A1DHH / A1 + (A1DH / A1) * (A1DH / A1) +
                                T1DHH / T1 - (T1DH / T1) * (T1DH / T1));
    amrex::Real B0 = 0.341308_rt + 12.070873_rt * THETA2 + 1.148889_rt * THETA4;
    amrex::Real B0DH = 24.141746_rt * THETA + 4.595556_rt * THETA3;
    amrex::Real B0DHH = 24.141746_rt + 13.786668_rt * THETA2;
    amrex::Real B1 = 1.0_rt + 10.495346_rt * THETA2 + 1.326623 * THETA4;
    amrex::Real B1DH = 20.990692_rt * THETA + 5.306492 * THETA3;
    amrex::Real B1DHH = 20.990692_rt + 15.919476_rt * THETA2;
    amrex::Real B = SQTH * T2 * B0 / B1;
    amrex::Real BH = 0.5_rt / THETA + T2DH / T2 + B0DH / B0 - B1DH / B1;
    amrex::Real BDH = B * BH;
    amrex::Real BDHH = BDH * BH + B * (-0.5_rt / THETA2 + T2DHH / T2 - (T2DH / T2) * (T2DH / T2) +
                                B0DHH / B0 - (B0DH / B0) * (B0DH / B0) - B1DHH / B1 +
                                (B1DH / B1) * (B1DH / B1));
    amrex::Real D0 = 0.614925_rt + 16.996055_rt * THETA2 + 1.489056_rt * THETA4;
    amrex::Real D0DH = 33.99211_rt * THETA + 5.956224_rt * THETA3;
    amrex::Real D0DHH = 33.99211_rt + 17.868672_rt * THETA2;
    amrex::Real D1 = 1.0_rt + 10.10935_rt * THETA2 + 1.22184_rt * THETA4;
    amrex::Real D1DH = 20.2187_rt * THETA + 4.88736_rt * THETA3;
    amrex::Real D1DHH = 20.2187_rt + 14.66208_rt * THETA2;
    amrex::Real D = SQTH * T2 * D0 / D1;
    amrex::Real DH = 0.5_rt / THETA + T2DH / T2 + D0DH / D0 - D1DH / D1;
    amrex::Real DDH = D * DH;
    amrex::Real DDHH = DDH * DH + D * (-0.5_rt / THETA2 + T2DHH / T2 - (T2DH / T2) * (T2DH / T2) +
                                D0DHH / D0 - (D0DH / D0) * (D0DH / D0) - D1DHH / D1 +
                                (D1DH / D1) * (D1DH / D1));
    amrex::Real E0 = 0.539409_rt + 2.522206_rt * THETA2 + 0.178484_rt * THETA4;
    amrex::Real E0DH = 5.044412_rt * THETA + 0.713936_rt * THETA3;
    amrex::Real E0DHH = 5.044412_rt + 2.141808_rt * THETA2;
    amrex::Real E1 = 1.0_rt + 2.555501_rt * THETA2 + 0.146319_rt * THETA4;
    amrex::Real E1DH = 5.111002_rt * THETA + 0.585276_rt * THETA3;
    amrex::Real E1DHH = 5.111002_rt + 1.755828_rt * THETA2;
    amrex::Real E = THETA * T1 * E0 / E1;
    amrex::Real EH = 1.0_rt / THETA + T1DH / T1 + E0DH / E0 - E1DH / E1;
    amrex::Real EDH = E * EH;
    amrex::Real EDHH = EDH * EH + E * (T1DHH / T1 - (T1DH / T1) * (T1DH / T1) + E0DHH / E0 -
                                (E0DH / E0) * (E0DH / E0) -
                                E1DHH / E1 + (E1DH / E1) * (E1DH / E1) - 1.0_rt / THETA2);
    amrex::Real EXP1TH = std::exp(-1.0_rt / THETA);
    amrex::Real C = (0.872496_rt + 0.025248_rt * EXP1TH) * E;
    amrex::Real CDH = 0.025248_rt * EXP1TH / THETA2 * E + C * EDH / E;
    amrex::Real CDHH = 0.025248_rt * EXP1TH / THETA2 * (EDH + (1.0_rt - 2.0_rt * THETA) / THETA2 * E) +
                CDH * EDH / E + C * EDHH / E - C * (EDH / E) * (EDH / E);
    amrex::Real DISCR = std::sqrt(4.0_rt * E - D * D);
    amrex::Real DIDH = 0.5_rt / DISCR * (4.0_rt * EDH - 2.0_rt * D * DDH);
    amrex::Real DIDHH = (-amrex::Math::powi<2>((2.0_rt * EDH - D * DDH) / DISCR) + 2.0_rt * EDHH -
                  DDH * DDH - D * DDHH) / DISCR;
    amrex::Real S1 = -C / E * GAME;
    amrex::Real S1H = CDH / C - EDH / E;
    amrex::Real S1DH = S1 * S1H;
    amrex::Real S1DHH = S1DH * S1H + S1 * (CDHH / C - (CDH / C) * (CDH / C) -
                                    EDHH / E + (EDH / E) * (EDH / E));
    amrex::Real S1DG = -C / E; // = > S1DGG = 0
    amrex::Real S1DHG = S1DG * (CDH / C - EDH / E);
    amrex::Real B2 = B - C * D / E;
    amrex::Real B2DH = BDH - (CDH * D + C * DDH) / E + C * D * EDH / (E * E);
    amrex::Real B2DHH = BDHH - (CDHH * D + 2.0_rt * CDH * DDH + C * DDHH) / E +
                 (2.0_rt * (CDH * D + C * DDH - C * D * EDH / E) * EDH +
                  C * D * EDHH) / (E * E);
    amrex::Real SQGE = std::sqrt(GAME);
    amrex::Real S2 = -2.0_rt / E * B2 * SQGE;
    amrex::Real S2H = B2DH / B2 - EDH / E;
    amrex::Real S2DH = S2 * S2H;
    amrex::Real S2DHH = S2DH * S2H + S2 * (B2DHH / B2 - (B2DH / B2) * (B2DH / B2) -
                                    EDHH / E + (EDH / E) * (EDH / E));
    amrex::Real S2DG = 0.5_rt * S2 / GAME;
    amrex::Real S2DGG = -0.5_rt * S2DG / GAME;
    amrex::Real S2DHG = 0.5_rt * S2DH / GAME;
    amrex::Real R3 = E * GAME + D * SQGE + 1.0_rt;
    amrex::Real R3DH = EDH * GAME + DDH * SQGE;
    amrex::Real R3DHH = EDHH * GAME + DDHH * SQGE;
    amrex::Real R3DG = E + 0.5_rt * D / SQGE;
    amrex::Real R3DGG = -0.25_rt * D / (GAME * SQGE);
    amrex::Real R3DHG = EDH + 0.5_rt * DDH / SQGE;
    amrex::Real B3 = A - C / E;
    amrex::Real B3DH = ADH - CDH / E + C * EDH / (E * E);
    amrex::Real B3DHH = ADHH - CDHH / E + (2.0_rt * CDH * EDH + C * EDHH) / (E * E) -
                 2.0_rt * C * EDH * EDH / (E * E * E);
    amrex::Real C3 = (D / E * B2 - B3) / E; // = D * B2 / (E * E) - B3 / E;
    amrex::Real C3DH = (DDH * B2 + D * B2DH + B3 * EDH) / (E * E) -
                2.0_rt * D * B2 * EDH / (E * E * E) - B3DH / E;
    amrex::Real C3DHH = (-B3DHH +
                  (DDHH * B2 + 2.0_rt * DDH * B2DH + D * B2DHH +
                   B3DH * EDH + B3 * EDHH + B3DH * EDH) / E -
                  2.0_rt * ((DDH * B2 + D * B2DH + B3 * EDH + DDH * B2 + D * B2DH) * EDH +
                            D * B2 * EDHH) / (E * E) +
                  6.0_rt * D * B2 * EDH * EDH / (E * E * E)) / E;
    amrex::Real S3 = C3 * std::log(R3);
    amrex::Real S3DH = S3 * C3DH / C3 + C3 * R3DH / R3;
    amrex::Real S3DHH = (S3DH * C3DH + S3 * C3DHH) / C3 - S3 * (C3DH / C3) * (C3DH / C3) +
                 (C3DH * R3DH + C3 * R3DHH) / R3 - C3 * (R3DH / R3) * (R3DH / R3);
    amrex::Real S3DG = C3 * R3DG / R3;
    amrex::Real S3DGG = C3 * (R3DGG / R3 - (R3DG / R3) * (R3DG / R3));
    amrex::Real S3DHG = (C3DH * R3DG + C3 * R3DHG) / R3 - C3 * R3DG * R3DH / (R3 * R3);
    amrex::Real B4 = 2.0_rt - D * D / E;
    amrex::Real B4DH = EDH * (D / E) * (D / E) - 2.0_rt * D * DDH / E;
    amrex::Real B4DHH = EDHH * (D / E) * (D / E) + 2.0_rt * EDH * (D / E) * (D / E) * (DDH / D - EDH / E) -
                 2.0_rt * (DDH * DDH + D * DDHH) / E + 2.0_rt * D * DDH * EDH / (E * E);
    amrex::Real C4 = 2.0_rt * E * SQGE + D;
    amrex::Real C4DH = 2.0_rt * EDH * SQGE + DDH;
    amrex::Real C4DHH = 2.0_rt * EDHH * SQGE + DDHH;
    amrex::Real C4DG = E / SQGE;
    amrex::Real C4DGG = -0.5_rt * E / (GAME * SQGE);
    amrex::Real C4DHG = EDH / SQGE;
    amrex::Real S4A = 2.0_rt / E / DISCR;
    amrex::Real S4AH = EDH / E + DIDH / DISCR;
    amrex::Real S4ADH = -S4A * S4AH;
    amrex::Real S4ADHH = -S4ADH * S4AH -
                   S4A * (EDHH / E - (EDH / E) * (EDH / E) + DIDHH / DISCR -
                          (DIDH / DISCR) * (DIDH / DISCR));
    amrex::Real S4B = D * B3 + B4 * B2;
    amrex::Real S4BDH = DDH * B3 + D * B3DH + B4DH * B2 + B4 * B2DH;
    amrex::Real S4BDHH = DDHH * B3 + 2.0_rt * DDH * B3DH + D * B3DHH + B4DHH * B2 +
                  2.0_rt * B4DH * B2DH + B4 * B2DHH;
    amrex::Real S4C = std::atan(C4 / DISCR) - std::atan(D / DISCR);
    amrex::Real UP1 = C4DH * DISCR - C4 * DIDH;
    amrex::Real DN1 = DISCR * DISCR + C4 * C4;
    amrex::Real UP2 = DDH * DISCR - D * DIDH;
    amrex::Real DN2 = DISCR * DISCR + D * D;
    amrex::Real S4CDH = UP1 / DN1 - UP2 / DN2;
    amrex::Real S4CDHH = (C4DHH * DISCR - C4 * DIDHH) / DN1 -
                  UP1 * 2.0_rt * (DISCR * DIDH + C4 * C4DH) / (DN1 * DN1) -
                  (DDHH * DISCR - D * DIDHH) / DN2 + UP2 * 2.0_rt *
                  (DISCR * DIDH + D * DDH) / (DN2 * DN2);
    amrex::Real S4CDG = C4DG * DISCR / DN1;
    amrex::Real S4CDGG = C4DGG * DISCR / DN1 - 2.0_rt * C4 * DISCR * (C4DG / DN1) * (C4DG / DN1);
    amrex::Real S4CDHG = (C4DHG * DISCR + C4DG * DIDH -
                   C4DG * DISCR / DN1 * 2.0_rt * (DISCR * DIDH + C4 * C4DH)) / DN1;
    amrex::Real S4 = S4A * S4B * S4C;
    amrex::Real S4DH = S4ADH * S4B * S4C + S4A * S4BDH * S4C + S4A * S4B * S4CDH;
    amrex::Real S4DHH = S4ADHH * S4B * S4C + S4A * S4BDHH * S4C + S4A * S4B * S4CDHH +
                 2.0_rt * (S4ADH * S4BDH * S4C + S4ADH * S4B * S4CDH + S4A * S4BDH * S4CDH);
    amrex::Real S4DG = S4A * S4B * S4CDG;
    amrex::Real S4DGG = S4A * S4B * S4CDGG;
    amrex::Real S4DHG = S4A * S4B * S4CDHG + S4CDG * (S4ADH * S4B + S4A * S4BDH);

    FXC = S1 + S2 + S3 + S4;
    amrex::Real FXCDH = S1DH + S2DH + S3DH + S4DH;
    amrex::Real FXCDG = S1DG + S2DG + S3DG + S4DG;
    amrex::Real FXCDHH = S1DHH + S2DHH + S3DHH + S4DHH;
    amrex::Real FXCDGG = S2DGG + S3DGG + S4DGG;
    amrex::Real FXCDHG = S1DHG + S2DHG + S3DHG + S4DHG;
    PXC = (GAME * FXCDG - 2.0_rt * THETA * FXCDH) / 3.0_rt;
    UXC = GAME * FXCDG - THETA * FXCDH;
    SXC = (GAME * S2DG - S2 + GAME * S3DG - S3 + S4A * S4B * (GAME * S4CDG - S4C)) -
          THETA * FXCDH;
    if (std::abs(SXC) < EPS * std::abs(THETA * FXCDH)) {
        SXC = 0.0_rt; // accuracy loss
    }
    CVXC = 2.0_rt * THETA * (GAME * FXCDHG - FXCDH) - THETA * THETA * FXCDHH - GAME * GAME * FXCDGG;
    if (std::abs(CVXC) < EPS * std::abs(GAME * GAME * FXCDGG)) {
        CVXC = 0.0_rt; // accuracy
    }
    amrex::Real PDLH = THETA * (GAME * FXCDHG - 2.0_rt * FXCDH - 2.0_rt * THETA * FXCDHH) / 3.0_rt;
    amrex::Real PDLG = GAME * (FXCDG + GAME * FXCDGG - 2.0_rt * THETA * FXCDHG) / 3.0_rt;
    PDRXC = PXC + (PDLG - 2.0_rt * PDLH) / 3.0_rt;
    PDTXC = GAME * (THETA * FXCDHG - GAME * FXCDGG / 3.0_rt) -
            THETA * (FXCDH / 0.75_rt + THETA * FXCDHH / 1.5_rt);
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void subfermj (amrex::Real CMU1,
               amrex::Real& CJ00, amrex::Real& CJ10, amrex::Real& CJ20,
               amrex::Real& CJ01, amrex::Real& CJ11, amrex::Real& CJ21,
               amrex::Real& CJ02, amrex::Real& CJ12, amrex::Real& CJ22,
               amrex::Real& CJ03, amrex::Real& CJ13, amrex::Real& CJ23,
               amrex::Real& CJ04, amrex::Real& CJ14, amrex::Real& CJ24, amrex::Real& CJ05)
{
    // Version 17.11.11
    // corrected 04.03.21
    // Supplement to SOMMERF
    const amrex::Real EPS = 1.e-4_rt; // inserted 04.03.21
    if (CMU1 <= 0.0_rt) {
        printf("SUBFERMJ: small CHI\n");
        exit(1);
    }

    amrex::Real CMU = 1.0_rt + CMU1;
    amrex::Real X0 = std::sqrt(CMU1 * (2.0_rt + CMU1));
    amrex::Real X3 = X0 * X0 * X0;
    amrex::Real X5 = X3 * X0 * X0;
    amrex::Real X7 = X5 * X0 * X0;
    if (X0 < EPS) {
        CJ00 = X3 / 3.0_rt;
        CJ10 = 0.1_rt * X5;
        CJ20 = X7 / 28.0_rt;
    }
    else {
        amrex::Real CL = std::log(X0 + CMU);
        CJ00 = 0.5_rt * (X0 * CMU - CL); // J_{1/2}^0
        CJ10 = X3 / 3.0_rt - CJ00; // J_{3/2}^0
        CJ20 = (0.75_rt * CMU - 2.0_rt) / 3.0_rt * X3 + 1.25_rt * CJ00; // J_{5/2}^0
    }

    CJ01 = X0; // J_{1/2}^1
    CJ11 = CJ01 * CMU1; // J_{3/2}^1
    CJ21 = CJ11 * CMU1; // J_{5/2}^1
    CJ02 = CMU / X0; // J_{1/2}^2
    CJ12 = CMU1 / X0 * (3.0_rt + 2.0_rt * CMU1); // J_{3/2}^2
    CJ22 = CMU1 * CMU1 / X0 * (5.0_rt + 3.0_rt * CMU1); // J_{5/2}^2
    CJ03 = -1.0_rt / X3; // J_{1/2}^3
    CJ13 = CMU1 / X3 * (2.0_rt * CMU1 * CMU1 + 6.0_rt * CMU1 + 3.0_rt);
    CJ23 = CMU1 * CMU1 / X3 * (6.0_rt * CMU1 * CMU1 + 2.0e1_rt * CMU1 + 1.5e1_rt);
    CJ04 = 3.0_rt * CMU / X5;
    CJ14 = -3.0_rt * CMU1 / X5;
    CJ24 = CMU1 * CMU1 / X5 * (6.0_rt * CMU1 * CMU1 * CMU1 + 3.0e1_rt * CMU1 * CMU1 +
                               45.0_rt * CMU1 + 15.0_rt);
    CJ05 = (-12.0_rt * CMU1 * CMU1 - 24.0_rt * CMU1 - 15.0_rt) / (X7);
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void sommerf (amrex::Real TEMR, amrex::Real CHI,
              amrex::Real& W0, amrex::Real& W0DX, amrex::Real& W0DT, amrex::Real& W0DXX, amrex::Real& W0DTT, amrex::Real& W0DXT,
              amrex::Real& W1, amrex::Real& W1DX, amrex::Real& W1DT, amrex::Real& W1DXX, amrex::Real& W1DTT, amrex::Real& W1DXT,
              amrex::Real& W2, amrex::Real& W2DX, amrex::Real& W2DT, amrex::Real& W2DXX, amrex::Real& W2DTT, amrex::Real& W2DXT,
              amrex::Real& W0XXX, amrex::Real& W0XTT, amrex::Real& W0XXT)
{
    // Version 17.11.11
    // Sommerfeld expansion for the Fermi-Dirac integrals
    // Input: TEMR=T/mc^2; CHI=(\mu-mc^2)/T
    // Output: Wk - Fermi-Dirac integral of the order k+1/2
    //         WkDX=dWk/dCHI, WkDT = dWk/dT, WkDXX=d^2 Wk / d CHI^2,
    //         WkDTT=d^2 Wk / d T^2, WkDXT=d^2 Wk /dCHIdT,
    //         W0XXX=d^3 W0 / d CHI^3, W0XTT=d^3 W0 /(d CHI d^2 T),
    //         W0XXT=d^3 W0 /dCHI^2 dT
    // [Draft source: yellow book pages 124-127]

    const amrex::Real PI = 3.141592653_rt;

    if (CHI < 0.5_rt) {
        printf("SOMMERF: non-degenerate (small CHI)\n");
        exit(1);
    }

    if (TEMR <= 0.0_rt) {
        printf("SOMMERF: T < 0\n");
        exit(1);
    }

    amrex::Real CMU1 = CHI * TEMR; // chemical potential in rel.units

    amrex::Real CJ00, CJ10, CJ20;
    amrex::Real CJ01, CJ11, CJ21;
    amrex::Real CJ02, CJ12, CJ22;
    amrex::Real CJ03, CJ13, CJ23;
    amrex::Real CJ04, CJ14, CJ24;
    amrex::Real CJ05;

    subfermj(CMU1,
             CJ00, CJ10, CJ20,
             CJ01, CJ11, CJ21,
             CJ02, CJ12, CJ22,
             CJ03, CJ13, CJ23,
             CJ04, CJ14, CJ24, CJ05);

    amrex::Real PIT26 = (PI * TEMR)*(PI * TEMR) / 6.0_rt;
    amrex::Real CN0 = std::sqrt(0.5_rt / TEMR) / TEMR;
    amrex::Real CN1 = CN0 / TEMR;
    amrex::Real CN2 = CN1 / TEMR;
    W0 = CN0 * (CJ00 + PIT26 * CJ02); // + CN0 * PITAU4 * CJ04
    W1 = CN1 * (CJ10 + PIT26 * CJ12); // + CN1 * PITAU4 * CJ14
    W2 = CN2 * (CJ20 + PIT26 * CJ22); // + CN2 * PITAU4 * CJ24
    W0DX = CN0 * TEMR * (CJ01 + PIT26 * CJ03); //  + CN0 * PITAU4 * CJ05
    W1DX = CN0 * (CJ11 + PIT26 * CJ13);
    W2DX = CN1 * (CJ21 + PIT26 * CJ23);
    W0DT = CN1 * (CMU1 * CJ01 - 1.5_rt * CJ00 + PIT26 * (CMU1 * CJ03 + 0.5_rt * CJ02));
    W1DT = CN2 * (CMU1 * CJ11 - 2.5_rt * CJ10 + PIT26 * (CMU1 * CJ13 - 0.5_rt * CJ12));
    W2DT = CN2 / TEMR * (CMU1 * CJ21 - 3.5_rt * CJ20 + PIT26 * (CMU1 * CJ23 - 1.5_rt * CJ22));
    W0DXX = CN0 * TEMR * TEMR * (CJ02 + PIT26 * CJ04);
    W1DXX = CN0 * TEMR * (CJ12 + PIT26 * CJ14);
    W2DXX = CN0 * (CJ22 + PIT26 * CJ24);
    W0DXT = CN0 * (CMU1 * CJ02 - 0.5_rt * CJ01 + PIT26 * (CMU1 * CJ04 + 1.5_rt * CJ03));
    W1DXT = CN1 * (CMU1 * CJ12 - 1.5_rt * CJ11 + PIT26 * (CMU1 * CJ14 + 0.5_rt * CJ13));
    W2DXT = CN2 * (CMU1 * CJ22 - 2.5_rt * CJ21 + PIT26 * (CMU1 * CJ24 - 0.5_rt * CJ23));
    W0DTT = CN2 * (3.75_rt * CJ00 - 3.0_rt * CMU1 * CJ01 + CMU1 * CMU1 * CJ02 +
                   PIT26 * (-0.25_rt * CJ02 + CMU1 * CJ03 + CMU1 * CMU1 * CJ04));
    W1DTT = CN2 / TEMR * (8.75_rt * CJ10 - 5.0_rt * CMU1 * CJ11 + CMU1 * CMU1 * CJ12 +
                          PIT26 * (0.75_rt * CJ12 - CMU1 * CJ13 + CMU1 * CMU1 * CJ14));
    W2DTT = CN2 / (TEMR * TEMR) * (15.75_rt * CJ20 - 7.0_rt * CMU1 * CJ21 + CMU1 * CMU1 * CJ22 +
                                 PIT26 * (3.75_rt * CJ22 - 3.0_rt * CMU1 * CJ23 + CMU1 * CMU1 * CJ24));
    W0XXX = CN0 * TEMR * TEMR * TEMR * (CJ03 + PIT26 * CJ05);
    W0XXT = CN0 * TEMR * (CMU1 * CJ03 + 0.5_rt * CJ02 + PIT26 * (CMU1 * CJ05 + 2.5_rt * CJ04));
    W0XTT = CN1 * (0.75_rt * CJ01 - CMU1 * CJ02 + CMU1 * CMU1 * CJ03 +
                   PIT26 * (0.75_rt * CJ03 + 3.0_rt * CMU1 * CJ04 + CMU1 * CMU1 * CJ05));
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void elect11b(amrex::Real TEMP, amrex::Real CHI,
              amrex::Real& DENS, amrex::Real& FEid, amrex::Real& PEid, amrex::Real& UEid,
              amrex::Real& SEid, amrex::Real& CVE, amrex::Real& CHITE, amrex::Real& CHIRE,
              amrex::Real& DlnDH, amrex::Real& DlnDT, amrex::Real& DlnDHH,
              amrex::Real& DlnDTT, amrex::Real& DlnDHT)
{
    // Version 17.11.11
    // Stems from ELECT9b v.19.01.10, Diff. - additional output.
    // Sommerfeld expansion at very large CHI.

    const amrex::Real BOHR = 137.036_rt;
    const amrex::Real PI = 3.141592653_rt;
    const amrex::Real PI2 = PI * PI;
    const amrex::Real BOHR2 = BOHR * BOHR;
    const amrex::Real BOHR3 = BOHR2 * BOHR; // cleaned 15/6

    amrex::Real TEMR = TEMP / BOHR2; // T in rel.units ( = T/mc^2)
    amrex::Real EF = CHI * TEMR; // Fermi energy in mc^2 - zeroth aprox.  =  CMU1
    amrex::Real DeltaEF = PI2 * TEMR * TEMR / 6.0_rt * (1.0_rt + 2.0_rt * EF * (2.0_rt + EF)) /
                   (EF * (1.0_rt + EF) * (2.0_rt + EF)); // corr. [p.125, equiv.Eq.(6) of PC'10]
    EF = EF + DeltaEF; // corrected Fermi energy (14.02.09)
    amrex::Real G = 1.0_rt + EF; // electron Lorentz-factor

    amrex::Real PF, F, DF, P, DP;

    if (EF > 1.e-5_rt) { // relativistic expansion (Yak.&Shal.'89)
        PF = std::sqrt(G * G - 1.0_rt); // Fermi momentum [rel.un. = mc]
        F = (PF * (1.0_rt + 2.0_rt * PF * PF) * G - PF * PF * PF / .375_rt - std::log(PF + G)) / 8.0_rt / PI2; // F/V
        DF = -TEMR * TEMR * PF * G / 6.0_rt; // thermal correction to F/V
        P = (PF * G * (PF * PF / 1.5_rt - 1.0_rt) + std::log(PF + G)) / 8.0_rt / PI2; // P(T = 0)
        DP = TEMR * TEMR * PF * (PF * PF + 2.0_rt) / G / 18.0_rt; // thermal correction to P
        CVE = PI2 * TEMR * G / (PF * PF);
    }
    else { // nonrelativistic limit
        PF = std::sqrt(2.0_rt * EF);
        F = (PF * PF * PF * PF * PF) * 0.1_rt / PI2;
        DF = -TEMR * TEMR * PF / 6.0_rt;
        P = F / 1.5_rt;
        DP = TEMR * TEMR * PF / 9.0_rt;
        CVE = PI2 * TEMR / EF / 2.0_rt;
    }

    F = F + DF;
    P = P + DP;
    amrex::Real S = -2.0_rt * DF; // entropy per unit volume [rel.un.]
    amrex::Real U = F + S;
    CHIRE = (PF * PF * PF * PF * PF) / (9.0_rt * PI2 * P * G);
    CHITE = 2.0_rt * DP / P;
    amrex::Real DENR = PF * PF * PF / 3.0_rt / PI2; // n_e [rel.un. = \Compton^{-3}]
    DENS = DENR * BOHR3; // conversion to a.u.( = \Bohr_radius^{-3})

    // derivatives over chi at constant T and T at constant chi:
    amrex::Real TPI = TEMR * std::sqrt(2.0_rt * TEMR) / PI2; // common pre-factor

    amrex::Real W0, W0DX, W0DT, W0DXX, W0DTT, W0DXT;
    amrex::Real W1, W1DX, W1DT, W1DXX, W1DTT, W1DXT;
    amrex::Real W2, W2DX, W2DT, W2DXX, W2DTT, W2DXT;
    amrex::Real W0XXX, W0XTT, W0XXT;

    sommerf(TEMR, CHI,
            W0, W0DX, W0DT, W0DXX, W0DTT, W0DXT,
            W1, W1DX, W1DT, W1DXX, W1DTT, W1DXT,
            W2, W2DX, W2DT, W2DXX, W2DTT, W2DXT,
            W0XXX, W0XTT, W0XXT);

    amrex::Real dndH = TPI * (W0DX + TEMR * W1DX); // (d n_e/d\chi)_T
    amrex::Real dndT = TPI * (1.5_rt * W0 / TEMR + 2.5 * W1 + W0DT + TEMR * W1DT); // (d n_e/dT)_\chi
    amrex::Real dndHH = TPI * (W0DXX + TEMR * W1DXX); // (d^2 n_e/d\chi)_T
    amrex::Real dndTT = TPI * (0.75_rt * W0 / (TEMR * TEMR) + 3. * W0DT / TEMR + W0DTT +
                        3.75 * W1 / TEMR + 5. * W1DT + TEMR * W1DTT);
    amrex::Real dndHT = TPI * (1.5_rt * W0DX / TEMR + W0DXT + 2.5 * W1DX + TEMR * W1DXT);

    DlnDH = dndH / DENR; // (d ln n_e/d\chi)_T
    DlnDT = dndT * TEMR / DENR; // (d ln n_e/d ln T)_\chi
    DlnDHH = dndHH / DENR - DlnDH * DlnDH; // (d^2 ln n_e/d\chi^2)_T
    DlnDTT = TEMR * TEMR / DENR * dndTT + DlnDT - DlnDT * DlnDT; // d^2 ln n_e/d ln T^2
    DlnDHT = TEMR / DENR * (dndHT - dndT * DlnDH); // d^2 ln n_e/d\chi d ln T

    amrex::Real DT = DENR * TEMR;
    PEid = P / DT;
    UEid = U / DT;
    FEid = F / DT;
    SEid = S / DT;

    // Empirical corrections of 16.02.09:
    amrex::Real D1 = DeltaEF / EF;
    amrex::Real D2 = D1 * (4.0_rt - 2.0_rt * (PF / G));
    CVE = CVE / (1.0_rt + D2);
    SEid = SEid / (1.0_rt + D1);
    CHITE = CHITE / (1.0_rt + D2);
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void elect11a(amrex::Real TEMP, amrex::Real CHI,
              amrex::Real& DENS, amrex::Real& FEid, amrex::Real& PEid, amrex::Real& UEid,
              amrex::Real& SEid, amrex::Real& CVE, amrex::Real& CHITE, amrex::Real& CHIRE,
              amrex::Real& DlnDH, amrex::Real& DlnDT, amrex::Real& DlnDHH, amrex::Real& DlnDTT,
              amrex::Real& DlnDHT)
{
    // Version 16.11.11
    // This is THE FIRST PART of ELECT9 v.04.03.09.
    const amrex::Real BOHR = 137.036_rt;
    const amrex::Real PI = 3.141592653_rt;
    const amrex::Real PI2 = PI * PI;
    const amrex::Real BOHR2 = BOHR * BOHR;
    const amrex::Real BOHR3 = BOHR2 * BOHR; // cleaned 15/6

    amrex::Real TEMR = TEMP / BOHR2; // T in rel.units (=T/mc^2)

    amrex::Real W0, W0DX, W0DT, W0DXX, W0DTT, W0DXT;
    amrex::Real W1, W1DX, W1DT, W1DXX, W1DTT, W1DXT;
    amrex::Real W2, W2DX, W2DT, W2DXX, W2DTT, W2DXT;
    amrex::Real W0XXX, W0XTT, W0XXT;

    blin9(TEMR, CHI,
          W0, W0DX, W0DT, W0DXX, W0DTT, W0DXT,
          W1, W1DX, W1DT, W1DXX, W1DTT, W1DXT,
          W2, W2DX, W2DT, W2DXX, W2DTT, W2DXT,
          W0XXX, W0XTT, W0XXT);

    amrex::Real TPI = TEMR * std::sqrt(2.0_rt * TEMR) / PI2; // common pre-factor
    amrex::Real DENR = TPI * (W1 * TEMR + W0);
    amrex::Real PR = TEMR * TPI / 3.0_rt * (W2 * TEMR + 2.0_rt * W1);
    amrex::Real U = TEMR * TPI * (W2 * TEMR + W1);

    // (these are density, pressure, and internal energy in the rel.units)
    PEid = PR / (DENR * TEMR);
    UEid = U / (DENR * TEMR);
    FEid = CHI - PEid;
    DENS = DENR * BOHR3; // converts from rel.units to a.u.
    SEid = UEid - FEid;

    // derivatives over T at constant chi:
    amrex::Real dndT = TPI * (1.5_rt * W0 / TEMR + 2.5_rt * W1 + W0DT + TEMR * W1DT); // (d n_e/dT)_\chi
    amrex::Real dPdT = TPI / 3.0_rt * (5.0_rt * W1 + 2.0_rt * TEMR * W1DT + 3.5_rt * TEMR * W2 + TEMR * TEMR * W2DT); //dP/dT
    amrex::Real dUdT = TPI * (2.5_rt * W1 + TEMR * W1DT + 3.5_rt * TEMR * W2 + TEMR * TEMR * W2DT); //dU/dT_\chi

    // derivatives over chi at constant T and second derivatives:
    amrex::Real dndH = TPI * (W0DX + TEMR * W1DX); // (d n_e/d\chi)_T
    amrex::Real dndHH = TPI * (W0DXX + TEMR * W1DXX); // (d^2 n_e/d\chi)_T
    amrex::Real dndTT = TPI * (0.75_rt * W0 / (TEMR * TEMR) + 3.0_rt * W0DT / TEMR + W0DTT +
                        3.75_rt * W1 / TEMR + 5.0_rt * W1DT + TEMR * W1DTT);
    amrex::Real dndHT = TPI * (1.5_rt * W0DX / TEMR + W0DXT + 2.5_rt * W1DX + TEMR * W1DXT);

    DlnDH = dndH / DENR; // (d ln n_e/d\chi)_T
    DlnDT = dndT * TEMR / DENR; // (d ln n_e/d ln T)_\chi
    DlnDHH = dndHH / DENR - DlnDH * DlnDH; // (d^2 ln n_e/d\chi^2)_T
    DlnDTT = TEMR * TEMR / DENR * dndTT + DlnDT - DlnDT * DlnDT; // d^2 ln n_e/d ln T^2
    DlnDHT = TEMR / DENR * (dndHT - dndT * DlnDH); // d^2 ln n_e/d\chi d ln T
    amrex::Real dPdH = TPI / 3.0_rt * TEMR * (2.0_rt * W1DX + TEMR * W2DX); // (d P_e/d\chi)_T
    amrex::Real dUdH = TPI * TEMR * (W1DX + TEMR * W2DX); // (d U_e/d\chi)_T
    CVE = (dUdT - dUdH * dndT / dndH) / DENR;
    CHITE = TEMR / PR * (dPdT - dPdH * dndT / dndH);
    CHIRE = DENR / PR * dPdH / dndH; // (dndH * TEMR * PEid) // DENS / PRE * dPdH / dndH
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void elect11 (double TEMP, double CHI,
              amrex::Real& DENS, amrex::Real& FEid, amrex::Real& PEid, amrex::Real& UEid,
              amrex::Real& SEid, amrex::Real& CVE, amrex::Real& CHITE, amrex::Real& CHIRE,
              amrex::Real& DlnDH, amrex::Real& DlnDT, amrex::Real& DlnDHH, amrex::Real& DlnDTT,
              amrex::Real& DlnDHT)
{
    // Version 17.11.11
    // safeguard against huge (-CHI) values is added 27.05.17
    // ELECT9 v.04.03.09 + smooth match of two fits at chi >> 1 + add.outputs
    // Compared to ELECTRON v.06.07.00, this S/R is completely rewritten:
    //        numerical differentiation is avoided now.
    // Compared to ELECT7 v.06.06.07,
    //    - call BLIN7 is changed to call BLIN9,
    //    - Sommerfeld expansion is used at chi >~ 28 i.o. 1.e4
    //    - Sommerfeld expansion is corrected: introduced DeltaEF, D1 and D2.
    // Ideal electron-gas EOS.
    // Input: TEMP - T [a.u.], CHI=\mu/T
    // Output: DENS - electron number density n_e [a.u.],
    //         FEid - free energy / N_e kT, UEid - internal energy / N_e kT,
    //         PEid - pressure (P_e) / n_e kT, SEid - entropy / N_e k,
    //         CVE - heat capacity / N_e k,
    //         CHITE=(d ln P_e/d ln T)_V, CHIRE=(d ln P_e/d ln n_e)_T
    //         DlnDH=(d ln n_e/d CHI)_T = (T/n_e) (d n_e/d\mu)_T
    //         DlnDT=(d ln n_e/d ln T)_CHI
    //         DlnDHH=(d^2 ln n_e/d CHI^2)_T
    //         DlnDTT=(d^2 ln n_e/d (ln T)^2)_CHI
    //         DlnDHT=d^2 ln n_e/d (ln T) d CHI

    const amrex::Real CHI2 = 28.0_rt;
    const amrex::Real XMAX = 20.0_rt;
    const amrex::Real DCHI2 = CHI2 - 1.0_rt;
    const amrex::Real XSCAL2 = XMAX / DCHI2;

    if (CHI < -1.e2_rt) {
        printf("ELECT11: too large negative CHI\n"); // 27.05.17
        exit(1);
    }

    amrex::Real X2 = (CHI - CHI2) * XSCAL2;
    if (X2 < -XMAX) {
        elect11a(TEMP, CHI,
                 DENS, FEid, PEid, UEid, SEid, CVE, CHITE, CHIRE,
                 DlnDH, DlnDT, DlnDHH, DlnDTT, DlnDHT);
    }
    else if (X2 > XMAX) {
        elect11b(TEMP, CHI,
                 DENS, FEid, PEid, UEid, SEid, CVE, CHITE, CHIRE,
                 DlnDH, DlnDT, DlnDHH, DlnDTT, DlnDHT);
    }
    else {
        amrex::Real FP, FM;
        fermi10(X2, XMAX, FP, FM);

        amrex::Real DENSa, FEida, PEida, UEida, SEida, CVEa, CHITEa, CHIREa;
        amrex::Real DlnDHa, DlnDTa, DlnDHHa, DlnDTTa, DlnDHTa;

        elect11a(TEMP, CHI,
                 DENSa, FEida, PEida, UEida, SEida, CVEa, CHITEa, CHIREa,
                 DlnDHa, DlnDTa, DlnDHHa, DlnDTTa, DlnDHTa);

        amrex::Real DENSb, FEidb, PEidb, UEidb, SEidb, CVEb, CHITEb, CHIREb;
        amrex::Real DlnDHb, DlnDTb, DlnDHHb, DlnDTTb, DlnDHTb;

        elect11b(TEMP, CHI,
                 DENSb, FEidb, PEidb, UEidb, SEidb, CVEb, CHITEb, CHIREb,
                 DlnDHb, DlnDTb, DlnDHHb, DlnDTTb, DlnDHTb);

        DENS = DENSa * FP + DENSb * FM;
        FEid = FEida * FP + FEidb * FM;
        PEid = PEida * FP + PEidb * FM;
        UEid = UEida * FP + UEidb * FM;
        SEid = SEida * FP + SEidb * FM;
        CVE = CVEa * FP + CVEb * FM;
        CHITE = CHITEa * FP + CHITEb * FM;
        CHIRE = CHIREa * FP + CHIREb * FM;
        DlnDH = DlnDHa * FP + DlnDHb * FM;
        DlnDT = DlnDTa * FP + DlnDTb * FM;
        DlnDHH = DlnDHHa * FP + DlnDHHb * FM;
        DlnDHT = DlnDHTa * FP + DlnDHTb * FM;
        DlnDTT = DlnDTTa * FP + DlnDTTb * FM;
    }
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void fscrsol8 (amrex::Real RS, amrex::Real GAMI, amrex::Real ZNUCL, amrex::Real TPT,
               amrex::Real& FSCR, amrex::Real& USCR, amrex::Real& PSCR, amrex::Real& S_SCR,
               amrex::Real& CVSCR, amrex::Real& PDTSCR, amrex::Real& PDRSCR)
{
    // Version 28.05.08
    // undefined zero variable Q1DXG is wiped out 21.06.10
    // accuracy-loss safeguard added 10.08.16
    // safeguard against Zion < 1 added 27.05.17
    // Fit to the el.-ion screening in bcc or fcc Coulomb solid
    // Stems from FSCRsol8 v.09.06.07. Included a check for RS = 0.
    //   INPUT: RS - el. density parameter, GAMI - ion coupling parameter,
    //          ZNUCL - ion charge, TPT = T_p/T - ion quantum parameter
    //   OUTPUT: FSCR - screening (e-i) free energy per kT per 1 ion,
    //           USCR - internal energy per kT per 1 ion (screen.contrib.)
    //           PSCR - pressure divided by (n_i kT) (screen.contrib.)
    //           S_SCR - screening entropy contribution / (N_i k)
    //           CVSCR - heat capacity per 1 ion (screen.contrib.)
    //           PDTSCR,PDRSCR  =  PSCR + d PSCR / d ln(T,\rho)

    const amrex::Real C13 = 1.0_rt / 3.0_rt;
    const amrex::Real ENAT = 2.7182818285_rt;
    const amrex::Real TINY = 1.e-19_rt;

    const amrex::Real AP[4] = {1.1866_rt, 0.684_rt, 17.9_rt, 41.5_rt};
    const amrex::Real PX = 0.205_rt; // for bcc lattice

    if (RS < 0.0_rt) {
        printf("FSCRliq8: RS < 0\n");
        exit(1);
    }

    if (RS < TINY) {
        FSCR = 0.0_rt;
        USCR = 0.0_rt;
        PSCR = 0.0_rt;
        S_SCR = 0.0_rt;
        CVSCR = 0.0_rt;
        PDTSCR = 0.0_rt;
        PDRSCR = 0.0_rt;
        return;
    }

    amrex::Real Zion = ZNUCL;
    if (Zion < 1.0_rt) { // 27.05.17
        Zion = 1.0_rt;
    }

    amrex::Real XSR = 0.0140047_rt / RS; // relativity parameter
    amrex::Real Z13 = std::pow(Zion, C13);
    amrex::Real P1 = 0.00352_rt * (1.0_rt - AP[0] / std::pow(Zion, 0.267_rt) + 0.27_rt / Zion);
    amrex::Real P2 = 1.0_rt + 2.25_rt / Z13 *
              (1.0_rt + AP[1] * (Zion * Zion * Zion * Zion * Zion) +
               0.222_rt * (Zion * Zion * Zion * Zion * Zion * Zion)) /
              (1.0_rt + .222 * Zion * Zion * Zion * Zion * Zion * Zion);
    amrex::Real ZLN = std::log(Zion);
    amrex::Real Finf = std::sqrt(P2 / (XSR * XSR) + 1.0_rt) * Z13 * Z13 * P1; // The TF limit
    amrex::Real FinfX = -P2 / ((P2 + XSR * XSR) * XSR);
    amrex::Real FinfDX = Finf * FinfX;
    amrex::Real FinfDXX = FinfDX * FinfX - FinfDX * (P2 + 3.0_rt * XSR * XSR) / ((P2 + XSR * XSR) * XSR);
    amrex::Real R1 = AP[3] / (1.0_rt + ZLN);
    amrex::Real R2 = 0.395_rt * ZLN + .347 / Zion / std::sqrt(Zion);
    amrex::Real R3 = 1.0_rt / (1.0_rt + ZLN * std::sqrt(ZLN) * 0.01_rt + 0.097_rt / (Zion * Zion));
    amrex::Real Q1U = R1 + AP[2] * XSR * XSR;
    amrex::Real Q1D = 1.0_rt + R2 * XSR * XSR;
    amrex::Real Q1 = Q1U / Q1D;
    amrex::Real Q1X = 2.0_rt * XSR * (AP[2] / Q1U - R2 / Q1D);
    amrex::Real Q1XDX = Q1X / XSR + 4.0_rt * XSR * XSR * ((R2 / Q1D) * (R2 / Q1D) - (AP[2] / Q1U) * (AP[2] / Q1U));
    amrex::Real Q1DX = Q1 * Q1X;
    amrex::Real Q1DXX = Q1DX * Q1X + Q1 * Q1XDX;

    amrex::Real SUP, SUPDX, SUPDG, SUPDXX, SUPDGG, SUPDXG;

    // New quantum factor, in order to suppress CVSCR at TPT >> 1
    if (TPT < 6.0_rt / PX) {
        amrex::Real Y0 = (PX * TPT) * (PX * TPT);
        amrex::Real Y0DX = Y0 / XSR;
        amrex::Real Y0DG = 2.0_rt * Y0 / GAMI;
        amrex::Real Y0DXX = 0.0_rt;
        amrex::Real Y0DGG = Y0DG / GAMI;
        amrex::Real Y0DXG = Y0DG / XSR;
        amrex::Real Y1 = std::exp(Y0);
        amrex::Real Y1DX = Y1 * Y0DX;
        amrex::Real Y1DG = Y1 * Y0DG;
        amrex::Real Y1DXX = Y1 * (Y0DX * Y0DX + Y0DXX);
        amrex::Real Y1DGG = Y1 * (Y0DG * Y0DG + Y0DGG);
        amrex::Real Y1DXG = Y1 * (Y0DX * Y0DG + Y0DXG);
        amrex::Real SA = 1.0_rt + Y1;
        amrex::Real SUPA = std::log(SA);
        amrex::Real SUPADX = Y1DX / SA;
        amrex::Real SUPADG = Y1DG / SA;
        amrex::Real SUPADXX = (Y1DXX - Y1DX * Y1DX / SA) / SA;
        amrex::Real SUPADGG = (Y1DGG - Y1DG * Y1DG / SA) / SA;
        amrex::Real SUPADXG = (Y1DXG - Y1DX * Y1DG / SA) / SA;
        amrex::Real EM2 = ENAT - 2.0_rt;
        amrex::Real SB = ENAT - EM2 / Y1;
        amrex::Real SUPB = std::log(SB);
        amrex::Real EM2Y1 = EM2 / (Y1 * Y1 * SB);
        amrex::Real SUPBDX = EM2Y1 * Y1DX;
        amrex::Real SUPBDG = EM2Y1 * Y1DG;
        amrex::Real SUPBDXX = EM2Y1 * (Y1DXX - 2.0_rt * Y1DX * Y1DX / Y1 - Y1DX * SUPBDX);
        amrex::Real SUPBDGG = EM2Y1 * (Y1DGG - 2.0_rt * Y1DG * Y1DG / Y1 - Y1DG * SUPBDG);
        amrex::Real SUPBDXG = EM2Y1 * (Y1DXG - 2.0_rt * Y1DX * Y1DG / Y1 - Y1DG * SUPBDX);

        SUP = std::sqrt(SUPA / SUPB);
        amrex::Real SUPX = 0.5_rt * (SUPADX / SUPA - SUPBDX / SUPB);
        SUPDX = SUP * SUPX;
        amrex::Real SUPG = 0.5_rt * (SUPADG / SUPA - SUPBDG / SUPB);
        SUPDG = SUP * SUPG;
        SUPDXX = SUPDX * SUPX +
                 SUP * 0.5_rt * (SUPADXX / SUPA - (SUPADX / SUPA) * (SUPADX / SUPA) -
                                 SUPBDXX / SUPB + (SUPBDX / SUPB) * (SUPBDX / SUPB));
        SUPDGG = SUPDG * SUPG +
                 SUP * 0.5_rt * (SUPADGG / SUPA - (SUPADG / SUPA) * (SUPADG / SUPA) -
                                 SUPBDGG / SUPB + (SUPBDG / SUPB) * (SUPBDG / SUPB));
        SUPDXG = SUPDX * SUPG +
                 SUP * 0.5_rt * ((SUPADXG - SUPADX * SUPADG / SUPA) / SUPA -
                                 (SUPBDXG - SUPBDX * SUPBDG / SUPB) / SUPB);
    }
    else {
        SUP = PX * TPT;
        SUPDX = 0.5_rt * PX * TPT / XSR;
        SUPDG = PX * TPT / GAMI;
        SUPDXX =  - 0.5_rt * SUPDX / XSR;
        SUPDGG = 0.0_rt;
        SUPDXG = SUPDX / GAMI;
    }

    amrex::Real GR3 = std::pow(GAMI / SUP, R3);
    amrex::Real GR3X = -R3 * SUPDX / SUP;
    amrex::Real GR3DX = GR3 * GR3X;
    amrex::Real GR3DXX = GR3DX * GR3X - R3 * GR3 * (SUPDXX / SUP - (SUPDX / SUP) * (SUPDX / SUP));
    amrex::Real GR3G = R3 * (1.0_rt / GAMI - SUPDG / SUP);
    amrex::Real GR3DG = GR3 * GR3G;
    amrex::Real GR3DGG = GR3DG * GR3G + GR3 * R3 * ((SUPDG / SUP) * (SUPDG / SUP) - SUPDGG / SUP - 1.0_rt / (GAMI * GAMI));
    amrex::Real GR3DXG = GR3DG * GR3X + GR3 * R3 * (SUPDX * SUPDG / (SUP * SUP) - SUPDXG / SUP);
    amrex::Real W = 1.0_rt + Q1 / GR3;
    amrex::Real WDX = Q1DX / GR3 - Q1 * GR3DX / (GR3 * GR3);
    amrex::Real WDG = -Q1 * GR3DG / (GR3 * GR3);
    amrex::Real WDXX = Q1DXX / GR3 -
                (2.0_rt * Q1DX * GR3DX + Q1 * (GR3DXX - 2.0_rt * GR3DX * GR3DX / GR3)) / (GR3 * GR3);
    amrex::Real WDGG = Q1 * (2.0_rt * GR3DG * GR3DG / GR3 - GR3DGG) / (GR3 * GR3);
    amrex::Real WDXG = -(Q1DX * GR3DG + Q1 * (GR3DXG - 2.0_rt * GR3DX * GR3DG / GR3)) / (GR3 * GR3);
    FSCR = -GAMI * Finf * W;
    amrex::Real FDX = -GAMI * (FinfDX * W + Finf * WDX);
    amrex::Real FDXX = -GAMI * (FinfDXX * W + 2.0_rt * FinfDX * WDX + Finf * WDXX);
    amrex::Real FDG = -Finf * W - GAMI * Finf * WDG;
    amrex::Real FDGG = -2.0_rt * Finf * WDG - GAMI * Finf * WDGG;
    if (std::abs(FDGG) < TINY) {
        FDGG = 0.0_rt; // 10.08.16: roundoff err.safeguard
    }
    amrex::Real FDXG = -FinfDX * W - Finf * WDX - GAMI * (FinfDX * WDG + Finf * WDXG);
    S_SCR = -GAMI * GAMI * Finf * WDG;
    USCR = S_SCR + FSCR;
    CVSCR = -GAMI * GAMI * FDGG;
    PSCR = (XSR * FDX + GAMI * FDG) / 3.0_rt;
    PDTSCR = GAMI * GAMI * (XSR * Finf * (FinfX * WDG + WDXG) - FDGG) / 3.0_rt;
    PDRSCR = (12.0_rt * PSCR + XSR * XSR * FDXX + 2.0_rt * XSR * GAMI * FDXG +
              GAMI * GAMI * FDGG) / 9.0_rt;
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void anhbc (amrex::Real GAMI, amrex::Real TPT,
            amrex::Real& Fah, amrex::Real& Uah, amrex::Real& Pah,
            amrex::Real& CVah, amrex::Real& PDTah, amrex::Real& PDRah)
{
    // Anharmonic corrections for an OCP crystal, ANHBC (09.06.22).
    // GAMI is the ion coupling parameter and TPT is the ion plasma temperature / T.
    constexpr amrex::Real A1CL = 10.2_rt;
    constexpr amrex::Real A2CL = 248.0_rt;
    constexpr amrex::Real A3CL = 2.03e5_rt;
    constexpr amrex::Real A1Q = -0.62_rt / 6.0_rt;
    constexpr amrex::Real A2Q = -0.56_rt;
    constexpr amrex::Real A3Q = 2.35_rt;
    constexpr amrex::Real A11 = -10.0_rt;
    constexpr amrex::Real A12 = 6.0e-3_rt;
    constexpr amrex::Real A13 = -A1CL - A11;
    constexpr amrex::Real A14 = (A1Q - A11 * A12) / A13;
    const amrex::Real A21 = std::pow(-2.0_rt * A2Q / A2CL, 4.0_rt / 3.0_rt);

    if (TPT <= 0.0_rt || GAMI <= 0.0_rt) {
        amrex::Error("PC EOS: ANHBC requires positive TPT and GAMI");
    }
    Fah = 0.0_rt;
    Uah = 0.0_rt;
    Pah = 0.0_rt;
    CVah = 0.0_rt;
    PDTah = 0.0_rt;
    PDRah = 0.0_rt;
    if (TPT < 1.e-19_rt) {
        return;
    }

    const amrex::Real GAMQ = GAMI / TPT;
    const amrex::Real GAMQ2 = GAMQ * GAMQ;
    const amrex::Real GAMQ3 = GAMQ2 * GAMQ;
    const amrex::Real GAMQ4 = GAMQ2 * GAMQ2;
    const amrex::Real TPT2 = TPT * TPT;
    const amrex::Real TPT3 = TPT2 * TPT;
    const amrex::Real TPT4 = TPT2 * TPT2;
    const amrex::Real DN12 = 1.0_rt + A12 * TPT2;
    const amrex::Real DN14 = 1.0_rt + A14 * TPT2;
    const amrex::Real DN2F = 1.0_rt + A21 * TPT4;
    const amrex::Real root4 = std::sqrt(std::sqrt(DN2F));

    // Internal energy, Baiko & Chugunov (2022), Eq. (5).
    const amrex::Real A1U = -A11 / TPT2 * (3.0_rt * A12 * TPT2 + 1.0_rt) / (DN12 * DN12) -
                            A13 / TPT2 * (3.0_rt * A14 * TPT2 + 1.0_rt) / (DN14 * DN14) + A1Q;
    const amrex::Real A2U = (A2CL / TPT3) * (2.0_rt - A21 * TPT4) * 0.5_rt / root4;
    const amrex::Real A3U = A3CL / TPT4 + A3Q;
    Uah = GAMI * (A1U / GAMQ2 + A2U / GAMQ3 + A3U / GAMQ4);

    // Free energy and its TPT derivatives, Eq. (15).
    const amrex::Real A1F1 = A11 / TPT2 / DN12;
    const amrex::Real A1F2 = A13 / TPT2 / DN14;
    const amrex::Real A1F = A1F1 + A1F2 + A1Q;
    const amrex::Real A1FD = A1F1 * (-2.0_rt - 2.0_rt * A12 * TPT2 / DN12) +
                            A1F2 * (-2.0_rt - 2.0_rt * A14 * TPT2 / DN14);
    const amrex::Real A2F = -0.5_rt * A2CL * amrex::Math::powi<3>(root4 / TPT);
    const amrex::Real A2FD = A2F * (-3.0_rt + 3.0_rt * A21 * TPT4 / DN2F);
    const amrex::Real A3F = -A3CL / (3.0_rt * TPT4) + A3Q;
    const amrex::Real A3FD = A3CL / (0.75_rt * TPT4);
    Fah = GAMI * (A1F / GAMQ2 + A2F / GAMQ3 + A3F / GAMQ4);

    const amrex::Real A1S1 = -2.0_rt * A11 / TPT * (2.0_rt * A12 * TPT2 + 1.0_rt) / (DN12 * DN12);
    const amrex::Real A1S2 = -2.0_rt * A13 / TPT * (2.0_rt * A14 * TPT2 + 1.0_rt) / (DN14 * DN14);
    const amrex::Real A1S = A1S1 + A1S2;
    const amrex::Real A1S1D = A1S1 * (-1.0_rt + 4.0_rt * A12 *
        (TPT2 / (2.0_rt * A12 * TPT2 + 1.0_rt) - TPT2 / DN12));
    const amrex::Real A1S2D = A1S2 * (-1.0_rt + 4.0_rt * A14 *
        (TPT2 / (2.0_rt * A14 * TPT2 + 1.0_rt) - TPT2 / DN14));
    const amrex::Real A1SD = A1S1D + A1S2D;
    const amrex::Real A2S = 1.5_rt * A2CL / TPT2 / root4;
    const amrex::Real A2SD = A2S * (-2.0_rt - A21 * TPT4 / DN2F);
    const amrex::Real A3S = A3CL / (0.75_rt * TPT3);
    const amrex::Real A3SD = -3.0_rt * A3S;
    const amrex::Real Sah = A1S / GAMQ + A2S / GAMQ2 + A3S / GAMQ3;
    const amrex::Real SahDR = (A1S / 6.0_rt + 0.5_rt * A1SD) / GAMQ +
                             (A2S / 3.0_rt + 0.5_rt * A2SD) / GAMQ2 +
                              0.5_rt * (A3S + A3SD) / GAMQ3;
    const amrex::Real SahDT = -A1SD / GAMQ - A2SD / GAMQ2 - A3SD / GAMQ3;
    Pah = 0.5_rt * Sah + TPT * (A1F / (1.5_rt * GAMQ) + A2F / (1.2_rt * GAMQ2) + A3F / GAMQ3);
    const amrex::Real PahDR = 0.5_rt * SahDR + TPT * ((A1F / 2.25_rt + A1FD / 3.0_rt) / GAMQ +
        (A2FD / 2.4_rt + A2F / 1.44_rt) / GAMQ2 + (0.5_rt * A3FD + A3F) / GAMQ3);
    const amrex::Real PahDT = 0.5_rt * SahDT - TPT * ((A1FD + A1F) / (1.5_rt * GAMQ) +
        (A2FD + A2F) / (1.2_rt * GAMQ2) + (A3FD + A3F) / GAMQ3);
    PDRah = Pah + PahDR;
    PDTah = Pah + PahDT;
    CVah = SahDT;
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void hlfit12 (amrex::Real eta,
              amrex::Real& F, amrex::Real& U, amrex::Real& CV, amrex::Real& S,
              amrex::Real& U1, amrex::Real& CW, int LATTICE)
{
    // Version 24.04.12
    // Stems from HLfit8 v.03.12.08;
    //   differences: E0 excluded from  U and F;
    //   U1 and d(CV)/d\ln(T) are added on the output.
    // Fit to thermal part of the thermodynamic functions.
    // Baiko, Potekhin, & Yakovlev (2001).
    // Zero-point lattice quantum energy 1.5u_1\eta EXCLUDED (unlike HLfit8).
    // Input: eta = Tp/T, LATTICE = 1 for bcc, 2 for fcc
    // Output: F and U (normalized to NkT) - due to phonon excitations,
    //   CV and S (normalized to Nk) in the HL model,
    //   U1 - the 1st phonon moment,
    //   CW = d(CV)/d\ln(T)

    const amrex::Real EPS = 1.e-5_rt;
    const amrex::Real TINY = 1.e-99_rt;

    amrex::Real CLM, ALPHA, BETA, GAMMA;
    amrex::Real A1, A2, A3, A4, A6, A8;
    amrex::Real B0, B2, B4, B5, B6, B7, C9, C11;

    if (LATTICE == 1) { // bcc lattice
        CLM = -2.49389_rt; // 3 * ln<\omega/\omega_p>
        U1 = 0.5113875_rt;
        ALPHA = 0.265764_rt;
        BETA = 0.334547_rt;
        GAMMA = 0.932446_rt;
        A1 = 0.1839_rt;
        A2 = 0.593586_rt;
        A3 = 0.0054814_rt;
        A4 = 5.01813e-4_rt;
        A6 = 3.9247e-7_rt;
        A8 = 5.8356e-11_rt;
        B0 = 261.66_rt;
        B2 = 7.07997_rt;
        B4 = 0.0409484_rt;
        B5 = 0.000397355_rt;
        B6 = 5.11148e-5_rt;
        B7 = 2.19749e-6_rt;
        C9 = 0.004757014_rt;
        C11 = 0.0047770935_rt;
    }
    else if (LATTICE == 2) { // fcc lattice
        CLM = -2.45373_rt;
        U1 = 0.513194_rt;
        ALPHA = 0.257591_rt;
        BETA = 0.365284_rt;
        GAMMA = 0.9167070_rt;
        A1 = 0.0_rt;
        A2 = 0.532535_rt;
        A3 = 0.0_rt;
        A4 = 3.76545e-4_rt;
        A6 = 2.63013e-7_rt;
        A8 = 6.6318e-11_rt;
        B0 = 303.20_rt;
        B2 = 7.7255_rt;
        B4 = 0.0439597_rt;
        B5 = 0.000114295_rt;
        B6 = 5.63434e-5_rt;
        B7 = 1.36488e-6_rt;
        C9 = 0.00492387_rt;
        C11 = 0.00437506_rt;
    }
    else {
        printf("HLfit: unknown lattice type\n");
        exit(1);
    }

    if (eta > 1.0_rt / EPS) { // asymptote of Eq.(13) of BPY'01
        U = 3.0_rt / (C11 * eta * eta * eta);
        F = -U / 3.0_rt;
        CV = 4.0_rt * U;
        S = U - F;
        return;
    }
    else if (eta < EPS) { // Eq.(17) of BPY'01
        if (eta < TINY) {
            printf("HLfit: eta is too small\n");
            exit(1);
        }
        F = 3.0_rt * std::log(eta) + CLM - 1.5_rt * U1 * eta + eta * eta / 24.0_rt;
        U = 3.0_rt - 1.5_rt * U1 * eta + eta * eta / 12.0_rt;
        CV = 3.0_rt - eta * eta / 12.0_rt;
        S = U - F;
        return;
    }

    amrex::Real eta2 = eta * eta;
    amrex::Real eta3 = eta2 * eta;
    amrex::Real eta4 = eta3 * eta;
    amrex::Real eta5 = eta4 * eta;
    amrex::Real eta6 = eta5 * eta;
    amrex::Real eta7 = eta6 * eta;
    amrex::Real eta8 = eta7 * eta;
    amrex::Real B9 = A6 * C9;
    amrex::Real B11 = A8 * C11;
    amrex::Real UP = 1.0_rt + A1 * eta + A2 * eta2 + A3 * eta3 + A4 * eta4 + A6 * eta6 + A8 * eta8;
    amrex::Real DN = B0 + B2 * eta2 + B4 * eta4 + B5 * eta5 + B6 * eta6 +
              B7 * eta7 + eta8 * (B9 * eta + B11 * eta3);
    amrex::Real EA = std::exp(-ALPHA * eta);
    amrex::Real EB = std::exp(-BETA * eta);
    amrex::Real EG = std::exp(-GAMMA * eta);
    F = std::log(1.0_rt - EA) + std::log(1.0_rt - EB) + std::log(1.0_rt - EG) - UP / DN; // F_{thermal}/NT
    amrex::Real UP1 = A1 + 2.0_rt * A2 * eta + 3.0_rt * A3 * eta2 + 4.0_rt * A4 * eta3 +
               6.0_rt * A6 * eta5 + 8. * A8 * eta7;
    amrex::Real UP2 = 2.0_rt * A2 + 6.0_rt * A3 * eta + 12.0_rt * A4 * eta2 + 30.0_rt * A6 * eta4 + 56.0_rt * A8 * eta6;
    amrex::Real UP3 = 6.0_rt * A3 + 24.0_rt * A4 * eta + 120.0_rt * A6 * eta3 + 336.0_rt * A8 * eta5;
    amrex::Real DN1 = 2.0_rt * B2 * eta + 4.0_rt * B4 * eta3 + 5.0_rt * B5 * eta4 + 6.0_rt * B6 * eta5 +
               7.0_rt * B7 * eta6 + eta8 * (9.0_rt * B9 + 11.0_rt * B11 * eta2);
    amrex::Real DN2 = 2.0_rt * B2 + 12.0_rt * B4 * eta2 + 20. * B5 * eta3 + 30.0_rt * B6 * eta4 +
               42.0_rt * B7 * eta5 + 72.0_rt * B9 * eta7 + 110.0_rt * B11 * eta8 * eta;
    amrex::Real DN3 = 24.0_rt * B4 * eta + 60.0_rt * B5 * eta2 + 120.0_rt * B6 * eta3 +
               210.0_rt * B7 * eta4 + 504.0_rt * B9 * eta6 + 990.0_rt * B11 * eta8;
    amrex::Real DF1 = ALPHA * EA / (1.0_rt - EA) + BETA * EB / (1.0_rt - EB) + GAMMA * EG / (1.0_rt - EG) -
               (UP1 * DN - DN1 * UP) / (DN * DN); // int.en./NT/eta  =  df/d\eta
    amrex::Real DF2 = ALPHA * ALPHA * EA / ((1.0_rt - EA) * (1.0_rt - EA)) + BETA * BETA * EB /
               ((1.0_rt - EB) * (1.0_rt - EB)) + GAMMA * GAMMA * EG / ((1.0_rt - EG) * (1.0_rt - EG)) +
               ((UP2 * DN - DN2 * UP) * DN - 2.0_rt * (UP1 * DN - DN1 * UP) * DN1) / (DN * DN * DN); // -d2f/d\eta^2
    U = DF1 * eta;
    CV = DF2 * eta2;
    amrex::Real DF3 = -ALPHA * ALPHA * ALPHA * EA / amrex::Math::powi<3>(1.0_rt - EA) * (1.0_rt + EA) -
               BETA * BETA * BETA * EB / amrex::Math::powi<3>(1.0_rt - EB) * (1.0_rt + EB) -
               GAMMA * GAMMA * GAMMA * EG / amrex::Math::powi<3>(1.0_rt - EG) * (1.0_rt + EG) +
               UP3 / DN - (3.0_rt * UP2 * DN1 + 3.0_rt * UP1 * DN2 + UP * DN3) / (DN * DN) +
               6.0_rt * DN1 * (UP1 * DN1 + UP * DN2) / (DN * DN * DN) -
               6.0_rt * UP * DN1 * DN1 * DN1 / (DN * DN * DN * DN); // -d3f/d\eta^3
    CW = -2.0_rt * CV - eta3 * DF3;
    S = U - F;
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void fharm12(amrex::Real GAMI, amrex::Real TPT,
             amrex::Real& Fharm, amrex::Real& Uharm, amrex::Real& Pharm, amrex::Real& CVth,
             amrex::Real& Sth, amrex::Real& PDTharm, amrex::Real& PDRharm)
{
    // Thermodynamic functions of a harmonic crystal, incl.stat.Coul.lattice
    //
    // Version 27.04.12
    // Stems from FHARM8 v.15.02.08
    // Replaced HLfit8 with HLfit12: rearranged output.
    // Input: GAMI - ionic Gamma, TPT = T_{p,i}/T
    // Output: Fharm = F/(N_i T), Uharm = U/(N_i T), Pharm = P/(n_i T),
    // CVth = C_V/N_i, Sharm = S/N_i
    // PDTharm  =  Pharm  +  d Pharm / d ln T, PDRharm  =  Pharm  +  d Pharm/d ln\rho

    const amrex::Real CM = 0.895929256_rt; // Madelung

    amrex::Real F, U, U1, CW;
    hlfit12(TPT, F, U, CVth, Sth, U1, CW, 1);

    amrex::Real U0 = -CM * GAMI; // perfect lattice
    amrex::Real E0 = 1.5_rt * U1 * TPT; // zero-point energy
    amrex::Real Uth = U + E0;
    amrex::Real Fth = F + E0;
    Uharm = U0 + Uth;
    Fharm = U0 + Fth;
    Pharm = U0 / 3.0_rt + Uth / 2.0_rt;
    PDTharm = 0.5_rt * CVth;
    PDRharm = U0 / 2.25_rt + 0.75_rt * Uth - 0.25_rt * CVth;
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void cormix (amrex::Real RS, amrex::Real GAME, amrex::Real Zmean, amrex::Real Z2mean, amrex::Real Z52, amrex::Real Z53, amrex::Real Z321,
             amrex::Real& FMIX, amrex::Real& UMIX, amrex::Real& PMIX, amrex::Real& CVMIX, amrex::Real& PDTMIX, amrex::Real& PDRMIX)
{
    // Version 02.07.09
    // Correction to the linear mixing rule for moderate to small Gamma
    // Input: RS = r_s (if RS = 0, then OCP, otherwise EIP)
    //        GAME = \Gamma_e
    //        Zmean = <Z> (average Z of all ions, without electrons)
    //        Z2mean = <Z^2>, Z52 = <Z^2.5>, Z53 = <Z^{5/3}>, Z321 = <Z(Z + 1)^1.5>
    // Output: FMIX = \Delta f - corr.to the reduced free energy f = F/N_{ion}kT
    //         UMIX = \Delta u - corr.to the reduced internal energy u
    //         PMIX = \Delta u - corr.to the reduced pressure P = P/n_{ion}kT
    //         CVMIX = \Delta c - corr.to the reduced heat capacity c_V
    //         PDTMIX = (1/n_{ion}kT)d\Delta P / d ln T
    //                =  \Delta p  +   d \Delta p / d ln T
    //         PDRMIX = (1/n_{ion}kT)d\Delta P / d ln n_e
    // (composition is assumed fixed: Zmean,Z2mean,Z52,Z53 = constant)

    const amrex::Real TINY = 1.e-9_rt;
    amrex::Real GAMImean = GAME * Z53;

    amrex::Real Dif0;
    if (RS < TINY) { // OCP
        Dif0 = Z52 - std::sqrt(Z2mean * Z2mean * Z2mean / Zmean);
    }
    else {
        Dif0 = Z321 - std::sqrt(amrex::Math::powi<3>(Z2mean + Zmean) / Zmean);
    }

    amrex::Real DifR = Dif0 / Z52;
    amrex::Real DifFDH = Dif0 * GAME * std::sqrt(GAME / 3.0_rt); // F_DH - F_LM(DH)
    amrex::Real D = Z2mean / (Zmean * Zmean);
    if (std::abs(D - 1.0_rt) < TINY) { // no correction
        FMIX = 0.0_rt;
        UMIX = 0.0_rt;
        PMIX = 0.0_rt;
        CVMIX = 0.0_rt;
        PDTMIX = 0.0_rt;
        PDRMIX = 0.0_rt;
        return;
    }

    amrex::Real P3 = std::pow(D, -0.2_rt);
    amrex::Real D0 = (2.6_rt * DifR + 14.0_rt * DifR * DifR * DifR) / (1.0_rt - P3);
    amrex::Real GP = D0 * std::pow(GAMImean, P3);
    amrex::Real FMIX0 = DifFDH / (1.0_rt + GP);
    amrex::Real Q = D * D * 0.0117_rt;
    amrex::Real R = 1.5_rt / P3 - 1.0_rt;
    amrex::Real GQ = Q * GP;
    FMIX = FMIX0 / std::pow(1.0_rt + GQ, R);
    amrex::Real G = 1.5_rt - P3 * GP / (1.0_rt + GP) - R * P3 * GQ / (1.0_rt + GQ);
    UMIX = FMIX * G;
    PMIX = UMIX / 3.0_rt;
    amrex::Real GDG = -P3 * P3 * (GP / ((1.0_rt + GP) * (1.0_rt + GP)) + R * GQ / ((1.0_rt + GQ) * (1.0_rt + GQ))); // d G /d ln Gamma
    amrex::Real UDG = UMIX * G + FMIX * GDG; // d u_mix /d ln Gamma
    CVMIX = UMIX - UDG;
    PDTMIX = PMIX - UDG / 3.0_rt;
    PDRMIX = PMIX + UDG / 9.0_rt;
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void fscrliq8 (amrex::Real RS, amrex::Real GAME, amrex::Real Zion,
               amrex::Real& FSCR, amrex::Real& USCR, amrex::Real& PSCR,
               amrex::Real& CVSCR, amrex::Real& PDTSCR, amrex::Real& PDRSCR)
{
    // fit to the el.-ion scr.
    // Version 11.09.08
    // cleaned 16.06.09
    // Stems from FSCRliq7 v. 09.06.07. Included a check for RS=0.
    //   INPUT: RS - density parameter, GAME - electron Coulomb parameter,
    //          Zion - ion charge number,
    //   OUTPUT: FSCR - screening (e-i) free energy per kT per 1 ion,
    //           USCR - internal energy per kT per 1 ion (screen.contrib.)
    //           PSCR - pressure divided by (n_i kT) (screen.contrib.)
    //           CVSCR - heat capacity per 1 ion (screen.contrib.)
    //           PDTSCR,PDRSCR = PSCR + d PSCR / d ln(T,\rho)

    const amrex::Real XRS = 0.0140047_rt;
    const amrex::Real TINY = 1.e-19_rt;

    if (RS < 0.0_rt) {
        printf("FSCRliq8: RS < 0\n");
        exit(1);
    }

    if (RS < TINY) {
        FSCR = 0.0_rt;
        USCR = 0.0_rt;
        PSCR = 0.0_rt;
        CVSCR = 0.0_rt;
        PDTSCR = 0.0_rt;
        PDRSCR = 0.0_rt;
        return;
    }

    amrex::Real SQG = std::sqrt(GAME);
    amrex::Real SQZ1 = std::sqrt(1.0_rt + Zion);
    amrex::Real SQZ = std::sqrt(Zion);
    amrex::Real CDH0 = Zion / 1.73205_rt; // 1.73205 = std::sqrt(3.0_rt)
    amrex::Real CDH = CDH0 * (SQZ1 * SQZ1 * SQZ1 - SQZ * SQZ * SQZ - 1.0_rt);
    amrex::Real ZLN = std::log(Zion);
    amrex::Real Z13 = std::exp(ZLN / 3.0_rt); // Zion**(1.0_rt / 3.0_rt)
    amrex::Real X = XRS / RS; // relativity parameter
    amrex::Real CTF = Zion * Zion * 0.2513_rt * (Z13 - 1.0_rt + 0.2_rt / std::sqrt(Z13));
    // Thomas - Fermi constant; .2513 = (18 / 175)(12 / \pi)^{2 / 3}
    amrex::Real P01 = 1.11_rt * std::exp(0.475_rt * ZLN);
    amrex::Real P03 = 0.2_rt + 0.078_rt * ZLN * ZLN;
    amrex::Real PTX = 1.16_rt + 0.08_rt * ZLN;
    amrex::Real TX = std::pow(GAME, PTX);
    amrex::Real TXDG = PTX * TX / GAME;
    amrex::Real TXDGG = (PTX - 1.0_rt) * TXDG / GAME;
    amrex::Real TY1 = 1.0_rt / (1.e-3_rt * Zion * Zion + 2.0_rt * GAME);
    amrex::Real TY1DG = -2.0_rt * TY1 * TY1;
    amrex::Real TY1DGG = -4.0_rt * TY1 * TY1DG;
    amrex::Real TY2 = 1.0_rt + 6.0_rt * RS * RS;
    amrex::Real TY2DX = -12.0_rt * RS * RS / X;
    amrex::Real TY2DXX = -3.0_rt * TY2DX / X;
    amrex::Real TY = RS * RS * RS / TY2 * (1.0_rt + TY1);
    amrex::Real TYX = 3.0_rt / X + TY2DX / TY2;
    amrex::Real TYDX = -TY * TYX;
    amrex::Real TYDG = RS * RS * RS * TY1DG / TY2;
    amrex::Real P1 = (Zion - 1.0_rt) / 9.0_rt;
    amrex::Real COR1 = 1.0_rt + P1 * TY;
    amrex::Real COR1DX = P1 * TYDX;
    amrex::Real COR1DG = P1 * TYDG;
    amrex::Real COR1DXX = P1 * (TY * (3.0_rt / (X * X) + (TY2DX / TY2) * (TY2DX / TY2) - TY2DXX / TY2) - TYDX * TYX);
    amrex::Real COR1DGG = P1 * RS * RS * RS * TY1DGG / TY2;
    amrex::Real COR1DXG = -P1 * TYDG * TYX;
    amrex::Real U0 = 0.78_rt * std::sqrt(GAME / Zion) * RS * RS * RS;
    amrex::Real U0DX = -3.0_rt * U0 / X;
    amrex::Real U0DG = 0.5_rt * U0 / GAME;
    amrex::Real U0DXX = -4.0_rt * U0DX / X;
    amrex::Real U0DGG = -0.5_rt * U0DG / GAME;
    amrex::Real U0DXG = -3.0_rt * U0DG / X;
    amrex::Real D0DG = Zion * Zion * Zion;
    amrex::Real D0 = GAME * D0DG + 21.0_rt * RS * RS * RS;
    amrex::Real D0DX = -63.0_rt * RS * RS * RS / X;
    amrex::Real D0DXX = 252.0_rt * RS * RS * RS / (X * X);
    amrex::Real COR0 = 1.0_rt + U0 / D0;
    amrex::Real COR0DX = (U0DX - U0 * D0DX / D0) / D0;
    amrex::Real COR0DG = (U0DG - U0 * D0DG / D0) / D0;
    // Correct the second derivative of COR0 = 1 + U0 / D0. The original
    // Fortran FSCRliq8 also omits U0 in the final term; this fixes that error.
    amrex::Real COR0DXX = (U0DXX - (2.0_rt * U0DX * D0DX + U0 * D0DXX) / D0 +
                         2.0_rt * U0 * (D0DX / D0) * (D0DX / D0)) / D0;
    amrex::Real COR0DGG = (U0DGG - 2.0_rt * U0DG * D0DG / D0 + 2.0_rt * U0 * (D0DG / D0) * (D0DG / D0)) / D0;
    amrex::Real COR0DXG = (U0DXG - (U0DX * D0DG + U0DG * D0DX) / D0 + 2.0_rt * U0 * D0DX * D0DG / (D0 * D0)) / D0;
    // Relativism:
    amrex::Real RELE = std::sqrt(1.0_rt + X * X);
    amrex::Real Q1 = 0.18_rt / std::sqrt(std::sqrt(Zion));
    amrex::Real Q2 = 0.2_rt + 0.37_rt / std::sqrt(Zion);
    amrex::Real H1U = 1.0_rt + X * X / 5.0_rt;
    amrex::Real H1D = 1.0_rt + Q1 * X + Q2 * X * X;
    amrex::Real H1 = H1U / H1D;
    amrex::Real H1X = 0.4_rt * X / H1U - (Q1 + 2.0_rt * Q2 * X) / H1D;
    amrex::Real H1DX = H1 * H1X;
    amrex::Real H1DXX = H1DX * H1X +
                 H1 * (0.4_rt / H1U - (0.4_rt * X / H1U) * (0.4_rt * X / H1U) - 2.0_rt * Q2 / H1D +
                       amrex::Math::powi<2>((Q1 + 2.0_rt * Q2 * X) / H1D));
    amrex::Real UP = CDH * SQG + P01 * CTF * TX * COR0 * H1;
    amrex::Real UPDX = P01 * CTF * TX * (COR0DX * H1 + COR0 * H1DX);
    amrex::Real UPDG = 0.5_rt * CDH / SQG + P01 * CTF * (TXDG * COR0 + TX * COR0DG) * H1;
    amrex::Real UPDXX = P01 * CTF * TX * (COR0DXX * H1 + 2.0_rt * COR0DX * H1DX + COR0 * H1DXX);
    amrex::Real UPDGG = -0.25_rt * CDH / (SQG * GAME) +
                 P01 * CTF * (TXDGG * COR0 + 2.0_rt * TXDG * COR0DG + TX * COR0DGG) * H1;
    amrex::Real UPDXG = P01 * CTF * (TXDG * (COR0DX * H1 + COR0 * H1DX) +
                              TX * (COR0DXG * H1 + COR0DG * H1DX));
    amrex::Real DN1 = P03 * SQG + P01 / RS * TX * COR1;
    amrex::Real DN1DX = P01 * TX * (COR1 / XRS + COR1DX / RS);
    amrex::Real DN1DG = 0.5_rt * P03 / SQG + P01 / RS * (TXDG * COR1 + TX * COR1DG);
    amrex::Real DN1DXX = P01 * TX / XRS * (2.0_rt * COR1DX + X * COR1DXX);
    amrex::Real DN1DGG = -0.25_rt * P03 / (GAME * SQG) +
                  P01 / RS * (TXDGG * COR1 + 2.0_rt * TXDG * COR1DG + TX * COR1DGG);
    amrex::Real DN1DXG = P01 * (TXDG * (COR1 / XRS + COR1DX / RS) + TX * (COR1DG / XRS + COR1DXG / RS));
    amrex::Real DN = 1.0_rt + DN1 / RELE;
    amrex::Real DNDX = DN1DX / RELE - X * DN1 / (RELE * RELE * RELE);
    amrex::Real DNDXX = (DN1DXX - ((2.0_rt * X * DN1DX + DN1) - 3.0_rt * X * X * DN1 / (RELE * RELE)) / (RELE * RELE)) / RELE;
    amrex::Real DNDG = DN1DG / RELE;
    amrex::Real DNDGG = DN1DGG / RELE;
    amrex::Real DNDXG = DN1DXG / RELE - X * DN1DG / (RELE * RELE * RELE);
    FSCR = -UP / DN * GAME;
    amrex::Real FX = (UP * DNDX / DN - UPDX) / DN;
    amrex::Real FXDG = ((UPDG * DNDX + UPDX * DNDG + UP * DNDXG - 2.0_rt * UP * DNDX * DNDG / DN) / DN -
                 UPDXG) / DN;
    amrex::Real FDX = FX * GAME;
    amrex::Real FG = (UP * DNDG / DN - UPDG) / DN;
    amrex::Real FDG = FG * GAME - UP / DN;
    amrex::Real FDXX = ((UP * DNDXX + 2.0_rt * (UPDX * DNDX - UP * DNDX * DNDX / DN)) / DN - UPDXX) / DN * GAME;
    amrex::Real FDGG = 2.0_rt * FG + GAME * ((2.0_rt * DNDG * (UPDG - UP * DNDG / DN) + UP * DNDGG) / DN - UPDGG) / DN;
    amrex::Real FDXG = FX + GAME * FXDG;
    USCR = GAME * FDG;
    CVSCR = -GAME * GAME * FDGG;
    PSCR = (X * FDX + GAME * FDG) / 3.0_rt;
    PDTSCR = -GAME * GAME * (X * FXDG + FDGG) / 3.0_rt;
    PDRSCR = (12.0_rt * PSCR + X * X * FDXX + 2.0_rt * X * GAME * FDXG + GAME * GAME * FDGG) / 9.0_rt;
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void fition9 (amrex::Real GAMI, amrex::Real& FION, amrex::Real& UION, amrex::Real& PION,
              amrex::Real& CVii, amrex::Real& PDTii, amrex::Real& PDRii)
{
    // Version 11.09.08
    // Dummy argument Zion is deleted in 2009.
    // Non - ideal contributions to thermodynamic functions of classical OCP.
    //   Stems from FITION00 v.24.05.00.
    // Input: GAMI  -  ion coupling parameter
    // Output: FION  -  ii free energy  /  N_i kT
    //         UION  -  ii internal energy  /  N_i kT
    //         PION  -  ii pressure  /  n_i kT
    //         CVii  -  ii heat capacity  /  N_i k
    //         PDTii  =  PION  +  d(PION) / d ln T  =  (1 / N_i kT) * (d P_{ii} / d ln T)
    //         PDRii  =  PION  +  d(PION) / d ln\rho
    //   Parameters adjusted to Caillol (1999).

    const amrex::Real A1 = -0.907347_rt;
    const amrex::Real A2 = 0.62849_rt;
    const amrex::Real C1 = 0.004500_rt;
    const amrex::Real G1 = 170.0_rt;
    const amrex::Real C2 = -8.4e-5_rt;
    const amrex::Real G2 = 0.0037_rt;
    const amrex::Real SQ32 = 0.8660254038_rt; // SQ32 = sqrt(3) / 2
    amrex::Real A3 = -SQ32 - A1 / std::sqrt(A2);
    amrex::Real F0 = A1 * (std::sqrt(GAMI * (A2 + GAMI)) -
                    A2 * std::log(std::sqrt(GAMI / A2) + std::sqrt(1.0_rt + GAMI / A2))) +
              2.0_rt * A3 * (std::sqrt(GAMI) - std::atan(std::sqrt(GAMI)));
    amrex::Real U0 = std::pow(GAMI, 1.5_rt) * (A1 / std::sqrt(A2 + GAMI) + A3 / (1.0_rt + GAMI));
    //   This is the zeroth approximation. Correction:
    UION = U0 + C1 * GAMI * GAMI / (G1 + GAMI) + C2 * GAMI * GAMI / (G2 + GAMI * GAMI);
    FION = F0 + C1 * (GAMI - G1 * std::log(1.0_rt + GAMI / G1)) +
           C2 / 2.0_rt * std::log(1.0_rt + GAMI * GAMI / G2);
    CVii = -0.5_rt * std::pow(GAMI, 1.5_rt) * (A1 * A2 / std::pow(A2 + GAMI, 1.5_rt) +
           A3 * (1.0_rt - GAMI) / ((1.0_rt + GAMI) * (1.0_rt + GAMI))) -
           GAMI * GAMI * (C1 * G1 / ((G1 + GAMI) * (G1 + GAMI)) +
                          C2 * (G2 - GAMI * GAMI) / ((G2 + GAMI * GAMI) * (G2 + GAMI * GAMI)));
    PION = UION / 3.0_rt;
    PDRii = (4.0_rt * UION - CVii) / 9.0_rt; // p_{ii}  +  d p_{ii}  /  d ln\rho
    PDTii = CVii / 3.0_rt; // p_{ii}  +  d p_{ii}  /  d ln T
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void liqubc (amrex::Real RSI, amrex::Real TPT,
             amrex::Real& FQL, amrex::Real& UQL, amrex::Real& PQL,
             amrex::Real& CVQL, amrex::Real& PDTQL, amrex::Real& PDRQL)
{
    // Quantum corrections for a liquid OCP, LIQUBC (04.06.22).
    // RSI is the ion-sphere radius / ion Bohr radius.
    constexpr amrex::Real P1 = 0.351_rt;
    constexpr amrex::Real P2 = 0.294_rt;
    constexpr amrex::Real P3 = 90.0_rt;

    if (TPT <= 0.0_rt || RSI <= 0.0_rt) {
        amrex::Error("PC EOS: LIQUBC requires positive TPT and RSI");
    }
    FQL = 0.0_rt;
    UQL = 0.0_rt;
    PQL = 0.0_rt;
    CVQL = 0.0_rt;
    PDTQL = 0.0_rt;
    PDRQL = 0.0_rt;
    if (TPT < 1.e-19_rt) {
        return;
    }

    const amrex::Real C1 = P1 * RSI / (P3 + RSI);
    const amrex::Real C3 = std::sqrt(1.0_rt - C1 * C1 - P2 * P2);
    const amrex::Real D1 = P3 / (P3 + RSI);
    const amrex::Real C[3] = {C1, P2, C3};
    const amrex::Real D[3] = {D1, 0.0_rt, -(C1 / C3) * (C1 / C3) * D1};

    for (int i = 0; i < 3; ++i) {
        const amrex::Real TPTI = C[i] * TPT;
        const amrex::Real DI = D[i];
        amrex::Real FQLI, UQLI, CVQLI, PDTQLI, PDRQLI;
        if (TPTI < 2.e-3_rt) {
            FQLI = TPTI * TPTI / 24.0_rt;
            UQLI = 2.0_rt * FQLI;
            CVQLI = -UQLI;
            PDTQLI = -FQLI;
            PDRQLI = UQLI;
        }
        else {
            if (TPTI > 33.0_rt) {
                FQLI = 0.5_rt * TPTI - std::log(TPTI);
                UQLI = 0.5_rt * TPTI - 1.0_rt;
                CVQLI = -1.0_rt;
            }
            else {
                const amrex::Real ET = std::exp(-TPTI);
                const amrex::Real ET1 = -std::expm1(-TPTI);
                FQLI = std::log(ET1 / (ET * TPTI)) - 0.5_rt * TPTI;
                UQLI = TPTI / ET1 - 0.5_rt * TPTI - 1.0_rt;
                CVQLI = TPTI * TPTI * ET / (ET1 * ET1) - 1.0_rt;
            }
            PDTQLI = (0.5_rt - DI / 3.0_rt) * CVQLI;
            PDRQLI = 0.75_rt * UQLI - 0.25_rt * CVQLI -
                     0.5_rt * DI * (UQLI - CVQLI / 3.0_rt) -
                     RSI / (P3 + RSI) * DI / 9.0_rt * UQLI;
        }
        FQL += FQLI;
        UQL += UQLI;
        PQL += (0.5_rt - DI / 3.0_rt) * UQLI;
        CVQL += CVQLI;
        PDTQL += PDTQLI;
        PDRQL += PDRQLI;
    }
}

// Minimum ion charge is exclusive, as in the reference EOSFI22.
inline constexpr amrex::Real pc_ion_charge_cutoff = 0.1_rt;
inline constexpr amrex::Real pc_amu_over_me = 1822.88848_rt;

AMREX_GPU_HOST_DEVICE AMREX_INLINE
void eosfi22(int LIQSOL, amrex::Real CMI, amrex::Real Zion, amrex::Real RS, amrex::Real GAMI,
             amrex::Real& FC1, amrex::Real& UC1, amrex::Real& PC1, amrex::Real& SC1, amrex::Real& CV1,
             amrex::Real& PDT1, amrex::Real& PDR1, amrex::Real& FC2, amrex::Real& UC2, amrex::Real& PC2,
             amrex::Real& SC2, amrex::Real& CV2, amrex::Real& PDT2, amrex::Real& PDR2)
{
    // EOSFI22 (09.06.22), with the LIQUBC and ANHBC ion corrections.
    // Non - ideal parts of thermodynamic functions in the fully ionized plasma
    // Input: LIQSOL = 0 / 1(liquid / solid),
    //        Zion,CMI  -  ion charge and mass numbers,
    //        RS = r_s (electronic density parameter),
    //        GAMI = Gamma_i (ion coupling),
    // Output: FC1 and UC1  -  non - ideal "ii + ie + ee" contribution to the
    //         free and internal energies (per ion per kT),
    //         PC1  -  analogous contribution to pressure divided by (n_i kT),
    //         CV1  -  "ii + ie + ee" heat capacity per ion [units of k]
    //         PDT1 = (1 / n_i kT) * (d P_C / d ln T)_V
    //         PDR1 = (1 / n_i kT) * (d P_C / d ln\rho)_T
    // FC2,UC2,PC2,SC2,CV2  -  analogous to FC1,UC1,PC1,SC1,CV1, but including
    // the part corresponding to the ideal ion gas. This is useful for
    // preventing accuracy loss in some cases (e.g., when SC2 << SC1).
    // FC2 does not take into account the entropy of mixing S_{mix}: in a
    // mixture, S_{mix} / (N_i k) has to be added externally (see MELANGE9).
    // FC2 does not take into account the ion spin degeneracy either.
    // When needed, the spin term must be added to the entropy externally.

    const amrex::Real C53 = 5.0_rt / 3.0_rt;
    const amrex::Real C76 = 7.0_rt / 6.0_rt; // TINY excl.10.12.14

    if (LIQSOL != 1 && LIQSOL != 0) {
        printf("EOSFI22: invalid LIQSOL\n");
        exit(1);
    }
    if (CMI <= 0.1_rt) {
        printf("EOSFI22: too small CMI\n");
        exit(1);
    }
    if (Zion <= pc_ion_charge_cutoff) {
        printf("EOSFI22: too small Zion\n");
        exit(1);
    }
    if (RS <= 0.0_rt) {
        printf("EOSFI22: invalid RS\n");
        exit(1);
    }
    if (GAMI <= 0.0_rt) {
        printf("EOSFI22: invalid GAMI\n");
        exit(1);
    }

    amrex::Real GAME = GAMI / std::pow(Zion, C53);
    amrex::Real FXC, UXC, PXC, CVXC, SXC, PDTXC, PDRXC;
    excor7(RS, GAME, FXC, UXC, PXC, CVXC, SXC, PDTXC, PDRXC); // "ee"("xc")

    // Calculate "ii" part:
    amrex::Real COTPT = std::sqrt(3.0_rt / pc_amu_over_me / CMI) / std::pow(Zion, C76); // auxiliary coefficient
    amrex::Real TPT = GAMI / std::sqrt(RS) * COTPT;            // = T_p / T in the OCP
    amrex::Real FidION = 1.5_rt * std::log(TPT * TPT / GAMI) - 1.323515_rt;
    // 1.3235 = 1 + 0.5 * ln(6 / pi); FidION  =  F_{id.ion gas} / (N_i kT), but without
    // the term x_i ln x_i  =   - S_{mix} / (N_i k).

    amrex::Real FItot, UItot, PItot, CVItot, SCItot, PDTi, PDRi;
    amrex::Real FION, UION, PION, CVii, PDTii, PDRii;

    if (LIQSOL == 0) {               // liquid
        fition9(GAMI, FION, UION, PION, CVii, PDTii, PDRii);
        const amrex::Real RSI = 3.0_rt * (GAMI / TPT) * (GAMI / TPT);
        amrex::Real FQL, UQL, PQL, CVQL, PDTQL, PDRQL;
        liqubc(RSI, TPT, FQL, UQL, PQL, CVQL, PDTQL, PDRQL);
        FItot = FION + FidION + FQL;
        UItot = UION + 1.5_rt + UQL;
        PItot = PION + 1.0_rt + PQL;
        CVItot = CVii + 1.5_rt + CVQL;
        SCItot = UItot - FItot;
        PDTi = PDTii + 1.0_rt + PDTQL;
        // eos26.f adds PDTQL here as well. LIQUBC returns PDRQL for dP/dln(rho).
        PDRi = PDRii + 1.0_rt + PDRQL;
    }
    else {                           // solid
        amrex::Real Fharm, Uharm, Pharm, CVharm, Sharm, PDTharm, PDRharm;
        fharm12(GAMI, TPT, Fharm, Uharm, Pharm,
                CVharm, Sharm, PDTharm, PDRharm); // harm."ii"

        amrex::Real Fah, Uah, Pah, CVah, PDTah, PDRah;
        anhbc(GAMI, TPT, Fah, Uah, Pah, CVah, PDTah, PDRah);

        FItot = Fharm + Fah;
        FION = FItot - FidION;
        UItot = Uharm + Uah;
        UION = UItot - 1.5_rt; // minus 1.5 = ideal - gas, in order to get "ii"
        PItot = Pharm + Pah;
        PION = PItot - 1.0_rt; // minus 1 = ideal - gas
        PDTi = PDTharm + PDTah;
        PDRi = PDRharm + PDRah;
        PDTii = PDTi - 1.0_rt; // minus 1 = ideal - gas
        PDRii = PDRi - 1.0_rt; // minus 1 = ideal - gas
        CVItot = CVharm + CVah;
        SCItot = Sharm + Uah - Fah;
        CVii = CVItot - 1.5_rt; // minus 1.5 = ideal - gas
    }

    // Calculate "ie" part:

    amrex::Real FSCR, USCR, PSCR, S_SCR, CVSCR, PDTSCR, PDRSCR;
    if (LIQSOL == 1) {
        fscrsol8(RS, GAMI, Zion, TPT,
                 FSCR, USCR, PSCR, S_SCR, CVSCR, PDTSCR, PDRSCR);
    }
    else {
        fscrliq8(RS, GAME, Zion,
                 FSCR, USCR, PSCR, CVSCR, PDTSCR, PDRSCR);
        S_SCR = USCR - FSCR;
    }

    // Total excess quantities ("ii" + "ie" + "ee", per ion):
    amrex::Real FC0 = FSCR + Zion * FXC;
    amrex::Real UC0 = USCR + Zion * UXC;
    amrex::Real PC0 = PSCR + Zion * PXC;
    amrex::Real SC0 = S_SCR + Zion * SXC;
    amrex::Real CV0 = CVSCR + Zion * CVXC;
    amrex::Real PDT0 = PDTSCR + Zion * PDTXC;
    amrex::Real PDR0 = PDRSCR + Zion * PDRXC;

    FC1 = FION + FC0;
    UC1 = UION + UC0;
    PC1 = PION + PC0;
    SC1 = (UION - FION) + SC0;
    CV1 = CVii + CV0;
    PDT1 = PDTii + PDT0;
    PDR1 = PDRii + PDR0;

    // Total excess + ideal - ion quantities
    FC2 = FItot + FC0;
    UC2 = UItot + UC0;
    PC2 = PItot + PC0;
    SC2 = SCItot + SC0;
    CV2 = CVItot + CV0;
    PDT2 = PDTi + PDT0;
    PDR2 = PDRi + PDR0;
}

// Solid mixing requires Z2 >= Z1. Orient each pair locally so network
// species ordering is immaterial, and reject absent pairs before division.
AMREX_GPU_HOST_DEVICE AMREX_INLINE
amrex::Real pc_solid_pair (amrex::Real z1, amrex::Real z2,
                          amrex::Real x1, amrex::Real x2, amrex::Real game)
{
    constexpr amrex::Real tiny = 1.e-7_rt;
    constexpr amrex::Real c53 = 5.0_rt / 3.0_rt;
    if (x1 <= 0.0_rt || x2 <= 0.0_rt ||
        z1 <= pc_ion_charge_cutoff || z2 <= pc_ion_charge_cutoff || z1 == z2) {
        return 0.0_rt;
    }
    if (z2 < z1) {
        const auto ztmp = z1;
        z1 = z2;
        z2 = ztmp;
        const auto xtmp = x1;
        x1 = x2;
        x2 = xtmp;
    }
    const amrex::Real rz = z2 / z1;
    const amrex::Real f2 = x2 / (x1 + x2);
    const amrex::Real f1 = x1 / (x1 + x2);
    if (f1 < tiny || f2 < tiny) {
        return 0.0_rt;
    }
    const amrex::Real x = f2 / rz + (1.0_rt - 1.0_rt / rz) * std::pow(f2, rz);
    const amrex::Real gamma = std::pow(z1, c53) * game;
    amrex::Real delta = 0.012_rt * (1.0_rt - 1.0_rt / (rz * rz)) *
                       (f1 + f2 * std::pow(rz, c53));
    delta *= x / f2 * std::max(0.0_rt, 1.0_rt - x) / f1;
    return x1 * x2 * gamma * delta;
}

template <typename EOSState>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void melange9 (EOSState& state)
{
    // MELANGE9 (09.06.22) for a fully ionized electron-ion plasma mixture.
    // The phase criterion uses the effective ion coupling parameter.
    // The thermodynamic derivatives assume fixed composition.
    // Input: state.rho [g/cm^3], state.T [K], and state.xn (mass fractions).
    // Output: the available thermodynamic and electron fields in state, in CGS.
    // The chemical potential fit followed by ELECT11 gives an electron density
    // slightly different from the requested density (fit error < 0.4%). The
    // analytic derivatives below are those of the reference plasma EOS at this
    // fitted density, not exact derivatives through the approximate inverse fit.

    amrex::Real RHO = state.rho;
    amrex::Real T = state.T;

    // The application can raise the shared EOS floors. Use the PC limits
    // here so the inversion can evaluate an initial guess below those floors.
    if (!std::isfinite(RHO) || !std::isfinite(T) ||
        RHO < pc_min_density || RHO > pc_max_density ||
        T < eos_rp::pc_min_temp() || T > eos_rp::pc_max_temp()) {
#ifndef AMREX_USE_GPU
        std::cout << "density = " << RHO << std::endl;
        std::cout << "temperature = " << T << std::endl;
#endif
        amrex::Error("PC EOS: density or temperature outside configured bounds");
    }

    const amrex::Real TEMP = T / 315775.0_rt; // T in atomic units (Hartree / k)

    const amrex::Real TINY = 1.e-7_rt;
    const amrex::Real PI = std::numbers::pi;
    const amrex::Real C53 = 5.0_rt / 3.0_rt;
    const amrex::Real C13 = 1.0_rt / 3.0_rt;
    const amrex::Real GAMIMELT = 175.0_rt; // OCP value of Gamma_i for melting

    // MELANGE uses ion number fractions, while state.xn contains mass fractions.
    // x_i = (X_i / A_i) / sum_j(X_j / A_j).
    amrex::Real number_fractions[NumSpec];
    amrex::Real sum_molar = 0.0_rt;
    for (int i = 0; i < NumSpec; ++i) {
        if (!std::isfinite(state.xn[i]) || state.xn[i] < 0.0_rt) {
            amrex::Error("PC EOS: mass fractions must be finite and nonnegative");
        }
        number_fractions[i] = state.xn[i] / aion[i];
        sum_molar += number_fractions[i];
    }
    if (!std::isfinite(sum_molar) || sum_molar <= 0.0_rt) {
        amrex::Error("PC EOS: composition must have positive total abundance");
    }
    for (int i = 0; i < NumSpec; ++i) {
        number_fractions[i] /= sum_molar;
        // MELANGE9 checks ion charge only for species passed to the ion EOS.
        if (number_fractions[i] >= TINY && zion[i] <= pc_ion_charge_cutoff) {
            amrex::Error("PC EOS: species with number fraction >= 1.e-7 require Z > 0.1");
        }
    }

    // Calculation of average values:
    amrex::Real zbar = 0.0_rt;
    amrex::Real z2bar = 0.0_rt;
    amrex::Real Z52 = 0.0_rt;
    amrex::Real Z53 = 0.0_rt;
    amrex::Real Z321 = 0.0_rt; // corr.26.12.09
    amrex::Real abar = 0.0_rt;

    for (int i = 0; i < NumSpec; ++i) {
        zbar = zbar + number_fractions[i] * zion[i];
        z2bar = z2bar + number_fractions[i] * zion[i] * zion[i];
        amrex::Real Z13 = std::pow(zion[i], C13);
        Z53 = Z53 + number_fractions[i] * amrex::Math::powi<5>(Z13);
        Z52 = Z52 + number_fractions[i] * std::pow(zion[i], 2.5_rt);
        Z321 = Z321 + number_fractions[i] * zion[i] * std::pow(zion[i] + 1.0_rt, 1.5_rt); // 26.12.09
        abar = abar + number_fractions[i] * aion[i];
    }

    // (1) ideal electron gas (including relativity and degeneracy)
    amrex::Real DENS = RHO / 11.20587 * zbar / abar; // number density of electrons [au]
    amrex::Real CHI;
    chemfit(DENS, TEMP, CHI);

    // NB: CHI can be used as true input instead of RHO or DENS
    amrex::Real FEid, PEid, UEid, SEid, CVE, CHITE, CHIRE;
    amrex::Real DlnDH, DlnDT, DlnDHH, DlnDTT, DlnDHT;
    elect11(TEMP, CHI,
            DENS, FEid, PEid, UEid, SEid, CVE, CHITE, CHIRE,
            DlnDH, DlnDT, DlnDHH, DlnDTT, DlnDHT);

    // NB: at this point DENS is redefined (the difference can be ~0.1%)
    amrex::Real DTE = DENS * TEMP;
    amrex::Real PRESSE = PEid * DTE; // P_e [a.u.]
    amrex::Real UINTE = UEid * DTE; // U_e  /  V [a.u.]

    // (2) non - ideal Coulomb EIP
    amrex::Real RS = std::pow(0.75_rt / PI / DENS, C13); // r_s - electron density parameter
    amrex::Real GAME = 1.0_rt / RS / TEMP; // electron Coulomb parameter Gamma_e
    amrex::Real GAMImean = Z53 * GAME; // effective Gamma_i - ion Coulomb parameter

    const int LIQSOL = GAMImean < GAMIMELT ? 0 : 1;

    // Calculate partial thermodynamic quantities and combine them together:
    amrex::Real UINT = UINTE;
    amrex::Real PRESS = PRESSE;
    amrex::Real CVtot = CVE * DENS;
    amrex::Real Stot = SEid * DENS;
    amrex::Real PDLT = PRESSE * CHITE; // d P_e[a.u.]  /  d ln T
    amrex::Real PDLR = PRESSE * CHIRE; // d P_e[a.u.]  /  d ln\rho
    amrex::Real DENSI = DENS / zbar; // number density of all ions
    amrex::Real PRESSI = DENSI * TEMP; // ideal - ions total pressure (normalization)

    // Add Coulomb + xc nonideal contributions, and ideal free energy:
    for (int i = 0; i < NumSpec; ++i) {
        if (number_fractions[i] >= TINY) {
            amrex::Real Zion = zion[i];
            amrex::Real CMI = aion[i];
            amrex::Real GAMI = std::pow(Zion, C53) * GAME; // Gamma_i for given ion species
            amrex::Real DNI = DENSI * number_fractions[i]; // number density of ions of given type
            amrex::Real PRI = DNI * TEMP; //  =  ideal - ions partial pressure (normalization)

            amrex::Real FC1, UC1, PC1, SC1, CV1, PDT1, PDR1;
            amrex::Real FC2, UC2, PC2, SC2, CV2, PDT2, PDR2;

            eosfi22(LIQSOL, CMI, Zion, RS, GAMI,
                    FC1, UC1, PC1, SC1, CV1, PDT1, PDR1,
                    FC2, UC2, PC2, SC2, CV2, PDT2, PDR2);

            // First - order TD functions:
            UINT = UINT + UC2 * PRI; // internal energy density (e + i + Coul.)
            Stot = Stot + DNI * (SC2 - std::log(number_fractions[i])); //entropy per unit volume[a.u.]
            PRESS = PRESS + PC2 * PRI; // pressure (e + i + Coul.) [a.u.]

            // Second - order functions (they take into account compositional changes):
            CVtot = CVtot + DNI * CV2; // C_V (e + i + Coul.) /  V (optim.10.12.14)
            PDLT = PDLT + PRI * PDT2; // d P  /  d ln T
            PDLR = PDLR + PRI * PDR2; // d P  /  d ln\rho
        }
    }

    // Corrections to the linear mixing rule:
    amrex::Real FMIX, UMIX, PMIX, CVMIX, PDTMIX, PDRMIX;
    if (LIQSOL == 0) { // liquid phase
        cormix(RS, GAME, zbar, z2bar, Z52, Z53, Z321,
               FMIX, UMIX, PMIX, CVMIX, PDTMIX, PDRMIX);
    }
    else { // solid phase (only Madelung contribution) [22.12.12]
        FMIX = 0.0_rt;
        for (int i = 0; i < NumSpec; ++i) {
            for (int j = i+1; j < NumSpec; ++j) {
                FMIX += pc_solid_pair(zion[i], zion[j], number_fractions[i],
                                      number_fractions[j], GAME);
            }
        }

        UMIX = FMIX;
        PMIX = FMIX / 3.0_rt;
        CVMIX = 0.0_rt;
        PDTMIX = 0.0_rt;
        PDRMIX = FMIX / 2.25_rt;
    }

    UINT = UINT + UMIX * PRESSI;
    Stot = Stot + DENSI * (UMIX - FMIX);
    PRESS = PRESS + PMIX * PRESSI;
    CVtot = CVtot + DENSI * CVMIX;
    PDLT = PDLT + PRESSI * PDTMIX;
    PDLR = PDLR + PRESSI * PDRMIX;

    // Use one conversion factor for pressure, specific energies, entropy,
    // and specific heats, so the thermodynamic identities use consistent units.
    constexpr amrex::Real avo_eos = 6.0221417930e23_rt;
    constexpr amrex::Real k_B = 1.3806488e-16_rt;
    const amrex::Real N = avo_eos / abar; // ions per gram
    const amrex::Real Nk = N * k_B;
    const amrex::Real rhoinv = 1.0_rt / RHO;
    const amrex::Real Tinv = 1.0_rt / T;
    const amrex::Real pressure_scale = RHO * Nk * T / PRESSI;

    // Match Helmholtz's equilibrium radiation contribution and constants.
    // With separate radiation evolution, the EOS must not include photons.
    constexpr amrex::Real clight = 2.99792458e10_rt;
#ifdef RADIATION
    constexpr amrex::Real ssol = 0.0_rt;
#else
    constexpr amrex::Real ssol = 5.67051e-5_rt;
#endif
    constexpr amrex::Real asol = 4.0_rt * ssol / clight;
    amrex::Real prad = (asol / 3.0_rt) * T * T * T * T;
    if (eos_rp::prad_limiter_rho_c() > 0.0_rt && eos_rp::prad_limiter_delta_rho() > 0.0_rt) {
        prad *= 0.5_rt * (1.0_rt + std::tanh((RHO - eos_rp::prad_limiter_rho_c()) /
                                           eos_rp::prad_limiter_delta_rho()));
    }
    // As in Helmholtz, ignore density derivatives of the limiter itself.
    const amrex::Real dprad_dT = 4.0_rt * prad * Tinv;
    const amrex::Real erad = 3.0_rt * prad * rhoinv;

    // Coulomb corrections can drive the total pressure, including radiation,
    // to zero or below. Fall back to ideal electrons and ions for all plasma
    // quantities so the pressure, energy, entropy, and derivatives agree.
    if (eos_rp::pc_coulomb_fallback() && PRESS * pressure_scale + prad <= 0.0_rt) {
        amrex::Real ideal_ion_density = 0.0_rt;
        Stot = SEid * DENS;
        for (int i = 0; i < NumSpec; ++i) {
            if (number_fractions[i] >= TINY) {
                const amrex::Real DNI = DENSI * number_fractions[i];
                ideal_ion_density += DNI;
                if constexpr (has_entropy<EOSState>) {
                    // Sackur-Tetrode entropy using the partial density of each ion.
                    const amrex::Real inverse_lambda2 = pc_amu_over_me * aion[i] * TEMP / (2.0_rt * PI);
                    Stot += DNI * (2.5_rt + 1.5_rt * std::log(inverse_lambda2) - std::log(DNI));
                }
            }
        }
        const amrex::Real ideal_ion_pressure = ideal_ion_density * TEMP;
        PRESS = PRESSE + ideal_ion_pressure;
        UINT = UINTE + 1.5_rt * ideal_ion_pressure;
        CVtot = CVE * DENS + 1.5_rt * ideal_ion_density;
        PDLT = PRESSE * CHITE + ideal_ion_pressure;
        PDLR = PRESSE * CHIRE + ideal_ion_pressure;
    }

    // PDLT and PDLR are derivatives of pressure with respect to log T and log rho.
    const amrex::Real pressure = PRESS * pressure_scale + prad;
    const amrex::Real energy = (UINT / PRESSI) * Nk * T + erad;
    const amrex::Real entropy = (Stot / DENSI) * Nk + (prad * rhoinv + erad) * Tinv;
    const amrex::Real cv = (CVtot / DENSI) * Nk + 3.0_rt * dprad_dT * rhoinv;
    const amrex::Real dpdT = PDLT * pressure_scale * Tinv + dprad_dT;
    const amrex::Real dpdr = PDLR * pressure_scale * rhoinv;

    // Fixed-composition thermodynamic identities:
    // (de/drho)_T = (P - T (dP/dT)_rho) / rho^2,
    // (ds/drho)_T = -(dP/dT)_rho / rho^2.
    const amrex::Real dedr = (pressure - T * dpdT) * rhoinv * rhoinv;

    if constexpr (has_energy<EOSState>) {
        state.e = energy;
        state.dedT = cv;
        state.dedr = dedr;
        state.cv = cv;
    }
    if constexpr (has_pressure<EOSState>) {
        state.p = pressure;
        state.dpdT = dpdT;
        state.dpdr = dpdr;
        state.dpde = dpdT / cv;
        state.dpdr_e = dpdr - dpdT * dedr / cv;
        state.cp = cv + T * (dpdT * rhoinv) * (dpdT * rhoinv) / dpdr;
        // Recompute the response of the combined plasma + radiation EOS.
        const amrex::Real chit = T * dpdT / pressure;
        const amrex::Real chir = RHO * dpdr / pressure;
        state.gam1 = chir + chit * chit * pressure * rhoinv / (T * cv);
        state.cs = std::sqrt(state.gam1 * pressure * rhoinv);
    }
    if constexpr (has_enthalpy<EOSState>) {
        state.h = energy + pressure * rhoinv;
        state.dhdT = cv + dpdT * rhoinv;
        state.dhdr = dedr + dpdr * rhoinv - pressure * rhoinv * rhoinv;
    }
    if constexpr (has_entropy<EOSState>) {
        state.s = entropy;
        state.dsdT = cv * Tinv;
        state.dsdr = -dpdT * rhoinv * rhoinv;
    }

    state.abar = abar;
    state.zbar = zbar;
    state.y_e = zbar / abar;
    state.mu_e = abar / zbar;
    state.mu = abar / (1.0_rt + zbar);
    if constexpr (has_eta<EOSState>) {
        state.eta = CHI; // electron chemical potential excluding rest mass / kT
    }
    if constexpr (has_xne_xnp<EOSState>) {
        // Use the requested mass density, consistent with the CGS normalization
        // above, rather than the slightly different density returned by ELECT11.
        state.xne = RHO * N * zbar;
        state.xnp = 0.0_rt; // positrons are outside this model
    }
    if constexpr (has_pele_ppos<EOSState>) {
        state.pele = PEid * zbar * RHO * Nk * T; // ideal electron contribution
        state.ppos = 0.0_rt;
    }

}


template <typename I, typename T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void finalize_state (I input, T& state,
                     amrex::Real v_want, amrex::Real v1_want, amrex::Real v2_want)
{

    // nothing to do here

}


template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void actual_eos (T& state)
{
    melange9(state);
}

AMREX_INLINE
void actual_eos_init ()
{
    // Temperature limits are numerical guardrails.
    EOSData::set_mindens(pc_min_density);
    EOSData::set_maxdens(pc_max_density);
    EOSData::set_mintemp(eos_rp::pc_min_temp());
    EOSData::set_maxtemp(eos_rp::pc_max_temp());
    EOSData::set_minx(0.0_rt);
    if (!std::isfinite(EOSData::mintemp()) || !std::isfinite(EOSData::maxtemp()) ||
        EOSData::mintemp() <= 0.0_rt || EOSData::maxtemp() < EOSData::mintemp()) {
        amrex::Error("PC EOS: require 0 < pc_min_temp <= pc_max_temp, both finite");
    }
}

AMREX_INLINE
void actual_eos_finalize ()
{
}

template <typename I>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool is_input_valid (I input)
{
  static_assert(std::is_same<I, eos_input_t>::value, "input must be an eos_input_t");

  bool valid = true;

  if (input != eos_input_rt && input != eos_input_tg) {
      valid = false;
  }

  return valid;
}


#endif
