#ifndef SCREEN_H
#define SCREEN_H

// these need to be defined before screen_data.H is included
#define SCREEN_METHOD_null 0
#define SCREEN_METHOD_screen5 1
#define SCREEN_METHOD_chugunov2007 2
#define SCREEN_METHOD_chugunov2009 3
#define SCREEN_METHOD_chabrier1998 4
#define SCREEN_METHOD_debye_huckel 5

#include <cmath>
#include <iostream>
#include <string>
#include <string_view>
#include <type_traits>

#include <AMReX.H>
#include <AMReX_Algorithm.H>
#include <AMReX_Array.H>
#include <AMReX_Vector.H>
#include <AMReX_REAL.H>

#include <network_properties.H>
#include <microphysics_math.H>
#include <microphysics_autodiff.H>
#include <fundamental_constants.H>
#include <screen_data.H>
#include <extern_parameters.H>
#include <approx_math.H>

using namespace amrex::literals;

#if SCREEN_METHOD == SCREEN_METHOD_null
constexpr std::string_view screen_name = "null";
#elif SCREEN_METHOD == SCREEN_METHOD_screen5
constexpr std::string_view screen_name = "screen5";
#elif SCREEN_METHOD == SCREEN_METHOD_chugunov2007
constexpr std::string_view screen_name = "chugunov2007";
#elif SCREEN_METHOD == SCREEN_METHOD_chugunov2009
constexpr std::string_view screen_name = "chugunov2009";
#elif SCREEN_METHOD == SCREEN_METHOD_chabrier1998
constexpr std::string_view screen_name = "chabrier1998";
#elif SCREEN_METHOD == SCREEN_METHOD_debye_huckel
constexpr std::string_view screen_name = "debye_huckel";
#endif

// Gradient components are (T, M1, M2), where M1 = sum(Z_i Y_i) and
// M2 = sum(Z_i^2 Y_i) over ALL plasma species.  Density and the reacting
// pair's nuclear properties are held fixed when taking these derivatives.
using screening_dual_t = autodiff::dual_array<1, 3>;

template <typename number_t = amrex::Real>
struct plasma_state_t {
    number_t qlam0z;
    number_t taufac;
    number_t aa;
    number_t temp;
    number_t zbar;
    number_t z2bar;
    number_t n_e;
    number_t gamma_e_fac;
};

template <typename number_t>
inline
std::ostream& operator<< (std::ostream& o, plasma_state_t<number_t> const& pstate)
{
    o << "qlam0z   = " << pstate.qlam0z << std::endl;
    if constexpr (autodiff::detail::isDual<number_t>) {
        if constexpr (std::is_same_v<number_t, screening_dual_t>) {
            o << "qlam0zdt = " << autodiff::derivative(pstate.qlam0z)(1) << std::endl;
        } else {
            o << "qlam0zdt = " << autodiff::derivative(pstate.qlam0z) << std::endl;
        }
    }
    o << "taufac   = " << pstate.taufac << std::endl;
    if constexpr (autodiff::detail::isDual<number_t>) {
        if constexpr (std::is_same_v<number_t, screening_dual_t>) {
            o << "taufacdt = " << autodiff::derivative(pstate.taufac)(1) << std::endl;
        } else {
            o << "taufacdt = " << autodiff::derivative(pstate.taufac) << std::endl;
        }
    }
    o << "aa       = " << pstate.aa << std::endl;
    if constexpr (autodiff::detail::isDual<number_t>) {
        if constexpr (std::is_same_v<number_t, screening_dual_t>) {
            o << "daadt    = " << autodiff::derivative(pstate.aa)(1) << std::endl;
        } else {
            o << "daadt    = " << autodiff::derivative(pstate.aa) << std::endl;
        }
    }
    o << "temp     = " << pstate.temp << std::endl;
    o << "zbar     = " << pstate.zbar << std::endl;
    o << "z2bar    = " << pstate.z2bar << std::endl;
    o << "n_e      = " << pstate.n_e << std::endl;
    o << "gamma_e_fac = " << pstate.gamma_e_fac << std::endl;

    return o;
}

AMREX_FORCE_INLINE
void
screening_init() {

}

AMREX_FORCE_INLINE
void
screening_finalize() {

}

template <typename number_t, typename temp_t>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void
fill_plasma_state(plasma_state_t<number_t>& state, const temp_t& temp,
                  const amrex::Real dens, amrex::Array1D<amrex::Real, 1, NumSpec> const& y) {

    amrex::Real sum = 0.0_rt;
    for (int n = 1; n <= NumSpec; n++) {
        sum += y(n);
    }
    amrex::Real abar = 1.0_rt / sum;
    amrex::Real ytot = sum;

    number_t m1 = 0.0_rt;
    number_t m2 = 0.0_rt;
    for (int n = 1; n <= NumSpec; n++) {
        m1 += zion[n-1]*y(n);
        m2 += zion[n-1]*zion[n-1]*y(n);
    }

    number_t temp_ad = temp;
    if constexpr (std::is_same_v<number_t, screening_dual_t>) {
        // Seed the independent plasma moments, not individual abundances.
        // Although zbar and z2bar contain abar, it cancels from every
        // screening expression: rr*zbar = rho*M1, rr*(zbar+z2bar) =
        // rho*(M1+M2), and z2bar/zbar = M2/M1.  Thus no third composition
        // derivative (with respect to sum(Y_i) or abar) is needed.
        autodiff::seed_array(temp_ad, m1, m2);
    }

    // Part of Eq.6 in Itoh:1979
    // 4.248719e3 = (27*pi^2*e^4*m_u/(2*k_B*hbar^2))^(1/3)
    // the extra (1/3) to make tau -> tau/3
    const amrex::Real co2 = (1.0_rt/3.0_rt) * 4.248719e3_rt;

    number_t zbar = m1 * abar;
    number_t z2bar = m2 * abar;

    // ntot
    amrex::Real rr = dens * ytot;
    number_t tempi = 1.0_rt / temp_ad;

    // Part of Eq. 19 in Graboske:1973
    // pp = sqrt( \tilde{z}*(rho/u_I/T) )
    number_t pp = admath::sqrt(rr*tempi*(z2bar + zbar));

    // Part version of Eq. 19 in Graboske:1973
    state.qlam0z = 1.88e8_rt * tempi * pp;

    // Part of Eq.6 in Itoh:1979
    state.taufac = co2 * admath::cbrt(tempi);

    number_t xni = admath::cbrt(rr * zbar);

    // Part of Eq.4 in Itoh:1979
    // 2.27493e5 = e^2 / ( (3*m_u/(4pi))^(1/3) *k_B )
    state.aa = 2.27493e5_rt * tempi * xni;

    state.temp = temp_ad;
    state.zbar = zbar;
    state.z2bar = z2bar;

    // Electron number density
    // zbar * ntot works out to sum(z[i] * n[i]), after cancelling terms
    state.n_e = zbar * rr * static_cast<amrex::Real>(C::n_A);

    // precomputed part of Gamma_e, from Chugunov 2009 eq. 6
    constexpr amrex::Real gamma_e_constants =
        C::q_e * C::q_e * gcem::pow(4.0_rt * M_PI / 3.0_rt, 1.0_rt / 3.0_rt) / C::k_B;
    state.gamma_e_fac = gamma_e_constants * admath::cbrt(state.n_e);
}

template <typename number_t>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
number_t debye_huckel (const plasma_state_t<number_t>& state,
                       const scrn::screen_factors_t& scn_fac)
{
    // Calculates the Debye-Huckel enhancement factor for weak Coloumb coupling,
    // as listed in the Appendix of Chugunov and DeWitt 2009, PhRvC, 80, 014611

    // input:
    // state   = plasma state (T, rho, abar, zbar, etc.)
    // scn_fac = screening factors for A and Z

    amrex::Real z1z2 = scn_fac.z1 * scn_fac.z2;
    number_t z_ratio = state.z2bar / state.zbar;

    // Gamma_e from eq. 6
    number_t Gamma_e = state.gamma_e_fac / state.temp;

    // eq. A1
    number_t h_DH = z1z2 * admath::sqrt(3 * admath::powi<3>(Gamma_e) * z_ratio);

    // assume h >= 0.0
    return admath::max(h_DH, 0.0_rt);
}

#if SCREEN_METHOD == SCREEN_METHOD_screen5
template <typename number_t>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
number_t actual_screen5 (const plasma_state_t<number_t>& state,
                         const scrn::screen_factors_t& scn_fac)
{
    // this subroutine calculates screening factors and their derivatives
    // for nuclear reaction rates in the weak, intermediate and strong regimes.
    // based on graboske, dewit, grossman and cooper apj 181 457 1973 for
    // weak screening. based on alastuey and jancovici apj 226 1034 1978,
    // with plasma parameters from itoh et al apj 234 1079 1979, for strong
    // screening.

    // input:
    // state   = plasma state (T, rho, abar, zbar, etc.)
    // scn_fac = screening factors for A and Z


    // fact = 2^(1/3)
    constexpr amrex::Real fact    = 1.25992104989487e0_rt;
    constexpr amrex::Real gamefx  = 0.3e0_rt;          // lower gamma limit for intermediate screening
    constexpr amrex::Real gamefs  = 0.8e0_rt;          // upper gamma limit for intermediate screening
    constexpr amrex::Real inv_dg = 1.0_rt / (gamefs - gamefx);

    // Get the ion data based on the input index
    const amrex::Real z1 = scn_fac.z1;
    const amrex::Real z2 = scn_fac.z2;

    // calculate individual screening factors
    const amrex::Real bb = z1 * z2;
    number_t gamp = state.aa;

    // In Eq.4 in Itoh:1979, this term is 2*Z_1*Z_2/(Z_1^(1/3) + Z_2^(1/3))
    // However here we follow Wallace:1982 Eq. A13, which is Z_1*Z_2*(2/(Z_1+Z_2))^(1/3)

    amrex::Real qq = fact * bb * scn_fac.zs13inv;

    // Full Equation of Wallace:1982 Eq. A13

    number_t gamef = qq * gamp;

    // Full version of Eq.6 in Itoh:1979 with extra 1/3 factor
    // the extra 1/3 factor is there for convenience.
    // tau12 = Eq.6 / 3

    number_t tau12 = state.taufac * scn_fac.aznut;

    // alph12 = 3*gamma_ij/tau_ij

    number_t alph12 = gamef / tau12;


    // limit alph12 to 1.6 to prevent unphysical behavior.
    // See Introduction in Alastuey:1978

    // this should really be replaced by a pycnonuclear reaction rate formula
    if (alph12 > 1.6_rt) {
        alph12   = 1.6e0_rt;

        // redetermine previous factors if 3*gamma_ij/tau_ij > 1.6

        gamef    = 1.6e0_rt * tau12;

        qq = scn_fac.zs13/(fact * bb);
        gamp = gamef * qq;
    }

    // weak screening regime
    // Full version of Eq. 19 in Graboske:1973 by considering weak regime
    // and Wallace:1982 Eq. A14. Here the degeneracy factor is assumed to be 1.

    const number_t h12w = bb * state.qlam0z;

    number_t h12 = h12w;

    // intermediate and strong sceening regime

    if (gamef > gamefx) {

        // gamma_ij^(1/4)
        const number_t gamp14 = admath::sqrt(admath::sqrt(gamp));

        // Here we follow Eq. A9 in Wallace:1982
        // See Eq. 25 Alastuey:1978, Eq. 16 and 17 in Jancovici:1977 for reference
        const number_t cc = 0.896434e0_rt * gamp * scn_fac.zhat
            - 3.44740e0_rt * gamp14 * scn_fac.zhat2
            - 0.5551e0_rt * (admath::log(gamp) + scn_fac.lzav)
            - 2.996e0_rt;

        // (3gamma_ij/tau_ij)^3
        const number_t a3 = alph12 * alph12 * alph12;

        // Part of Eq. 28 in Alastuey:1978
        const number_t rr = (5.0_rt/32.0_rt) - alph12*(0.014e0_rt + 0.0128e0_rt*alph12);

        // Part of Eq. 28 in Alastuey:1978
        const number_t ss = tau12*rr;

        // Part of Eq. 31 in Alastuey:1978
        const number_t tt = -0.0098e0_rt + 0.0048e0_rt*alph12;

        // Part of Eq. 31 in Alastuey:1978
        const number_t uu = 0.0055e0_rt + alph12*tt;

        // Part of Eq. 31 in Alastuey:1978
        const number_t vv = gamef * alph12 * uu;

        // Exponent of Eq. 32 in Alastuey:1978, which uses Eq.28 and Eq.31
        // Strong screening factor
        h12 = cc - a3 * (ss + vv);

        // See conclusion and Eq. 34 in Alastuey:1978
        // This is an extra factor to account for quantum effects
        // In extreme case, limit to 0.77, see conclusion in Alastuey:1978

        const number_t xlgfac = admath::max(1.0_rt - 0.0562e0_rt*a3, 0.77_rt);

        // Include the extra factor that accounts for quantum effects
        h12 += admath::log(xlgfac);

        // If gamma_ij < upper limit of intermediate regime
        // then it is in the intermediate regime, else strong screening.
        if (gamef <= gamefs) {
            const number_t weight1 =  inv_dg * (gamefs - gamef);
            const number_t weight2 = inv_dg * (gamef - gamefx);

            // Then the screening factor is a combination
            // of the strong and weak screening factor.
            h12 = h12w * weight1 + h12 * weight2;
        }

        // end of intermediate and strong screening
    }

    // further limit to avoid the pycnonuclear regime
    return admath::max(h12, 0.0_rt);
}

#elif SCREEN_METHOD == SCREEN_METHOD_chugunov2007
template <typename number_t>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
number_t chugunov2007 (const plasma_state_t<number_t>& state,
                     const scrn::screen_factors_t& scn_fac)
{
    // Calculates screening factors based on Chugunov et al. 2007, following the
    // the approach in Yakovlev 2006 to extend to a multi-component plasma.
    //
    // References:
    //   Chugunov, DeWitt, and Yakovlev 2007, PhRvD, 76, 025028
    //   Yakovlev, Gasques, Afanasjev, Beard, and Wiescher 2006, PhRvC, 74, 035803
    //   Chugunov and DeWitt 2009, PhRvC, 80, 014611

    // input:
    // state   = plasma state (T, rho, abar, zbar, etc.)
    // scn_fac = screening factors for A and Z

    // Plasma temperature T_p
    // This formula comes from working backwards from zeta_ij (Chugunov 2009 eq. 12)
    // through Chugunov 2007 eq. 3 to Chugunov 2007 eq. 2.
    // Ultimately, the changes from the expression in Chugunov 2007 are:
    //   Z^2 -> Z1 * Z2
    //   n_i -> n_e / ztilde^3, where ztilde = (Z1^(1/3) + Z2^(1/3)) / 2
    //   m_i -> 2 mu12 (reduced mass)
    // This prescription reduces to the expressions from Chugunov 2007 in the case
    // of an OCP, and to Chugunov 2009 in the case of a binary ionic mixture.
    // This also matches Yakovlev et al. 2006, eq. 10.
    //
    // For reference, MESA r21.12.1 does:
    //   Z^2 -> Z1 * Z2
    //   n_i -> n_e / zbar (=ntot)
    //   m_i -> m_u * abar
    // Sam Jones' Fortran implementation (linked in issue #146) does:
    //   Z^2 -> zbar^2
    //   n_i -> ntot
    //   m_i -> m_u * abar
    const amrex::Real mu12 = scn_fac.a1 * scn_fac.a2 / (scn_fac.a1 + scn_fac.a2);
    const amrex::Real z_factor = scn_fac.z1 * scn_fac.z2;
    const number_t n_i = state.n_e / scn_fac.ztilde3;
    const amrex::Real m_i = 2.0_rt * mu12 / C::n_A;

    constexpr amrex::Real T_p_factor = C::hbar/C::k_B*C::q_e*gcem::sqrt(4.0_rt*GCEM_PI);
    number_t T_p = T_p_factor * admath::sqrt(z_factor * n_i / m_i);

    // Normalized temperature
    number_t T_norm = state.temp / T_p;

    // The fit has only been verified down to T ~ 0.1 T_p, below which the rate
    // should be nearly temperature-independent (in the pycnonuclear regime),
    // and we clip the temperature to 0.1 T_p at small T.
    // start the transition here
    constexpr amrex::Real T_norm_fade = 0.2_rt;
    constexpr amrex::Real T_norm_min = 0.1_rt;

    if (T_norm < T_norm_min) {
        // clip temperature to the minimum value
        T_norm = T_norm_min;
    } else if (T_norm <= T_norm_fade) {
        // blend using a cosine, after MESA
        constexpr amrex::Real delta_T = T_norm_fade - T_norm_min;
        number_t tmp = M_PI * (T_norm - T_norm_min) / delta_T;
        number_t f = 0.5_rt * (1.0_rt - admath::cos(tmp));
        T_norm = (1.0_rt - f) * T_norm_min + f * T_norm;
    }
    number_t inv_T_norm = 1.0_rt / T_norm;

    // Coulomb coupling parameter from Yakovlev 2006 eq. 10
    number_t Gamma = state.gamma_e_fac*scn_fac.z1*scn_fac.z2 / (scn_fac.ztilde*T_p) * inv_T_norm;

    // The fit for Gamma is only applicable up to ~600, so smoothly cap its value
    constexpr amrex::Real Gamma_fade = 590;
    constexpr amrex::Real Gamma_max = 600;

    if (Gamma > Gamma_max) {
        // clip Gamma to the max value
        Gamma = Gamma_max;
    } else if (Gamma >= Gamma_fade) {
        // blend using a cosine, after MESA
        constexpr amrex::Real delta_gamma = Gamma_max - Gamma_fade;
        number_t tmp = M_PI * (Gamma - Gamma_fade) / delta_gamma;
        number_t f = 0.5_rt * (1.0_rt - admath::cos(tmp));
        Gamma = (1.0_rt - f) * Gamma + f * Gamma_max;
    }

    // Chugunov 2007 eq. 3
    constexpr amrex::Real zeta_factor = 4.0_rt / (3.0_rt * GCEM_PI*GCEM_PI);
    number_t zeta = admath::cbrt(zeta_factor * (inv_T_norm*inv_T_norm));

    // Gamma tilde from Chugunov 2007 eq. 21
    constexpr amrex::Real fit_alpha = 0.022_rt;
    number_t fit_beta = 0.41_rt - 0.6_rt / Gamma;
    number_t fit_gamma = 0.06_rt + 2.2_rt / Gamma;
    // Polynomial term in Gamma tilde
    number_t poly = 1.0_rt + zeta*(fit_alpha + zeta*(fit_beta + fit_gamma*zeta));

    number_t gamtilde = Gamma / admath::cbrt(poly);

    // fit parameters just after Chugunov 2007 eq. 19
    constexpr amrex::Real A1 = 2.7822_rt;
    constexpr amrex::Real A2 = 98.34_rt;
    constexpr amrex::Real A3 = gcem::sqrt(3.0_rt) - A1 / gcem::sqrt(A2);
    constexpr amrex::Real B1 = -1.7476_rt;
    constexpr amrex::Real B2 = 66.07_rt;
    constexpr amrex::Real B3 = 1.12_rt;
    constexpr amrex::Real B4 = 65_rt;
    number_t gamtilde2 = gamtilde * gamtilde;

    // Chugunov 2007 eq. 19
    number_t term1 = 1.0_rt / admath::sqrt(A2 + gamtilde);
    number_t term2 = 1.0_rt / (1.0_rt + gamtilde);
    number_t term3 = gamtilde2 / (B2 + gamtilde);
    number_t term4 = gamtilde2 / (B4 + gamtilde2);

    number_t inner = A1 * term1 + A3 * term2;
    number_t h = admath::pow(gamtilde, 1.5_rt) * inner + B1 * term3 + B3 * term4;

    // assume h >= 0.0
    return admath::max(h, 0.0_rt);
}

#elif SCREEN_METHOD == SCREEN_METHOD_chugunov2009
template <typename number_t>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
number_t chugunov2009_f0 (const number_t& gamma)
{
    // Calculates the free energy per ion in a OCP, from Chugunov and DeWitt 2009
    // equation 24.

    // fit parameters
    constexpr amrex::Real A1 = -0.907_rt;
    constexpr amrex::Real A2 = 0.62954_rt;
    constexpr amrex::Real A3 = -gcem::sqrt(3.0_rt) / 2.0_rt - A1 / gcem::sqrt(A2);
    constexpr amrex::Real B1 = 0.00456_rt;
    constexpr amrex::Real B2 = 211.6_rt;
    constexpr amrex::Real B3 = -1e-4_rt;
    constexpr amrex::Real B4 = 0.00462_rt;
    number_t gamma_12 = admath::sqrt(gamma);

    number_t term1 = gamma_12 * admath::sqrt(A2 + gamma);
    number_t term2 = admath::log(admath::sqrt(gamma / A2) + admath::sqrt(1.0_rt + gamma / A2));
    number_t term3 = gamma_12 - admath::fast_atan(gamma_12);
    number_t term4 = admath::log(1.0_rt + gamma / B2);
    number_t term5 = admath::log(1.0_rt + gamma * gamma / B4);

    return A1*(term1 - A2*term2) + 2.0_rt*A3*term3 + B1*(gamma - B2*term4) + 0.5_rt*B3*term5;
}

template <typename number_t>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
number_t chugunov2009 (const plasma_state_t<number_t>& state,
                     const scrn::screen_factors_t& scn_fac)
{
    // Calculates screening factors based on Chugunov and DeWitt 2009, PhRvC, 80, 014611

    // input:
    // state   = plasma state (T, rho, abar, zbar, etc.)
    // scn_fac = screening factors for A and Z

    const amrex::Real z1z2 = scn_fac.z1 * scn_fac.z2;
    const amrex::Real zcomp = scn_fac.z1 + scn_fac.z2;

    // Gamma_e from eq. 6
    number_t Gamma_e = state.gamma_e_fac / state.temp;

    // Coulomb coupling parameters for ions and compound nucleus, eqs. 7 & 9
    number_t Gamma_1 = Gamma_e * scn_fac.z1_53;
    number_t Gamma_2 = Gamma_e * scn_fac.z2_53;
    number_t Gamma_comp = Gamma_e * scn_fac.zs53;

    number_t Gamma_12 = Gamma_e * z1z2 / scn_fac.ztilde;

    // Coulomb barrier penetrability, eq. 10

    constexpr amrex::Real tau_factor = gcem::pow(
        27.0_rt/2.0_rt * amrex::Math::powi<2>(M_PI*C::q_e*C::q_e/C::hbar)
        / (C::n_A*C::k_B), 1.0_rt/3.0_rt);

    number_t tau_12 = tau_factor * scn_fac.aznut / admath::cbrt(state.temp);

    // eq. 12
    number_t zeta = 3.0_rt * Gamma_12 / tau_12;

    // additional fit parameters, eq. 25
    amrex::Real y_12 = 4.0_rt * z1z2 / (zcomp * zcomp);
    amrex::Real c1 = 0.013_rt * y_12 * y_12;
    amrex::Real c2 = 0.406_rt * std::pow(y_12, 0.14_rt);
    number_t c3 = 0.062_rt * std::pow(y_12, 0.19_rt) + 1.8_rt / Gamma_12;

    number_t t_12 = admath::cbrt(1.0_rt + zeta*(c1 + zeta*(c2 + c3*zeta)));

    // strong screening enhancement factor, eq. 23, replacing tau_ij with t_ij
    // Using Gamma/tau_ij gives extremely low values, while Gamma/t_ij gives
    // values similar to those from Chugunov 2007.
    auto term1 = chugunov2009_f0<number_t>(Gamma_1 / t_12);
    auto term2 = chugunov2009_f0<number_t>(Gamma_2 / t_12);
    auto term3 = chugunov2009_f0<number_t>(Gamma_comp / t_12);
    number_t h_fit = term1 + term2 - term3;

    // weak screening correction term, eq. A3
    number_t corr_C = 3.0_rt*z1z2 * admath::sqrt(state.z2bar/state.zbar) /
                         (scn_fac.zs52 - scn_fac.z1_52 - scn_fac.z2_52);

    // corrected enhancement factor, eq. A4
    number_t Gamma_12_2 = Gamma_12 * Gamma_12;
    number_t h12 = (corr_C + Gamma_12_2) / (1.0_rt + Gamma_12_2) * h_fit;

    // assume h >= 0.0
    return admath::max(h12, 0.0_rt);
}

#elif SCREEN_METHOD == SCREEN_METHOD_chabrier1998
template <typename number_t>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
number_t chabrier1998_helmholtz_F(const number_t& gamma) {
    // Helmholtz free energy, See Chabrier & Potekhin 1998 Eq. 28

    // Fitted parameters, see Chabrier & Potekhin 1998 Sec.IV

    constexpr amrex::Real A_1 = -0.9052_rt;
    constexpr amrex::Real A_2 = 0.6322_rt;
    constexpr amrex::Real A_2i = 1.0_rt / A_2;
    constexpr amrex::Real sqrt_A2 = gcem::sqrt(A_2);
    constexpr amrex::Real sqrt_A2i = 1.0_rt / sqrt_A2;
    constexpr amrex::Real A_3 = -0.5_rt * gcem::sqrt(3.0_rt) - A_1 * sqrt_A2i;

    // Compute the square root terms individually, for simpler code
    const number_t sqrt_gamma = admath::sqrt(gamma);
    const number_t term3 = admath::sqrt(1.0_rt + gamma * A_2i);
    const number_t term1 = sqrt_gamma * sqrt_A2 * term3;
    const number_t term2 = sqrt_gamma * sqrt_A2i;

    return A_1 * (term1 - A_2 * admath::log(term2 + term3)) +
           2.0_rt * A_3 * (sqrt_gamma - admath::fast_atan(sqrt_gamma));
}

template <typename number_t>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
number_t chabrier1998 (const plasma_state_t<number_t>& state,
                       const scrn::screen_factors_t& scn_fac)
{
    // Calculates screening factors based on Chabrier & Potekhin 1998,
    // Calder2007 and partly screen5 routine mentioned in Alastuey 1978.

    // This screening is valid for weak screening: Gamma < 0.1
    // and strong screening: 1 <= Gamma <= 160
    // Reference:
    //            Chabrier & Potekhin 1998, PhRvE, 58, 4941
    //            Calder 2007, doi:10.1086/510709
    //            Wallace & Woosley 1982
    //            Alastuey 1978

    // Eq. 2 in Chabrier & Potekhin 1998
    number_t Gamma_e = state.gamma_e_fac / state.temp;

    // See Calder2007 appendix Eq. A9
    number_t Gamma1 = Gamma_e * scn_fac.z1_53;
    number_t Gamma2 = Gamma_e * scn_fac.z2_53;
    number_t Gamma12 = Gamma_e * scn_fac.zs53;

    // Helmholtz free energy
    number_t f1 = chabrier1998_helmholtz_F(Gamma1);
    number_t f2 = chabrier1998_helmholtz_F(Gamma2);
    number_t f12 = chabrier1998_helmholtz_F(Gamma12);

    // Now we add quantum correction terms discussed in Alastuey 1978.
    // Notice in Alastuey 1978, they have a different classical term,
    // which is implemented in the strong screening limit of our screen5 routine.
    number_t quantum_corr_1 = 0.0_rt;
    number_t quantum_corr_2 = 0.0_rt;

    if (screening_rp::enable_chabrier1998_quantum_corr()) {
        // See Wallace1982, Eq. A13
        constexpr amrex::Real CBRT_2 = gcem::pow(2.0_rt, 1.0_rt/3.0_rt);
        number_t Gamma_eff = CBRT_2 * scn_fac.z1 * scn_fac.z2 *
                           scn_fac.zs13inv * Gamma_e;

        // TAU/3, see Wallace1982, Eq. A2
        number_t tau12 = state.taufac * scn_fac.aznut;

        // see Calder 2007 Eq. A8
        number_t b_fac = Gamma_eff / tau12;

        // Quantum correction terms (same as screen5)
        //see Calder 2007 Eq.A8 and Alastuey1978, Eq. 24 and 31
        quantum_corr_1 = -tau12 * (5.0_rt/32.0_rt * admath::powi<3>(b_fac) -
                                   0.014_rt * admath::powi<4>(b_fac) -
                                   0.128_rt * admath::powi<5>(b_fac));

        quantum_corr_2 = -Gamma_eff * (0.0055_rt * admath::powi<4>(b_fac) -
                                       0.0098_rt * admath::powi<5>(b_fac) +
                                       0.0048_rt * admath::powi<6>(b_fac));
    }
    // See Calder2007 Appendix Eq. A8.
    // f1 + f2 - f12 gives the classical terms
    // The difference between this and strong screening of screen5
    // is that we replaced the classical term which is f1 + f2 - f12
    // using results from Chabrier&Potekhin1998.

    number_t h12 = f1 + f2 - f12 + quantum_corr_1 + quantum_corr_2;

    // assume h >= 0.0
    return admath::max(h12, 0.0_rt);
}
#endif

template <typename number_t>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
number_t actual_log_screen(const plasma_state_t<number_t>& state,
                           const scrn::screen_factors_t& scn_fac)
{
    number_t log_scor = 0.0_rt;
#if SCREEN_METHOD == SCREEN_METHOD_null
    // null screening
    amrex::ignore_unused(state, scn_fac);
    return log_scor;
#endif
    if (screening_rp::enable_debye_huckel_skip()) {
        log_scor = debye_huckel(state, scn_fac);
        if (log_scor <= screening_rp::debye_huckel_skip_threshold()) {
            return log_scor;
        }
    }
#if SCREEN_METHOD == SCREEN_METHOD_debye_huckel
    log_scor = debye_huckel(state, scn_fac);
#elif SCREEN_METHOD == SCREEN_METHOD_screen5
    log_scor = actual_screen5(state, scn_fac);
#elif SCREEN_METHOD == SCREEN_METHOD_chugunov2007
    log_scor = chugunov2007(state, scn_fac);
#elif SCREEN_METHOD == SCREEN_METHOD_chugunov2009
    log_scor = chugunov2009(state, scn_fac);
#elif SCREEN_METHOD == SCREEN_METHOD_chabrier1998
    log_scor = chabrier1998(state, scn_fac);
#endif
    return log_scor;
}

template <typename number_t>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void actual_log_screen(const plasma_state_t<number_t>& state,
                       const scrn::screen_factors_t& scn_fac,
                       amrex::Real& log_scor, amrex::Real& log_scordt)
{
    number_t log_scor_dual;
    log_scor_dual = actual_log_screen(state, scn_fac);
    if constexpr (autodiff::detail::isDual<number_t>) {
        log_scor = autodiff::val(log_scor_dual);
        if constexpr (std::is_same_v<number_t, screening_dual_t>) {
            log_scordt = autodiff::derivative(log_scor_dual)(1);
        } else {
            log_scordt = autodiff::derivative(log_scor_dual);
        }
    } else {
        log_scor = log_scor_dual;
        log_scordt = std::numeric_limits<amrex::Real>::quiet_NaN();
    }
}

template <typename number_t>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
number_t actual_screen(const plasma_state_t<number_t>& state,
                       const scrn::screen_factors_t& scn_fac)
{
    number_t log_scor = actual_log_screen(state, scn_fac);
    if (log_scor <= 0.0) {
        return 1.0_rt;
    }

    // Machine limit output
    constexpr amrex::Real log_scor_max = 300.0_rt;
    log_scor = admath::min(log_scor, log_scor_max);

    return admath::exp(log_scor);
}

template <typename number_t>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void actual_screen(const plasma_state_t<number_t>& state,
                   const scrn::screen_factors_t& scn_fac,
                   amrex::Real& scor, amrex::Real& scordt)
{
    number_t scor_dual;
    scor_dual = actual_screen(state, scn_fac);
    if constexpr (autodiff::detail::isDual<number_t>) {
        scor = autodiff::val(scor_dual);
        if constexpr (std::is_same_v<number_t, screening_dual_t>) {
            scordt = autodiff::derivative(scor_dual)(1);
        } else {
            scordt = autodiff::derivative(scor_dual);
        }
    } else {
        scor = scor_dual;
        scordt = std::numeric_limits<amrex::Real>::quiet_NaN();
    }
}

// These overloads expose all three partial derivatives in one evaluation.
// For h = log_scor, dh/dY_j = Z_j*dh/dM1 + Z_j^2*dh/dM2.
// The same chain rule applies to scor.  Calling actual_screen preserves
// its clipping policy, including zero derivatives when the factor is capped.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void actual_log_screen(const plasma_state_t<screening_dual_t>& state,
                       const scrn::screen_factors_t& scn_fac,
                       amrex::Real& log_scor, amrex::Real& log_scordt,
                       amrex::Real& log_scordM1, amrex::Real& log_scordM2)
{
    const screening_dual_t result = actual_log_screen(state, scn_fac);
    log_scor = autodiff::val(result);
    const auto& grad = autodiff::derivative(result);
    log_scordt = grad(1);
    log_scordM1 = grad(2);
    log_scordM2 = grad(3);
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void actual_screen(const plasma_state_t<screening_dual_t>& state,
                   const scrn::screen_factors_t& scn_fac,
                   amrex::Real& scor, amrex::Real& scordt,
                   amrex::Real& scordM1, amrex::Real& scordM2)
{
    const screening_dual_t result = actual_screen(state, scn_fac);
    scor = autodiff::val(result);
    const auto& grad = autodiff::derivative(result);
    scordt = grad(1);
    scordM1 = grad(2);
    scordM2 = grad(3);
}

#endif
