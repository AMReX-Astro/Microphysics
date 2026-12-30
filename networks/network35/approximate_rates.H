#ifndef APPROXIMATE_RATES_H
#define APPROXIMATE_RATES_H

#include <AMReX.H>
#include <AMReX_Print.H>

#include <tfactors.H>
#include <actual_network.H>
#include <rate_type.H>

namespace approximate_rates {

    using namespace Rates;
    using namespace Species;

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Fe52_n_n_to_Fe54_approx(T& rate_eval, const amrex::Real rho, const amrex::Array1D<amrex::Real, 1, NumSpec>& Y) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real drate_dYN{};
        amrex::Real Yn = Y(N);
        amrex::Real r2_ng = rate_eval.screened_rates(k_Fe53_n_to_Fe54_reaclib);
        amrex::Real r1_gn = rate_eval.screened_rates(k_Fe53_to_n_Fe52_reaclib);
        amrex::Real dd = 1.0_rt / (rho * Yn * r2_ng + r1_gn);
        amrex::Real r1_ng = rate_eval.screened_rates(k_Fe52_n_to_Fe53_reaclib);
        rate = 2.0_rt * r1_ng * r2_ng * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real dr1dT_ng = rate_eval.dscreened_rates_dT(k_Fe52_n_to_Fe53_reaclib);
            amrex::Real dr2dT_ng = rate_eval.dscreened_rates_dT(k_Fe53_n_to_Fe54_reaclib);
            amrex::Real dr1dT_gn = rate_eval.dscreened_rates_dT(k_Fe53_to_n_Fe52_reaclib);
            drate_dT = 2.0_rt * (dr1dT_ng * r2_ng * dd + r1_ng * dr2dT_ng * dd - r1_ng * r2_ng * dd * dd * (rho * Yn * dr2dT_ng + dr1dT_gn));
            drate_dYN = -rate * dd * rho * r2_ng;
        }
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.drate_Fe52_n_n_to_Fe54_approx_dYN = drate_dYN;
        }
        rate_eval.screened_rates(k_Fe52_n_n_to_Fe54_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Fe52_n_n_to_Fe54_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Fe54_to_Fe52_n_n_approx(T& rate_eval, const amrex::Real rho, const amrex::Array1D<amrex::Real, 1, NumSpec>& Y) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real drate_dYN{};
        amrex::Real Yn = Y(N);
        amrex::Real r2_ng = rate_eval.screened_rates(k_Fe53_n_to_Fe54_reaclib);
        amrex::Real r1_gn = rate_eval.screened_rates(k_Fe53_to_n_Fe52_reaclib);
        amrex::Real dd = 1.0_rt / (rho * Yn * r2_ng + r1_gn);
        amrex::Real r2_gn = rate_eval.screened_rates(k_Fe54_to_n_Fe53_reaclib);
        rate = r1_gn * r2_gn * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real dr1dT_gn = rate_eval.dscreened_rates_dT(k_Fe53_to_n_Fe52_reaclib);
            amrex::Real dr2dT_gn = rate_eval.dscreened_rates_dT(k_Fe54_to_n_Fe53_reaclib);
            amrex::Real dr2dT_ng = rate_eval.dscreened_rates_dT(k_Fe53_n_to_Fe54_reaclib);
            drate_dT = dr1dT_gn * r2_gn * dd + r1_gn * dr2dT_gn * dd - r1_gn * r2_gn * dd * dd * (rho * Yn * dr2dT_ng + dr1dT_gn);
            drate_dYN = -rate * dd * rho * r2_ng;
        }
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.drate_Fe54_to_Fe52_n_n_approx_dYN = drate_dYN;
        }
        rate_eval.screened_rates(k_Fe54_to_Fe52_n_n_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Fe54_to_Fe52_n_n_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Fe54_n_n_to_Fe56_approx(T& rate_eval, const amrex::Real rho, const amrex::Array1D<amrex::Real, 1, NumSpec>& Y) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real drate_dYN{};
        amrex::Real Yn = Y(N);
        amrex::Real r2_ng = rate_eval.screened_rates(k_Fe55_n_to_Fe56_reaclib);
        amrex::Real r1_gn = rate_eval.screened_rates(k_Fe55_to_n_Fe54_reaclib);
        amrex::Real dd = 1.0_rt / (rho * Yn * r2_ng + r1_gn);
        amrex::Real r1_ng = rate_eval.screened_rates(k_Fe54_n_to_Fe55_reaclib);
        rate = 2.0_rt * r1_ng * r2_ng * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real dr1dT_ng = rate_eval.dscreened_rates_dT(k_Fe54_n_to_Fe55_reaclib);
            amrex::Real dr2dT_ng = rate_eval.dscreened_rates_dT(k_Fe55_n_to_Fe56_reaclib);
            amrex::Real dr1dT_gn = rate_eval.dscreened_rates_dT(k_Fe55_to_n_Fe54_reaclib);
            drate_dT = 2.0_rt * (dr1dT_ng * r2_ng * dd + r1_ng * dr2dT_ng * dd - r1_ng * r2_ng * dd * dd * (rho * Yn * dr2dT_ng + dr1dT_gn));
            drate_dYN = -rate * dd * rho * r2_ng;
        }
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.drate_Fe54_n_n_to_Fe56_approx_dYN = drate_dYN;
        }
        rate_eval.screened_rates(k_Fe54_n_n_to_Fe56_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Fe54_n_n_to_Fe56_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Fe56_to_Fe54_n_n_approx(T& rate_eval, const amrex::Real rho, const amrex::Array1D<amrex::Real, 1, NumSpec>& Y) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real drate_dYN{};
        amrex::Real Yn = Y(N);
        amrex::Real r2_ng = rate_eval.screened_rates(k_Fe55_n_to_Fe56_reaclib);
        amrex::Real r1_gn = rate_eval.screened_rates(k_Fe55_to_n_Fe54_reaclib);
        amrex::Real dd = 1.0_rt / (rho * Yn * r2_ng + r1_gn);
        amrex::Real r2_gn = rate_eval.screened_rates(k_Fe56_to_n_Fe55_reaclib);
        rate = r1_gn * r2_gn * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real dr1dT_gn = rate_eval.dscreened_rates_dT(k_Fe55_to_n_Fe54_reaclib);
            amrex::Real dr2dT_gn = rate_eval.dscreened_rates_dT(k_Fe56_to_n_Fe55_reaclib);
            amrex::Real dr2dT_ng = rate_eval.dscreened_rates_dT(k_Fe55_n_to_Fe56_reaclib);
            drate_dT = dr1dT_gn * r2_gn * dd + r1_gn * dr2dT_gn * dd - r1_gn * r2_gn * dd * dd * (rho * Yn * dr2dT_ng + dr1dT_gn);
            drate_dYN = -rate * dd * rho * r2_ng;
        }
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.drate_Fe56_to_Fe54_n_n_approx_dYN = drate_dYN;
        }
        rate_eval.screened_rates(k_Fe56_to_Fe54_n_n_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Fe56_to_Fe54_n_n_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_C12_C12_to_Mg24_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pY = rate_eval.screened_rates(k_Na23_p_to_C12_C12_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_Na23_p_to_He4_Ne20_reaclib);
        amrex::Real r_pg = rate_eval.screened_rates(k_Na23_p_to_Mg24_reaclib);
        amrex::Real dd = 1.0_rt / (r_pY + r_pa + r_pg);
        amrex::Real r_Yg = 0.0_rt;
        amrex::Real r_Yp = rate_eval.screened_rates(k_C12_C12_to_p_Na23_reaclib);
        rate = r_Yg + r_Yp * r_pg * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_pY = rate_eval.dscreened_rates_dT(k_Na23_p_to_C12_C12_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_Na23_p_to_He4_Ne20_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_Na23_p_to_Mg24_reaclib);
            amrex::Real drdT_Yg = 0.0_rt;
            amrex::Real drdT_Yp = rate_eval.dscreened_rates_dT(k_C12_C12_to_p_Na23_reaclib);
            drate_dT = drdT_Yg + drdT_Yp * r_pg * dd + r_Yp * drdT_pg * dd - r_Yp * r_pg * dd * dd * (drdT_pY + drdT_pa + drdT_pg);
        }
        rate_eval.screened_rates(k_C12_C12_to_Mg24_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_C12_C12_to_Mg24_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Mg24_to_C12_C12_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pY = rate_eval.screened_rates(k_Na23_p_to_C12_C12_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_Na23_p_to_He4_Ne20_reaclib);
        amrex::Real r_pg = rate_eval.screened_rates(k_Na23_p_to_Mg24_reaclib);
        amrex::Real dd = 1.0_rt / (r_pY + r_pa + r_pg);
        amrex::Real r_gY = 0.0_rt;
        amrex::Real r_gp = rate_eval.screened_rates(k_Mg24_to_p_Na23_reaclib);
        rate = r_gY + r_pY * r_gp * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_pY = rate_eval.dscreened_rates_dT(k_Na23_p_to_C12_C12_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_Na23_p_to_He4_Ne20_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_Na23_p_to_Mg24_reaclib);
            amrex::Real drdT_gY = 0.0_rt;
            amrex::Real drdT_gp = rate_eval.dscreened_rates_dT(k_Mg24_to_p_Na23_reaclib);
            drate_dT = drdT_gY + drdT_pY * r_gp * dd + r_pY * drdT_gp * dd - r_pY * r_gp * dd * dd * (drdT_pY + drdT_pa + drdT_pg);
        }
        rate_eval.screened_rates(k_Mg24_to_C12_C12_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Mg24_to_C12_C12_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_C12_C12_to_Ne20_He4_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pY = rate_eval.screened_rates(k_Na23_p_to_C12_C12_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_Na23_p_to_He4_Ne20_reaclib);
        amrex::Real r_pg = rate_eval.screened_rates(k_Na23_p_to_Mg24_reaclib);
        amrex::Real dd = 1.0_rt / (r_pY + r_pa + r_pg);
        amrex::Real r_Ya = rate_eval.screened_rates(k_C12_C12_to_He4_Ne20_reaclib);
        amrex::Real r_Yp = rate_eval.screened_rates(k_C12_C12_to_p_Na23_reaclib);
        rate = r_Ya + r_Yp * r_pa * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_pY = rate_eval.dscreened_rates_dT(k_Na23_p_to_C12_C12_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_Na23_p_to_He4_Ne20_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_Na23_p_to_Mg24_reaclib);
            amrex::Real drdT_Ya = rate_eval.dscreened_rates_dT(k_C12_C12_to_He4_Ne20_reaclib);
            amrex::Real drdT_Yp = rate_eval.dscreened_rates_dT(k_C12_C12_to_p_Na23_reaclib);
            drate_dT = drdT_Ya + drdT_Yp * r_pa * dd + r_Yp * drdT_pa * dd - r_Yp * r_pa * dd * dd * (drdT_pY + drdT_pa + drdT_pg);
        }
        rate_eval.screened_rates(k_C12_C12_to_Ne20_He4_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_C12_C12_to_Ne20_He4_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Ne20_He4_to_C12_C12_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pY = rate_eval.screened_rates(k_Na23_p_to_C12_C12_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_Na23_p_to_He4_Ne20_reaclib);
        amrex::Real r_pg = rate_eval.screened_rates(k_Na23_p_to_Mg24_reaclib);
        amrex::Real dd = 1.0_rt / (r_pY + r_pa + r_pg);
        amrex::Real r_aY = rate_eval.screened_rates(k_Ne20_He4_to_C12_C12_reaclib);
        amrex::Real r_ap = rate_eval.screened_rates(k_Ne20_He4_to_p_Na23_reaclib);
        rate = r_aY + r_pY * r_ap * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_pY = rate_eval.dscreened_rates_dT(k_Na23_p_to_C12_C12_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_Na23_p_to_He4_Ne20_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_Na23_p_to_Mg24_reaclib);
            amrex::Real drdT_aY = rate_eval.dscreened_rates_dT(k_Ne20_He4_to_C12_C12_reaclib);
            amrex::Real drdT_ap = rate_eval.dscreened_rates_dT(k_Ne20_He4_to_p_Na23_reaclib);
            drate_dT = drdT_aY + drdT_pY * r_ap * dd + r_pY * drdT_ap * dd - r_pY * r_ap * dd * dd * (drdT_pY + drdT_pa + drdT_pg);
        }
        rate_eval.screened_rates(k_Ne20_He4_to_C12_C12_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Ne20_He4_to_C12_C12_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Ne20_He4_to_Mg24_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pg = rate_eval.screened_rates(k_Na23_p_to_Mg24_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_Na23_p_to_He4_Ne20_reaclib);
        amrex::Real r_pY = rate_eval.screened_rates(k_Na23_p_to_C12_C12_reaclib);
        amrex::Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        amrex::Real r_ag = rate_eval.screened_rates(k_Ne20_He4_to_Mg24_reaclib);
        amrex::Real r_ap = rate_eval.screened_rates(k_Ne20_He4_to_p_Na23_reaclib);
        rate = r_ag + r_ap * r_pg * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_ag = rate_eval.dscreened_rates_dT(k_Ne20_He4_to_Mg24_reaclib);
            amrex::Real drdT_ap = rate_eval.dscreened_rates_dT(k_Ne20_He4_to_p_Na23_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_Na23_p_to_Mg24_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_Na23_p_to_He4_Ne20_reaclib);
            amrex::Real drdT_pY = rate_eval.dscreened_rates_dT(k_Na23_p_to_C12_C12_reaclib);
            drate_dT = drdT_ag + drdT_ap * r_pg * dd + r_ap * drdT_pg * dd - r_ap * r_pg * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_Ne20_He4_to_Mg24_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Ne20_He4_to_Mg24_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Mg24_to_Ne20_He4_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pg = rate_eval.screened_rates(k_Na23_p_to_Mg24_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_Na23_p_to_He4_Ne20_reaclib);
        amrex::Real r_pY = rate_eval.screened_rates(k_Na23_p_to_C12_C12_reaclib);
        amrex::Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        amrex::Real r_ga = rate_eval.screened_rates(k_Mg24_to_He4_Ne20_reaclib);
        amrex::Real r_gp = rate_eval.screened_rates(k_Mg24_to_p_Na23_reaclib);
        rate = r_ga + r_gp * r_pa * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_ga = rate_eval.dscreened_rates_dT(k_Mg24_to_He4_Ne20_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_Na23_p_to_He4_Ne20_reaclib);
            amrex::Real drdT_gp = rate_eval.dscreened_rates_dT(k_Mg24_to_p_Na23_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_Na23_p_to_Mg24_reaclib);
            amrex::Real drdT_pY = rate_eval.dscreened_rates_dT(k_Na23_p_to_C12_C12_reaclib);
            drate_dT = drdT_ga + drdT_gp * r_pa * dd + r_gp * drdT_pa * dd - r_gp * r_pa * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_Mg24_to_Ne20_He4_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Mg24_to_Ne20_He4_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_O16_O16_to_S32_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pY = rate_eval.screened_rates(k_P31_p_to_O16_O16_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_P31_p_to_He4_Si28_reaclib);
        amrex::Real r_pg = rate_eval.screened_rates(k_P31_p_to_S32_reaclib);
        amrex::Real dd = 1.0_rt / (r_pY + r_pa + r_pg);
        amrex::Real r_Yg = 0.0_rt;
        amrex::Real r_Yp = rate_eval.screened_rates(k_O16_O16_to_p_P31_reaclib);
        rate = r_Yg + r_Yp * r_pg * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_pY = rate_eval.dscreened_rates_dT(k_P31_p_to_O16_O16_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_P31_p_to_He4_Si28_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_P31_p_to_S32_reaclib);
            amrex::Real drdT_Yg = 0.0_rt;
            amrex::Real drdT_Yp = rate_eval.dscreened_rates_dT(k_O16_O16_to_p_P31_reaclib);
            drate_dT = drdT_Yg + drdT_Yp * r_pg * dd + r_Yp * drdT_pg * dd - r_Yp * r_pg * dd * dd * (drdT_pY + drdT_pa + drdT_pg);
        }
        rate_eval.screened_rates(k_O16_O16_to_S32_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_O16_O16_to_S32_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_S32_to_O16_O16_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pY = rate_eval.screened_rates(k_P31_p_to_O16_O16_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_P31_p_to_He4_Si28_reaclib);
        amrex::Real r_pg = rate_eval.screened_rates(k_P31_p_to_S32_reaclib);
        amrex::Real dd = 1.0_rt / (r_pY + r_pa + r_pg);
        amrex::Real r_gY = 0.0_rt;
        amrex::Real r_gp = rate_eval.screened_rates(k_S32_to_p_P31_reaclib);
        rate = r_gY + r_pY * r_gp * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_pY = rate_eval.dscreened_rates_dT(k_P31_p_to_O16_O16_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_P31_p_to_He4_Si28_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_P31_p_to_S32_reaclib);
            amrex::Real drdT_gY = 0.0_rt;
            amrex::Real drdT_gp = rate_eval.dscreened_rates_dT(k_S32_to_p_P31_reaclib);
            drate_dT = drdT_gY + drdT_pY * r_gp * dd + r_pY * drdT_gp * dd - r_pY * r_gp * dd * dd * (drdT_pY + drdT_pa + drdT_pg);
        }
        rate_eval.screened_rates(k_S32_to_O16_O16_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_S32_to_O16_O16_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_O16_O16_to_Si28_He4_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pY = rate_eval.screened_rates(k_P31_p_to_O16_O16_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_P31_p_to_He4_Si28_reaclib);
        amrex::Real r_pg = rate_eval.screened_rates(k_P31_p_to_S32_reaclib);
        amrex::Real dd = 1.0_rt / (r_pY + r_pa + r_pg);
        amrex::Real r_Ya = rate_eval.screened_rates(k_O16_O16_to_He4_Si28_reaclib);
        amrex::Real r_Yp = rate_eval.screened_rates(k_O16_O16_to_p_P31_reaclib);
        rate = r_Ya + r_Yp * r_pa * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_pY = rate_eval.dscreened_rates_dT(k_P31_p_to_O16_O16_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_P31_p_to_He4_Si28_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_P31_p_to_S32_reaclib);
            amrex::Real drdT_Ya = rate_eval.dscreened_rates_dT(k_O16_O16_to_He4_Si28_reaclib);
            amrex::Real drdT_Yp = rate_eval.dscreened_rates_dT(k_O16_O16_to_p_P31_reaclib);
            drate_dT = drdT_Ya + drdT_Yp * r_pa * dd + r_Yp * drdT_pa * dd - r_Yp * r_pa * dd * dd * (drdT_pY + drdT_pa + drdT_pg);
        }
        rate_eval.screened_rates(k_O16_O16_to_Si28_He4_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_O16_O16_to_Si28_He4_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Si28_He4_to_O16_O16_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pY = rate_eval.screened_rates(k_P31_p_to_O16_O16_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_P31_p_to_He4_Si28_reaclib);
        amrex::Real r_pg = rate_eval.screened_rates(k_P31_p_to_S32_reaclib);
        amrex::Real dd = 1.0_rt / (r_pY + r_pa + r_pg);
        amrex::Real r_aY = rate_eval.screened_rates(k_Si28_He4_to_O16_O16_reaclib);
        amrex::Real r_ap = rate_eval.screened_rates(k_Si28_He4_to_p_P31_reaclib);
        rate = r_aY + r_pY * r_ap * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_pY = rate_eval.dscreened_rates_dT(k_P31_p_to_O16_O16_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_P31_p_to_He4_Si28_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_P31_p_to_S32_reaclib);
            amrex::Real drdT_aY = rate_eval.dscreened_rates_dT(k_Si28_He4_to_O16_O16_reaclib);
            amrex::Real drdT_ap = rate_eval.dscreened_rates_dT(k_Si28_He4_to_p_P31_reaclib);
            drate_dT = drdT_aY + drdT_pY * r_ap * dd + r_pY * drdT_ap * dd - r_pY * r_ap * dd * dd * (drdT_pY + drdT_pa + drdT_pg);
        }
        rate_eval.screened_rates(k_Si28_He4_to_O16_O16_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Si28_He4_to_O16_O16_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Si28_He4_to_S32_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pg = rate_eval.screened_rates(k_P31_p_to_S32_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_P31_p_to_He4_Si28_reaclib);
        amrex::Real r_pY = rate_eval.screened_rates(k_P31_p_to_O16_O16_reaclib);
        amrex::Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        amrex::Real r_ag = rate_eval.screened_rates(k_Si28_He4_to_S32_reaclib);
        amrex::Real r_ap = rate_eval.screened_rates(k_Si28_He4_to_p_P31_reaclib);
        rate = r_ag + r_ap * r_pg * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_ag = rate_eval.dscreened_rates_dT(k_Si28_He4_to_S32_reaclib);
            amrex::Real drdT_ap = rate_eval.dscreened_rates_dT(k_Si28_He4_to_p_P31_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_P31_p_to_S32_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_P31_p_to_He4_Si28_reaclib);
            amrex::Real drdT_pY = rate_eval.dscreened_rates_dT(k_P31_p_to_O16_O16_reaclib);
            drate_dT = drdT_ag + drdT_ap * r_pg * dd + r_ap * drdT_pg * dd - r_ap * r_pg * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_Si28_He4_to_S32_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Si28_He4_to_S32_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_S32_to_Si28_He4_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pg = rate_eval.screened_rates(k_P31_p_to_S32_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_P31_p_to_He4_Si28_reaclib);
        amrex::Real r_pY = rate_eval.screened_rates(k_P31_p_to_O16_O16_reaclib);
        amrex::Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        amrex::Real r_ga = rate_eval.screened_rates(k_S32_to_He4_Si28_reaclib);
        amrex::Real r_gp = rate_eval.screened_rates(k_S32_to_p_P31_reaclib);
        rate = r_ga + r_gp * r_pa * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_ga = rate_eval.dscreened_rates_dT(k_S32_to_He4_Si28_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_P31_p_to_He4_Si28_reaclib);
            amrex::Real drdT_gp = rate_eval.dscreened_rates_dT(k_S32_to_p_P31_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_P31_p_to_S32_reaclib);
            amrex::Real drdT_pY = rate_eval.dscreened_rates_dT(k_P31_p_to_O16_O16_reaclib);
            drate_dT = drdT_ga + drdT_gp * r_pa * dd + r_gp * drdT_pa * dd - r_gp * r_pa * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_S32_to_Si28_He4_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_S32_to_Si28_He4_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_C12_O16_to_Si28_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pY = rate_eval.screened_rates(k_Al27_p_to_C12_O16_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_Al27_p_to_He4_Mg24_reaclib);
        amrex::Real r_pg = rate_eval.screened_rates(k_Al27_p_to_Si28_reaclib);
        amrex::Real dd = 1.0_rt / (r_pY + r_pa + r_pg);
        amrex::Real r_Yg = 0.0_rt;
        amrex::Real r_Yp = rate_eval.screened_rates(k_O16_C12_to_p_Al27_reaclib);
        rate = r_Yg + r_Yp * r_pg * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_pY = rate_eval.dscreened_rates_dT(k_Al27_p_to_C12_O16_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_Al27_p_to_He4_Mg24_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_Al27_p_to_Si28_reaclib);
            amrex::Real drdT_Yg = 0.0_rt;
            amrex::Real drdT_Yp = rate_eval.dscreened_rates_dT(k_O16_C12_to_p_Al27_reaclib);
            drate_dT = drdT_Yg + drdT_Yp * r_pg * dd + r_Yp * drdT_pg * dd - r_Yp * r_pg * dd * dd * (drdT_pY + drdT_pa + drdT_pg);
        }
        rate_eval.screened_rates(k_C12_O16_to_Si28_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_C12_O16_to_Si28_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Si28_to_O16_C12_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pY = rate_eval.screened_rates(k_Al27_p_to_C12_O16_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_Al27_p_to_He4_Mg24_reaclib);
        amrex::Real r_pg = rate_eval.screened_rates(k_Al27_p_to_Si28_reaclib);
        amrex::Real dd = 1.0_rt / (r_pY + r_pa + r_pg);
        amrex::Real r_gY = 0.0_rt;
        amrex::Real r_gp = rate_eval.screened_rates(k_Si28_to_p_Al27_reaclib);
        rate = r_gY + r_pY * r_gp * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_pY = rate_eval.dscreened_rates_dT(k_Al27_p_to_C12_O16_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_Al27_p_to_He4_Mg24_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_Al27_p_to_Si28_reaclib);
            amrex::Real drdT_gY = 0.0_rt;
            amrex::Real drdT_gp = rate_eval.dscreened_rates_dT(k_Si28_to_p_Al27_reaclib);
            drate_dT = drdT_gY + drdT_pY * r_gp * dd + r_pY * drdT_gp * dd - r_pY * r_gp * dd * dd * (drdT_pY + drdT_pa + drdT_pg);
        }
        rate_eval.screened_rates(k_Si28_to_O16_C12_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Si28_to_O16_C12_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_C12_O16_to_Mg24_He4_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pY = rate_eval.screened_rates(k_Al27_p_to_C12_O16_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_Al27_p_to_He4_Mg24_reaclib);
        amrex::Real r_pg = rate_eval.screened_rates(k_Al27_p_to_Si28_reaclib);
        amrex::Real dd = 1.0_rt / (r_pY + r_pa + r_pg);
        amrex::Real r_Ya = rate_eval.screened_rates(k_O16_C12_to_He4_Mg24_reaclib);
        amrex::Real r_Yp = rate_eval.screened_rates(k_O16_C12_to_p_Al27_reaclib);
        rate = r_Ya + r_Yp * r_pa * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_pY = rate_eval.dscreened_rates_dT(k_Al27_p_to_C12_O16_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_Al27_p_to_He4_Mg24_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_Al27_p_to_Si28_reaclib);
            amrex::Real drdT_Ya = rate_eval.dscreened_rates_dT(k_O16_C12_to_He4_Mg24_reaclib);
            amrex::Real drdT_Yp = rate_eval.dscreened_rates_dT(k_O16_C12_to_p_Al27_reaclib);
            drate_dT = drdT_Ya + drdT_Yp * r_pa * dd + r_Yp * drdT_pa * dd - r_Yp * r_pa * dd * dd * (drdT_pY + drdT_pa + drdT_pg);
        }
        rate_eval.screened_rates(k_C12_O16_to_Mg24_He4_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_C12_O16_to_Mg24_He4_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Mg24_He4_to_O16_C12_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pY = rate_eval.screened_rates(k_Al27_p_to_C12_O16_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_Al27_p_to_He4_Mg24_reaclib);
        amrex::Real r_pg = rate_eval.screened_rates(k_Al27_p_to_Si28_reaclib);
        amrex::Real dd = 1.0_rt / (r_pY + r_pa + r_pg);
        amrex::Real r_aY = rate_eval.screened_rates(k_Mg24_He4_to_C12_O16_reaclib);
        amrex::Real r_ap = rate_eval.screened_rates(k_Mg24_He4_to_p_Al27_reaclib);
        rate = r_aY + r_pY * r_ap * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_pY = rate_eval.dscreened_rates_dT(k_Al27_p_to_C12_O16_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_Al27_p_to_He4_Mg24_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_Al27_p_to_Si28_reaclib);
            amrex::Real drdT_aY = rate_eval.dscreened_rates_dT(k_Mg24_He4_to_C12_O16_reaclib);
            amrex::Real drdT_ap = rate_eval.dscreened_rates_dT(k_Mg24_He4_to_p_Al27_reaclib);
            drate_dT = drdT_aY + drdT_pY * r_ap * dd + r_pY * drdT_ap * dd - r_pY * r_ap * dd * dd * (drdT_pY + drdT_pa + drdT_pg);
        }
        rate_eval.screened_rates(k_Mg24_He4_to_O16_C12_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Mg24_He4_to_O16_C12_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Mg24_He4_to_Si28_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pg = rate_eval.screened_rates(k_Al27_p_to_Si28_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_Al27_p_to_He4_Mg24_reaclib);
        amrex::Real r_pY = rate_eval.screened_rates(k_Al27_p_to_C12_O16_reaclib);
        amrex::Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        amrex::Real r_ag = rate_eval.screened_rates(k_Mg24_He4_to_Si28_reaclib);
        amrex::Real r_ap = rate_eval.screened_rates(k_Mg24_He4_to_p_Al27_reaclib);
        rate = r_ag + r_ap * r_pg * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_ag = rate_eval.dscreened_rates_dT(k_Mg24_He4_to_Si28_reaclib);
            amrex::Real drdT_ap = rate_eval.dscreened_rates_dT(k_Mg24_He4_to_p_Al27_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_Al27_p_to_Si28_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_Al27_p_to_He4_Mg24_reaclib);
            amrex::Real drdT_pY = rate_eval.dscreened_rates_dT(k_Al27_p_to_C12_O16_reaclib);
            drate_dT = drdT_ag + drdT_ap * r_pg * dd + r_ap * drdT_pg * dd - r_ap * r_pg * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_Mg24_He4_to_Si28_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Mg24_He4_to_Si28_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Si28_to_Mg24_He4_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pg = rate_eval.screened_rates(k_Al27_p_to_Si28_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_Al27_p_to_He4_Mg24_reaclib);
        amrex::Real r_pY = rate_eval.screened_rates(k_Al27_p_to_C12_O16_reaclib);
        amrex::Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        amrex::Real r_ga = rate_eval.screened_rates(k_Si28_to_He4_Mg24_reaclib);
        amrex::Real r_gp = rate_eval.screened_rates(k_Si28_to_p_Al27_reaclib);
        rate = r_ga + r_gp * r_pa * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_ga = rate_eval.dscreened_rates_dT(k_Si28_to_He4_Mg24_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_Al27_p_to_He4_Mg24_reaclib);
            amrex::Real drdT_gp = rate_eval.dscreened_rates_dT(k_Si28_to_p_Al27_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_Al27_p_to_Si28_reaclib);
            amrex::Real drdT_pY = rate_eval.dscreened_rates_dT(k_Al27_p_to_C12_O16_reaclib);
            drate_dT = drdT_ga + drdT_gp * r_pa * dd + r_gp * drdT_pa * dd - r_gp * r_pa * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_Si28_to_Mg24_He4_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Si28_to_Mg24_He4_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_S32_He4_to_Ar36_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pg = rate_eval.screened_rates(k_Cl35_p_to_Ar36_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_Cl35_p_to_He4_S32_reaclib);
        amrex::Real r_pY = 0.0_rt;
        amrex::Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        amrex::Real r_ag = rate_eval.screened_rates(k_S32_He4_to_Ar36_reaclib);
        amrex::Real r_ap = rate_eval.screened_rates(k_S32_He4_to_p_Cl35_reaclib);
        rate = r_ag + r_ap * r_pg * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_ag = rate_eval.dscreened_rates_dT(k_S32_He4_to_Ar36_reaclib);
            amrex::Real drdT_ap = rate_eval.dscreened_rates_dT(k_S32_He4_to_p_Cl35_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_Cl35_p_to_Ar36_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_Cl35_p_to_He4_S32_reaclib);
            amrex::Real drdT_pY = 0.0_rt;
            drate_dT = drdT_ag + drdT_ap * r_pg * dd + r_ap * drdT_pg * dd - r_ap * r_pg * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_S32_He4_to_Ar36_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_S32_He4_to_Ar36_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Ar36_to_S32_He4_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pg = rate_eval.screened_rates(k_Cl35_p_to_Ar36_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_Cl35_p_to_He4_S32_reaclib);
        amrex::Real r_pY = 0.0_rt;
        amrex::Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        amrex::Real r_ga = rate_eval.screened_rates(k_Ar36_to_He4_S32_reaclib);
        amrex::Real r_gp = rate_eval.screened_rates(k_Ar36_to_p_Cl35_reaclib);
        rate = r_ga + r_gp * r_pa * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_ga = rate_eval.dscreened_rates_dT(k_Ar36_to_He4_S32_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_Cl35_p_to_He4_S32_reaclib);
            amrex::Real drdT_gp = rate_eval.dscreened_rates_dT(k_Ar36_to_p_Cl35_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_Cl35_p_to_Ar36_reaclib);
            amrex::Real drdT_pY = 0.0_rt;
            drate_dT = drdT_ga + drdT_gp * r_pa * dd + r_gp * drdT_pa * dd - r_gp * r_pa * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_Ar36_to_S32_He4_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Ar36_to_S32_He4_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Ar36_He4_to_Ca40_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pg = rate_eval.screened_rates(k_K39_p_to_Ca40_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_K39_p_to_He4_Ar36_reaclib);
        amrex::Real r_pY = 0.0_rt;
        amrex::Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        amrex::Real r_ag = rate_eval.screened_rates(k_Ar36_He4_to_Ca40_reaclib);
        amrex::Real r_ap = rate_eval.screened_rates(k_Ar36_He4_to_p_K39_reaclib);
        rate = r_ag + r_ap * r_pg * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_ag = rate_eval.dscreened_rates_dT(k_Ar36_He4_to_Ca40_reaclib);
            amrex::Real drdT_ap = rate_eval.dscreened_rates_dT(k_Ar36_He4_to_p_K39_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_K39_p_to_Ca40_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_K39_p_to_He4_Ar36_reaclib);
            amrex::Real drdT_pY = 0.0_rt;
            drate_dT = drdT_ag + drdT_ap * r_pg * dd + r_ap * drdT_pg * dd - r_ap * r_pg * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_Ar36_He4_to_Ca40_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Ar36_He4_to_Ca40_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Ca40_to_Ar36_He4_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pg = rate_eval.screened_rates(k_K39_p_to_Ca40_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_K39_p_to_He4_Ar36_reaclib);
        amrex::Real r_pY = 0.0_rt;
        amrex::Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        amrex::Real r_ga = rate_eval.screened_rates(k_Ca40_to_He4_Ar36_reaclib);
        amrex::Real r_gp = rate_eval.screened_rates(k_Ca40_to_p_K39_reaclib);
        rate = r_ga + r_gp * r_pa * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_ga = rate_eval.dscreened_rates_dT(k_Ca40_to_He4_Ar36_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_K39_p_to_He4_Ar36_reaclib);
            amrex::Real drdT_gp = rate_eval.dscreened_rates_dT(k_Ca40_to_p_K39_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_K39_p_to_Ca40_reaclib);
            amrex::Real drdT_pY = 0.0_rt;
            drate_dT = drdT_ga + drdT_gp * r_pa * dd + r_gp * drdT_pa * dd - r_gp * r_pa * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_Ca40_to_Ar36_He4_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Ca40_to_Ar36_He4_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Ca40_He4_to_Ti44_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pg = rate_eval.screened_rates(k_Sc43_p_to_Ti44_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_Sc43_p_to_He4_Ca40_reaclib);
        amrex::Real r_pY = 0.0_rt;
        amrex::Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        amrex::Real r_ag = rate_eval.screened_rates(k_Ca40_He4_to_Ti44_reaclib);
        amrex::Real r_ap = rate_eval.screened_rates(k_Ca40_He4_to_p_Sc43_reaclib);
        rate = r_ag + r_ap * r_pg * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_ag = rate_eval.dscreened_rates_dT(k_Ca40_He4_to_Ti44_reaclib);
            amrex::Real drdT_ap = rate_eval.dscreened_rates_dT(k_Ca40_He4_to_p_Sc43_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_Sc43_p_to_Ti44_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_Sc43_p_to_He4_Ca40_reaclib);
            amrex::Real drdT_pY = 0.0_rt;
            drate_dT = drdT_ag + drdT_ap * r_pg * dd + r_ap * drdT_pg * dd - r_ap * r_pg * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_Ca40_He4_to_Ti44_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Ca40_He4_to_Ti44_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Ti44_to_Ca40_He4_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pg = rate_eval.screened_rates(k_Sc43_p_to_Ti44_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_Sc43_p_to_He4_Ca40_reaclib);
        amrex::Real r_pY = 0.0_rt;
        amrex::Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        amrex::Real r_ga = rate_eval.screened_rates(k_Ti44_to_He4_Ca40_reaclib);
        amrex::Real r_gp = rate_eval.screened_rates(k_Ti44_to_p_Sc43_reaclib);
        rate = r_ga + r_gp * r_pa * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_ga = rate_eval.dscreened_rates_dT(k_Ti44_to_He4_Ca40_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_Sc43_p_to_He4_Ca40_reaclib);
            amrex::Real drdT_gp = rate_eval.dscreened_rates_dT(k_Ti44_to_p_Sc43_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_Sc43_p_to_Ti44_reaclib);
            amrex::Real drdT_pY = 0.0_rt;
            drate_dT = drdT_ga + drdT_gp * r_pa * dd + r_gp * drdT_pa * dd - r_gp * r_pa * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_Ti44_to_Ca40_He4_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Ti44_to_Ca40_He4_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Ti44_He4_to_Cr48_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pg = rate_eval.screened_rates(k_V47_p_to_Cr48_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_V47_p_to_He4_Ti44_reaclib);
        amrex::Real r_pY = 0.0_rt;
        amrex::Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        amrex::Real r_ag = rate_eval.screened_rates(k_Ti44_He4_to_Cr48_reaclib);
        amrex::Real r_ap = rate_eval.screened_rates(k_Ti44_He4_to_p_V47_reaclib);
        rate = r_ag + r_ap * r_pg * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_ag = rate_eval.dscreened_rates_dT(k_Ti44_He4_to_Cr48_reaclib);
            amrex::Real drdT_ap = rate_eval.dscreened_rates_dT(k_Ti44_He4_to_p_V47_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_V47_p_to_Cr48_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_V47_p_to_He4_Ti44_reaclib);
            amrex::Real drdT_pY = 0.0_rt;
            drate_dT = drdT_ag + drdT_ap * r_pg * dd + r_ap * drdT_pg * dd - r_ap * r_pg * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_Ti44_He4_to_Cr48_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Ti44_He4_to_Cr48_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Cr48_to_Ti44_He4_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pg = rate_eval.screened_rates(k_V47_p_to_Cr48_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_V47_p_to_He4_Ti44_reaclib);
        amrex::Real r_pY = 0.0_rt;
        amrex::Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        amrex::Real r_ga = rate_eval.screened_rates(k_Cr48_to_He4_Ti44_reaclib);
        amrex::Real r_gp = rate_eval.screened_rates(k_Cr48_to_p_V47_reaclib);
        rate = r_ga + r_gp * r_pa * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_ga = rate_eval.dscreened_rates_dT(k_Cr48_to_He4_Ti44_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_V47_p_to_He4_Ti44_reaclib);
            amrex::Real drdT_gp = rate_eval.dscreened_rates_dT(k_Cr48_to_p_V47_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_V47_p_to_Cr48_reaclib);
            amrex::Real drdT_pY = 0.0_rt;
            drate_dT = drdT_ga + drdT_gp * r_pa * dd + r_gp * drdT_pa * dd - r_gp * r_pa * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_Cr48_to_Ti44_He4_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Cr48_to_Ti44_He4_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Cr48_He4_to_Fe52_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pg = rate_eval.screened_rates(k_Mn51_p_to_Fe52_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_Mn51_p_to_He4_Cr48_reaclib);
        amrex::Real r_pY = 0.0_rt;
        amrex::Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        amrex::Real r_ag = rate_eval.screened_rates(k_Cr48_He4_to_Fe52_reaclib);
        amrex::Real r_ap = rate_eval.screened_rates(k_Cr48_He4_to_p_Mn51_reaclib);
        rate = r_ag + r_ap * r_pg * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_ag = rate_eval.dscreened_rates_dT(k_Cr48_He4_to_Fe52_reaclib);
            amrex::Real drdT_ap = rate_eval.dscreened_rates_dT(k_Cr48_He4_to_p_Mn51_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_Mn51_p_to_Fe52_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_Mn51_p_to_He4_Cr48_reaclib);
            amrex::Real drdT_pY = 0.0_rt;
            drate_dT = drdT_ag + drdT_ap * r_pg * dd + r_ap * drdT_pg * dd - r_ap * r_pg * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_Cr48_He4_to_Fe52_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Cr48_He4_to_Fe52_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Fe52_to_Cr48_He4_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pg = rate_eval.screened_rates(k_Mn51_p_to_Fe52_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_Mn51_p_to_He4_Cr48_reaclib);
        amrex::Real r_pY = 0.0_rt;
        amrex::Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        amrex::Real r_ga = rate_eval.screened_rates(k_Fe52_to_He4_Cr48_reaclib);
        amrex::Real r_gp = rate_eval.screened_rates(k_Fe52_to_p_Mn51_reaclib);
        rate = r_ga + r_gp * r_pa * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_ga = rate_eval.dscreened_rates_dT(k_Fe52_to_He4_Cr48_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_Mn51_p_to_He4_Cr48_reaclib);
            amrex::Real drdT_gp = rate_eval.dscreened_rates_dT(k_Fe52_to_p_Mn51_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_Mn51_p_to_Fe52_reaclib);
            amrex::Real drdT_pY = 0.0_rt;
            drate_dT = drdT_ga + drdT_gp * r_pa * dd + r_gp * drdT_pa * dd - r_gp * r_pa * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_Fe52_to_Cr48_He4_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Fe52_to_Cr48_He4_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Fe52_He4_to_Ni56_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pg = rate_eval.screened_rates(k_Co55_p_to_Ni56_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_Co55_p_to_He4_Fe52_reaclib);
        amrex::Real r_pY = 0.0_rt;
        amrex::Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        amrex::Real r_ag = rate_eval.screened_rates(k_Fe52_He4_to_Ni56_reaclib);
        amrex::Real r_ap = rate_eval.screened_rates(k_Fe52_He4_to_p_Co55_reaclib);
        rate = r_ag + r_ap * r_pg * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_ag = rate_eval.dscreened_rates_dT(k_Fe52_He4_to_Ni56_reaclib);
            amrex::Real drdT_ap = rate_eval.dscreened_rates_dT(k_Fe52_He4_to_p_Co55_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_Co55_p_to_Ni56_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_Co55_p_to_He4_Fe52_reaclib);
            amrex::Real drdT_pY = 0.0_rt;
            drate_dT = drdT_ag + drdT_ap * r_pg * dd + r_ap * drdT_pg * dd - r_ap * r_pg * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_Fe52_He4_to_Ni56_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Fe52_He4_to_Ni56_approx) = drate_dT;
        }
    }

    template <typename T>
    AMREX_GPU_DEVICE AMREX_INLINE
    void rate_Ni56_to_Fe52_He4_approx(T& rate_eval) {

        amrex::Real rate{}, drate_dT{};
        amrex::Real r_pg = rate_eval.screened_rates(k_Co55_p_to_Ni56_reaclib);
        amrex::Real r_pa = rate_eval.screened_rates(k_Co55_p_to_He4_Fe52_reaclib);
        amrex::Real r_pY = 0.0_rt;
        amrex::Real dd = 1.0_rt / (r_pg + r_pa + r_pY);
        amrex::Real r_ga = rate_eval.screened_rates(k_Ni56_to_He4_Fe52_reaclib);
        amrex::Real r_gp = rate_eval.screened_rates(k_Ni56_to_p_Co55_reaclib);
        rate = r_ga + r_gp * r_pa * dd;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            amrex::Real drdT_ga = rate_eval.dscreened_rates_dT(k_Ni56_to_He4_Fe52_reaclib);
            amrex::Real drdT_pa = rate_eval.dscreened_rates_dT(k_Co55_p_to_He4_Fe52_reaclib);
            amrex::Real drdT_gp = rate_eval.dscreened_rates_dT(k_Ni56_to_p_Co55_reaclib);
            amrex::Real drdT_pg = rate_eval.dscreened_rates_dT(k_Co55_p_to_Ni56_reaclib);
            amrex::Real drdT_pY = 0.0_rt;
            drate_dT = drdT_ga + drdT_gp * r_pa * dd + r_gp * drdT_pa * dd - r_gp * r_pa * dd * dd * (drdT_pg + drdT_pa + drdT_pY);
        }
        rate_eval.screened_rates(k_Ni56_to_Fe52_He4_approx) = rate;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dscreened_rates_dT(k_Ni56_to_Fe52_He4_approx) = drate_dT;
        }
    }


}
#endif
