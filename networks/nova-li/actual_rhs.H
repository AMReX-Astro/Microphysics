#ifndef ACTUAL_RHS_H
#define ACTUAL_RHS_H

#include <AMReX_REAL.H>
#include <AMReX_Array.H>

#include <extern_parameters.H>
#include <actual_network.H>
#include <burn_type.H>
#include <jacobian_utilities.H>
#ifdef SCREENING
#include <screen.H>
#endif
#include <microphysics_autodiff.H>
#ifdef NEUTRINOS
#include <neutrino.H>
#endif
#include <rate_type.H>
#include <reaclib_rates.H>
#include <approximate_rates.H>
#include <modified_rates.H>
#include <branched_rates.H>
#include <beta_limited_rates.H>
#include <temperature_table_rates.H>
#include <tabular_weak_rates.H>
#include <derived_rates.H>
#include <fill_rates.H>

using namespace amrex::literals;

template<class T>
AMREX_GPU_DEVICE AMREX_INLINE
void ener_gener_rate(T const& dydt, amrex::Real& enuc)
{

    // Computes the instantaneous energy generation rate (from the nuclei)

    // This is basically e = m c**2

    enuc = 0.0_rt;

    amrex::constexpr_for<1, NumSpec+1>([&] (auto n)
    {
        enuc += dydt(n) * network::mion<n>();
    });

    enuc *= C::enuc_conv2;
}


#ifdef SCREENING
template <int do_T_derivatives, typename T>
AMREX_GPU_DEVICE AMREX_INLINE
void evaluate_screening(const burn_t& state,
                        const amrex::Array1D<amrex::Real, 1, NumSpec>& Y,
                        T& rate_eval) {

    using namespace Rates;

    // Evaluate screening terms

    using number_t = std::conditional_t<do_T_derivatives, screening_dual_t, amrex::Real>;
    amrex::Real temp = state.T;

    plasma_state_t<number_t> pstate{};
    fill_plasma_state(pstate, temp, state.rho, Y);

    amrex::Real log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2;

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 3.0_rt, 7.0_rt);
        static_assert(scn_fac.z1 == 1.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_p_Li7) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_p_Li7) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_p_Li7) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_p_Li7) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 9.0_rt, 18.0_rt);
        static_assert(scn_fac.z1 == 1.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_p_F18) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_p_F18) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_p_F18) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_p_F18) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 6.0_rt, 12.0_rt);
        static_assert(scn_fac.z1 == 1.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_p_C12) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_p_C12) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_p_C12) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_p_C12) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 3.0_rt, 2.0_rt, 3.0_rt);
        static_assert(scn_fac.z1 == 2.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_He3_He3) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_He3_He3) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_He3_He3) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_He3_He3) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 8.0_rt, 16.0_rt);
        static_assert(scn_fac.z1 == 2.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_He4_O16) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_He4_O16) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_He4_O16) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_He4_O16) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 9.0_rt, 17.0_rt);
        static_assert(scn_fac.z1 == 2.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_He4_F17) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_He4_F17) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_He4_F17) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_He4_F17) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 7.0_rt, 14.0_rt);
        static_assert(scn_fac.z1 == 2.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_He4_N14) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_He4_N14) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_He4_N14) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_He4_N14) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 3.0_rt, 2.0_rt, 4.0_rt);
        static_assert(scn_fac.z1 == 2.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_He3_He4) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_He3_He4) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_He3_He4) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_He3_He4) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 9.0_rt, 19.0_rt);
        static_assert(scn_fac.z1 == 1.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_p_F19) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_p_F19) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_p_F19) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_p_F19) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 6.0_rt, 13.0_rt);
        static_assert(scn_fac.z1 == 1.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_p_C13) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_p_C13) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_p_C13) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_p_C13) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 5.0_rt, 11.0_rt);
        static_assert(scn_fac.z1 == 1.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_p_B11) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_p_B11) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_p_B11) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_p_B11) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 3.0_rt, 4.0_rt, 7.0_rt);
        static_assert(scn_fac.z1 == 2.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_He3_Be7) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_He3_Be7) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_He3_Be7) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_He3_Be7) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 3.0_rt, 7.0_rt);
        static_assert(scn_fac.z1 == 2.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_He4_Li7) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_He4_Li7) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_He4_Li7) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_He4_Li7) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 9.0_rt, 18.0_rt);
        static_assert(scn_fac.z1 == 2.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_He4_F18) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_He4_F18) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_He4_F18) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_He4_F18) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 6.0_rt, 12.0_rt);
        static_assert(scn_fac.z1 == 2.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_He4_C12) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_He4_C12) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_He4_C12) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_He4_C12) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 1.0_rt, 1.0_rt);
        static_assert(scn_fac.z1 == 1.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_p_p) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_p_p) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_p_p) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_p_p) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 8.0_rt, 17.0_rt);
        static_assert(scn_fac.z1 == 1.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_p_O17) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_p_O17) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_p_O17) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_p_O17) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 7.0_rt, 15.0_rt);
        static_assert(scn_fac.z1 == 1.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_p_N15) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_p_N15) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_p_N15) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_p_N15) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 8.0_rt, 18.0_rt);
        static_assert(scn_fac.z1 == 1.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_p_O18) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_p_O18) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_p_O18) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_p_O18) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 1.0_rt, 2.0_rt);
        static_assert(scn_fac.z1 == 1.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_p_d) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_p_d) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_p_d) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_p_d) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 2.0_rt, 3.0_rt);
        static_assert(scn_fac.z1 == 1.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_p_He3) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_p_He3) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_p_He3) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_p_He3) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 8.0_rt, 17.0_rt);
        static_assert(scn_fac.z1 == 2.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_He4_O17) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_He4_O17) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_He4_O17) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_He4_O17) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 2.0_rt, 1.0_rt, 2.0_rt);
        static_assert(scn_fac.z1 == 1.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_d_d) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_d_d) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_d_d) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_d_d) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 7.0_rt, 15.0_rt);
        static_assert(scn_fac.z1 == 2.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_He4_N15) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_He4_N15) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_He4_N15) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_He4_N15) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 2.0_rt, 2.0_rt, 3.0_rt);
        static_assert(scn_fac.z1 == 1.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_d_He3) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_d_He3) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_d_He3) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_d_He3) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 4.0_rt, 7.0_rt);
        static_assert(scn_fac.z1 == 1.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_p_Be7) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_p_Be7) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_p_Be7) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_p_Be7) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 2.0_rt, 4.0_rt, 7.0_rt);
        static_assert(scn_fac.z1 == 1.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_d_Be7) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_d_Be7) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_d_Be7) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_d_Be7) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 7.0_rt, 13.0_rt);
        static_assert(scn_fac.z1 == 1.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_p_N13) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_p_N13) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_p_N13) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_p_N13) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 8.0_rt, 14.0_rt);
        static_assert(scn_fac.z1 == 2.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_He4_O14) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_He4_O14) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_He4_O14) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_He4_O14) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 2.0_rt, 4.0_rt);
        static_assert(scn_fac.z1 == 2.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_He4_He4) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_He4_He4) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_He4_He4) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_He4_He4) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 4.0_rt, 8.0_rt);
        static_assert(scn_fac.z1 == 2.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_He4_Be8) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_He4_Be8) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_He4_Be8) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_He4_Be8) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 8.0_rt, 16.0_rt);
        static_assert(scn_fac.z1 == 1.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_p_O16) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_p_O16) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_p_O16) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_p_O16) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 7.0_rt, 14.0_rt);
        static_assert(scn_fac.z1 == 1.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_p_N14) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_p_N14) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_p_N14) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_p_N14) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 9.0_rt, 17.0_rt);
        static_assert(scn_fac.z1 == 1.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_p_F17) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_p_F17) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_p_F17) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_p_F17) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 8.0_rt, 15.0_rt);
        static_assert(scn_fac.z1 == 2.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_He4_O15) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_He4_O15) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_He4_O15) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_He4_O15) = dlog_scor_dS2;
        }
    }

    {
        constexpr auto scn_fac = scrn::calculate_screen_factor(2.0_rt, 4.0_rt, 7.0_rt, 13.0_rt);
        static_assert(scn_fac.z1 == 2.0_rt);
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT, dlog_scor_dYe, dlog_scor_dS2);
        } else {
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
        }
        rate_eval.log_screen(k_He4_N13) = log_scor;
        if constexpr (std::is_same_v<T, rate_derivs_t>) {
            rate_eval.dlog_screen_dT(k_He4_N13) = dlog_scor_dT;
            rate_eval.dlog_screen_dYe(k_He4_N13) = dlog_scor_dYe;
            rate_eval.dlog_screen_dS2(k_He4_N13) = dlog_scor_dS2;
        }
    }

}
#endif


template <int do_T_derivatives, typename T>
AMREX_GPU_DEVICE AMREX_INLINE
void evaluate_rates(const burn_t& state,
                    const amrex::Array1D<amrex::Real, 1, NumSpec>& Y,
                    T& rate_eval) {

    using namespace Rates;

    // here Y is consistent with state.xn

    [[maybe_unused]] const amrex::Real rhoy = state.rho * state.y_e;

    const tf_t tfactors = evaluate_tfactors(state.T);

    // Precompute screening terms

#ifdef SCREENING
    evaluate_screening<do_T_derivatives, T>(state, Y, rate_eval);
#endif

    // Fill in different rates

    rate_util::fill_rates(tfactors, state.T, state.rho, rhoy, Y, rate_eval);

    // Apply any parameters to disable rates


}


// backwards-compatible wrapper
template <int do_T_derivatives, typename T>
AMREX_GPU_DEVICE AMREX_INLINE
void evaluate_rates(const burn_t& state,
                    T& rate_eval) {

    // create molar fractions
    amrex::Array1D<amrex::Real, 1, NumSpec> Y;
    for (int n = 1; n <= NumSpec; ++n) {
        Y(n) = state.xn[n-1] * aion_inv[n-1];
    }

    evaluate_rates<do_T_derivatives>(state, Y, rate_eval);
}


#ifdef NSE_NET
AMREX_GPU_DEVICE AMREX_INLINE
void get_ydot_weak(const burn_t& state,
                   amrex::Array1D<amrex::Real, 1, neqs>& ydot_nuc,
                   amrex::Real& enuc_weak,
                   [[maybe_unused]] const amrex::Array1D<amrex::Real, 1, NumSpec>& Y) {
    ///
    /// Calculate Ydots contribute only from weak reactions.
    /// This is used to calculate dyedt and energy generation from
    /// weak reactions for self-consistent NSE
    ///

    using namespace modified_rates;
    using namespace temp_tabular;

    // initialize ydot_nuc to 0

    for (int i = 1; i <= neqs; ++i) {
        ydot_nuc(i) = 0.0_rt;
    }

    rate_t rate_eval;

    [[maybe_unused]] const amrex::Real rhoy = state.rho * state.y_e;

    const tf_t tfactors = evaluate_tfactors(state.T);
<<<<<<< HEAD
=======

    // fill only the weak rates
    rate_util::fill_weak_rates(tfactors, state.T, state.rho, rhoy, Y, rate_eval);

    // assemble Ydot for just the weak rate evolution
>>>>>>> development

    // get screening terms for weak rates only
#ifdef SCREENING
    {
        plasma_state_t<amrex::Real> pstate{};
        fill_plasma_state(pstate, state.T, state.rho, Y);
        amrex::Real log_scor, dlog_scor_dT;
        {
            constexpr auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 2.0_rt, 3.0_rt);
            static_assert(scn_fac.z1 == 1.0_rt);
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
            rate_eval.log_screen(k_p_He3) = log_scor;
        }

        {
            constexpr auto scn_fac = scrn::calculate_screen_factor(1.0_rt, 1.0_rt, 1.0_rt, 1.0_rt);
            static_assert(scn_fac.z1 == 1.0_rt);
            actual_log_screen(pstate, scn_fac, log_scor, dlog_scor_dT);
            rate_eval.log_screen(k_p_p) = log_scor;
        }

    }
#endif

<<<<<<< HEAD

    // fill only the weak rates
    rate_util::fill_weak_rates(tfactors, state.T, state.rho, rhoy, Y, rate_eval);

    // assemble Ydot for just the weak rate evolution

=======
>>>>>>> development
    const auto& screened_rates = rate_eval.screened_rates;

    ydot_nuc(H1) =
        -screened_rates(k_p_p_to_d_beta_pos_reaclib)*amrex::Math::powi<2>(Y(H1))*state.rho +
        -screened_rates(k_p_p_to_d_electron_capture_reaclib)*amrex::Math::powi<2>(Y(H1))*amrex::Math::powi<2>(state.rho)*state.y_e +
        -screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(He3)*Y(H1)*state.rho;

    ydot_nuc(H2) =
        0.5*screened_rates(k_p_p_to_d_beta_pos_reaclib)*amrex::Math::powi<2>(Y(H1))*state.rho +
        0.5*screened_rates(k_p_p_to_d_electron_capture_reaclib)*amrex::Math::powi<2>(Y(H1))*amrex::Math::powi<2>(state.rho)*state.y_e;

    ydot_nuc(He3) =
        -screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(He3)*Y(H1)*state.rho;

    ydot_nuc(He4) =
        2.0*screened_rates(k_B8_to_He4_He4_beta_pos_reaclib)*Y(B8) +
        screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(He3)*Y(H1)*state.rho;

    ydot_nuc(Li7) =
        screened_rates(k_Be7_to_Li7_electron_capture_reaclib)*Y(Be7)*state.rho*state.y_e;

    ydot_nuc(Be7) =
        -screened_rates(k_Be7_to_Li7_electron_capture_reaclib)*Y(Be7)*state.rho*state.y_e;

    ydot_nuc(B8) =
        -screened_rates(k_B8_to_He4_He4_beta_pos_reaclib)*Y(B8);

    ydot_nuc(B11) = 0.0_rt;

    ydot_nuc(C12) = 0.0_rt;

    ydot_nuc(C13) =
        screened_rates(k_N13_to_C13_beta_pos_reaclib)*Y(N13);

    ydot_nuc(N13) =
        -screened_rates(k_N13_to_C13_beta_pos_reaclib)*Y(N13);

    ydot_nuc(N14) =
        screened_rates(k_O14_to_N14_beta_pos_reaclib)*Y(O14);

    ydot_nuc(N15) =
        screened_rates(k_O15_to_N15_beta_pos_reaclib)*Y(O15);

    ydot_nuc(O14) =
        -screened_rates(k_O14_to_N14_beta_pos_reaclib)*Y(O14);

    ydot_nuc(O15) =
        -screened_rates(k_O15_to_N15_beta_pos_reaclib)*Y(O15);

    ydot_nuc(O16) = 0.0_rt;

    ydot_nuc(O17) =
        screened_rates(k_F17_to_O17_electron_capture_weaktab)*Y(F17);

    ydot_nuc(O18) =
        screened_rates(k_F18_to_O18_electron_capture_weaktab)*Y(F18);

    ydot_nuc(F17) =
        -screened_rates(k_F17_to_O17_electron_capture_weaktab)*Y(F17);

    ydot_nuc(F18) =
        -screened_rates(k_F18_to_O18_electron_capture_weaktab)*Y(F18) +
        screened_rates(k_Ne18_to_F18_electron_capture_weaktab)*Y(Ne18);

    ydot_nuc(F19) =
        screened_rates(k_Ne19_to_F19_electron_capture_weaktab)*Y(Ne19);

    ydot_nuc(Ne18) =
        -screened_rates(k_Ne18_to_F18_electron_capture_weaktab)*Y(Ne18);

    ydot_nuc(Ne19) =
        -screened_rates(k_Ne19_to_F19_electron_capture_weaktab)*Y(Ne19);

    ydot_nuc(Ne20) = 0.0_rt;

    ydot_nuc(Ne21) = 0.0_rt;


    enuc_weak = rate_eval.enuc_weak;
}
#endif


AMREX_GPU_DEVICE AMREX_INLINE
void rhs_nuc(const burn_t& state,
             amrex::Array1D<amrex::Real, 1, neqs>& ydot_nuc,
             const amrex::Array1D<amrex::Real, 1, NumSpec>& Y,
             const amrex::Array1D<amrex::Real, 1, Rates::NumRates>& screened_rates) {

    using namespace Rates;

    ydot_nuc(H1) =
        -screened_rates(k_p_p_to_d_beta_pos_reaclib)*amrex::Math::powi<2>(Y(H1))*state.rho +
        -screened_rates(k_p_p_to_d_electron_capture_reaclib)*amrex::Math::powi<2>(Y(H1))*amrex::Math::powi<2>(state.rho)*state.y_e +
        -screened_rates(k_d_p_to_He3_reaclib)*Y(H2)*Y(H1)*state.rho +
        -screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(He3)*Y(H1)*state.rho +
        (-screened_rates(k_Be7_p_to_B8_reaclib)*Y(Be7)*Y(H1)*state.rho + screened_rates(k_B8_to_p_Be7_derived)*Y(B8)) +
        -screened_rates(k_B11_p_to_C12_reaclib)*Y(B11)*Y(H1)*state.rho +
        -screened_rates(k_C12_p_to_N13_reaclib)*Y(C12)*Y(H1)*state.rho +
        -screened_rates(k_C13_p_to_N14_reaclib)*Y(C13)*Y(H1)*state.rho +
        -screened_rates(k_N13_p_to_O14_reaclib)*Y(N13)*Y(H1)*state.rho +
        -screened_rates(k_N14_p_to_O15_reaclib)*Y(N14)*Y(H1)*state.rho +
        -screened_rates(k_N15_p_to_O16_reaclib)*Y(N15)*Y(H1)*state.rho +
        (-screened_rates(k_O16_p_to_F17_reaclib)*Y(O16)*Y(H1)*state.rho + screened_rates(k_F17_to_p_O16_derived)*Y(F17)) +
        -screened_rates(k_O17_p_to_F18_reaclib)*Y(O17)*Y(H1)*state.rho +
        -screened_rates(k_O18_p_to_F19_reaclib)*Y(O18)*Y(H1)*state.rho +
        -screened_rates(k_F17_p_to_Ne18_reaclib)*Y(F17)*Y(H1)*state.rho +
        -screened_rates(k_F18_p_to_Ne19_reaclib)*Y(F18)*Y(H1)*state.rho +
        -screened_rates(k_F19_p_to_Ne20_reaclib)*Y(F19)*Y(H1)*state.rho +
        screened_rates(k_He3_d_to_p_He4_reaclib)*Y(He3)*Y(H2)*state.rho +
        -screened_rates(k_Li7_p_to_He4_He4_reaclib)*Y(Li7)*Y(H1)*state.rho +
        screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(He4)*Y(N13)*state.rho +
        -screened_rates(k_N15_p_to_He4_C12_reaclib)*Y(N15)*Y(H1)*state.rho +
        screened_rates(k_O14_He4_to_p_F17_reaclib)*Y(He4)*Y(O14)*state.rho +
        -screened_rates(k_O17_p_to_He4_N14_reaclib)*Y(O17)*Y(H1)*state.rho +
        -screened_rates(k_O18_p_to_He4_N15_reaclib)*Y(O18)*Y(H1)*state.rho +
        -screened_rates(k_F18_p_to_He4_O15_reaclib)*Y(F18)*Y(H1)*state.rho +
        screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(F18)*Y(He4)*state.rho +
        -screened_rates(k_F19_p_to_He4_O16_reaclib)*Y(F19)*Y(H1)*state.rho +
        screened_rates(k_He3_He3_to_p_p_He4_reaclib)*amrex::Math::powi<2>(Y(He3))*state.rho +
        screened_rates(k_Be7_d_to_p_He4_He4_reaclib)*Y(Be7)*Y(H2)*state.rho +
        -screened_rates(k_B11_p_to_3He4_reaclib)*Y(B11)*Y(H1)*state.rho +
        2.0*screened_rates(k_Be7_He3_to_p_p_He4_He4_reaclib)*Y(Be7)*Y(He3)*state.rho +
        screened_rates(k_F17_He4_to_p_Ne20_derived)*Y(F17)*Y(He4)*state.rho;

    ydot_nuc(H2) =
        0.5*screened_rates(k_p_p_to_d_beta_pos_reaclib)*amrex::Math::powi<2>(Y(H1))*state.rho +
        0.5*screened_rates(k_p_p_to_d_electron_capture_reaclib)*amrex::Math::powi<2>(Y(H1))*amrex::Math::powi<2>(state.rho)*state.y_e +
        -screened_rates(k_d_p_to_He3_reaclib)*Y(H2)*Y(H1)*state.rho +
        -screened_rates(k_d_d_to_He4_reaclib)*amrex::Math::powi<2>(Y(H2))*state.rho +
        -screened_rates(k_He3_d_to_p_He4_reaclib)*Y(He3)*Y(H2)*state.rho +
        -screened_rates(k_Be7_d_to_p_He4_He4_reaclib)*Y(Be7)*Y(H2)*state.rho;

    ydot_nuc(He3) =
        screened_rates(k_d_p_to_He3_reaclib)*Y(H2)*Y(H1)*state.rho +
        -screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(He3)*Y(H1)*state.rho +
        -screened_rates(k_He3_He4_to_Be7_reaclib)*Y(He3)*Y(He4)*state.rho +
        -screened_rates(k_He3_d_to_p_He4_reaclib)*Y(He3)*Y(H2)*state.rho +
        -screened_rates(k_He3_He3_to_p_p_He4_reaclib)*amrex::Math::powi<2>(Y(He3))*state.rho +
        -screened_rates(k_Be7_He3_to_p_p_He4_He4_reaclib)*Y(Be7)*Y(He3)*state.rho;

    ydot_nuc(He4) =
        2.0*screened_rates(k_B8_to_He4_He4_beta_pos_reaclib)*Y(B8) +
        0.5*screened_rates(k_d_d_to_He4_reaclib)*amrex::Math::powi<2>(Y(H2))*state.rho +
        screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(He3)*Y(H1)*state.rho +
        -screened_rates(k_He3_He4_to_Be7_reaclib)*Y(He3)*Y(He4)*state.rho +
        -screened_rates(k_Li7_He4_to_B11_reaclib)*Y(He4)*Y(Li7)*state.rho +
        -screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*Y(He4)*state.rho +
        -screened_rates(k_N14_He4_to_F18_reaclib)*Y(He4)*Y(N14)*state.rho +
        -screened_rates(k_N15_He4_to_F19_reaclib)*Y(He4)*Y(N15)*state.rho +
        -screened_rates(k_O14_He4_to_Ne18_reaclib)*Y(He4)*Y(O14)*state.rho +
        -screened_rates(k_O15_He4_to_Ne19_reaclib)*Y(He4)*Y(O15)*state.rho +
        -screened_rates(k_O16_He4_to_Ne20_reaclib)*Y(He4)*Y(O16)*state.rho +
        -screened_rates(k_O17_He4_to_Ne21_reaclib)*Y(He4)*Y(O17)*state.rho +
        screened_rates(k_He3_d_to_p_He4_reaclib)*Y(He3)*Y(H2)*state.rho +
        2.0*screened_rates(k_Li7_p_to_He4_He4_reaclib)*Y(Li7)*Y(H1)*state.rho +
        -screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(He4)*Y(N13)*state.rho +
        screened_rates(k_N15_p_to_He4_C12_reaclib)*Y(N15)*Y(H1)*state.rho +
        -screened_rates(k_O14_He4_to_p_F17_reaclib)*Y(He4)*Y(O14)*state.rho +
        screened_rates(k_O17_p_to_He4_N14_reaclib)*Y(O17)*Y(H1)*state.rho +
        screened_rates(k_O18_p_to_He4_N15_reaclib)*Y(O18)*Y(H1)*state.rho +
        screened_rates(k_F18_p_to_He4_O15_reaclib)*Y(F18)*Y(H1)*state.rho +
        -screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(F18)*Y(He4)*state.rho +
        screened_rates(k_F19_p_to_He4_O16_reaclib)*Y(F19)*Y(H1)*state.rho +
        0.5*screened_rates(k_He3_He3_to_p_p_He4_reaclib)*amrex::Math::powi<2>(Y(He3))*state.rho +
        2.0*screened_rates(k_Be7_d_to_p_He4_He4_reaclib)*Y(Be7)*Y(H2)*state.rho +
        3.0*screened_rates(k_B11_p_to_3He4_reaclib)*Y(B11)*Y(H1)*state.rho +
        2.0*screened_rates(k_Be7_He3_to_p_p_He4_He4_reaclib)*Y(Be7)*Y(He3)*state.rho +
        -0.5*screened_rates(k_He4_He4_He4_to_C12_reaclib)*amrex::Math::powi<3>(Y(He4))*amrex::Math::powi<2>(state.rho) +
        -screened_rates(k_F17_He4_to_p_Ne20_derived)*Y(F17)*Y(He4)*state.rho;

    ydot_nuc(Li7) =
        screened_rates(k_Be7_to_Li7_electron_capture_reaclib)*Y(Be7)*state.rho*state.y_e +
        -screened_rates(k_Li7_He4_to_B11_reaclib)*Y(He4)*Y(Li7)*state.rho +
        -screened_rates(k_Li7_p_to_He4_He4_reaclib)*Y(Li7)*Y(H1)*state.rho;

    ydot_nuc(Be7) =
        -screened_rates(k_Be7_to_Li7_electron_capture_reaclib)*Y(Be7)*state.rho*state.y_e +
        screened_rates(k_He3_He4_to_Be7_reaclib)*Y(He3)*Y(He4)*state.rho +
        (-screened_rates(k_Be7_p_to_B8_reaclib)*Y(Be7)*Y(H1)*state.rho + screened_rates(k_B8_to_p_Be7_derived)*Y(B8)) +
        -screened_rates(k_Be7_d_to_p_He4_He4_reaclib)*Y(Be7)*Y(H2)*state.rho +
        -screened_rates(k_Be7_He3_to_p_p_He4_He4_reaclib)*Y(Be7)*Y(He3)*state.rho;

    ydot_nuc(B8) =
        -screened_rates(k_B8_to_He4_He4_beta_pos_reaclib)*Y(B8) +
        (screened_rates(k_Be7_p_to_B8_reaclib)*Y(Be7)*Y(H1)*state.rho + -screened_rates(k_B8_to_p_Be7_derived)*Y(B8));

    ydot_nuc(B11) =
        screened_rates(k_Li7_He4_to_B11_reaclib)*Y(He4)*Y(Li7)*state.rho +
        -screened_rates(k_B11_p_to_C12_reaclib)*Y(B11)*Y(H1)*state.rho +
        -screened_rates(k_B11_p_to_3He4_reaclib)*Y(B11)*Y(H1)*state.rho;

    ydot_nuc(C12) =
        screened_rates(k_B11_p_to_C12_reaclib)*Y(B11)*Y(H1)*state.rho +
        -screened_rates(k_C12_p_to_N13_reaclib)*Y(C12)*Y(H1)*state.rho +
        -screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*Y(He4)*state.rho +
        screened_rates(k_N15_p_to_He4_C12_reaclib)*Y(N15)*Y(H1)*state.rho +
        0.16666666666666667*screened_rates(k_He4_He4_He4_to_C12_reaclib)*amrex::Math::powi<3>(Y(He4))*amrex::Math::powi<2>(state.rho);

    ydot_nuc(C13) =
        screened_rates(k_N13_to_C13_beta_pos_reaclib)*Y(N13) +
        -screened_rates(k_C13_p_to_N14_reaclib)*Y(C13)*Y(H1)*state.rho;

    ydot_nuc(N13) =
        -screened_rates(k_N13_to_C13_beta_pos_reaclib)*Y(N13) +
        screened_rates(k_C12_p_to_N13_reaclib)*Y(C12)*Y(H1)*state.rho +
        -screened_rates(k_N13_p_to_O14_reaclib)*Y(N13)*Y(H1)*state.rho +
        -screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(He4)*Y(N13)*state.rho;

    ydot_nuc(N14) =
        screened_rates(k_O14_to_N14_beta_pos_reaclib)*Y(O14) +
        screened_rates(k_C13_p_to_N14_reaclib)*Y(C13)*Y(H1)*state.rho +
        -screened_rates(k_N14_p_to_O15_reaclib)*Y(N14)*Y(H1)*state.rho +
        -screened_rates(k_N14_He4_to_F18_reaclib)*Y(He4)*Y(N14)*state.rho +
        screened_rates(k_O17_p_to_He4_N14_reaclib)*Y(O17)*Y(H1)*state.rho;

    ydot_nuc(N15) =
        screened_rates(k_O15_to_N15_beta_pos_reaclib)*Y(O15) +
        -screened_rates(k_N15_p_to_O16_reaclib)*Y(N15)*Y(H1)*state.rho +
        -screened_rates(k_N15_He4_to_F19_reaclib)*Y(He4)*Y(N15)*state.rho +
        -screened_rates(k_N15_p_to_He4_C12_reaclib)*Y(N15)*Y(H1)*state.rho +
        screened_rates(k_O18_p_to_He4_N15_reaclib)*Y(O18)*Y(H1)*state.rho;

    ydot_nuc(O14) =
        -screened_rates(k_O14_to_N14_beta_pos_reaclib)*Y(O14) +
        screened_rates(k_N13_p_to_O14_reaclib)*Y(N13)*Y(H1)*state.rho +
        -screened_rates(k_O14_He4_to_Ne18_reaclib)*Y(He4)*Y(O14)*state.rho +
        -screened_rates(k_O14_He4_to_p_F17_reaclib)*Y(He4)*Y(O14)*state.rho;

    ydot_nuc(O15) =
        -screened_rates(k_O15_to_N15_beta_pos_reaclib)*Y(O15) +
        screened_rates(k_N14_p_to_O15_reaclib)*Y(N14)*Y(H1)*state.rho +
        -screened_rates(k_O15_He4_to_Ne19_reaclib)*Y(He4)*Y(O15)*state.rho +
        screened_rates(k_F18_p_to_He4_O15_reaclib)*Y(F18)*Y(H1)*state.rho;

    ydot_nuc(O16) =
        screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*Y(He4)*state.rho +
        screened_rates(k_N15_p_to_O16_reaclib)*Y(N15)*Y(H1)*state.rho +
        (-screened_rates(k_O16_p_to_F17_reaclib)*Y(O16)*Y(H1)*state.rho + screened_rates(k_F17_to_p_O16_derived)*Y(F17)) +
        -screened_rates(k_O16_He4_to_Ne20_reaclib)*Y(He4)*Y(O16)*state.rho +
        screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(He4)*Y(N13)*state.rho +
        screened_rates(k_F19_p_to_He4_O16_reaclib)*Y(F19)*Y(H1)*state.rho;

    ydot_nuc(O17) =
        -screened_rates(k_O17_p_to_F18_reaclib)*Y(O17)*Y(H1)*state.rho +
        -screened_rates(k_O17_He4_to_Ne21_reaclib)*Y(He4)*Y(O17)*state.rho +
        -screened_rates(k_O17_p_to_He4_N14_reaclib)*Y(O17)*Y(H1)*state.rho +
        screened_rates(k_F17_to_O17_electron_capture_weaktab)*Y(F17);

    ydot_nuc(O18) =
        -screened_rates(k_O18_p_to_F19_reaclib)*Y(O18)*Y(H1)*state.rho +
        -screened_rates(k_O18_p_to_He4_N15_reaclib)*Y(O18)*Y(H1)*state.rho +
        screened_rates(k_F18_to_O18_electron_capture_weaktab)*Y(F18);

    ydot_nuc(F17) =
        (screened_rates(k_O16_p_to_F17_reaclib)*Y(O16)*Y(H1)*state.rho + -screened_rates(k_F17_to_p_O16_derived)*Y(F17)) +
        -screened_rates(k_F17_p_to_Ne18_reaclib)*Y(F17)*Y(H1)*state.rho +
        screened_rates(k_O14_He4_to_p_F17_reaclib)*Y(He4)*Y(O14)*state.rho +
        -screened_rates(k_F17_He4_to_p_Ne20_derived)*Y(F17)*Y(He4)*state.rho +
        -screened_rates(k_F17_to_O17_electron_capture_weaktab)*Y(F17);

    ydot_nuc(F18) =
        screened_rates(k_N14_He4_to_F18_reaclib)*Y(He4)*Y(N14)*state.rho +
        screened_rates(k_O17_p_to_F18_reaclib)*Y(O17)*Y(H1)*state.rho +
        -screened_rates(k_F18_p_to_Ne19_reaclib)*Y(F18)*Y(H1)*state.rho +
        -screened_rates(k_F18_p_to_He4_O15_reaclib)*Y(F18)*Y(H1)*state.rho +
        -screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(F18)*Y(He4)*state.rho +
        -screened_rates(k_F18_to_O18_electron_capture_weaktab)*Y(F18) +
        screened_rates(k_Ne18_to_F18_electron_capture_weaktab)*Y(Ne18);

    ydot_nuc(F19) =
        screened_rates(k_N15_He4_to_F19_reaclib)*Y(He4)*Y(N15)*state.rho +
        screened_rates(k_O18_p_to_F19_reaclib)*Y(O18)*Y(H1)*state.rho +
        -screened_rates(k_F19_p_to_Ne20_reaclib)*Y(F19)*Y(H1)*state.rho +
        -screened_rates(k_F19_p_to_He4_O16_reaclib)*Y(F19)*Y(H1)*state.rho +
        screened_rates(k_Ne19_to_F19_electron_capture_weaktab)*Y(Ne19);

    ydot_nuc(Ne18) =
        screened_rates(k_O14_He4_to_Ne18_reaclib)*Y(He4)*Y(O14)*state.rho +
        screened_rates(k_F17_p_to_Ne18_reaclib)*Y(F17)*Y(H1)*state.rho +
        -screened_rates(k_Ne18_to_F18_electron_capture_weaktab)*Y(Ne18);

    ydot_nuc(Ne19) =
        screened_rates(k_O15_He4_to_Ne19_reaclib)*Y(He4)*Y(O15)*state.rho +
        screened_rates(k_F18_p_to_Ne19_reaclib)*Y(F18)*Y(H1)*state.rho +
        -screened_rates(k_Ne19_to_F19_electron_capture_weaktab)*Y(Ne19);

    ydot_nuc(Ne20) =
        screened_rates(k_O16_He4_to_Ne20_reaclib)*Y(He4)*Y(O16)*state.rho +
        screened_rates(k_F19_p_to_Ne20_reaclib)*Y(F19)*Y(H1)*state.rho +
        screened_rates(k_F17_He4_to_p_Ne20_derived)*Y(F17)*Y(He4)*state.rho;

    ydot_nuc(Ne21) =
        screened_rates(k_O17_He4_to_Ne21_reaclib)*Y(He4)*Y(O17)*state.rho +
        screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(F18)*Y(He4)*state.rho;

}


AMREX_GPU_DEVICE AMREX_INLINE
void actual_rhs (const burn_t& state, amrex::Array1D<amrex::Real, 1, neqs>& ydot)
{

    // Set molar abundances
    amrex::Array1D<amrex::Real, 1, NumSpec> Y;
    for (int i = 1; i <= NumSpec; ++i) {
        Y(i) = state.xn[i-1] * aion_inv[i-1];
    }

    // build the rates

    rate_t rate_eval;

    constexpr int do_T_derivatives = 0;

    evaluate_rates<do_T_derivatives, rate_t>(state, Y, rate_eval);

    rhs_nuc(state, ydot, Y, rate_eval.screened_rates);

    // ion binding energy contributions

    amrex::Real enuc;
    ener_gener_rate(ydot, enuc);

    // include any weak rate neutrino losses
    enuc += rate_eval.enuc_weak;

    // Get the thermal neutrino losses

    amrex::Real sneut{};
#ifdef NEUTRINOS
    constexpr int do_derivatives{0};
    amrex::Real dsneutdt{}, dsneutdd{}, dsnuda{}, dsnudz{};

    neutrino_cooling<do_derivatives>(state.T, state.rho, state.abar, state.zbar,
                                     sneut, dsneutdt, dsneutdd, dsnuda, dsnudz);
#endif

    // Append the energy equation (this is erg/g/s)

    ydot(net_ienuc) = enuc - sneut;

}


template<class MatrixType>
AMREX_GPU_DEVICE AMREX_INLINE
void jac_nuc(const burn_t& state,
             MatrixType& jac,
             const amrex::Array1D<amrex::Real, 1, NumSpec>& Y,
             const rate_derivs_t& rate_eval)
{

    using namespace Rates;

    const auto& screened_rates = rate_eval.screened_rates;

    amrex::Real scratch;

    // p row

    scratch = -screened_rates(k_B11_p_to_3He4_reaclib)*Y(B11)*state.rho
              - screened_rates(k_B11_p_to_C12_reaclib)*Y(B11)*state.rho
              - screened_rates(k_Be7_p_to_B8_reaclib)*Y(Be7)*state.rho
              - screened_rates(k_C12_p_to_N13_reaclib)*Y(C12)*state.rho
              - screened_rates(k_C13_p_to_N14_reaclib)*Y(C13)*state.rho
              - screened_rates(k_F17_p_to_Ne18_reaclib)*Y(F17)*state.rho
              - screened_rates(k_F18_p_to_He4_O15_reaclib)*Y(F18)*state.rho
              - screened_rates(k_F18_p_to_Ne19_reaclib)*Y(F18)*state.rho
              - screened_rates(k_F19_p_to_He4_O16_reaclib)*Y(F19)*state.rho
              - screened_rates(k_F19_p_to_Ne20_reaclib)*Y(F19)*state.rho
              - screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(He3)*state.rho
              - screened_rates(k_Li7_p_to_He4_He4_reaclib)*Y(Li7)*state.rho
              - screened_rates(k_N13_p_to_O14_reaclib)*Y(N13)*state.rho
              - screened_rates(k_N14_p_to_O15_reaclib)*Y(N14)*state.rho
              - screened_rates(k_N15_p_to_He4_C12_reaclib)*Y(N15)*state.rho
              - screened_rates(k_N15_p_to_O16_reaclib)*Y(N15)*state.rho
              - screened_rates(k_O16_p_to_F17_reaclib)*Y(O16)*state.rho
              - screened_rates(k_O17_p_to_F18_reaclib)*Y(O17)*state.rho
              - screened_rates(k_O17_p_to_He4_N14_reaclib)*Y(O17)*state.rho
              - screened_rates(k_O18_p_to_F19_reaclib)*Y(O18)*state.rho
              - screened_rates(k_O18_p_to_He4_N15_reaclib)*Y(O18)*state.rho
              - screened_rates(k_d_p_to_He3_reaclib)*Y(H2)*state.rho
              - 2.0*screened_rates(k_p_p_to_d_beta_pos_reaclib)*Y(H1)*state.rho
              - 2.0*screened_rates(k_p_p_to_d_electron_capture_reaclib)*Y(H1)*amrex::Math::powi<2>(state.rho)*state.y_e;
    jac.set(H1, H1, scratch);

    scratch = screened_rates(k_Be7_d_to_p_He4_He4_reaclib)*Y(Be7)*state.rho
              + screened_rates(k_He3_d_to_p_He4_reaclib)*Y(He3)*state.rho
              - screened_rates(k_d_p_to_He3_reaclib)*Y(H1)*state.rho;
    jac.set(H1, H2, scratch);

    scratch = 2.0*screened_rates(k_Be7_He3_to_p_p_He4_He4_reaclib)*Y(Be7)*state.rho
              + 2.0*screened_rates(k_He3_He3_to_p_p_He4_reaclib)*Y(He3)*state.rho
              + screened_rates(k_He3_d_to_p_He4_reaclib)*Y(H2)*state.rho
              - screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(H1)*state.rho;
    jac.set(H1, He3, scratch);

    scratch = screened_rates(k_F17_He4_to_p_Ne20_derived)*Y(F17)*state.rho
              + screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(F18)*state.rho
              + screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(N13)*state.rho
              + screened_rates(k_O14_He4_to_p_F17_reaclib)*Y(O14)*state.rho;
    jac.set(H1, He4, scratch);

    scratch = -screened_rates(k_Li7_p_to_He4_He4_reaclib)*Y(H1)*state.rho;
    jac.set(H1, Li7, scratch);

    scratch = 2.0*screened_rates(k_Be7_He3_to_p_p_He4_He4_reaclib)*Y(He3)*state.rho
              + screened_rates(k_Be7_d_to_p_He4_He4_reaclib)*Y(H2)*state.rho
              - screened_rates(k_Be7_p_to_B8_reaclib)*Y(H1)*state.rho;
    jac.set(H1, Be7, scratch);

    scratch = screened_rates(k_B8_to_p_Be7_derived);
    jac.set(H1, B8, scratch);

    scratch = -screened_rates(k_B11_p_to_3He4_reaclib)*Y(H1)*state.rho
              - screened_rates(k_B11_p_to_C12_reaclib)*Y(H1)*state.rho;
    jac.set(H1, B11, scratch);

    scratch = -screened_rates(k_C12_p_to_N13_reaclib)*Y(H1)*state.rho;
    jac.set(H1, C12, scratch);

    scratch = -screened_rates(k_C13_p_to_N14_reaclib)*Y(H1)*state.rho;
    jac.set(H1, C13, scratch);

    scratch = screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(He4)*state.rho
              - screened_rates(k_N13_p_to_O14_reaclib)*Y(H1)*state.rho;
    jac.set(H1, N13, scratch);

    scratch = -screened_rates(k_N14_p_to_O15_reaclib)*Y(H1)*state.rho;
    jac.set(H1, N14, scratch);

    scratch = -screened_rates(k_N15_p_to_He4_C12_reaclib)*Y(H1)*state.rho
              - screened_rates(k_N15_p_to_O16_reaclib)*Y(H1)*state.rho;
    jac.set(H1, N15, scratch);

    scratch = screened_rates(k_O14_He4_to_p_F17_reaclib)*Y(He4)*state.rho;
    jac.set(H1, O14, scratch);

    jac.set(H1, O15, 0.0);

    scratch = -screened_rates(k_O16_p_to_F17_reaclib)*Y(H1)*state.rho;
    jac.set(H1, O16, scratch);

    scratch = -screened_rates(k_O17_p_to_F18_reaclib)*Y(H1)*state.rho
              - screened_rates(k_O17_p_to_He4_N14_reaclib)*Y(H1)*state.rho;
    jac.set(H1, O17, scratch);

    scratch = -screened_rates(k_O18_p_to_F19_reaclib)*Y(H1)*state.rho
              - screened_rates(k_O18_p_to_He4_N15_reaclib)*Y(H1)*state.rho;
    jac.set(H1, O18, scratch);

    scratch = screened_rates(k_F17_He4_to_p_Ne20_derived)*Y(He4)*state.rho
              - screened_rates(k_F17_p_to_Ne18_reaclib)*Y(H1)*state.rho
              + screened_rates(k_F17_to_p_O16_derived);
    jac.set(H1, F17, scratch);

    scratch = screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(He4)*state.rho
              - screened_rates(k_F18_p_to_He4_O15_reaclib)*Y(H1)*state.rho
              - screened_rates(k_F18_p_to_Ne19_reaclib)*Y(H1)*state.rho;
    jac.set(H1, F18, scratch);

    scratch = -screened_rates(k_F19_p_to_He4_O16_reaclib)*Y(H1)*state.rho
              - screened_rates(k_F19_p_to_Ne20_reaclib)*Y(H1)*state.rho;
    jac.set(H1, F19, scratch);

    jac.set(H1, Ne18, 0.0);

    jac.set(H1, Ne19, 0.0);

    jac.set(H1, Ne20, 0.0);

    jac.set(H1, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = -screened_rates(k_p_p_to_d_beta_pos_reaclib)*amrex::Math::powi<2>(Y(H1))*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_p));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_p));
        }
        {
            const amrex::Real flux = -screened_rates(k_p_p_to_d_electron_capture_reaclib)*amrex::Math::powi<2>(Y(H1))*amrex::Math::powi<2>(state.rho)*state.y_e;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_p));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_p));
        }
        {
            const amrex::Real flux = -screened_rates(k_d_p_to_He3_reaclib)*Y(H2)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_d));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_d));
        }
        {
            const amrex::Real flux = -screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(He3)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_He3));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_He3));
        }
        {
            const amrex::Real flux = -screened_rates(k_Be7_p_to_B8_reaclib)*Y(Be7)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_Be7));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_Be7));
        }
        {
            const amrex::Real flux = -screened_rates(k_B11_p_to_C12_reaclib)*Y(B11)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_B11));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_B11));
        }
        {
            const amrex::Real flux = -screened_rates(k_C12_p_to_N13_reaclib)*Y(C12)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_C12));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_C12));
        }
        {
            const amrex::Real flux = -screened_rates(k_C13_p_to_N14_reaclib)*Y(C13)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_C13));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_C13));
        }
        {
            const amrex::Real flux = -screened_rates(k_N13_p_to_O14_reaclib)*Y(N13)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_N13));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_N13));
        }
        {
            const amrex::Real flux = -screened_rates(k_N14_p_to_O15_reaclib)*Y(N14)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_N14));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_N14));
        }
        {
            const amrex::Real flux = -screened_rates(k_N15_p_to_O16_reaclib)*Y(N15)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_N15));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_N15));
        }
        {
            const amrex::Real flux = -screened_rates(k_O16_p_to_F17_reaclib)*Y(O16)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_O16));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_O16));
        }
        {
            const amrex::Real flux = -screened_rates(k_O17_p_to_F18_reaclib)*Y(O17)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_O17));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_O17));
        }
        {
            const amrex::Real flux = -screened_rates(k_O18_p_to_F19_reaclib)*Y(O18)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_O18));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_O18));
        }
        {
            const amrex::Real flux = -screened_rates(k_F17_p_to_Ne18_reaclib)*Y(F17)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_F17));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_F17));
        }
        {
            const amrex::Real flux = -screened_rates(k_F18_p_to_Ne19_reaclib)*Y(F18)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_F18));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_F18));
        }
        {
            const amrex::Real flux = -screened_rates(k_F19_p_to_Ne20_reaclib)*Y(F19)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_F19));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_F19));
        }
        {
            const amrex::Real flux = screened_rates(k_He3_d_to_p_He4_reaclib)*Y(He3)*Y(H2)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_d_He3));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_d_He3));
        }
        {
            const amrex::Real flux = -screened_rates(k_Li7_p_to_He4_He4_reaclib)*Y(Li7)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_Li7));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_Li7));
        }
        {
            const amrex::Real flux = screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(He4)*Y(N13)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_N13));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_N13));
        }
        {
            const amrex::Real flux = -screened_rates(k_N15_p_to_He4_C12_reaclib)*Y(N15)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_N15));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_N15));
        }
        {
            const amrex::Real flux = screened_rates(k_O14_He4_to_p_F17_reaclib)*Y(He4)*Y(O14)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_O14));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_O14));
        }
        {
            const amrex::Real flux = -screened_rates(k_O17_p_to_He4_N14_reaclib)*Y(O17)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_O17));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_O17));
        }
        {
            const amrex::Real flux = -screened_rates(k_O18_p_to_He4_N15_reaclib)*Y(O18)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_O18));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_O18));
        }
        {
            const amrex::Real flux = screened_rates(k_F17_He4_to_p_Ne20_reaclib)*Y(F17)*Y(He4)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_F17));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_F17));
        }
        {
            const amrex::Real flux = -screened_rates(k_F18_p_to_He4_O15_reaclib)*Y(F18)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_F18));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_F18));
        }
        {
            const amrex::Real flux = screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(F18)*Y(He4)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_F18));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_F18));
        }
        {
            const amrex::Real flux = -screened_rates(k_F19_p_to_He4_O16_reaclib)*Y(F19)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_F19));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_F19));
        }
        {
            const amrex::Real flux = screened_rates(k_He3_He3_to_p_p_He4_reaclib)*amrex::Math::powi<2>(Y(He3))*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He3_He3));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He3_He3));
        }
        {
            const amrex::Real flux = screened_rates(k_Be7_d_to_p_He4_He4_reaclib)*Y(Be7)*Y(H2)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_d_Be7));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_d_Be7));
        }
        {
            const amrex::Real flux = -screened_rates(k_B11_p_to_3He4_reaclib)*Y(B11)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_B11));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_B11));
        }
        {
            const amrex::Real flux = 2.0*screened_rates(k_Be7_He3_to_p_p_He4_He4_reaclib)*Y(Be7)*Y(He3)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He3_Be7));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He3_Be7));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(H1, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // d row

    scratch = -screened_rates(k_d_p_to_He3_reaclib)*Y(H2)*state.rho
              + 1.0*screened_rates(k_p_p_to_d_beta_pos_reaclib)*Y(H1)*state.rho
              + 1.0*screened_rates(k_p_p_to_d_electron_capture_reaclib)*Y(H1)*amrex::Math::powi<2>(state.rho)*state.y_e;
    jac.set(H2, H1, scratch);

    scratch = -screened_rates(k_Be7_d_to_p_He4_He4_reaclib)*Y(Be7)*state.rho
              - screened_rates(k_He3_d_to_p_He4_reaclib)*Y(He3)*state.rho
              - 2.0*screened_rates(k_d_d_to_He4_reaclib)*Y(H2)*state.rho
              - screened_rates(k_d_p_to_He3_reaclib)*Y(H1)*state.rho;
    jac.set(H2, H2, scratch);

    scratch = -screened_rates(k_He3_d_to_p_He4_reaclib)*Y(H2)*state.rho;
    jac.set(H2, He3, scratch);

    jac.set(H2, He4, 0.0);

    jac.set(H2, Li7, 0.0);

    scratch = -screened_rates(k_Be7_d_to_p_He4_He4_reaclib)*Y(H2)*state.rho;
    jac.set(H2, Be7, scratch);

    jac.set(H2, B8, 0.0);

    jac.set(H2, B11, 0.0);

    jac.set(H2, C12, 0.0);

    jac.set(H2, C13, 0.0);

    jac.set(H2, N13, 0.0);

    jac.set(H2, N14, 0.0);

    jac.set(H2, N15, 0.0);

    jac.set(H2, O14, 0.0);

    jac.set(H2, O15, 0.0);

    jac.set(H2, O16, 0.0);

    jac.set(H2, O17, 0.0);

    jac.set(H2, O18, 0.0);

    jac.set(H2, F17, 0.0);

    jac.set(H2, F18, 0.0);

    jac.set(H2, F19, 0.0);

    jac.set(H2, Ne18, 0.0);

    jac.set(H2, Ne19, 0.0);

    jac.set(H2, Ne20, 0.0);

    jac.set(H2, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = 0.5*screened_rates(k_p_p_to_d_beta_pos_reaclib)*amrex::Math::powi<2>(Y(H1))*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_p));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_p));
        }
        {
            const amrex::Real flux = 0.5*screened_rates(k_p_p_to_d_electron_capture_reaclib)*amrex::Math::powi<2>(Y(H1))*amrex::Math::powi<2>(state.rho)*state.y_e;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_p));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_p));
        }
        {
            const amrex::Real flux = -screened_rates(k_d_p_to_He3_reaclib)*Y(H2)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_d));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_d));
        }
        {
            const amrex::Real flux = -screened_rates(k_d_d_to_He4_reaclib)*amrex::Math::powi<2>(Y(H2))*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_d_d));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_d_d));
        }
        {
            const amrex::Real flux = -screened_rates(k_He3_d_to_p_He4_reaclib)*Y(He3)*Y(H2)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_d_He3));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_d_He3));
        }
        {
            const amrex::Real flux = -screened_rates(k_Be7_d_to_p_He4_He4_reaclib)*Y(Be7)*Y(H2)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_d_Be7));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_d_Be7));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(H2, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // He3 row

    scratch = -screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(He3)*state.rho
              + screened_rates(k_d_p_to_He3_reaclib)*Y(H2)*state.rho;
    jac.set(He3, H1, scratch);

    scratch = -screened_rates(k_He3_d_to_p_He4_reaclib)*Y(He3)*state.rho
              + screened_rates(k_d_p_to_He3_reaclib)*Y(H1)*state.rho;
    jac.set(He3, H2, scratch);

    scratch = -screened_rates(k_Be7_He3_to_p_p_He4_He4_reaclib)*Y(Be7)*state.rho
              - 2.0*screened_rates(k_He3_He3_to_p_p_He4_reaclib)*Y(He3)*state.rho
              - screened_rates(k_He3_He4_to_Be7_reaclib)*Y(He4)*state.rho
              - screened_rates(k_He3_d_to_p_He4_reaclib)*Y(H2)*state.rho
              - screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(H1)*state.rho;
    jac.set(He3, He3, scratch);

    scratch = -screened_rates(k_He3_He4_to_Be7_reaclib)*Y(He3)*state.rho;
    jac.set(He3, He4, scratch);

    jac.set(He3, Li7, 0.0);

    scratch = -screened_rates(k_Be7_He3_to_p_p_He4_He4_reaclib)*Y(He3)*state.rho;
    jac.set(He3, Be7, scratch);

    jac.set(He3, B8, 0.0);

    jac.set(He3, B11, 0.0);

    jac.set(He3, C12, 0.0);

    jac.set(He3, C13, 0.0);

    jac.set(He3, N13, 0.0);

    jac.set(He3, N14, 0.0);

    jac.set(He3, N15, 0.0);

    jac.set(He3, O14, 0.0);

    jac.set(He3, O15, 0.0);

    jac.set(He3, O16, 0.0);

    jac.set(He3, O17, 0.0);

    jac.set(He3, O18, 0.0);

    jac.set(He3, F17, 0.0);

    jac.set(He3, F18, 0.0);

    jac.set(He3, F19, 0.0);

    jac.set(He3, Ne18, 0.0);

    jac.set(He3, Ne19, 0.0);

    jac.set(He3, Ne20, 0.0);

    jac.set(He3, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = screened_rates(k_d_p_to_He3_reaclib)*Y(H2)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_d));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_d));
        }
        {
            const amrex::Real flux = -screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(He3)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_He3));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_He3));
        }
        {
            const amrex::Real flux = -screened_rates(k_He3_He4_to_Be7_reaclib)*Y(He3)*Y(He4)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He3_He4));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He3_He4));
        }
        {
            const amrex::Real flux = -screened_rates(k_He3_d_to_p_He4_reaclib)*Y(He3)*Y(H2)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_d_He3));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_d_He3));
        }
        {
            const amrex::Real flux = -screened_rates(k_He3_He3_to_p_p_He4_reaclib)*amrex::Math::powi<2>(Y(He3))*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He3_He3));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He3_He3));
        }
        {
            const amrex::Real flux = -screened_rates(k_Be7_He3_to_p_p_He4_He4_reaclib)*Y(Be7)*Y(He3)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He3_Be7));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He3_Be7));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(He3, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // He4 row

    scratch = 3.0*screened_rates(k_B11_p_to_3He4_reaclib)*Y(B11)*state.rho
              + screened_rates(k_F18_p_to_He4_O15_reaclib)*Y(F18)*state.rho
              + screened_rates(k_F19_p_to_He4_O16_reaclib)*Y(F19)*state.rho
              + screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(He3)*state.rho
              + 2.0*screened_rates(k_Li7_p_to_He4_He4_reaclib)*Y(Li7)*state.rho
              + screened_rates(k_N15_p_to_He4_C12_reaclib)*Y(N15)*state.rho
              + screened_rates(k_O17_p_to_He4_N14_reaclib)*Y(O17)*state.rho
              + screened_rates(k_O18_p_to_He4_N15_reaclib)*Y(O18)*state.rho;
    jac.set(He4, H1, scratch);

    scratch = 2.0*screened_rates(k_Be7_d_to_p_He4_He4_reaclib)*Y(Be7)*state.rho
              + screened_rates(k_He3_d_to_p_He4_reaclib)*Y(He3)*state.rho
              + 1.0*screened_rates(k_d_d_to_He4_reaclib)*Y(H2)*state.rho;
    jac.set(He4, H2, scratch);

    scratch = 2.0*screened_rates(k_Be7_He3_to_p_p_He4_He4_reaclib)*Y(Be7)*state.rho
              + 1.0*screened_rates(k_He3_He3_to_p_p_He4_reaclib)*Y(He3)*state.rho
              - screened_rates(k_He3_He4_to_Be7_reaclib)*Y(He4)*state.rho
              + screened_rates(k_He3_d_to_p_He4_reaclib)*Y(H2)*state.rho
              + screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(H1)*state.rho;
    jac.set(He4, He3, scratch);

    scratch = -screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*state.rho
              - screened_rates(k_F17_He4_to_p_Ne20_derived)*Y(F17)*state.rho
              - screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(F18)*state.rho
              - screened_rates(k_He3_He4_to_Be7_reaclib)*Y(He3)*state.rho
              - 1.5*screened_rates(k_He4_He4_He4_to_C12_reaclib)*amrex::Math::powi<2>(Y(He4))*amrex::Math::powi<2>(state.rho)
              - screened_rates(k_Li7_He4_to_B11_reaclib)*Y(Li7)*state.rho
              - screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(N13)*state.rho
              - screened_rates(k_N14_He4_to_F18_reaclib)*Y(N14)*state.rho
              - screened_rates(k_N15_He4_to_F19_reaclib)*Y(N15)*state.rho
              - screened_rates(k_O14_He4_to_Ne18_reaclib)*Y(O14)*state.rho
              - screened_rates(k_O14_He4_to_p_F17_reaclib)*Y(O14)*state.rho
              - screened_rates(k_O15_He4_to_Ne19_reaclib)*Y(O15)*state.rho
              - screened_rates(k_O16_He4_to_Ne20_reaclib)*Y(O16)*state.rho
              - screened_rates(k_O17_He4_to_Ne21_reaclib)*Y(O17)*state.rho;
    jac.set(He4, He4, scratch);

    scratch = -screened_rates(k_Li7_He4_to_B11_reaclib)*Y(He4)*state.rho
              + 2.0*screened_rates(k_Li7_p_to_He4_He4_reaclib)*Y(H1)*state.rho;
    jac.set(He4, Li7, scratch);

    scratch = 2.0*screened_rates(k_Be7_He3_to_p_p_He4_He4_reaclib)*Y(He3)*state.rho
              + 2.0*screened_rates(k_Be7_d_to_p_He4_He4_reaclib)*Y(H2)*state.rho;
    jac.set(He4, Be7, scratch);

    scratch = 2.0*screened_rates(k_B8_to_He4_He4_beta_pos_reaclib);
    jac.set(He4, B8, scratch);

    scratch = 3.0*screened_rates(k_B11_p_to_3He4_reaclib)*Y(H1)*state.rho;
    jac.set(He4, B11, scratch);

    scratch = -screened_rates(k_C12_He4_to_O16_reaclib)*Y(He4)*state.rho;
    jac.set(He4, C12, scratch);

    jac.set(He4, C13, 0.0);

    scratch = -screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(He4)*state.rho;
    jac.set(He4, N13, scratch);

    scratch = -screened_rates(k_N14_He4_to_F18_reaclib)*Y(He4)*state.rho;
    jac.set(He4, N14, scratch);

    scratch = -screened_rates(k_N15_He4_to_F19_reaclib)*Y(He4)*state.rho
              + screened_rates(k_N15_p_to_He4_C12_reaclib)*Y(H1)*state.rho;
    jac.set(He4, N15, scratch);

    scratch = -screened_rates(k_O14_He4_to_Ne18_reaclib)*Y(He4)*state.rho
              - screened_rates(k_O14_He4_to_p_F17_reaclib)*Y(He4)*state.rho;
    jac.set(He4, O14, scratch);

    scratch = -screened_rates(k_O15_He4_to_Ne19_reaclib)*Y(He4)*state.rho;
    jac.set(He4, O15, scratch);

    scratch = -screened_rates(k_O16_He4_to_Ne20_reaclib)*Y(He4)*state.rho;
    jac.set(He4, O16, scratch);

    scratch = -screened_rates(k_O17_He4_to_Ne21_reaclib)*Y(He4)*state.rho
              + screened_rates(k_O17_p_to_He4_N14_reaclib)*Y(H1)*state.rho;
    jac.set(He4, O17, scratch);

    scratch = screened_rates(k_O18_p_to_He4_N15_reaclib)*Y(H1)*state.rho;
    jac.set(He4, O18, scratch);

    scratch = -screened_rates(k_F17_He4_to_p_Ne20_derived)*Y(He4)*state.rho;
    jac.set(He4, F17, scratch);

    scratch = -screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(He4)*state.rho
              + screened_rates(k_F18_p_to_He4_O15_reaclib)*Y(H1)*state.rho;
    jac.set(He4, F18, scratch);

    scratch = screened_rates(k_F19_p_to_He4_O16_reaclib)*Y(H1)*state.rho;
    jac.set(He4, F19, scratch);

    jac.set(He4, Ne18, 0.0);

    jac.set(He4, Ne19, 0.0);

    jac.set(He4, Ne20, 0.0);

    jac.set(He4, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = 0.5*screened_rates(k_d_d_to_He4_reaclib)*amrex::Math::powi<2>(Y(H2))*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_d_d));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_d_d));
        }
        {
            const amrex::Real flux = screened_rates(k_He3_p_to_He4_beta_pos_reaclib)*Y(He3)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_He3));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_He3));
        }
        {
            const amrex::Real flux = -screened_rates(k_He3_He4_to_Be7_reaclib)*Y(He3)*Y(He4)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He3_He4));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He3_He4));
        }
        {
            const amrex::Real flux = -screened_rates(k_Li7_He4_to_B11_reaclib)*Y(He4)*Y(Li7)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_Li7));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_Li7));
        }
        {
            const amrex::Real flux = -screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*Y(He4)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_C12));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_C12));
        }
        {
            const amrex::Real flux = -screened_rates(k_N14_He4_to_F18_reaclib)*Y(He4)*Y(N14)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_N14));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_N14));
        }
        {
            const amrex::Real flux = -screened_rates(k_N15_He4_to_F19_reaclib)*Y(He4)*Y(N15)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_N15));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_N15));
        }
        {
            const amrex::Real flux = -screened_rates(k_O14_He4_to_Ne18_reaclib)*Y(He4)*Y(O14)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_O14));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_O14));
        }
        {
            const amrex::Real flux = -screened_rates(k_O15_He4_to_Ne19_reaclib)*Y(He4)*Y(O15)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_O15));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_O15));
        }
        {
            const amrex::Real flux = -screened_rates(k_O16_He4_to_Ne20_reaclib)*Y(He4)*Y(O16)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_O16));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_O16));
        }
        {
            const amrex::Real flux = -screened_rates(k_O17_He4_to_Ne21_reaclib)*Y(He4)*Y(O17)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_O17));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_O17));
        }
        {
            const amrex::Real flux = screened_rates(k_He3_d_to_p_He4_reaclib)*Y(He3)*Y(H2)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_d_He3));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_d_He3));
        }
        {
            const amrex::Real flux = 2.0*screened_rates(k_Li7_p_to_He4_He4_reaclib)*Y(Li7)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_Li7));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_Li7));
        }
        {
            const amrex::Real flux = -screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(He4)*Y(N13)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_N13));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_N13));
        }
        {
            const amrex::Real flux = screened_rates(k_N15_p_to_He4_C12_reaclib)*Y(N15)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_N15));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_N15));
        }
        {
            const amrex::Real flux = -screened_rates(k_O14_He4_to_p_F17_reaclib)*Y(He4)*Y(O14)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_O14));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_O14));
        }
        {
            const amrex::Real flux = screened_rates(k_O17_p_to_He4_N14_reaclib)*Y(O17)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_O17));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_O17));
        }
        {
            const amrex::Real flux = screened_rates(k_O18_p_to_He4_N15_reaclib)*Y(O18)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_O18));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_O18));
        }
        {
            const amrex::Real flux = -screened_rates(k_F17_He4_to_p_Ne20_reaclib)*Y(F17)*Y(He4)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_F17));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_F17));
        }
        {
            const amrex::Real flux = screened_rates(k_F18_p_to_He4_O15_reaclib)*Y(F18)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_F18));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_F18));
        }
        {
            const amrex::Real flux = -screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(F18)*Y(He4)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_F18));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_F18));
        }
        {
            const amrex::Real flux = screened_rates(k_F19_p_to_He4_O16_reaclib)*Y(F19)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_F19));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_F19));
        }
        {
            const amrex::Real flux = 0.5*screened_rates(k_He3_He3_to_p_p_He4_reaclib)*amrex::Math::powi<2>(Y(He3))*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He3_He3));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He3_He3));
        }
        {
            const amrex::Real flux = 2.0*screened_rates(k_Be7_d_to_p_He4_He4_reaclib)*Y(Be7)*Y(H2)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_d_Be7));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_d_Be7));
        }
        {
            const amrex::Real flux = 3.0*screened_rates(k_B11_p_to_3He4_reaclib)*Y(B11)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_B11));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_B11));
        }
        {
            const amrex::Real flux = 2.0*screened_rates(k_Be7_He3_to_p_p_He4_He4_reaclib)*Y(Be7)*Y(He3)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He3_Be7));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He3_Be7));
        }
        {
            const amrex::Real flux = -0.5*screened_rates(k_He4_He4_He4_to_C12_reaclib)*amrex::Math::powi<3>(Y(He4))*amrex::Math::powi<2>(state.rho);
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_He4) + rate_eval.dlog_screen_dYe(k_He4_Be8));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_He4) + rate_eval.dlog_screen_dS2(k_He4_Be8));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(He4, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // Li7 row

    scratch = -screened_rates(k_Li7_p_to_He4_He4_reaclib)*Y(Li7)*state.rho;
    jac.set(Li7, H1, scratch);

    jac.set(Li7, H2, 0.0);

    jac.set(Li7, He3, 0.0);

    scratch = -screened_rates(k_Li7_He4_to_B11_reaclib)*Y(Li7)*state.rho;
    jac.set(Li7, He4, scratch);

    scratch = -screened_rates(k_Li7_He4_to_B11_reaclib)*Y(He4)*state.rho
              - screened_rates(k_Li7_p_to_He4_He4_reaclib)*Y(H1)*state.rho;
    jac.set(Li7, Li7, scratch);

    scratch = screened_rates(k_Be7_to_Li7_electron_capture_reaclib)*state.rho*state.y_e;
    jac.set(Li7, Be7, scratch);

    jac.set(Li7, B8, 0.0);

    jac.set(Li7, B11, 0.0);

    jac.set(Li7, C12, 0.0);

    jac.set(Li7, C13, 0.0);

    jac.set(Li7, N13, 0.0);

    jac.set(Li7, N14, 0.0);

    jac.set(Li7, N15, 0.0);

    jac.set(Li7, O14, 0.0);

    jac.set(Li7, O15, 0.0);

    jac.set(Li7, O16, 0.0);

    jac.set(Li7, O17, 0.0);

    jac.set(Li7, O18, 0.0);

    jac.set(Li7, F17, 0.0);

    jac.set(Li7, F18, 0.0);

    jac.set(Li7, F19, 0.0);

    jac.set(Li7, Ne18, 0.0);

    jac.set(Li7, Ne19, 0.0);

    jac.set(Li7, Ne20, 0.0);

    jac.set(Li7, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = -screened_rates(k_Li7_He4_to_B11_reaclib)*Y(He4)*Y(Li7)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_Li7));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_Li7));
        }
        {
            const amrex::Real flux = -screened_rates(k_Li7_p_to_He4_He4_reaclib)*Y(Li7)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_Li7));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_Li7));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(Li7, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // Be7 row

    scratch = -screened_rates(k_Be7_p_to_B8_reaclib)*Y(Be7)*state.rho;
    jac.set(Be7, H1, scratch);

    scratch = -screened_rates(k_Be7_d_to_p_He4_He4_reaclib)*Y(Be7)*state.rho;
    jac.set(Be7, H2, scratch);

    scratch = -screened_rates(k_Be7_He3_to_p_p_He4_He4_reaclib)*Y(Be7)*state.rho
              + screened_rates(k_He3_He4_to_Be7_reaclib)*Y(He4)*state.rho;
    jac.set(Be7, He3, scratch);

    scratch = screened_rates(k_He3_He4_to_Be7_reaclib)*Y(He3)*state.rho;
    jac.set(Be7, He4, scratch);

    jac.set(Be7, Li7, 0.0);

    scratch = -screened_rates(k_Be7_He3_to_p_p_He4_He4_reaclib)*Y(He3)*state.rho
              - screened_rates(k_Be7_d_to_p_He4_He4_reaclib)*Y(H2)*state.rho
              - screened_rates(k_Be7_p_to_B8_reaclib)*Y(H1)*state.rho
              - screened_rates(k_Be7_to_Li7_electron_capture_reaclib)*state.rho*state.y_e;
    jac.set(Be7, Be7, scratch);

    scratch = screened_rates(k_B8_to_p_Be7_derived);
    jac.set(Be7, B8, scratch);

    jac.set(Be7, B11, 0.0);

    jac.set(Be7, C12, 0.0);

    jac.set(Be7, C13, 0.0);

    jac.set(Be7, N13, 0.0);

    jac.set(Be7, N14, 0.0);

    jac.set(Be7, N15, 0.0);

    jac.set(Be7, O14, 0.0);

    jac.set(Be7, O15, 0.0);

    jac.set(Be7, O16, 0.0);

    jac.set(Be7, O17, 0.0);

    jac.set(Be7, O18, 0.0);

    jac.set(Be7, F17, 0.0);

    jac.set(Be7, F18, 0.0);

    jac.set(Be7, F19, 0.0);

    jac.set(Be7, Ne18, 0.0);

    jac.set(Be7, Ne19, 0.0);

    jac.set(Be7, Ne20, 0.0);

    jac.set(Be7, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = screened_rates(k_He3_He4_to_Be7_reaclib)*Y(He3)*Y(He4)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He3_He4));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He3_He4));
        }
        {
            const amrex::Real flux = -screened_rates(k_Be7_p_to_B8_reaclib)*Y(Be7)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_Be7));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_Be7));
        }
        {
            const amrex::Real flux = -screened_rates(k_Be7_d_to_p_He4_He4_reaclib)*Y(Be7)*Y(H2)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_d_Be7));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_d_Be7));
        }
        {
            const amrex::Real flux = -screened_rates(k_Be7_He3_to_p_p_He4_He4_reaclib)*Y(Be7)*Y(He3)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He3_Be7));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He3_Be7));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(Be7, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // B8 row

    scratch = screened_rates(k_Be7_p_to_B8_reaclib)*Y(Be7)*state.rho;
    jac.set(B8, H1, scratch);

    jac.set(B8, H2, 0.0);

    jac.set(B8, He3, 0.0);

    jac.set(B8, He4, 0.0);

    jac.set(B8, Li7, 0.0);

    scratch = screened_rates(k_Be7_p_to_B8_reaclib)*Y(H1)*state.rho;
    jac.set(B8, Be7, scratch);

    scratch = -screened_rates(k_B8_to_He4_He4_beta_pos_reaclib)
              - screened_rates(k_B8_to_p_Be7_derived);
    jac.set(B8, B8, scratch);

    jac.set(B8, B11, 0.0);

    jac.set(B8, C12, 0.0);

    jac.set(B8, C13, 0.0);

    jac.set(B8, N13, 0.0);

    jac.set(B8, N14, 0.0);

    jac.set(B8, N15, 0.0);

    jac.set(B8, O14, 0.0);

    jac.set(B8, O15, 0.0);

    jac.set(B8, O16, 0.0);

    jac.set(B8, O17, 0.0);

    jac.set(B8, O18, 0.0);

    jac.set(B8, F17, 0.0);

    jac.set(B8, F18, 0.0);

    jac.set(B8, F19, 0.0);

    jac.set(B8, Ne18, 0.0);

    jac.set(B8, Ne19, 0.0);

    jac.set(B8, Ne20, 0.0);

    jac.set(B8, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = screened_rates(k_Be7_p_to_B8_reaclib)*Y(Be7)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_Be7));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_Be7));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(B8, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // B11 row

    scratch = -screened_rates(k_B11_p_to_3He4_reaclib)*Y(B11)*state.rho
              - screened_rates(k_B11_p_to_C12_reaclib)*Y(B11)*state.rho;
    jac.set(B11, H1, scratch);

    jac.set(B11, H2, 0.0);

    jac.set(B11, He3, 0.0);

    scratch = screened_rates(k_Li7_He4_to_B11_reaclib)*Y(Li7)*state.rho;
    jac.set(B11, He4, scratch);

    scratch = screened_rates(k_Li7_He4_to_B11_reaclib)*Y(He4)*state.rho;
    jac.set(B11, Li7, scratch);

    jac.set(B11, Be7, 0.0);

    jac.set(B11, B8, 0.0);

    scratch = -screened_rates(k_B11_p_to_3He4_reaclib)*Y(H1)*state.rho
              - screened_rates(k_B11_p_to_C12_reaclib)*Y(H1)*state.rho;
    jac.set(B11, B11, scratch);

    jac.set(B11, C12, 0.0);

    jac.set(B11, C13, 0.0);

    jac.set(B11, N13, 0.0);

    jac.set(B11, N14, 0.0);

    jac.set(B11, N15, 0.0);

    jac.set(B11, O14, 0.0);

    jac.set(B11, O15, 0.0);

    jac.set(B11, O16, 0.0);

    jac.set(B11, O17, 0.0);

    jac.set(B11, O18, 0.0);

    jac.set(B11, F17, 0.0);

    jac.set(B11, F18, 0.0);

    jac.set(B11, F19, 0.0);

    jac.set(B11, Ne18, 0.0);

    jac.set(B11, Ne19, 0.0);

    jac.set(B11, Ne20, 0.0);

    jac.set(B11, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = screened_rates(k_Li7_He4_to_B11_reaclib)*Y(He4)*Y(Li7)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_Li7));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_Li7));
        }
        {
            const amrex::Real flux = -screened_rates(k_B11_p_to_C12_reaclib)*Y(B11)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_B11));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_B11));
        }
        {
            const amrex::Real flux = -screened_rates(k_B11_p_to_3He4_reaclib)*Y(B11)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_B11));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_B11));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(B11, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // C12 row

    scratch = screened_rates(k_B11_p_to_C12_reaclib)*Y(B11)*state.rho
              - screened_rates(k_C12_p_to_N13_reaclib)*Y(C12)*state.rho
              + screened_rates(k_N15_p_to_He4_C12_reaclib)*Y(N15)*state.rho;
    jac.set(C12, H1, scratch);

    jac.set(C12, H2, 0.0);

    jac.set(C12, He3, 0.0);

    scratch = -screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*state.rho
              + 0.5*screened_rates(k_He4_He4_He4_to_C12_reaclib)*amrex::Math::powi<2>(Y(He4))*amrex::Math::powi<2>(state.rho);
    jac.set(C12, He4, scratch);

    jac.set(C12, Li7, 0.0);

    jac.set(C12, Be7, 0.0);

    jac.set(C12, B8, 0.0);

    scratch = screened_rates(k_B11_p_to_C12_reaclib)*Y(H1)*state.rho;
    jac.set(C12, B11, scratch);

    scratch = -screened_rates(k_C12_He4_to_O16_reaclib)*Y(He4)*state.rho
              - screened_rates(k_C12_p_to_N13_reaclib)*Y(H1)*state.rho;
    jac.set(C12, C12, scratch);

    jac.set(C12, C13, 0.0);

    jac.set(C12, N13, 0.0);

    jac.set(C12, N14, 0.0);

    scratch = screened_rates(k_N15_p_to_He4_C12_reaclib)*Y(H1)*state.rho;
    jac.set(C12, N15, scratch);

    jac.set(C12, O14, 0.0);

    jac.set(C12, O15, 0.0);

    jac.set(C12, O16, 0.0);

    jac.set(C12, O17, 0.0);

    jac.set(C12, O18, 0.0);

    jac.set(C12, F17, 0.0);

    jac.set(C12, F18, 0.0);

    jac.set(C12, F19, 0.0);

    jac.set(C12, Ne18, 0.0);

    jac.set(C12, Ne19, 0.0);

    jac.set(C12, Ne20, 0.0);

    jac.set(C12, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = screened_rates(k_B11_p_to_C12_reaclib)*Y(B11)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_B11));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_B11));
        }
        {
            const amrex::Real flux = -screened_rates(k_C12_p_to_N13_reaclib)*Y(C12)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_C12));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_C12));
        }
        {
            const amrex::Real flux = -screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*Y(He4)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_C12));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_C12));
        }
        {
            const amrex::Real flux = screened_rates(k_N15_p_to_He4_C12_reaclib)*Y(N15)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_N15));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_N15));
        }
        {
            const amrex::Real flux = 0.16666666666666667*screened_rates(k_He4_He4_He4_to_C12_reaclib)*amrex::Math::powi<3>(Y(He4))*amrex::Math::powi<2>(state.rho);
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_He4) + rate_eval.dlog_screen_dYe(k_He4_Be8));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_He4) + rate_eval.dlog_screen_dS2(k_He4_Be8));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(C12, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // C13 row

    scratch = -screened_rates(k_C13_p_to_N14_reaclib)*Y(C13)*state.rho;
    jac.set(C13, H1, scratch);

    jac.set(C13, H2, 0.0);

    jac.set(C13, He3, 0.0);

    jac.set(C13, He4, 0.0);

    jac.set(C13, Li7, 0.0);

    jac.set(C13, Be7, 0.0);

    jac.set(C13, B8, 0.0);

    jac.set(C13, B11, 0.0);

    jac.set(C13, C12, 0.0);

    scratch = -screened_rates(k_C13_p_to_N14_reaclib)*Y(H1)*state.rho;
    jac.set(C13, C13, scratch);

    scratch = screened_rates(k_N13_to_C13_beta_pos_reaclib);
    jac.set(C13, N13, scratch);

    jac.set(C13, N14, 0.0);

    jac.set(C13, N15, 0.0);

    jac.set(C13, O14, 0.0);

    jac.set(C13, O15, 0.0);

    jac.set(C13, O16, 0.0);

    jac.set(C13, O17, 0.0);

    jac.set(C13, O18, 0.0);

    jac.set(C13, F17, 0.0);

    jac.set(C13, F18, 0.0);

    jac.set(C13, F19, 0.0);

    jac.set(C13, Ne18, 0.0);

    jac.set(C13, Ne19, 0.0);

    jac.set(C13, Ne20, 0.0);

    jac.set(C13, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = -screened_rates(k_C13_p_to_N14_reaclib)*Y(C13)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_C13));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_C13));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(C13, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // N13 row

    scratch = screened_rates(k_C12_p_to_N13_reaclib)*Y(C12)*state.rho
              - screened_rates(k_N13_p_to_O14_reaclib)*Y(N13)*state.rho;
    jac.set(N13, H1, scratch);

    jac.set(N13, H2, 0.0);

    jac.set(N13, He3, 0.0);

    scratch = -screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(N13)*state.rho;
    jac.set(N13, He4, scratch);

    jac.set(N13, Li7, 0.0);

    jac.set(N13, Be7, 0.0);

    jac.set(N13, B8, 0.0);

    jac.set(N13, B11, 0.0);

    scratch = screened_rates(k_C12_p_to_N13_reaclib)*Y(H1)*state.rho;
    jac.set(N13, C12, scratch);

    jac.set(N13, C13, 0.0);

    scratch = -screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(He4)*state.rho
              - screened_rates(k_N13_p_to_O14_reaclib)*Y(H1)*state.rho
              - screened_rates(k_N13_to_C13_beta_pos_reaclib);
    jac.set(N13, N13, scratch);

    jac.set(N13, N14, 0.0);

    jac.set(N13, N15, 0.0);

    jac.set(N13, O14, 0.0);

    jac.set(N13, O15, 0.0);

    jac.set(N13, O16, 0.0);

    jac.set(N13, O17, 0.0);

    jac.set(N13, O18, 0.0);

    jac.set(N13, F17, 0.0);

    jac.set(N13, F18, 0.0);

    jac.set(N13, F19, 0.0);

    jac.set(N13, Ne18, 0.0);

    jac.set(N13, Ne19, 0.0);

    jac.set(N13, Ne20, 0.0);

    jac.set(N13, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = screened_rates(k_C12_p_to_N13_reaclib)*Y(C12)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_C12));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_C12));
        }
        {
            const amrex::Real flux = -screened_rates(k_N13_p_to_O14_reaclib)*Y(N13)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_N13));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_N13));
        }
        {
            const amrex::Real flux = -screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(He4)*Y(N13)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_N13));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_N13));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(N13, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // N14 row

    scratch = screened_rates(k_C13_p_to_N14_reaclib)*Y(C13)*state.rho
              - screened_rates(k_N14_p_to_O15_reaclib)*Y(N14)*state.rho
              + screened_rates(k_O17_p_to_He4_N14_reaclib)*Y(O17)*state.rho;
    jac.set(N14, H1, scratch);

    jac.set(N14, H2, 0.0);

    jac.set(N14, He3, 0.0);

    scratch = -screened_rates(k_N14_He4_to_F18_reaclib)*Y(N14)*state.rho;
    jac.set(N14, He4, scratch);

    jac.set(N14, Li7, 0.0);

    jac.set(N14, Be7, 0.0);

    jac.set(N14, B8, 0.0);

    jac.set(N14, B11, 0.0);

    jac.set(N14, C12, 0.0);

    scratch = screened_rates(k_C13_p_to_N14_reaclib)*Y(H1)*state.rho;
    jac.set(N14, C13, scratch);

    jac.set(N14, N13, 0.0);

    scratch = -screened_rates(k_N14_He4_to_F18_reaclib)*Y(He4)*state.rho
              - screened_rates(k_N14_p_to_O15_reaclib)*Y(H1)*state.rho;
    jac.set(N14, N14, scratch);

    jac.set(N14, N15, 0.0);

    scratch = screened_rates(k_O14_to_N14_beta_pos_reaclib);
    jac.set(N14, O14, scratch);

    jac.set(N14, O15, 0.0);

    jac.set(N14, O16, 0.0);

    scratch = screened_rates(k_O17_p_to_He4_N14_reaclib)*Y(H1)*state.rho;
    jac.set(N14, O17, scratch);

    jac.set(N14, O18, 0.0);

    jac.set(N14, F17, 0.0);

    jac.set(N14, F18, 0.0);

    jac.set(N14, F19, 0.0);

    jac.set(N14, Ne18, 0.0);

    jac.set(N14, Ne19, 0.0);

    jac.set(N14, Ne20, 0.0);

    jac.set(N14, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = screened_rates(k_C13_p_to_N14_reaclib)*Y(C13)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_C13));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_C13));
        }
        {
            const amrex::Real flux = -screened_rates(k_N14_p_to_O15_reaclib)*Y(N14)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_N14));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_N14));
        }
        {
            const amrex::Real flux = -screened_rates(k_N14_He4_to_F18_reaclib)*Y(He4)*Y(N14)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_N14));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_N14));
        }
        {
            const amrex::Real flux = screened_rates(k_O17_p_to_He4_N14_reaclib)*Y(O17)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_O17));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_O17));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(N14, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // N15 row

    scratch = -screened_rates(k_N15_p_to_He4_C12_reaclib)*Y(N15)*state.rho
              - screened_rates(k_N15_p_to_O16_reaclib)*Y(N15)*state.rho
              + screened_rates(k_O18_p_to_He4_N15_reaclib)*Y(O18)*state.rho;
    jac.set(N15, H1, scratch);

    jac.set(N15, H2, 0.0);

    jac.set(N15, He3, 0.0);

    scratch = -screened_rates(k_N15_He4_to_F19_reaclib)*Y(N15)*state.rho;
    jac.set(N15, He4, scratch);

    jac.set(N15, Li7, 0.0);

    jac.set(N15, Be7, 0.0);

    jac.set(N15, B8, 0.0);

    jac.set(N15, B11, 0.0);

    jac.set(N15, C12, 0.0);

    jac.set(N15, C13, 0.0);

    jac.set(N15, N13, 0.0);

    jac.set(N15, N14, 0.0);

    scratch = -screened_rates(k_N15_He4_to_F19_reaclib)*Y(He4)*state.rho
              - screened_rates(k_N15_p_to_He4_C12_reaclib)*Y(H1)*state.rho
              - screened_rates(k_N15_p_to_O16_reaclib)*Y(H1)*state.rho;
    jac.set(N15, N15, scratch);

    jac.set(N15, O14, 0.0);

    scratch = screened_rates(k_O15_to_N15_beta_pos_reaclib);
    jac.set(N15, O15, scratch);

    jac.set(N15, O16, 0.0);

    jac.set(N15, O17, 0.0);

    scratch = screened_rates(k_O18_p_to_He4_N15_reaclib)*Y(H1)*state.rho;
    jac.set(N15, O18, scratch);

    jac.set(N15, F17, 0.0);

    jac.set(N15, F18, 0.0);

    jac.set(N15, F19, 0.0);

    jac.set(N15, Ne18, 0.0);

    jac.set(N15, Ne19, 0.0);

    jac.set(N15, Ne20, 0.0);

    jac.set(N15, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = -screened_rates(k_N15_p_to_O16_reaclib)*Y(N15)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_N15));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_N15));
        }
        {
            const amrex::Real flux = -screened_rates(k_N15_He4_to_F19_reaclib)*Y(He4)*Y(N15)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_N15));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_N15));
        }
        {
            const amrex::Real flux = -screened_rates(k_N15_p_to_He4_C12_reaclib)*Y(N15)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_N15));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_N15));
        }
        {
            const amrex::Real flux = screened_rates(k_O18_p_to_He4_N15_reaclib)*Y(O18)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_O18));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_O18));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(N15, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // O14 row

    scratch = screened_rates(k_N13_p_to_O14_reaclib)*Y(N13)*state.rho;
    jac.set(O14, H1, scratch);

    jac.set(O14, H2, 0.0);

    jac.set(O14, He3, 0.0);

    scratch = -screened_rates(k_O14_He4_to_Ne18_reaclib)*Y(O14)*state.rho
              - screened_rates(k_O14_He4_to_p_F17_reaclib)*Y(O14)*state.rho;
    jac.set(O14, He4, scratch);

    jac.set(O14, Li7, 0.0);

    jac.set(O14, Be7, 0.0);

    jac.set(O14, B8, 0.0);

    jac.set(O14, B11, 0.0);

    jac.set(O14, C12, 0.0);

    jac.set(O14, C13, 0.0);

    scratch = screened_rates(k_N13_p_to_O14_reaclib)*Y(H1)*state.rho;
    jac.set(O14, N13, scratch);

    jac.set(O14, N14, 0.0);

    jac.set(O14, N15, 0.0);

    scratch = -screened_rates(k_O14_He4_to_Ne18_reaclib)*Y(He4)*state.rho
              - screened_rates(k_O14_He4_to_p_F17_reaclib)*Y(He4)*state.rho
              - screened_rates(k_O14_to_N14_beta_pos_reaclib);
    jac.set(O14, O14, scratch);

    jac.set(O14, O15, 0.0);

    jac.set(O14, O16, 0.0);

    jac.set(O14, O17, 0.0);

    jac.set(O14, O18, 0.0);

    jac.set(O14, F17, 0.0);

    jac.set(O14, F18, 0.0);

    jac.set(O14, F19, 0.0);

    jac.set(O14, Ne18, 0.0);

    jac.set(O14, Ne19, 0.0);

    jac.set(O14, Ne20, 0.0);

    jac.set(O14, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = screened_rates(k_N13_p_to_O14_reaclib)*Y(N13)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_N13));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_N13));
        }
        {
            const amrex::Real flux = -screened_rates(k_O14_He4_to_Ne18_reaclib)*Y(He4)*Y(O14)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_O14));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_O14));
        }
        {
            const amrex::Real flux = -screened_rates(k_O14_He4_to_p_F17_reaclib)*Y(He4)*Y(O14)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_O14));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_O14));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(O14, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // O15 row

    scratch = screened_rates(k_F18_p_to_He4_O15_reaclib)*Y(F18)*state.rho
              + screened_rates(k_N14_p_to_O15_reaclib)*Y(N14)*state.rho;
    jac.set(O15, H1, scratch);

    jac.set(O15, H2, 0.0);

    jac.set(O15, He3, 0.0);

    scratch = -screened_rates(k_O15_He4_to_Ne19_reaclib)*Y(O15)*state.rho;
    jac.set(O15, He4, scratch);

    jac.set(O15, Li7, 0.0);

    jac.set(O15, Be7, 0.0);

    jac.set(O15, B8, 0.0);

    jac.set(O15, B11, 0.0);

    jac.set(O15, C12, 0.0);

    jac.set(O15, C13, 0.0);

    jac.set(O15, N13, 0.0);

    scratch = screened_rates(k_N14_p_to_O15_reaclib)*Y(H1)*state.rho;
    jac.set(O15, N14, scratch);

    jac.set(O15, N15, 0.0);

    jac.set(O15, O14, 0.0);

    scratch = -screened_rates(k_O15_He4_to_Ne19_reaclib)*Y(He4)*state.rho
              - screened_rates(k_O15_to_N15_beta_pos_reaclib);
    jac.set(O15, O15, scratch);

    jac.set(O15, O16, 0.0);

    jac.set(O15, O17, 0.0);

    jac.set(O15, O18, 0.0);

    jac.set(O15, F17, 0.0);

    scratch = screened_rates(k_F18_p_to_He4_O15_reaclib)*Y(H1)*state.rho;
    jac.set(O15, F18, scratch);

    jac.set(O15, F19, 0.0);

    jac.set(O15, Ne18, 0.0);

    jac.set(O15, Ne19, 0.0);

    jac.set(O15, Ne20, 0.0);

    jac.set(O15, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = screened_rates(k_N14_p_to_O15_reaclib)*Y(N14)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_N14));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_N14));
        }
        {
            const amrex::Real flux = -screened_rates(k_O15_He4_to_Ne19_reaclib)*Y(He4)*Y(O15)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_O15));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_O15));
        }
        {
            const amrex::Real flux = screened_rates(k_F18_p_to_He4_O15_reaclib)*Y(F18)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_F18));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_F18));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(O15, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // O16 row

    scratch = screened_rates(k_F19_p_to_He4_O16_reaclib)*Y(F19)*state.rho
              + screened_rates(k_N15_p_to_O16_reaclib)*Y(N15)*state.rho
              - screened_rates(k_O16_p_to_F17_reaclib)*Y(O16)*state.rho;
    jac.set(O16, H1, scratch);

    jac.set(O16, H2, 0.0);

    jac.set(O16, He3, 0.0);

    scratch = screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*state.rho
              + screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(N13)*state.rho
              - screened_rates(k_O16_He4_to_Ne20_reaclib)*Y(O16)*state.rho;
    jac.set(O16, He4, scratch);

    jac.set(O16, Li7, 0.0);

    jac.set(O16, Be7, 0.0);

    jac.set(O16, B8, 0.0);

    jac.set(O16, B11, 0.0);

    scratch = screened_rates(k_C12_He4_to_O16_reaclib)*Y(He4)*state.rho;
    jac.set(O16, C12, scratch);

    jac.set(O16, C13, 0.0);

    scratch = screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(He4)*state.rho;
    jac.set(O16, N13, scratch);

    jac.set(O16, N14, 0.0);

    scratch = screened_rates(k_N15_p_to_O16_reaclib)*Y(H1)*state.rho;
    jac.set(O16, N15, scratch);

    jac.set(O16, O14, 0.0);

    jac.set(O16, O15, 0.0);

    scratch = -screened_rates(k_O16_He4_to_Ne20_reaclib)*Y(He4)*state.rho
              - screened_rates(k_O16_p_to_F17_reaclib)*Y(H1)*state.rho;
    jac.set(O16, O16, scratch);

    jac.set(O16, O17, 0.0);

    jac.set(O16, O18, 0.0);

    scratch = screened_rates(k_F17_to_p_O16_derived);
    jac.set(O16, F17, scratch);

    jac.set(O16, F18, 0.0);

    scratch = screened_rates(k_F19_p_to_He4_O16_reaclib)*Y(H1)*state.rho;
    jac.set(O16, F19, scratch);

    jac.set(O16, Ne18, 0.0);

    jac.set(O16, Ne19, 0.0);

    jac.set(O16, Ne20, 0.0);

    jac.set(O16, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = screened_rates(k_C12_He4_to_O16_reaclib)*Y(C12)*Y(He4)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_C12));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_C12));
        }
        {
            const amrex::Real flux = screened_rates(k_N15_p_to_O16_reaclib)*Y(N15)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_N15));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_N15));
        }
        {
            const amrex::Real flux = -screened_rates(k_O16_p_to_F17_reaclib)*Y(O16)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_O16));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_O16));
        }
        {
            const amrex::Real flux = -screened_rates(k_O16_He4_to_Ne20_reaclib)*Y(He4)*Y(O16)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_O16));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_O16));
        }
        {
            const amrex::Real flux = screened_rates(k_N13_He4_to_p_O16_reaclib)*Y(He4)*Y(N13)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_N13));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_N13));
        }
        {
            const amrex::Real flux = screened_rates(k_F19_p_to_He4_O16_reaclib)*Y(F19)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_F19));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_F19));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(O16, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // O17 row

    scratch = -screened_rates(k_O17_p_to_F18_reaclib)*Y(O17)*state.rho
              - screened_rates(k_O17_p_to_He4_N14_reaclib)*Y(O17)*state.rho;
    jac.set(O17, H1, scratch);

    jac.set(O17, H2, 0.0);

    jac.set(O17, He3, 0.0);

    scratch = -screened_rates(k_O17_He4_to_Ne21_reaclib)*Y(O17)*state.rho;
    jac.set(O17, He4, scratch);

    jac.set(O17, Li7, 0.0);

    jac.set(O17, Be7, 0.0);

    jac.set(O17, B8, 0.0);

    jac.set(O17, B11, 0.0);

    jac.set(O17, C12, 0.0);

    jac.set(O17, C13, 0.0);

    jac.set(O17, N13, 0.0);

    jac.set(O17, N14, 0.0);

    jac.set(O17, N15, 0.0);

    jac.set(O17, O14, 0.0);

    jac.set(O17, O15, 0.0);

    jac.set(O17, O16, 0.0);

    scratch = -screened_rates(k_O17_He4_to_Ne21_reaclib)*Y(He4)*state.rho
              - screened_rates(k_O17_p_to_F18_reaclib)*Y(H1)*state.rho
              - screened_rates(k_O17_p_to_He4_N14_reaclib)*Y(H1)*state.rho;
    jac.set(O17, O17, scratch);

    jac.set(O17, O18, 0.0);

    scratch = screened_rates(k_F17_to_O17_electron_capture_weaktab);
    jac.set(O17, F17, scratch);

    jac.set(O17, F18, 0.0);

    jac.set(O17, F19, 0.0);

    jac.set(O17, Ne18, 0.0);

    jac.set(O17, Ne19, 0.0);

    jac.set(O17, Ne20, 0.0);

    jac.set(O17, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = -screened_rates(k_O17_p_to_F18_reaclib)*Y(O17)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_O17));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_O17));
        }
        {
            const amrex::Real flux = -screened_rates(k_O17_He4_to_Ne21_reaclib)*Y(He4)*Y(O17)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_O17));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_O17));
        }
        {
            const amrex::Real flux = -screened_rates(k_O17_p_to_He4_N14_reaclib)*Y(O17)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_O17));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_O17));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(O17, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // O18 row

    scratch = -screened_rates(k_O18_p_to_F19_reaclib)*Y(O18)*state.rho
              - screened_rates(k_O18_p_to_He4_N15_reaclib)*Y(O18)*state.rho;
    jac.set(O18, H1, scratch);

    jac.set(O18, H2, 0.0);

    jac.set(O18, He3, 0.0);

    jac.set(O18, He4, 0.0);

    jac.set(O18, Li7, 0.0);

    jac.set(O18, Be7, 0.0);

    jac.set(O18, B8, 0.0);

    jac.set(O18, B11, 0.0);

    jac.set(O18, C12, 0.0);

    jac.set(O18, C13, 0.0);

    jac.set(O18, N13, 0.0);

    jac.set(O18, N14, 0.0);

    jac.set(O18, N15, 0.0);

    jac.set(O18, O14, 0.0);

    jac.set(O18, O15, 0.0);

    jac.set(O18, O16, 0.0);

    jac.set(O18, O17, 0.0);

    scratch = -screened_rates(k_O18_p_to_F19_reaclib)*Y(H1)*state.rho
              - screened_rates(k_O18_p_to_He4_N15_reaclib)*Y(H1)*state.rho;
    jac.set(O18, O18, scratch);

    jac.set(O18, F17, 0.0);

    scratch = screened_rates(k_F18_to_O18_electron_capture_weaktab);
    jac.set(O18, F18, scratch);

    jac.set(O18, F19, 0.0);

    jac.set(O18, Ne18, 0.0);

    jac.set(O18, Ne19, 0.0);

    jac.set(O18, Ne20, 0.0);

    jac.set(O18, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = -screened_rates(k_O18_p_to_F19_reaclib)*Y(O18)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_O18));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_O18));
        }
        {
            const amrex::Real flux = -screened_rates(k_O18_p_to_He4_N15_reaclib)*Y(O18)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_O18));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_O18));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(O18, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // F17 row

    scratch = -screened_rates(k_F17_p_to_Ne18_reaclib)*Y(F17)*state.rho
              + screened_rates(k_O16_p_to_F17_reaclib)*Y(O16)*state.rho;
    jac.set(F17, H1, scratch);

    jac.set(F17, H2, 0.0);

    jac.set(F17, He3, 0.0);

    scratch = -screened_rates(k_F17_He4_to_p_Ne20_derived)*Y(F17)*state.rho
              + screened_rates(k_O14_He4_to_p_F17_reaclib)*Y(O14)*state.rho;
    jac.set(F17, He4, scratch);

    jac.set(F17, Li7, 0.0);

    jac.set(F17, Be7, 0.0);

    jac.set(F17, B8, 0.0);

    jac.set(F17, B11, 0.0);

    jac.set(F17, C12, 0.0);

    jac.set(F17, C13, 0.0);

    jac.set(F17, N13, 0.0);

    jac.set(F17, N14, 0.0);

    jac.set(F17, N15, 0.0);

    scratch = screened_rates(k_O14_He4_to_p_F17_reaclib)*Y(He4)*state.rho;
    jac.set(F17, O14, scratch);

    jac.set(F17, O15, 0.0);

    scratch = screened_rates(k_O16_p_to_F17_reaclib)*Y(H1)*state.rho;
    jac.set(F17, O16, scratch);

    jac.set(F17, O17, 0.0);

    jac.set(F17, O18, 0.0);

    scratch = -screened_rates(k_F17_He4_to_p_Ne20_derived)*Y(He4)*state.rho
              - screened_rates(k_F17_p_to_Ne18_reaclib)*Y(H1)*state.rho
              - screened_rates(k_F17_to_O17_electron_capture_weaktab)
              - screened_rates(k_F17_to_p_O16_derived);
    jac.set(F17, F17, scratch);

    jac.set(F17, F18, 0.0);

    jac.set(F17, F19, 0.0);

    jac.set(F17, Ne18, 0.0);

    jac.set(F17, Ne19, 0.0);

    jac.set(F17, Ne20, 0.0);

    jac.set(F17, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = screened_rates(k_O16_p_to_F17_reaclib)*Y(O16)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_O16));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_O16));
        }
        {
            const amrex::Real flux = -screened_rates(k_F17_p_to_Ne18_reaclib)*Y(F17)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_F17));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_F17));
        }
        {
            const amrex::Real flux = screened_rates(k_O14_He4_to_p_F17_reaclib)*Y(He4)*Y(O14)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_O14));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_O14));
        }
        {
            const amrex::Real flux = -screened_rates(k_F17_He4_to_p_Ne20_reaclib)*Y(F17)*Y(He4)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_F17));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_F17));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(F17, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // F18 row

    scratch = -screened_rates(k_F18_p_to_He4_O15_reaclib)*Y(F18)*state.rho
              - screened_rates(k_F18_p_to_Ne19_reaclib)*Y(F18)*state.rho
              + screened_rates(k_O17_p_to_F18_reaclib)*Y(O17)*state.rho;
    jac.set(F18, H1, scratch);

    jac.set(F18, H2, 0.0);

    jac.set(F18, He3, 0.0);

    scratch = -screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(F18)*state.rho
              + screened_rates(k_N14_He4_to_F18_reaclib)*Y(N14)*state.rho;
    jac.set(F18, He4, scratch);

    jac.set(F18, Li7, 0.0);

    jac.set(F18, Be7, 0.0);

    jac.set(F18, B8, 0.0);

    jac.set(F18, B11, 0.0);

    jac.set(F18, C12, 0.0);

    jac.set(F18, C13, 0.0);

    jac.set(F18, N13, 0.0);

    scratch = screened_rates(k_N14_He4_to_F18_reaclib)*Y(He4)*state.rho;
    jac.set(F18, N14, scratch);

    jac.set(F18, N15, 0.0);

    jac.set(F18, O14, 0.0);

    jac.set(F18, O15, 0.0);

    jac.set(F18, O16, 0.0);

    scratch = screened_rates(k_O17_p_to_F18_reaclib)*Y(H1)*state.rho;
    jac.set(F18, O17, scratch);

    jac.set(F18, O18, 0.0);

    jac.set(F18, F17, 0.0);

    scratch = -screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(He4)*state.rho
              - screened_rates(k_F18_p_to_He4_O15_reaclib)*Y(H1)*state.rho
              - screened_rates(k_F18_p_to_Ne19_reaclib)*Y(H1)*state.rho
              - screened_rates(k_F18_to_O18_electron_capture_weaktab);
    jac.set(F18, F18, scratch);

    jac.set(F18, F19, 0.0);

    scratch = screened_rates(k_Ne18_to_F18_electron_capture_weaktab);
    jac.set(F18, Ne18, scratch);

    jac.set(F18, Ne19, 0.0);

    jac.set(F18, Ne20, 0.0);

    jac.set(F18, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = screened_rates(k_N14_He4_to_F18_reaclib)*Y(He4)*Y(N14)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_N14));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_N14));
        }
        {
            const amrex::Real flux = screened_rates(k_O17_p_to_F18_reaclib)*Y(O17)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_O17));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_O17));
        }
        {
            const amrex::Real flux = -screened_rates(k_F18_p_to_Ne19_reaclib)*Y(F18)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_F18));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_F18));
        }
        {
            const amrex::Real flux = -screened_rates(k_F18_p_to_He4_O15_reaclib)*Y(F18)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_F18));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_F18));
        }
        {
            const amrex::Real flux = -screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(F18)*Y(He4)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_F18));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_F18));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(F18, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // F19 row

    scratch = -screened_rates(k_F19_p_to_He4_O16_reaclib)*Y(F19)*state.rho
              - screened_rates(k_F19_p_to_Ne20_reaclib)*Y(F19)*state.rho
              + screened_rates(k_O18_p_to_F19_reaclib)*Y(O18)*state.rho;
    jac.set(F19, H1, scratch);

    jac.set(F19, H2, 0.0);

    jac.set(F19, He3, 0.0);

    scratch = screened_rates(k_N15_He4_to_F19_reaclib)*Y(N15)*state.rho;
    jac.set(F19, He4, scratch);

    jac.set(F19, Li7, 0.0);

    jac.set(F19, Be7, 0.0);

    jac.set(F19, B8, 0.0);

    jac.set(F19, B11, 0.0);

    jac.set(F19, C12, 0.0);

    jac.set(F19, C13, 0.0);

    jac.set(F19, N13, 0.0);

    jac.set(F19, N14, 0.0);

    scratch = screened_rates(k_N15_He4_to_F19_reaclib)*Y(He4)*state.rho;
    jac.set(F19, N15, scratch);

    jac.set(F19, O14, 0.0);

    jac.set(F19, O15, 0.0);

    jac.set(F19, O16, 0.0);

    jac.set(F19, O17, 0.0);

    scratch = screened_rates(k_O18_p_to_F19_reaclib)*Y(H1)*state.rho;
    jac.set(F19, O18, scratch);

    jac.set(F19, F17, 0.0);

    jac.set(F19, F18, 0.0);

    scratch = -screened_rates(k_F19_p_to_He4_O16_reaclib)*Y(H1)*state.rho
              - screened_rates(k_F19_p_to_Ne20_reaclib)*Y(H1)*state.rho;
    jac.set(F19, F19, scratch);

    jac.set(F19, Ne18, 0.0);

    scratch = screened_rates(k_Ne19_to_F19_electron_capture_weaktab);
    jac.set(F19, Ne19, scratch);

    jac.set(F19, Ne20, 0.0);

    jac.set(F19, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = screened_rates(k_N15_He4_to_F19_reaclib)*Y(He4)*Y(N15)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_N15));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_N15));
        }
        {
            const amrex::Real flux = screened_rates(k_O18_p_to_F19_reaclib)*Y(O18)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_O18));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_O18));
        }
        {
            const amrex::Real flux = -screened_rates(k_F19_p_to_Ne20_reaclib)*Y(F19)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_F19));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_F19));
        }
        {
            const amrex::Real flux = -screened_rates(k_F19_p_to_He4_O16_reaclib)*Y(F19)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_F19));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_F19));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(F19, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // Ne18 row

    scratch = screened_rates(k_F17_p_to_Ne18_reaclib)*Y(F17)*state.rho;
    jac.set(Ne18, H1, scratch);

    jac.set(Ne18, H2, 0.0);

    jac.set(Ne18, He3, 0.0);

    scratch = screened_rates(k_O14_He4_to_Ne18_reaclib)*Y(O14)*state.rho;
    jac.set(Ne18, He4, scratch);

    jac.set(Ne18, Li7, 0.0);

    jac.set(Ne18, Be7, 0.0);

    jac.set(Ne18, B8, 0.0);

    jac.set(Ne18, B11, 0.0);

    jac.set(Ne18, C12, 0.0);

    jac.set(Ne18, C13, 0.0);

    jac.set(Ne18, N13, 0.0);

    jac.set(Ne18, N14, 0.0);

    jac.set(Ne18, N15, 0.0);

    scratch = screened_rates(k_O14_He4_to_Ne18_reaclib)*Y(He4)*state.rho;
    jac.set(Ne18, O14, scratch);

    jac.set(Ne18, O15, 0.0);

    jac.set(Ne18, O16, 0.0);

    jac.set(Ne18, O17, 0.0);

    jac.set(Ne18, O18, 0.0);

    scratch = screened_rates(k_F17_p_to_Ne18_reaclib)*Y(H1)*state.rho;
    jac.set(Ne18, F17, scratch);

    jac.set(Ne18, F18, 0.0);

    jac.set(Ne18, F19, 0.0);

    scratch = -screened_rates(k_Ne18_to_F18_electron_capture_weaktab);
    jac.set(Ne18, Ne18, scratch);

    jac.set(Ne18, Ne19, 0.0);

    jac.set(Ne18, Ne20, 0.0);

    jac.set(Ne18, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = screened_rates(k_O14_He4_to_Ne18_reaclib)*Y(He4)*Y(O14)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_O14));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_O14));
        }
        {
            const amrex::Real flux = screened_rates(k_F17_p_to_Ne18_reaclib)*Y(F17)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_F17));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_F17));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(Ne18, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // Ne19 row

    scratch = screened_rates(k_F18_p_to_Ne19_reaclib)*Y(F18)*state.rho;
    jac.set(Ne19, H1, scratch);

    jac.set(Ne19, H2, 0.0);

    jac.set(Ne19, He3, 0.0);

    scratch = screened_rates(k_O15_He4_to_Ne19_reaclib)*Y(O15)*state.rho;
    jac.set(Ne19, He4, scratch);

    jac.set(Ne19, Li7, 0.0);

    jac.set(Ne19, Be7, 0.0);

    jac.set(Ne19, B8, 0.0);

    jac.set(Ne19, B11, 0.0);

    jac.set(Ne19, C12, 0.0);

    jac.set(Ne19, C13, 0.0);

    jac.set(Ne19, N13, 0.0);

    jac.set(Ne19, N14, 0.0);

    jac.set(Ne19, N15, 0.0);

    jac.set(Ne19, O14, 0.0);

    scratch = screened_rates(k_O15_He4_to_Ne19_reaclib)*Y(He4)*state.rho;
    jac.set(Ne19, O15, scratch);

    jac.set(Ne19, O16, 0.0);

    jac.set(Ne19, O17, 0.0);

    jac.set(Ne19, O18, 0.0);

    jac.set(Ne19, F17, 0.0);

    scratch = screened_rates(k_F18_p_to_Ne19_reaclib)*Y(H1)*state.rho;
    jac.set(Ne19, F18, scratch);

    jac.set(Ne19, F19, 0.0);

    jac.set(Ne19, Ne18, 0.0);

    scratch = -screened_rates(k_Ne19_to_F19_electron_capture_weaktab);
    jac.set(Ne19, Ne19, scratch);

    jac.set(Ne19, Ne20, 0.0);

    jac.set(Ne19, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = screened_rates(k_O15_He4_to_Ne19_reaclib)*Y(He4)*Y(O15)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_O15));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_O15));
        }
        {
            const amrex::Real flux = screened_rates(k_F18_p_to_Ne19_reaclib)*Y(F18)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_F18));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_F18));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(Ne19, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // Ne20 row

    scratch = screened_rates(k_F19_p_to_Ne20_reaclib)*Y(F19)*state.rho;
    jac.set(Ne20, H1, scratch);

    jac.set(Ne20, H2, 0.0);

    jac.set(Ne20, He3, 0.0);

    scratch = screened_rates(k_F17_He4_to_p_Ne20_derived)*Y(F17)*state.rho
              + screened_rates(k_O16_He4_to_Ne20_reaclib)*Y(O16)*state.rho;
    jac.set(Ne20, He4, scratch);

    jac.set(Ne20, Li7, 0.0);

    jac.set(Ne20, Be7, 0.0);

    jac.set(Ne20, B8, 0.0);

    jac.set(Ne20, B11, 0.0);

    jac.set(Ne20, C12, 0.0);

    jac.set(Ne20, C13, 0.0);

    jac.set(Ne20, N13, 0.0);

    jac.set(Ne20, N14, 0.0);

    jac.set(Ne20, N15, 0.0);

    jac.set(Ne20, O14, 0.0);

    jac.set(Ne20, O15, 0.0);

    scratch = screened_rates(k_O16_He4_to_Ne20_reaclib)*Y(He4)*state.rho;
    jac.set(Ne20, O16, scratch);

    jac.set(Ne20, O17, 0.0);

    jac.set(Ne20, O18, 0.0);

    scratch = screened_rates(k_F17_He4_to_p_Ne20_derived)*Y(He4)*state.rho;
    jac.set(Ne20, F17, scratch);

    jac.set(Ne20, F18, 0.0);

    scratch = screened_rates(k_F19_p_to_Ne20_reaclib)*Y(H1)*state.rho;
    jac.set(Ne20, F19, scratch);

    jac.set(Ne20, Ne18, 0.0);

    jac.set(Ne20, Ne19, 0.0);

    jac.set(Ne20, Ne20, 0.0);

    jac.set(Ne20, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = screened_rates(k_O16_He4_to_Ne20_reaclib)*Y(He4)*Y(O16)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_O16));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_O16));
        }
        {
            const amrex::Real flux = screened_rates(k_F19_p_to_Ne20_reaclib)*Y(F19)*Y(H1)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_p_F19));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_p_F19));
        }
        {
            const amrex::Real flux = screened_rates(k_F17_He4_to_p_Ne20_reaclib)*Y(F17)*Y(He4)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_F17));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_F17));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(Ne20, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif

    // Ne21 row

    jac.set(Ne21, H1, 0.0);

    jac.set(Ne21, H2, 0.0);

    jac.set(Ne21, He3, 0.0);

    scratch = screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(F18)*state.rho
              + screened_rates(k_O17_He4_to_Ne21_reaclib)*Y(O17)*state.rho;
    jac.set(Ne21, He4, scratch);

    jac.set(Ne21, Li7, 0.0);

    jac.set(Ne21, Be7, 0.0);

    jac.set(Ne21, B8, 0.0);

    jac.set(Ne21, B11, 0.0);

    jac.set(Ne21, C12, 0.0);

    jac.set(Ne21, C13, 0.0);

    jac.set(Ne21, N13, 0.0);

    jac.set(Ne21, N14, 0.0);

    jac.set(Ne21, N15, 0.0);

    jac.set(Ne21, O14, 0.0);

    jac.set(Ne21, O15, 0.0);

    jac.set(Ne21, O16, 0.0);

    scratch = screened_rates(k_O17_He4_to_Ne21_reaclib)*Y(He4)*state.rho;
    jac.set(Ne21, O17, scratch);

    jac.set(Ne21, O18, 0.0);

    jac.set(Ne21, F17, 0.0);

    scratch = screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(He4)*state.rho;
    jac.set(Ne21, F18, scratch);

    jac.set(Ne21, F19, 0.0);

    jac.set(Ne21, Ne18, 0.0);

    jac.set(Ne21, Ne19, 0.0);

    jac.set(Ne21, Ne20, 0.0);

    jac.set(Ne21, Ne21, 0.0);

#ifdef SCREENING
    {
        // Screening dependence through Ye = sum(Z Y) and S2 = sum(Z^2 Y).
        amrex::Real dscreen_ydot_dYe{};
        amrex::Real dscreen_ydot_dS2{};
        {
            const amrex::Real flux = screened_rates(k_O17_He4_to_Ne21_reaclib)*Y(He4)*Y(O17)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_O17));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_O17));
        }
        {
            const amrex::Real flux = screened_rates(k_F18_He4_to_p_Ne21_reaclib)*Y(F18)*Y(He4)*state.rho;
            dscreen_ydot_dYe += flux * (rate_eval.dlog_screen_dYe(k_He4_F18));
            dscreen_ydot_dS2 += flux * (rate_eval.dlog_screen_dS2(k_He4_F18));
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            const amrex::Real Z = zion[jcol-1];
            jac.add(Ne21, jcol, dscreen_ydot_dYe * Z + dscreen_ydot_dS2 * Z * Z);
        }
    }
#endif


    // add ∂λ_weak / ∂Y_e terms now
    // this uses ∂Y_e/∂Y_i = Z_i
    for (int irow = 1; irow <= NumSpec; ++irow) {
        const auto dweak = rate_eval.dweak_ydot_dYe(irow);
        if (dweak == 0.0_rt) {
            continue;
        }
        for (int jcol = 1; jcol <= NumSpec; ++jcol) {
            jac.add(irow, jcol, dweak * NetworkProperties::zion(jcol));
        }
    }

}



template<class MatrixType>
AMREX_GPU_DEVICE AMREX_INLINE
void actual_jac(const burn_t& state, MatrixType& jac)
{

    // Set molar abundances
    amrex::Array1D<amrex::Real, 1, NumSpec> Y;
    for (int i = 1; i <= NumSpec; ++i) {
        Y(i) = state.xn[i-1] * aion_inv[i-1];
    }


    rate_derivs_t rate_eval;

    constexpr int do_T_derivatives = 1;

    evaluate_rates<do_T_derivatives, rate_derivs_t>(state, Y, rate_eval);

    // there are effectively 4 regions in the Jacobian:
    //
    //                    |
    //   1) ∂Ydot_i/∂Y_j  | 3) ∂Ydot/∂e
    //                    |
    //   -----------------+---------------
    //                    |
    //   2) ∂edot/∂Y_j    | 4) ∂edot/∂e
    //                    |


    // region 1

    // Species Jacobian elements with respect to other species
    // J_ij = ∂(Ydot_i)/∂Y_j

    jac_nuc(state, jac, Y, rate_eval);


    // region 2

    // Energy generation rate Jacobian elements with respect to species
    // J_{ienuc,j} = ∂(ε_nuc)/∂Y_j
    //
    // we compute this as ∂(ε_nuc)/∂Y_j = -N_A Σ_i ∂(Ydot_i)/∂Y_j m_i c²

    for (int j = 1; j <= NumSpec; ++j) {
        // create a function that gives us jac(i) for the column j
        auto jac_slice_2 = [&](int i) -> amrex::Real { return jac.get(i, j); };

        amrex::Real tmp{};
        ener_gener_rate(jac_slice_2, tmp);
        jac(net_ienuc,j) = tmp;
    }

    // Account for the weak rate neutrino losses
    // There are two contributions here:
    // ∂(ε_{ν,weak})/∂Y_j and ∂(ε_{ν,weak})/∂Y_e ∂Y_e/∂Y_j
    for (int jcol = 1; jcol <= NumSpec; ++jcol) {
        jac.add(net_ienuc, jcol,
                rate_eval.denuc_weak_dY(jcol) +
                rate_eval.denuc_weak_dYe * NetworkProperties::zion(jcol));
    }

    // Account for the thermal neutrino losses

    amrex::Real dsneutdt{};
#ifdef NEUTRINOS
    amrex::Real sneut, dsneutdd, dsnuda, dsnudz;
    constexpr int do_derivatives{1};
    neutrino_cooling<do_derivatives>(state.T, state.rho, state.abar, state.zbar,
                                     sneut, dsneutdt, dsneutdd, dsnuda, dsnudz);

    for (int j = 1; j <= NumSpec; ++j) {
       amrex::Real b1 = (-state.abar * state.abar * dsnuda + (zion[j-1] - state.zbar) * state.abar * dsnudz);
       jac.add(net_ienuc, j, -b1);
    }
#endif


    // region 3

    // J_{i,ienuc} = ∂(Ydot_i)/∂T for rows i = 1, ..., NumSpec

    amrex::Array1D<amrex::Real, 1, neqs> yderivs;

    // Evaluate the Jacobian elements with respect to energy by
    // calling the RHS using d(rate) / dT and then transform them
    // to our energy integration variable.

    rhs_nuc(state, yderivs, Y, rate_eval.dscreened_rates_dT);

    // convert the derivatives in this column from ∂/∂T to ∂/∂e
    for (int k = 1; k <= NumSpec; k++) {
        jac.set(k, net_ienuc, temperature_to_energy_jacobian(state, yderivs(k)));
    }


    // region 4

    // J_{ienuc, ienuc} = ∂(edot)/∂e.
    // We start by doing the derivatives as ∂/∂T.

    // first the contribution from the strong rates, ∂(ε_nuc)/∂T,
    // which we compute as ∂(ε_nuc)/∂T = -N_A Σ ∂(Ydot_i)/T m_i c²

    amrex::Real jac_e_T{};

    ener_gener_rate(yderivs, jac_e_T);

    // Account for the weak rate neutrino losses
    jac_e_T += rate_eval.denuc_weak_dT;

    // and the thermal neutrino contribution

    jac_e_T -= dsneutdt;

    // finally, convert d(de/dt)/dT to d(de/dt)/de

    jac.set(net_ienuc, net_ienuc, temperature_to_energy_jacobian(state, jac_e_T));

}


AMREX_INLINE
void actual_rhs_init () {


}


#endif
