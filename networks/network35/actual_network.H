#ifndef ACTUAL_NETWORK_H
#define ACTUAL_NETWORK_H

#include <random>
#include <string_view>

#include <AMReX_REAL.H>
#include <AMReX_Array.H>
#include <AMReX_Loop.H>

#include <extern_parameters.H>
#include <fundamental_constants.H>
#include <network_properties.H>

using namespace amrex::literals;


inline
void actual_network_init() {


}

constexpr std::string_view network_name = "pynucastro-cxx";

namespace network
{

    template<int spec>
    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    constexpr amrex::Real bion () {
        using namespace Species;

        static_assert(spec >= 1 && spec <= NumSpec);

        // Set the binding energy of the element

        if constexpr (spec == N) {
            return 0.0_rt;
        }
        else if constexpr (spec == H1) {
            return 0.0_rt;
        }
        else if constexpr (spec == P_nse) {
            return 0.0_rt;
        }
        else if constexpr (spec == He3) {
            return 7.718041347999588_rt;
        }
        else if constexpr (spec == He4) {
            return 28.295662457999697_rt;
        }
        else if constexpr (spec == C12) {
            return 92.16173498399803_rt;
        }
        else if constexpr (spec == O16) {
            return 127.6193154119992_rt;
        }
        else if constexpr (spec == Ne20) {
            return 160.64482384000075_rt;
        }
        else if constexpr (spec == Mg24) {
            return 198.2570479679962_rt;
        }
        else if constexpr (spec == Si28) {
            return 236.53684539599638_rt;
        }
        else if constexpr (spec == S32) {
            return 271.78016372399725_rt;
        }
        else if constexpr (spec == Ar36) {
            return 306.7167469519991_rt;
        }
        else if constexpr (spec == Ca40) {
            return 342.05218528000114_rt;
        }
        else if constexpr (spec == Ti44) {
            return 375.47496160800074_rt;
        }
        else if constexpr (spec == Cr48) {
            return 411.4679399359957_rt;
        }
        else if constexpr (spec == Cr56) {
            return 488.50258473600115_rt;
        }
        else if constexpr (spec == Mn56) {
            return 489.3468076999998_rt;
        }
        else if constexpr (spec == Fe52) {
            return 447.6996182639923_rt;
        }
        else if constexpr (spec == Fe54) {
            return 471.76475446399854_rt;
        }
        else if constexpr (spec == Fe56) {
            return 492.2599506639962_rt;
        }
        else if constexpr (spec == Co56) {
            return 486.91094362799777_rt;
        }
        else if constexpr (spec == Ni56) {
            return 483.9956965919919_rt;
        }


        // Return zero if we don't recognize the species.
        return 0.0_rt;
    }

    template<int spec>
    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    constexpr amrex::Real mion () {
        using namespace Species;

        static_assert(spec >= 1 && spec <= NumSpec);

        // Set the mass of the element

        if constexpr (spec == N) {
            return 1.674927498034172e-24_rt;
        }
        else if constexpr (spec == H1) {
            return 1.6735328377636005e-24_rt;
        }
        else if constexpr (spec == P_nse) {
            return 1.6735328377636005e-24_rt;
        }
        else if constexpr (spec == He3) {
            return 5.008234515140786e-24_rt;
        }
        else if constexpr (spec == He4) {
            return 6.646479071584587e-24_rt;
        }
        else if constexpr (spec == C12) {
            return 1.99264687992e-23_rt;
        }
        else if constexpr (spec == O16) {
            return 2.6560180592333686e-23_rt;
        }
        else if constexpr (spec == Ne20) {
            return 3.3198227947612416e-23_rt;
        }
        else if constexpr (spec == Mg24) {
            return 3.9828098739467446e-23_rt;
        }
        else if constexpr (spec == Si28) {
            return 4.6456779473820677e-23_rt;
        }
        else if constexpr (spec == S32) {
            return 5.309087322384128e-23_rt;
        }
        else if constexpr (spec == Ar36) {
            return 5.972551377884467e-23_rt;
        }
        else if constexpr (spec == Ca40) {
            return 6.635944331004904e-23_rt;
        }
        else if constexpr (spec == Ti44) {
            return 7.299678247096977e-23_rt;
        }
        else if constexpr (spec == Cr48) {
            return 7.962953983065421e-23_rt;
        }
        else if constexpr (spec == Cr56) {
            return 9.289163308699692e-23_rt;
        }
        else if constexpr (spec == Mn56) {
            return 9.288873346259506e-23_rt;
        }
        else if constexpr (spec == Fe52) {
            return 8.626187166893794e-23_rt;
        }
        else if constexpr (spec == Fe54) {
            return 8.95688266630639e-23_rt;
        }
        else if constexpr (spec == Fe56) {
            return 9.288214565329033e-23_rt;
        }
        else if constexpr (spec == Co56) {
            return 9.289028646418131e-23_rt;
        }
        else if constexpr (spec == Ni56) {
            return 9.289408870379396e-23_rt;
        }


        // Return zero if we don't recognize the species.
        return 0.0_rt;
    }

    // Legacy (non-templated) interfaces

    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    amrex::Real bion (int spec) {
        using namespace Species;

        amrex::Real b = 0.0_rt;

        // Set the binding energy of the element
        amrex::constexpr_for<1, NumSpec+1>([&] (auto n) {
            if (n == spec) {
                b = bion<n>();
            }
        });

        return b;
    }

    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    amrex::Real mion (int spec) {
        using namespace Species;

        amrex::Real m = 0.0_rt;

        amrex::constexpr_for<1, NumSpec+1>([&] (auto n) {
            if (n == spec) {
                m = mion<n>();
            }
        });

        return m;
    }
}

namespace Rates
{

    enum NetworkRates :
    std::uint8_t
    {
        k_He4_to_n_He3_reaclib = 1,
        k_O16_to_He4_C12_reaclib = 2,
        k_Ne20_to_He4_O16_reaclib = 3,
        k_C12_to_3He4_reaclib = 4,
        k_He3_n_to_He4_reaclib = 5,
        k_He3_p_to_He4_beta_pos_reaclib = 6,
        k_C12_He4_to_O16_reaclib = 7,
        k_O16_He4_to_Ne20_reaclib = 8,
        k_Ne20_C12_to_He4_Si28_reaclib = 9,
        k_Si28_He4_to_C12_Ne20_reaclib = 10,
        k_Cr56_p_nse_to_n_Mn56_reaclib = 11,
        k_Mn56_n_to_p_nse_Cr56_reaclib = 12,
        k_Mn56_p_nse_to_n_Fe56_reaclib = 13,
        k_Fe56_n_to_p_nse_Mn56_reaclib = 14,
        k_Fe56_p_nse_to_n_Co56_reaclib = 15,
        k_Co56_n_to_p_nse_Fe56_reaclib = 16,
        k_Co56_p_nse_to_n_Ni56_reaclib = 17,
        k_Ni56_n_to_p_nse_Co56_reaclib = 18,
        k_He3_He3_to_p_p_He4_reaclib = 19,
        k_He4_He4_He4_to_C12_reaclib = 20,
        k_He4_p_p_to_He3_He3_reaclib = 21,
        k_Fe52_n_to_Fe53_reaclib = 22,
        k_Fe53_to_n_Fe52_reaclib = 23,
        k_Fe53_n_to_Fe54_reaclib = 24,
        k_Fe54_to_n_Fe53_reaclib = 25,
        k_Fe54_n_to_Fe55_reaclib = 26,
        k_Fe55_to_n_Fe54_reaclib = 27,
        k_Fe55_n_to_Fe56_reaclib = 28,
        k_Fe56_to_n_Fe55_reaclib = 29,
        k_C12_C12_to_p_Na23_reaclib = 30,
        k_Na23_p_to_C12_C12_reaclib = 31,
        k_Na23_p_to_He4_Ne20_reaclib = 32,
        k_Na23_p_to_Mg24_reaclib = 33,
        k_Mg24_to_p_Na23_reaclib = 34,
        k_C12_C12_to_He4_Ne20_reaclib = 35,
        k_Ne20_He4_to_C12_C12_reaclib = 36,
        k_Ne20_He4_to_p_Na23_reaclib = 37,
        k_Ne20_He4_to_Mg24_reaclib = 38,
        k_Mg24_to_He4_Ne20_reaclib = 39,
        k_O16_O16_to_p_P31_reaclib = 40,
        k_P31_p_to_O16_O16_reaclib = 41,
        k_P31_p_to_He4_Si28_reaclib = 42,
        k_P31_p_to_S32_reaclib = 43,
        k_S32_to_p_P31_reaclib = 44,
        k_O16_O16_to_He4_Si28_reaclib = 45,
        k_Si28_He4_to_O16_O16_reaclib = 46,
        k_Si28_He4_to_p_P31_reaclib = 47,
        k_Si28_He4_to_S32_reaclib = 48,
        k_S32_to_He4_Si28_reaclib = 49,
        k_O16_C12_to_p_Al27_reaclib = 50,
        k_Al27_p_to_C12_O16_reaclib = 51,
        k_Al27_p_to_He4_Mg24_reaclib = 52,
        k_Al27_p_to_Si28_reaclib = 53,
        k_Si28_to_p_Al27_reaclib = 54,
        k_O16_C12_to_He4_Mg24_reaclib = 55,
        k_Mg24_He4_to_C12_O16_reaclib = 56,
        k_Mg24_He4_to_p_Al27_reaclib = 57,
        k_Mg24_He4_to_Si28_reaclib = 58,
        k_Si28_to_He4_Mg24_reaclib = 59,
        k_S32_He4_to_p_Cl35_reaclib = 60,
        k_S32_He4_to_Ar36_reaclib = 61,
        k_Cl35_p_to_He4_S32_reaclib = 62,
        k_Cl35_p_to_Ar36_reaclib = 63,
        k_Ar36_to_He4_S32_reaclib = 64,
        k_Ar36_to_p_Cl35_reaclib = 65,
        k_Ar36_He4_to_p_K39_reaclib = 66,
        k_Ar36_He4_to_Ca40_reaclib = 67,
        k_K39_p_to_He4_Ar36_reaclib = 68,
        k_K39_p_to_Ca40_reaclib = 69,
        k_Ca40_to_He4_Ar36_reaclib = 70,
        k_Ca40_to_p_K39_reaclib = 71,
        k_Ca40_He4_to_p_Sc43_reaclib = 72,
        k_Ca40_He4_to_Ti44_reaclib = 73,
        k_Sc43_p_to_He4_Ca40_reaclib = 74,
        k_Sc43_p_to_Ti44_reaclib = 75,
        k_Ti44_to_He4_Ca40_reaclib = 76,
        k_Ti44_to_p_Sc43_reaclib = 77,
        k_Ti44_He4_to_p_V47_reaclib = 78,
        k_Ti44_He4_to_Cr48_reaclib = 79,
        k_V47_p_to_He4_Ti44_reaclib = 80,
        k_V47_p_to_Cr48_reaclib = 81,
        k_Cr48_to_He4_Ti44_reaclib = 82,
        k_Cr48_to_p_V47_reaclib = 83,
        k_Cr48_He4_to_p_Mn51_reaclib = 84,
        k_Cr48_He4_to_Fe52_reaclib = 85,
        k_Mn51_p_to_He4_Cr48_reaclib = 86,
        k_Mn51_p_to_Fe52_reaclib = 87,
        k_Fe52_to_He4_Cr48_reaclib = 88,
        k_Fe52_to_p_Mn51_reaclib = 89,
        k_Fe52_He4_to_p_Co55_reaclib = 90,
        k_Fe52_He4_to_Ni56_reaclib = 91,
        k_Co55_p_to_He4_Fe52_reaclib = 92,
        k_Co55_p_to_Ni56_reaclib = 93,
        k_Ni56_to_He4_Fe52_reaclib = 94,
        k_Ni56_to_p_Co55_reaclib = 95,
        k_Co56_to_Fe56_electron_capture_weaktab = 96,
        k_Co56_to_Ni56_beta_neg_weaktab = 97,
        k_Cr56_to_Mn56_beta_neg_weaktab = 98,
        k_Fe56_to_Co56_beta_neg_weaktab = 99,
        k_Fe56_to_Mn56_electron_capture_weaktab = 100,
        k_Mn56_to_Cr56_electron_capture_weaktab = 101,
        k_Mn56_to_Fe56_beta_neg_weaktab = 102,
        k_Ni56_to_Co56_electron_capture_weaktab = 103,
        k_n_to_p_beta_neg_weaktab = 104,
        k_p_to_n_electron_capture_weaktab = 105,
        k_Fe52_n_n_to_Fe54_approx = 106,
        k_Fe54_to_Fe52_n_n_approx = 107,
        k_Fe54_n_n_to_Fe56_approx = 108,
        k_Fe56_to_Fe54_n_n_approx = 109,
        k_C12_C12_to_Mg24_approx = 110,
        k_Mg24_to_C12_C12_approx = 111,
        k_C12_C12_to_Ne20_He4_approx = 112,
        k_Ne20_He4_to_C12_C12_approx = 113,
        k_Ne20_He4_to_Mg24_approx = 114,
        k_Mg24_to_Ne20_He4_approx = 115,
        k_O16_O16_to_S32_approx = 116,
        k_S32_to_O16_O16_approx = 117,
        k_O16_O16_to_Si28_He4_approx = 118,
        k_Si28_He4_to_O16_O16_approx = 119,
        k_Si28_He4_to_S32_approx = 120,
        k_S32_to_Si28_He4_approx = 121,
        k_C12_O16_to_Si28_approx = 122,
        k_Si28_to_O16_C12_approx = 123,
        k_C12_O16_to_Mg24_He4_approx = 124,
        k_Mg24_He4_to_O16_C12_approx = 125,
        k_Mg24_He4_to_Si28_approx = 126,
        k_Si28_to_Mg24_He4_approx = 127,
        k_S32_He4_to_Ar36_approx = 128,
        k_Ar36_to_S32_He4_approx = 129,
        k_Ar36_He4_to_Ca40_approx = 130,
        k_Ca40_to_Ar36_He4_approx = 131,
        k_Ca40_He4_to_Ti44_approx = 132,
        k_Ti44_to_Ca40_He4_approx = 133,
        k_Ti44_He4_to_Cr48_approx = 134,
        k_Cr48_to_Ti44_He4_approx = 135,
        k_Cr48_He4_to_Fe52_approx = 136,
        k_Fe52_to_Cr48_He4_approx = 137,
        k_Fe52_He4_to_Ni56_approx = 138,
        k_Ni56_to_Fe52_He4_approx = 139,
        NumRates = k_Ni56_to_Fe52_He4_approx
    };

    enum ScreenPairs :
    std::uint8_t
    {
        k_He2_He4 = 1,
        k_He3_He3 = 2,
        k_He4_O16 = 3,
        k_p_K39 = 4,
        k_He4_Ca40 = 5,
        k_He4_Ar36 = 6,
        k_p_Sc43 = 7,
        k_p_nse_Fe56 = 8,
        k_He4_C12 = 9,
        k_p_p = 10,
        k_He4_Ti44 = 11,
        k_He4_Mg24 = 12,
        k_C12_O16 = 13,
        k_p_V47 = 14,
        k_p_He3 = 15,
        k_He4_Cr48 = 16,
        k_p_nse_Mn56 = 17,
        k_C12_C12 = 18,
        k_p_Co55 = 19,
        k_He4_Ne20 = 20,
        k_p_Al27 = 21,
        k_p_Mn51 = 22,
        k_p_Na23 = 23,
        k_p_nse_Co56 = 24,
        k_He4_Fe52 = 25,
        k_He4_S32 = 26,
        k_p_P31 = 27,
        k_He4_He4 = 28,
        k_p_nse_Cr56 = 29,
        k_He4_Si28 = 30,
        k_C12_Ne20 = 31,
        k_p_Cl35 = 32,
        k_O16_O16 = 33,
        k_He4_Be8 = 34,
        NumScreenPairs = k_He4_Be8
    };

    // rate names -- note: the rates are 1-based, not zero-based, so we pad
    // this vector with rate_names[0] = "" so the indices line up with the
    // NetworkRates enum

    static const std::vector<std::string> rate_names = {
        "",   // 0
        "He4_to_n_He3_reaclib",  // 1,
        "O16_to_He4_C12_reaclib",  // 2,
        "Ne20_to_He4_O16_reaclib",  // 3,
        "C12_to_3He4_reaclib",  // 4,
        "He3_n_to_He4_reaclib",  // 5,
        "He3_p_to_He4_beta_pos_reaclib",  // 6,
        "C12_He4_to_O16_reaclib",  // 7,
        "O16_He4_to_Ne20_reaclib",  // 8,
        "Ne20_C12_to_He4_Si28_reaclib",  // 9,
        "Si28_He4_to_C12_Ne20_reaclib",  // 10,
        "Cr56_p_nse_to_n_Mn56_reaclib",  // 11,
        "Mn56_n_to_p_nse_Cr56_reaclib",  // 12,
        "Mn56_p_nse_to_n_Fe56_reaclib",  // 13,
        "Fe56_n_to_p_nse_Mn56_reaclib",  // 14,
        "Fe56_p_nse_to_n_Co56_reaclib",  // 15,
        "Co56_n_to_p_nse_Fe56_reaclib",  // 16,
        "Co56_p_nse_to_n_Ni56_reaclib",  // 17,
        "Ni56_n_to_p_nse_Co56_reaclib",  // 18,
        "He3_He3_to_p_p_He4_reaclib",  // 19,
        "He4_He4_He4_to_C12_reaclib",  // 20,
        "He4_p_p_to_He3_He3_reaclib",  // 21,
        "Fe52_n_to_Fe53_reaclib",  // 22,
        "Fe53_to_n_Fe52_reaclib",  // 23,
        "Fe53_n_to_Fe54_reaclib",  // 24,
        "Fe54_to_n_Fe53_reaclib",  // 25,
        "Fe54_n_to_Fe55_reaclib",  // 26,
        "Fe55_to_n_Fe54_reaclib",  // 27,
        "Fe55_n_to_Fe56_reaclib",  // 28,
        "Fe56_to_n_Fe55_reaclib",  // 29,
        "C12_C12_to_p_Na23_reaclib",  // 30,
        "Na23_p_to_C12_C12_reaclib",  // 31,
        "Na23_p_to_He4_Ne20_reaclib",  // 32,
        "Na23_p_to_Mg24_reaclib",  // 33,
        "Mg24_to_p_Na23_reaclib",  // 34,
        "C12_C12_to_He4_Ne20_reaclib",  // 35,
        "Ne20_He4_to_C12_C12_reaclib",  // 36,
        "Ne20_He4_to_p_Na23_reaclib",  // 37,
        "Ne20_He4_to_Mg24_reaclib",  // 38,
        "Mg24_to_He4_Ne20_reaclib",  // 39,
        "O16_O16_to_p_P31_reaclib",  // 40,
        "P31_p_to_O16_O16_reaclib",  // 41,
        "P31_p_to_He4_Si28_reaclib",  // 42,
        "P31_p_to_S32_reaclib",  // 43,
        "S32_to_p_P31_reaclib",  // 44,
        "O16_O16_to_He4_Si28_reaclib",  // 45,
        "Si28_He4_to_O16_O16_reaclib",  // 46,
        "Si28_He4_to_p_P31_reaclib",  // 47,
        "Si28_He4_to_S32_reaclib",  // 48,
        "S32_to_He4_Si28_reaclib",  // 49,
        "O16_C12_to_p_Al27_reaclib",  // 50,
        "Al27_p_to_C12_O16_reaclib",  // 51,
        "Al27_p_to_He4_Mg24_reaclib",  // 52,
        "Al27_p_to_Si28_reaclib",  // 53,
        "Si28_to_p_Al27_reaclib",  // 54,
        "O16_C12_to_He4_Mg24_reaclib",  // 55,
        "Mg24_He4_to_C12_O16_reaclib",  // 56,
        "Mg24_He4_to_p_Al27_reaclib",  // 57,
        "Mg24_He4_to_Si28_reaclib",  // 58,
        "Si28_to_He4_Mg24_reaclib",  // 59,
        "S32_He4_to_p_Cl35_reaclib",  // 60,
        "S32_He4_to_Ar36_reaclib",  // 61,
        "Cl35_p_to_He4_S32_reaclib",  // 62,
        "Cl35_p_to_Ar36_reaclib",  // 63,
        "Ar36_to_He4_S32_reaclib",  // 64,
        "Ar36_to_p_Cl35_reaclib",  // 65,
        "Ar36_He4_to_p_K39_reaclib",  // 66,
        "Ar36_He4_to_Ca40_reaclib",  // 67,
        "K39_p_to_He4_Ar36_reaclib",  // 68,
        "K39_p_to_Ca40_reaclib",  // 69,
        "Ca40_to_He4_Ar36_reaclib",  // 70,
        "Ca40_to_p_K39_reaclib",  // 71,
        "Ca40_He4_to_p_Sc43_reaclib",  // 72,
        "Ca40_He4_to_Ti44_reaclib",  // 73,
        "Sc43_p_to_He4_Ca40_reaclib",  // 74,
        "Sc43_p_to_Ti44_reaclib",  // 75,
        "Ti44_to_He4_Ca40_reaclib",  // 76,
        "Ti44_to_p_Sc43_reaclib",  // 77,
        "Ti44_He4_to_p_V47_reaclib",  // 78,
        "Ti44_He4_to_Cr48_reaclib",  // 79,
        "V47_p_to_He4_Ti44_reaclib",  // 80,
        "V47_p_to_Cr48_reaclib",  // 81,
        "Cr48_to_He4_Ti44_reaclib",  // 82,
        "Cr48_to_p_V47_reaclib",  // 83,
        "Cr48_He4_to_p_Mn51_reaclib",  // 84,
        "Cr48_He4_to_Fe52_reaclib",  // 85,
        "Mn51_p_to_He4_Cr48_reaclib",  // 86,
        "Mn51_p_to_Fe52_reaclib",  // 87,
        "Fe52_to_He4_Cr48_reaclib",  // 88,
        "Fe52_to_p_Mn51_reaclib",  // 89,
        "Fe52_He4_to_p_Co55_reaclib",  // 90,
        "Fe52_He4_to_Ni56_reaclib",  // 91,
        "Co55_p_to_He4_Fe52_reaclib",  // 92,
        "Co55_p_to_Ni56_reaclib",  // 93,
        "Ni56_to_He4_Fe52_reaclib",  // 94,
        "Ni56_to_p_Co55_reaclib",  // 95,
        "Co56_to_Fe56_electron_capture_weaktab",  // 96,
        "Co56_to_Ni56_beta_neg_weaktab",  // 97,
        "Cr56_to_Mn56_beta_neg_weaktab",  // 98,
        "Fe56_to_Co56_beta_neg_weaktab",  // 99,
        "Fe56_to_Mn56_electron_capture_weaktab",  // 100,
        "Mn56_to_Cr56_electron_capture_weaktab",  // 101,
        "Mn56_to_Fe56_beta_neg_weaktab",  // 102,
        "Ni56_to_Co56_electron_capture_weaktab",  // 103,
        "n_to_p_beta_neg_weaktab",  // 104,
        "p_to_n_electron_capture_weaktab",  // 105,
        "Fe52_n_n_to_Fe54_approx",  // 106,
        "Fe54_to_Fe52_n_n_approx",  // 107,
        "Fe54_n_n_to_Fe56_approx",  // 108,
        "Fe56_to_Fe54_n_n_approx",  // 109,
        "C12_C12_to_Mg24_approx",  // 110,
        "Mg24_to_C12_C12_approx",  // 111,
        "C12_C12_to_Ne20_He4_approx",  // 112,
        "Ne20_He4_to_C12_C12_approx",  // 113,
        "Ne20_He4_to_Mg24_approx",  // 114,
        "Mg24_to_Ne20_He4_approx",  // 115,
        "O16_O16_to_S32_approx",  // 116,
        "S32_to_O16_O16_approx",  // 117,
        "O16_O16_to_Si28_He4_approx",  // 118,
        "Si28_He4_to_O16_O16_approx",  // 119,
        "Si28_He4_to_S32_approx",  // 120,
        "S32_to_Si28_He4_approx",  // 121,
        "C12_O16_to_Si28_approx",  // 122,
        "Si28_to_O16_C12_approx",  // 123,
        "C12_O16_to_Mg24_He4_approx",  // 124,
        "Mg24_He4_to_O16_C12_approx",  // 125,
        "Mg24_He4_to_Si28_approx",  // 126,
        "Si28_to_Mg24_He4_approx",  // 127,
        "S32_He4_to_Ar36_approx",  // 128,
        "Ar36_to_S32_He4_approx",  // 129,
        "Ar36_He4_to_Ca40_approx",  // 130,
        "Ca40_to_Ar36_He4_approx",  // 131,
        "Ca40_He4_to_Ti44_approx",  // 132,
        "Ti44_to_Ca40_He4_approx",  // 133,
        "Ti44_He4_to_Cr48_approx",  // 134,
        "Cr48_to_Ti44_He4_approx",  // 135,
        "Cr48_He4_to_Fe52_approx",  // 136,
        "Fe52_to_Cr48_He4_approx",  // 137,
        "Fe52_He4_to_Ni56_approx",  // 138,
        "Ni56_to_Fe52_He4_approx"  // 139,
    };

    template<std::uint8_t rate>
    AMREX_GPU_DEVICE AMREX_INLINE
    constexpr amrex::Real get_p_random() {
        return 0.0_rt;
    }

}

#ifdef NSE_NET
namespace NSE_INDEX
{
    // A RatePair data table, 2D array of shape (NumNSERatePairs, 10).
    // Each row corresponds to a RatePair returned by _get_nse_rate_pairs().
    // Use enum names following NetworkSpecies and NetworkRates.

    //  - Columns 1–3: 1-based index of reactant nuclei (forward rate)
    //  - Columns 4–6: 1-based index of product nuclei (forward rate)
    //  - Columns 7-8: 1-based index of non (n, H1, He4) nuclei.
    //  - Column  9:   1-based index of the forward rate
    //  - Column  10:  1-based index of the reverse rate

    using namespace Species;
    using namespace Rates;

    constexpr int H1_index = 2;
    constexpr int N_index = 1;
    constexpr int He4_index = 5;
    constexpr int NumNSERatePairs = 13;

    inline AMREX_GPU_MANAGED amrex::Array2D<short, 1, NumNSERatePairs, 1, 10, amrex::Order::C> rate_pair_data {
        N, He3, -1, He4, -1, -1, He3, -1, k_He3_n_to_He4_reaclib, k_He4_to_n_He3_reaclib,
        He4, C12, -1, O16, -1, -1, C12, O16, k_C12_He4_to_O16_reaclib, k_O16_to_He4_C12_reaclib,
        He4, O16, -1, Ne20, -1, -1, O16, Ne20, k_O16_He4_to_Ne20_reaclib, k_Ne20_to_He4_O16_reaclib,
        He4, He4, He4, C12, -1, -1, C12, -1, k_He4_He4_He4_to_C12_reaclib, k_C12_to_3He4_reaclib,
        Ne20, He4, -1, Mg24, -1, -1, Ne20, Mg24, k_Ne20_He4_to_Mg24_approx, k_Mg24_to_Ne20_He4_approx,
        Si28, He4, -1, S32, -1, -1, Si28, S32, k_Si28_He4_to_S32_approx, k_S32_to_Si28_He4_approx,
        Mg24, He4, -1, Si28, -1, -1, Mg24, Si28, k_Mg24_He4_to_Si28_approx, k_Si28_to_Mg24_He4_approx,
        S32, He4, -1, Ar36, -1, -1, S32, Ar36, k_S32_He4_to_Ar36_approx, k_Ar36_to_S32_He4_approx,
        Ar36, He4, -1, Ca40, -1, -1, Ar36, Ca40, k_Ar36_He4_to_Ca40_approx, k_Ca40_to_Ar36_He4_approx,
        Ca40, He4, -1, Ti44, -1, -1, Ca40, Ti44, k_Ca40_He4_to_Ti44_approx, k_Ti44_to_Ca40_He4_approx,
        Ti44, He4, -1, Cr48, -1, -1, Ti44, Cr48, k_Ti44_He4_to_Cr48_approx, k_Cr48_to_Ti44_He4_approx,
        Cr48, He4, -1, Fe52, -1, -1, Cr48, Fe52, k_Cr48_He4_to_Fe52_approx, k_Fe52_to_Cr48_He4_approx,
        Fe52, He4, -1, Ni56, -1, -1, Fe52, Ni56, k_Fe52_He4_to_Ni56_approx, k_Ni56_to_Fe52_He4_approx
    };
}
#endif

#endif
