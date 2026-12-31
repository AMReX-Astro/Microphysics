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
        else if constexpr (spec == He4) {
            return 28.295662457999697_rt;
        }
        else if constexpr (spec == C12) {
            return 92.16173498399803_rt;
        }
        else if constexpr (spec == N13) {
            return 94.10522604799917_rt;
        }
        else if constexpr (spec == N14) {
            return 104.65860734799753_rt;
        }
        else if constexpr (spec == O16) {
            return 127.6193154119992_rt;
        }
        else if constexpr (spec == Ne20) {
            return 160.64482384000075_rt;
        }
        else if constexpr (spec == Na23) {
            return 186.56435240400242_rt;
        }
        else if constexpr (spec == Mg24) {
            return 198.2570479679962_rt;
        }
        else if constexpr (spec == Al27) {
            return 224.95193723199915_rt;
        }
        else if constexpr (spec == Si28) {
            return 236.53684539599638_rt;
        }
        else if constexpr (spec == P31) {
            return 262.9161999600037_rt;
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
        else if constexpr (spec == Mn51) {
            return 440.321747199996_rt;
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
        else if constexpr (spec == Co55) {
            return 476.82912552799826_rt;
        }
        else if constexpr (spec == Co56) {
            return 486.91094362799777_rt;
        }
        else if constexpr (spec == Co57) {
            return 498.28746172798856_rt;
        }
        else if constexpr (spec == Ni56) {
            return 483.9956965919919_rt;
        }
        else if constexpr (spec == Ni58) {
            return 506.4596327920008_rt;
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
        else if constexpr (spec == He4) {
            return 6.646479071584587e-24_rt;
        }
        else if constexpr (spec == C12) {
            return 1.99264687992e-23_rt;
        }
        else if constexpr (spec == N13) {
            return 2.1596537049448796e-23_rt;
        }
        else if constexpr (spec == N14) {
            return 2.3252651436495096e-23_rt;
        }
        else if constexpr (spec == O16) {
            return 2.6560180592333686e-23_rt;
        }
        else if constexpr (spec == Ne20) {
            return 3.3198227947612416e-23_rt;
        }
        else if constexpr (spec == Na23) {
            return 3.817541002484691e-23_rt;
        }
        else if constexpr (spec == Mg24) {
            return 3.9828098739467446e-23_rt;
        }
        else if constexpr (spec == Al27) {
            return 4.480389861070653e-23_rt;
        }
        else if constexpr (spec == Si28) {
            return 4.6456779473820677e-23_rt;
        }
        else if constexpr (spec == P31) {
            return 5.14331418367544e-23_rt;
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
        else if constexpr (spec == Mn51) {
            return 8.460149108098279e-23_rt;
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
        else if constexpr (spec == Co55) {
            return 9.123333143937473e-23_rt;
        }
        else if constexpr (spec == Co56) {
            return 9.289028646418131e-23_rt;
        }
        else if constexpr (spec == Co57) {
            return 9.454493347659797e-23_rt;
        }
        else if constexpr (spec == Ni56) {
            return 9.289408870379396e-23_rt;
        }
        else if constexpr (spec == Ni58) {
            return 9.620389809618879e-23_rt;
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
        k_C12_p_to_N13_reaclib = 1,
        k_C12_He4_to_O16_reaclib = 2,
        k_O16_He4_to_Ne20_reaclib = 3,
        k_Ne20_He4_to_Mg24_reaclib = 4,
        k_Na23_p_to_Mg24_reaclib = 5,
        k_Mg24_He4_to_Si28_reaclib = 6,
        k_Al27_p_to_Si28_reaclib = 7,
        k_Si28_He4_to_S32_reaclib = 8,
        k_P31_p_to_S32_reaclib = 9,
        k_Cr48_He4_to_Fe52_reaclib = 10,
        k_Mn51_p_nse_to_Fe52_reaclib = 11,
        k_Mn51_He4_to_Co55_reaclib = 12,
        k_Fe52_He4_to_Ni56_reaclib = 13,
        k_Co55_p_nse_to_Ni56_reaclib = 14,
        k_C12_C12_to_p_Na23_reaclib = 15,
        k_C12_C12_to_He4_Ne20_reaclib = 16,
        k_N13_He4_to_p_O16_reaclib = 17,
        k_O16_C12_to_p_Al27_reaclib = 18,
        k_O16_C12_to_He4_Mg24_reaclib = 19,
        k_O16_O16_to_p_P31_reaclib = 20,
        k_O16_O16_to_He4_Si28_reaclib = 21,
        k_Na23_p_to_He4_Ne20_reaclib = 22,
        k_Al27_p_to_He4_Mg24_reaclib = 23,
        k_P31_p_to_He4_Si28_reaclib = 24,
        k_Cr48_He4_to_p_nse_Mn51_reaclib = 25,
        k_Fe52_He4_to_p_nse_Co55_reaclib = 26,
        k_He4_He4_He4_to_C12_reaclib = 27,
        k_N14_He4_to_F18_reaclib = 28,
        k_O16_p_to_F17_reaclib = 29,
        k_C12_C12_to_n_Mg23_reaclib = 30,
        k_O16_O16_to_n_S31_reaclib = 31,
        k_O16_C12_to_n_Si27_reaclib = 32,
        k_Fe54_p_nse_to_Co55_reaclib = 33,
        k_Fe54_He4_to_Ni58_reaclib = 34,
        k_Fe56_p_nse_to_Co57_reaclib = 35,
        k_Co55_n_to_Co56_reaclib = 36,
        k_Co56_n_to_Co57_reaclib = 37,
        k_Co57_p_nse_to_Ni58_reaclib = 38,
        k_Mn51_He4_to_p_nse_Fe54_reaclib = 39,
        k_Co55_He4_to_p_nse_Ni58_reaclib = 40,
        k_Co56_n_to_p_nse_Fe56_reaclib = 41,
        k_Co57_p_nse_to_He4_Fe54_reaclib = 42,
        k_Ni56_n_to_p_nse_Co56_reaclib = 43,
        k_S32_He4_to_Ar36_reaclib = 44,
        k_Cl35_p_to_He4_S32_reaclib = 45,
        k_Cl35_p_to_Ar36_reaclib = 46,
        k_Ar36_He4_to_Ca40_reaclib = 47,
        k_K39_p_to_He4_Ar36_reaclib = 48,
        k_K39_p_to_Ca40_reaclib = 49,
        k_Ca40_He4_to_Ti44_reaclib = 50,
        k_Sc43_p_to_He4_Ca40_reaclib = 51,
        k_Sc43_p_to_Ti44_reaclib = 52,
        k_Ti44_He4_to_p_V47_reaclib = 53,
        k_Ti44_He4_to_Cr48_reaclib = 54,
        k_V47_p_to_Cr48_reaclib = 55,
        k_Fe52_n_to_Fe53_reaclib = 56,
        k_Fe53_n_to_Fe54_reaclib = 57,
        k_Fe54_n_to_Fe55_reaclib = 58,
        k_Fe55_n_to_Fe56_reaclib = 59,
        k_Ni56_n_to_Ni57_reaclib = 60,
        k_Ni57_n_to_Ni58_reaclib = 61,
        k_Co56_to_Fe56_electron_capture_weaktab = 62,
        k_Co56_to_Ni56_beta_neg_weaktab = 63,
        k_Fe56_to_Co56_beta_neg_weaktab = 64,
        k_Ni56_to_Co56_electron_capture_weaktab = 65,
        k_n_to_p_beta_neg_weaktab = 66,
        k_p_to_n_electron_capture_weaktab = 67,
        k_S32_He4_to_Ar36_approx = 68,
        k_Ar36_to_S32_He4_approx = 69,
        k_Ar36_He4_to_Ca40_approx = 70,
        k_Ca40_to_Ar36_He4_approx = 71,
        k_Ca40_He4_to_Ti44_approx = 72,
        k_Ti44_to_Ca40_He4_approx = 73,
        k_Ti44_He4_to_Cr48_approx = 74,
        k_Cr48_to_Ti44_He4_approx = 75,
        k_Fe52_n_n_to_Fe54_approx = 76,
        k_Fe54_to_Fe52_n_n_approx = 77,
        k_Fe54_n_n_to_Fe56_approx = 78,
        k_Fe56_to_Fe54_n_n_approx = 79,
        k_Ni56_n_n_to_Ni58_approx = 80,
        k_Ni58_to_Ni56_n_n_approx = 81,
        k_N14_1p5He4_to_Ne20_modified = 82,
        k_O16_p_p_to_N14_He4_beta_pos_modified = 83,
        k_C12_C12_to_Mg24_modified = 84,
        k_O16_O16_to_S32_modified = 85,
        k_O16_C12_to_Si28_modified = 86,
        k_N13_to_p_C12_derived = 87,
        k_O16_to_He4_C12_derived = 88,
        k_Ne20_to_He4_O16_derived = 89,
        k_Mg24_to_p_Na23_derived = 90,
        k_Mg24_to_He4_Ne20_derived = 91,
        k_Si28_to_p_Al27_derived = 92,
        k_Si28_to_He4_Mg24_derived = 93,
        k_S32_to_p_P31_derived = 94,
        k_S32_to_He4_Si28_derived = 95,
        k_Fe52_to_p_nse_Mn51_derived = 96,
        k_Fe52_to_He4_Cr48_derived = 97,
        k_Co55_to_He4_Mn51_derived = 98,
        k_Ni56_to_p_nse_Co55_derived = 99,
        k_Ni56_to_He4_Fe52_derived = 100,
        k_C12_to_3He4_derived = 101,
        k_O16_p_to_He4_N13_derived = 102,
        k_Ne20_He4_to_p_Na23_derived = 103,
        k_Mg24_He4_to_p_Al27_derived = 104,
        k_Si28_He4_to_p_P31_derived = 105,
        k_Mn51_p_nse_to_He4_Cr48_derived = 106,
        k_Co55_p_nse_to_He4_Fe52_derived = 107,
        k_Co55_to_p_nse_Fe54_derived = 108,
        k_Co56_to_n_Co55_derived = 109,
        k_Co57_to_n_Co56_derived = 110,
        k_Co57_to_p_nse_Fe56_derived = 111,
        k_Ni58_to_p_nse_Co57_derived = 112,
        k_Ni58_to_He4_Fe54_derived = 113,
        k_Fe54_p_nse_to_He4_Mn51_derived = 114,
        k_Fe54_He4_to_p_nse_Co57_derived = 115,
        k_Fe56_p_nse_to_n_Co56_derived = 116,
        k_Co56_p_nse_to_n_Ni56_derived = 117,
        k_Ni58_p_nse_to_He4_Co55_derived = 118,
        k_S32_He4_to_p_Cl35_derived = 119,
        k_Ar36_to_He4_S32_derived = 120,
        k_Ar36_to_p_Cl35_derived = 121,
        k_Ar36_He4_to_p_K39_derived = 122,
        k_Ca40_to_He4_Ar36_derived = 123,
        k_Ca40_to_p_K39_derived = 124,
        k_Ca40_He4_to_p_Sc43_derived = 125,
        k_Ti44_to_He4_Ca40_derived = 126,
        k_Ti44_to_p_Sc43_derived = 127,
        k_V47_p_to_He4_Ti44_derived = 128,
        k_Cr48_to_He4_Ti44_derived = 129,
        k_Cr48_to_p_V47_derived = 130,
        k_Fe53_to_n_Fe52_derived = 131,
        k_Fe54_to_n_Fe53_derived = 132,
        k_Fe55_to_n_Fe54_derived = 133,
        k_Fe56_to_n_Fe55_derived = 134,
        k_Ni57_to_n_Ni56_derived = 135,
        k_Ni58_to_n_Ni57_derived = 136,
        NumRates = k_Ni58_to_n_Ni57_derived
    };

    enum ScreenPairs :
    std::uint8_t
    {
        k_p_C12 = 1,
        k_He4_O16 = 2,
        k_He4_N14 = 3,
        k_p_nse_Co57 = 4,
        k_p_K39 = 5,
        k_He4_Ca40 = 6,
        k_He4_Ar36 = 7,
        k_p_Sc43 = 8,
        k_p_nse_Fe56 = 9,
        k_He4_C12 = 10,
        k_He4_Ti44 = 11,
        k_He4_Mg24 = 12,
        k_C12_O16 = 13,
        k_p_V47 = 14,
        k_He4_Cr48 = 15,
        k_p_nse_Co55 = 16,
        k_C12_C12 = 17,
        k_He4_Ne20 = 18,
        k_p_Al27 = 19,
        k_p_nse_Mn51 = 20,
        k_p_Na23 = 21,
        k_p_nse_Co56 = 22,
        k_p_nse_Fe54 = 23,
        k_He4_Fe52 = 24,
        k_He4_S32 = 25,
        k_He4_Mn51 = 26,
        k_He4_Co55 = 27,
        k_p_P31 = 28,
        k_He4_He4 = 29,
        k_p_nse_Ni58 = 30,
        k_p_O16 = 31,
        k_He4_Si28 = 32,
        k_He4_Fe54 = 33,
        k_p_Cl35 = 34,
        k_O16_O16 = 35,
        k_He4_Be8 = 36,
        k_He4_N13 = 37,
        NumScreenPairs = k_He4_N13
    };

    // rate names -- note: the rates are 1-based, not zero-based, so we pad
    // this vector with rate_names[0] = "" so the indices line up with the
    // NetworkRates enum

    static const std::vector<std::string> rate_names = {
        "",   // 0
        "C12_p_to_N13_reaclib",  // 1,
        "C12_He4_to_O16_reaclib",  // 2,
        "O16_He4_to_Ne20_reaclib",  // 3,
        "Ne20_He4_to_Mg24_reaclib",  // 4,
        "Na23_p_to_Mg24_reaclib",  // 5,
        "Mg24_He4_to_Si28_reaclib",  // 6,
        "Al27_p_to_Si28_reaclib",  // 7,
        "Si28_He4_to_S32_reaclib",  // 8,
        "P31_p_to_S32_reaclib",  // 9,
        "Cr48_He4_to_Fe52_reaclib",  // 10,
        "Mn51_p_nse_to_Fe52_reaclib",  // 11,
        "Mn51_He4_to_Co55_reaclib",  // 12,
        "Fe52_He4_to_Ni56_reaclib",  // 13,
        "Co55_p_nse_to_Ni56_reaclib",  // 14,
        "C12_C12_to_p_Na23_reaclib",  // 15,
        "C12_C12_to_He4_Ne20_reaclib",  // 16,
        "N13_He4_to_p_O16_reaclib",  // 17,
        "O16_C12_to_p_Al27_reaclib",  // 18,
        "O16_C12_to_He4_Mg24_reaclib",  // 19,
        "O16_O16_to_p_P31_reaclib",  // 20,
        "O16_O16_to_He4_Si28_reaclib",  // 21,
        "Na23_p_to_He4_Ne20_reaclib",  // 22,
        "Al27_p_to_He4_Mg24_reaclib",  // 23,
        "P31_p_to_He4_Si28_reaclib",  // 24,
        "Cr48_He4_to_p_nse_Mn51_reaclib",  // 25,
        "Fe52_He4_to_p_nse_Co55_reaclib",  // 26,
        "He4_He4_He4_to_C12_reaclib",  // 27,
        "N14_He4_to_F18_reaclib",  // 28,
        "O16_p_to_F17_reaclib",  // 29,
        "C12_C12_to_n_Mg23_reaclib",  // 30,
        "O16_O16_to_n_S31_reaclib",  // 31,
        "O16_C12_to_n_Si27_reaclib",  // 32,
        "Fe54_p_nse_to_Co55_reaclib",  // 33,
        "Fe54_He4_to_Ni58_reaclib",  // 34,
        "Fe56_p_nse_to_Co57_reaclib",  // 35,
        "Co55_n_to_Co56_reaclib",  // 36,
        "Co56_n_to_Co57_reaclib",  // 37,
        "Co57_p_nse_to_Ni58_reaclib",  // 38,
        "Mn51_He4_to_p_nse_Fe54_reaclib",  // 39,
        "Co55_He4_to_p_nse_Ni58_reaclib",  // 40,
        "Co56_n_to_p_nse_Fe56_reaclib",  // 41,
        "Co57_p_nse_to_He4_Fe54_reaclib",  // 42,
        "Ni56_n_to_p_nse_Co56_reaclib",  // 43,
        "S32_He4_to_Ar36_reaclib",  // 44,
        "Cl35_p_to_He4_S32_reaclib",  // 45,
        "Cl35_p_to_Ar36_reaclib",  // 46,
        "Ar36_He4_to_Ca40_reaclib",  // 47,
        "K39_p_to_He4_Ar36_reaclib",  // 48,
        "K39_p_to_Ca40_reaclib",  // 49,
        "Ca40_He4_to_Ti44_reaclib",  // 50,
        "Sc43_p_to_He4_Ca40_reaclib",  // 51,
        "Sc43_p_to_Ti44_reaclib",  // 52,
        "Ti44_He4_to_p_V47_reaclib",  // 53,
        "Ti44_He4_to_Cr48_reaclib",  // 54,
        "V47_p_to_Cr48_reaclib",  // 55,
        "Fe52_n_to_Fe53_reaclib",  // 56,
        "Fe53_n_to_Fe54_reaclib",  // 57,
        "Fe54_n_to_Fe55_reaclib",  // 58,
        "Fe55_n_to_Fe56_reaclib",  // 59,
        "Ni56_n_to_Ni57_reaclib",  // 60,
        "Ni57_n_to_Ni58_reaclib",  // 61,
        "Co56_to_Fe56_electron_capture_weaktab",  // 62,
        "Co56_to_Ni56_beta_neg_weaktab",  // 63,
        "Fe56_to_Co56_beta_neg_weaktab",  // 64,
        "Ni56_to_Co56_electron_capture_weaktab",  // 65,
        "n_to_p_beta_neg_weaktab",  // 66,
        "p_to_n_electron_capture_weaktab",  // 67,
        "S32_He4_to_Ar36_approx",  // 68,
        "Ar36_to_S32_He4_approx",  // 69,
        "Ar36_He4_to_Ca40_approx",  // 70,
        "Ca40_to_Ar36_He4_approx",  // 71,
        "Ca40_He4_to_Ti44_approx",  // 72,
        "Ti44_to_Ca40_He4_approx",  // 73,
        "Ti44_He4_to_Cr48_approx",  // 74,
        "Cr48_to_Ti44_He4_approx",  // 75,
        "Fe52_n_n_to_Fe54_approx",  // 76,
        "Fe54_to_Fe52_n_n_approx",  // 77,
        "Fe54_n_n_to_Fe56_approx",  // 78,
        "Fe56_to_Fe54_n_n_approx",  // 79,
        "Ni56_n_n_to_Ni58_approx",  // 80,
        "Ni58_to_Ni56_n_n_approx",  // 81,
        "N14_1p5He4_to_Ne20_modified",  // 82,
        "O16_p_p_to_N14_He4_beta_pos_modified",  // 83,
        "C12_C12_to_Mg24_modified",  // 84,
        "O16_O16_to_S32_modified",  // 85,
        "O16_C12_to_Si28_modified",  // 86,
        "N13_to_p_C12_derived",  // 87,
        "O16_to_He4_C12_derived",  // 88,
        "Ne20_to_He4_O16_derived",  // 89,
        "Mg24_to_p_Na23_derived",  // 90,
        "Mg24_to_He4_Ne20_derived",  // 91,
        "Si28_to_p_Al27_derived",  // 92,
        "Si28_to_He4_Mg24_derived",  // 93,
        "S32_to_p_P31_derived",  // 94,
        "S32_to_He4_Si28_derived",  // 95,
        "Fe52_to_p_nse_Mn51_derived",  // 96,
        "Fe52_to_He4_Cr48_derived",  // 97,
        "Co55_to_He4_Mn51_derived",  // 98,
        "Ni56_to_p_nse_Co55_derived",  // 99,
        "Ni56_to_He4_Fe52_derived",  // 100,
        "C12_to_3He4_derived",  // 101,
        "O16_p_to_He4_N13_derived",  // 102,
        "Ne20_He4_to_p_Na23_derived",  // 103,
        "Mg24_He4_to_p_Al27_derived",  // 104,
        "Si28_He4_to_p_P31_derived",  // 105,
        "Mn51_p_nse_to_He4_Cr48_derived",  // 106,
        "Co55_p_nse_to_He4_Fe52_derived",  // 107,
        "Co55_to_p_nse_Fe54_derived",  // 108,
        "Co56_to_n_Co55_derived",  // 109,
        "Co57_to_n_Co56_derived",  // 110,
        "Co57_to_p_nse_Fe56_derived",  // 111,
        "Ni58_to_p_nse_Co57_derived",  // 112,
        "Ni58_to_He4_Fe54_derived",  // 113,
        "Fe54_p_nse_to_He4_Mn51_derived",  // 114,
        "Fe54_He4_to_p_nse_Co57_derived",  // 115,
        "Fe56_p_nse_to_n_Co56_derived",  // 116,
        "Co56_p_nse_to_n_Ni56_derived",  // 117,
        "Ni58_p_nse_to_He4_Co55_derived",  // 118,
        "S32_He4_to_p_Cl35_derived",  // 119,
        "Ar36_to_He4_S32_derived",  // 120,
        "Ar36_to_p_Cl35_derived",  // 121,
        "Ar36_He4_to_p_K39_derived",  // 122,
        "Ca40_to_He4_Ar36_derived",  // 123,
        "Ca40_to_p_K39_derived",  // 124,
        "Ca40_He4_to_p_Sc43_derived",  // 125,
        "Ti44_to_He4_Ca40_derived",  // 126,
        "Ti44_to_p_Sc43_derived",  // 127,
        "V47_p_to_He4_Ti44_derived",  // 128,
        "Cr48_to_He4_Ti44_derived",  // 129,
        "Cr48_to_p_V47_derived",  // 130,
        "Fe53_to_n_Fe52_derived",  // 131,
        "Fe54_to_n_Fe53_derived",  // 132,
        "Fe55_to_n_Fe54_derived",  // 133,
        "Fe56_to_n_Fe55_derived",  // 134,
        "Ni57_to_n_Ni56_derived",  // 135,
        "Ni58_to_n_Ni57_derived"  // 136,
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
    constexpr int He4_index = 4;
    constexpr int NumNSERatePairs = 24;

    MICROPHYSICS_NETWORK_CONSTANT amrex::Array2D<short, 1, NumNSERatePairs, 1, 10, amrex::Order::C> rate_pair_data {
        H1, C12, -1, N13, -1, -1, C12, N13, k_C12_p_to_N13_reaclib, k_N13_to_p_C12_derived,
        He4, C12, -1, O16, -1, -1, C12, O16, k_C12_He4_to_O16_reaclib, k_O16_to_He4_C12_derived,
        He4, O16, -1, Ne20, -1, -1, O16, Ne20, k_O16_He4_to_Ne20_reaclib, k_Ne20_to_He4_O16_derived,
        He4, Ne20, -1, Mg24, -1, -1, Ne20, Mg24, k_Ne20_He4_to_Mg24_reaclib, k_Mg24_to_He4_Ne20_derived,
        H1, Na23, -1, Mg24, -1, -1, Na23, Mg24, k_Na23_p_to_Mg24_reaclib, k_Mg24_to_p_Na23_derived,
        He4, Mg24, -1, Si28, -1, -1, Mg24, Si28, k_Mg24_He4_to_Si28_reaclib, k_Si28_to_He4_Mg24_derived,
        H1, Al27, -1, Si28, -1, -1, Al27, Si28, k_Al27_p_to_Si28_reaclib, k_Si28_to_p_Al27_derived,
        He4, Si28, -1, S32, -1, -1, Si28, S32, k_Si28_He4_to_S32_reaclib, k_S32_to_He4_Si28_derived,
        H1, P31, -1, S32, -1, -1, P31, S32, k_P31_p_to_S32_reaclib, k_S32_to_p_P31_derived,
        He4, Cr48, -1, Fe52, -1, -1, Cr48, Fe52, k_Cr48_He4_to_Fe52_reaclib, k_Fe52_to_He4_Cr48_derived,
        He4, Mn51, -1, Co55, -1, -1, Mn51, Co55, k_Mn51_He4_to_Co55_reaclib, k_Co55_to_He4_Mn51_derived,
        He4, Fe52, -1, Ni56, -1, -1, Fe52, Ni56, k_Fe52_He4_to_Ni56_reaclib, k_Ni56_to_He4_Fe52_derived,
        He4, N13, -1, H1, O16, -1, N13, O16, k_N13_He4_to_p_O16_reaclib, k_O16_p_to_He4_N13_derived,
        H1, Na23, -1, He4, Ne20, -1, Na23, Ne20, k_Na23_p_to_He4_Ne20_reaclib, k_Ne20_He4_to_p_Na23_derived,
        H1, Al27, -1, He4, Mg24, -1, Al27, Mg24, k_Al27_p_to_He4_Mg24_reaclib, k_Mg24_He4_to_p_Al27_derived,
        H1, P31, -1, He4, Si28, -1, P31, Si28, k_P31_p_to_He4_Si28_reaclib, k_Si28_He4_to_p_P31_derived,
        He4, He4, He4, C12, -1, -1, C12, -1, k_He4_He4_He4_to_C12_reaclib, k_C12_to_3He4_derived,
        He4, Fe54, -1, Ni58, -1, -1, Fe54, Ni58, k_Fe54_He4_to_Ni58_reaclib, k_Ni58_to_He4_Fe54_derived,
        N, Co55, -1, Co56, -1, -1, Co55, Co56, k_Co55_n_to_Co56_reaclib, k_Co56_to_n_Co55_derived,
        N, Co56, -1, Co57, -1, -1, Co56, Co57, k_Co56_n_to_Co57_reaclib, k_Co57_to_n_Co56_derived,
        S32, He4, -1, Ar36, -1, -1, S32, Ar36, k_S32_He4_to_Ar36_approx, k_Ar36_to_S32_He4_approx,
        Ar36, He4, -1, Ca40, -1, -1, Ar36, Ca40, k_Ar36_He4_to_Ca40_approx, k_Ca40_to_Ar36_He4_approx,
        Ca40, He4, -1, Ti44, -1, -1, Ca40, Ti44, k_Ca40_He4_to_Ti44_approx, k_Ti44_to_Ca40_He4_approx,
        Ti44, He4, -1, Cr48, -1, -1, Ti44, Cr48, k_Ti44_He4_to_Cr48_approx, k_Cr48_to_Ti44_He4_approx
    };
}
#endif

#endif
