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

        if constexpr (spec == H1) {
            return 0.0_rt;
        }
        else if constexpr (spec == He4) {
            return 28.295662457999697_rt;
        }
        else if constexpr (spec == C12) {
            return 92.16173498399803_rt;
        }
        else if constexpr (spec == C13) {
            return 97.10804378399916_rt;
        }
        else if constexpr (spec == N13) {
            return 94.10522604799917_rt;
        }
        else if constexpr (spec == N14) {
            return 104.65860734799753_rt;
        }
        else if constexpr (spec == N15) {
            return 115.49190414799887_rt;
        }
        else if constexpr (spec == O14) {
            return 98.73189611199996_rt;
        }
        else if constexpr (spec == O15) {
            return 111.95539521199862_rt;
        }
        else if constexpr (spec == O16) {
            return 127.6193154119992_rt;
        }
        else if constexpr (spec == O17) {
            return 131.76239561199873_rt;
        }
        else if constexpr (spec == O18) {
            return 139.8077658120019_rt;
        }
        else if constexpr (spec == F17) {
            return 128.21958437599824_rt;
        }
        else if constexpr (spec == F18) {
            return 137.36950247599816_rt;
        }
        else if constexpr (spec == F19) {
            return 147.80136567599766_rt;
        }
        else if constexpr (spec == Ne18) {
            return 132.14265544000227_rt;
        }
        else if constexpr (spec == Ne19) {
            return 143.7795235400008_rt;
        }
        else if constexpr (spec == Ne20) {
            return 160.64482384000075_rt;
        }
        else if constexpr (spec == Ne21) {
            return 167.40598973999658_rt;
        }
        else if constexpr (spec == Na22) {
            return 174.14457080400098_rt;
        }
        else if constexpr (spec == Na23) {
            return 186.56435240400242_rt;
        }
        else if constexpr (spec == Mg22) {
            return 168.58082376800303_rt;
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
        else if constexpr (spec == Fe52) {
            return 447.6996182639923_rt;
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

        if constexpr (spec == H1) {
            return 1.6735328377636005e-24_rt;
        }
        else if constexpr (spec == He4) {
            return 6.646479071584587e-24_rt;
        }
        else if constexpr (spec == C12) {
            return 1.99264687992e-23_rt;
        }
        else if constexpr (spec == C13) {
            return 2.1592578700883826e-23_rt;
        }
        else if constexpr (spec == N13) {
            return 2.1596537049448796e-23_rt;
        }
        else if constexpr (spec == N14) {
            return 2.3252651436495096e-23_rt;
        }
        else if constexpr (spec == N15) {
            return 2.490826682883827e-23_rt;
        }
        else if constexpr (spec == O14) {
            return 2.3261822098665393e-23_rt;
        }
        else if constexpr (spec == O15) {
            return 2.4913176568383383e-23_rt;
        }
        else if constexpr (spec == O16) {
            return 2.6560180592333686e-23_rt;
        }
        else if constexpr (spec == O17) {
            return 2.822772237905709e-23_rt;
        }
        else if constexpr (spec == O18) {
            return 2.9888307701990364e-23_rt;
        }
        else if constexpr (spec == F17) {
            return 2.8232643353472436e-23_rt;
        }
        else if constexpr (spec == F18) {
            return 2.989125964092377e-23_rt;
        }
        else if constexpr (spec == F19) {
            return 3.1547590653659727e-23_rt;
        }
        else if constexpr (spec == Ne18) {
            return 2.9899182681834417e-23_rt;
        }
        else if constexpr (spec == Ne19) {
            return 3.155336557821978e-23_rt;
        }
        else if constexpr (spec == Ne20) {
            return 3.3198227947612416e-23_rt;
        }
        else if constexpr (spec == Ne21) {
            return 3.4861102572650884e-23_rt;
        }
        else if constexpr (spec == Na22) {
            return 3.652262279854593e-23_rt;
        }
        else if constexpr (spec == Na23) {
            return 3.817541002484691e-23_rt;
        }
        else if constexpr (spec == Mg22) {
            return 3.653114641825797e-23_rt;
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
        else if constexpr (spec == Fe52) {
            return 8.626187166893794e-23_rt;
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
        k_N13_to_C13_beta_pos_reaclib = 1,
        k_O14_to_N14_beta_pos_reaclib = 2,
        k_O15_to_N15_beta_pos_reaclib = 3,
        k_C12_p_to_N13_reaclib = 4,
        k_C12_He4_to_O16_reaclib = 5,
        k_C13_p_to_N14_reaclib = 6,
        k_N13_p_to_O14_reaclib = 7,
        k_N14_p_to_O15_reaclib = 8,
        k_N14_He4_to_F18_reaclib = 9,
        k_N15_p_to_O16_reaclib = 10,
        k_N15_He4_to_F19_reaclib = 11,
        k_O14_He4_to_Ne18_reaclib = 12,
        k_O15_He4_to_Ne19_reaclib = 13,
        k_O16_p_to_F17_reaclib = 14,
        k_O16_He4_to_Ne20_reaclib = 15,
        k_O17_p_to_F18_reaclib = 16,
        k_O17_He4_to_Ne21_reaclib = 17,
        k_O18_p_to_F19_reaclib = 18,
        k_F17_p_to_Ne18_reaclib = 19,
        k_F18_p_to_Ne19_reaclib = 20,
        k_F18_He4_to_Na22_reaclib = 21,
        k_F19_p_to_Ne20_reaclib = 22,
        k_F19_He4_to_Na23_reaclib = 23,
        k_Ne18_He4_to_Mg22_reaclib = 24,
        k_Ne20_He4_to_Mg24_reaclib = 25,
        k_Ne21_p_to_Na22_reaclib = 26,
        k_Na23_p_to_Mg24_reaclib = 27,
        k_Mg24_He4_to_Si28_reaclib = 28,
        k_Al27_p_to_Si28_reaclib = 29,
        k_Si28_He4_to_S32_reaclib = 30,
        k_P31_p_to_S32_reaclib = 31,
        k_C12_C12_to_p_Na23_reaclib = 32,
        k_C12_C12_to_He4_Ne20_reaclib = 33,
        k_N13_He4_to_p_O16_reaclib = 34,
        k_N15_p_to_He4_C12_reaclib = 35,
        k_O14_He4_to_p_F17_reaclib = 36,
        k_O16_C12_to_p_Al27_reaclib = 37,
        k_O16_C12_to_He4_Mg24_reaclib = 38,
        k_O16_O16_to_p_P31_reaclib = 39,
        k_O16_O16_to_He4_Si28_reaclib = 40,
        k_O17_p_to_He4_N14_reaclib = 41,
        k_O18_p_to_He4_N15_reaclib = 42,
        k_F18_p_to_He4_O15_reaclib = 43,
        k_F18_He4_to_p_Ne21_reaclib = 44,
        k_F19_p_to_He4_O16_reaclib = 45,
        k_Ne19_He4_to_p_Na22_reaclib = 46,
        k_Ne20_p_to_He4_F17_reaclib = 47,
        k_Na23_p_to_He4_Ne20_reaclib = 48,
        k_Al27_p_to_He4_Mg24_reaclib = 49,
        k_P31_p_to_He4_Si28_reaclib = 50,
        k_He4_He4_He4_to_C12_reaclib = 51,
        k_C12_C12_to_n_Mg23_reaclib = 52,
        k_O16_O16_to_n_S31_reaclib = 53,
        k_O16_C12_to_n_Si27_reaclib = 54,
        k_S32_He4_to_Ar36_reaclib = 55,
        k_Cl35_p_to_He4_S32_reaclib = 56,
        k_Cl35_p_to_Ar36_reaclib = 57,
        k_Ar36_He4_to_Ca40_reaclib = 58,
        k_K39_p_to_He4_Ar36_reaclib = 59,
        k_K39_p_to_Ca40_reaclib = 60,
        k_Ca40_He4_to_Ti44_reaclib = 61,
        k_Sc43_p_to_He4_Ca40_reaclib = 62,
        k_Sc43_p_to_Ti44_reaclib = 63,
        k_Ti44_He4_to_p_V47_reaclib = 64,
        k_Ti44_He4_to_Cr48_reaclib = 65,
        k_V47_p_to_Cr48_reaclib = 66,
        k_Cr48_He4_to_p_Mn51_reaclib = 67,
        k_Cr48_He4_to_Fe52_reaclib = 68,
        k_Mn51_p_to_Fe52_reaclib = 69,
        k_Fe52_He4_to_p_Co55_reaclib = 70,
        k_Fe52_He4_to_Ni56_reaclib = 71,
        k_Co55_p_to_Ni56_reaclib = 72,
        k_F17_to_O17_electron_capture_weaktab = 73,
        k_O17_to_F17_beta_neg_weaktab = 74,
        k_F18_to_Ne18_beta_neg_weaktab = 75,
        k_F18_to_O18_electron_capture_weaktab = 76,
        k_Ne18_to_F18_electron_capture_weaktab = 77,
        k_O18_to_F18_beta_neg_weaktab = 78,
        k_F19_to_Ne19_beta_neg_weaktab = 79,
        k_Ne19_to_F19_electron_capture_weaktab = 80,
        k_Mg22_to_Na22_electron_capture_weaktab = 81,
        k_Na22_to_Mg22_beta_neg_weaktab = 82,
        k_S32_He4_to_Ar36_approx = 83,
        k_Ar36_to_S32_He4_approx = 84,
        k_Ar36_He4_to_Ca40_approx = 85,
        k_Ca40_to_Ar36_He4_approx = 86,
        k_Ca40_He4_to_Ti44_approx = 87,
        k_Ti44_to_Ca40_He4_approx = 88,
        k_Ti44_He4_to_Cr48_approx = 89,
        k_Cr48_to_Ti44_He4_approx = 90,
        k_Cr48_He4_to_Fe52_approx = 91,
        k_Fe52_to_Cr48_He4_approx = 92,
        k_Fe52_He4_to_Ni56_approx = 93,
        k_Ni56_to_Fe52_He4_approx = 94,
        k_C12_C12_to_Mg24_modified = 95,
        k_O16_O16_to_S32_modified = 96,
        k_O16_C12_to_Si28_modified = 97,
        k_N13_to_p_C12_derived = 98,
        k_N14_to_p_C13_derived = 99,
        k_O14_to_p_N13_derived = 100,
        k_O15_to_p_N14_derived = 101,
        k_O16_to_p_N15_derived = 102,
        k_O16_to_He4_C12_derived = 103,
        k_F17_to_p_O16_derived = 104,
        k_F18_to_p_O17_derived = 105,
        k_F18_to_He4_N14_derived = 106,
        k_F19_to_p_O18_derived = 107,
        k_F19_to_He4_N15_derived = 108,
        k_Ne18_to_p_F17_derived = 109,
        k_Ne18_to_He4_O14_derived = 110,
        k_Ne19_to_p_F18_derived = 111,
        k_Ne19_to_He4_O15_derived = 112,
        k_Ne20_to_p_F19_derived = 113,
        k_Ne20_to_He4_O16_derived = 114,
        k_Ne21_to_He4_O17_derived = 115,
        k_Na22_to_p_Ne21_derived = 116,
        k_Na22_to_He4_F18_derived = 117,
        k_Na23_to_He4_F19_derived = 118,
        k_Mg22_to_He4_Ne18_derived = 119,
        k_Mg24_to_p_Na23_derived = 120,
        k_Mg24_to_He4_Ne20_derived = 121,
        k_Si28_to_p_Al27_derived = 122,
        k_Si28_to_He4_Mg24_derived = 123,
        k_S32_to_p_P31_derived = 124,
        k_S32_to_He4_Si28_derived = 125,
        k_C12_to_3He4_derived = 126,
        k_C12_He4_to_p_N15_derived = 127,
        k_N14_He4_to_p_O17_derived = 128,
        k_N15_He4_to_p_O18_derived = 129,
        k_O15_He4_to_p_F18_derived = 130,
        k_O16_p_to_He4_N13_derived = 131,
        k_O16_He4_to_p_F19_derived = 132,
        k_F17_p_to_He4_O14_derived = 133,
        k_F17_He4_to_p_Ne20_derived = 134,
        k_Ne20_He4_to_p_Na23_derived = 135,
        k_Ne21_p_to_He4_F18_derived = 136,
        k_Na22_p_to_He4_Ne19_derived = 137,
        k_Mg24_He4_to_p_Al27_derived = 138,
        k_Si28_He4_to_p_P31_derived = 139,
        k_S32_He4_to_p_Cl35_derived = 140,
        k_Ar36_to_He4_S32_derived = 141,
        k_Ar36_to_p_Cl35_derived = 142,
        k_Ar36_He4_to_p_K39_derived = 143,
        k_Ca40_to_He4_Ar36_derived = 144,
        k_Ca40_to_p_K39_derived = 145,
        k_Ca40_He4_to_p_Sc43_derived = 146,
        k_Ti44_to_He4_Ca40_derived = 147,
        k_Ti44_to_p_Sc43_derived = 148,
        k_V47_p_to_He4_Ti44_derived = 149,
        k_Cr48_to_He4_Ti44_derived = 150,
        k_Cr48_to_p_V47_derived = 151,
        k_Mn51_p_to_He4_Cr48_derived = 152,
        k_Fe52_to_He4_Cr48_derived = 153,
        k_Fe52_to_p_Mn51_derived = 154,
        k_Co55_p_to_He4_Fe52_derived = 155,
        k_Ni56_to_He4_Fe52_derived = 156,
        k_Ni56_to_p_Co55_derived = 157,
        NumRates = k_Ni56_to_p_Co55_derived
    };

    enum ScreenPairs :
    std::uint8_t
    {
        k_He4_Ne18 = 1,
        k_p_F18 = 2,
        k_p_C12 = 3,
        k_He4_O16 = 4,
        k_He4_F17 = 5,
        k_He4_N14 = 6,
        k_p_K39 = 7,
        k_He4_Ne19 = 8,
        k_p_F19 = 9,
        k_p_C13 = 10,
        k_He4_Ca40 = 11,
        k_He4_Ar36 = 12,
        k_p_Sc43 = 13,
        k_p_Na22 = 14,
        k_He4_F18 = 15,
        k_He4_C12 = 16,
        k_p_O17 = 17,
        k_He4_Ti44 = 18,
        k_p_N15 = 19,
        k_p_Ne20 = 20,
        k_He4_F19 = 21,
        k_He4_Mg24 = 22,
        k_C12_O16 = 23,
        k_p_O18 = 24,
        k_p_V47 = 25,
        k_p_Ne21 = 26,
        k_He4_Cr48 = 27,
        k_He4_O17 = 28,
        k_C12_C12 = 29,
        k_p_Co55 = 30,
        k_He4_N15 = 31,
        k_He4_Ne20 = 32,
        k_p_Al27 = 33,
        k_p_Mn51 = 34,
        k_p_Na23 = 35,
        k_He4_Fe52 = 36,
        k_He4_S32 = 37,
        k_p_N13 = 38,
        k_He4_O14 = 39,
        k_p_P31 = 40,
        k_He4_He4 = 41,
        k_He4_Be8 = 42,
        k_p_O16 = 43,
        k_p_N14 = 44,
        k_He4_Si28 = 45,
        k_p_Cl35 = 46,
        k_p_F17 = 47,
        k_O16_O16 = 48,
        k_He4_O15 = 49,
        k_He4_N13 = 50,
        NumScreenPairs = k_He4_N13
    };

    // rate names -- note: the rates are 1-based, not zero-based, so we pad
    // this vector with rate_names[0] = "" so the indices line up with the
    // NetworkRates enum

    static const std::vector<std::string> rate_names = {
        "",   // 0
        "N13_to_C13_beta_pos_reaclib",  // 1,
        "O14_to_N14_beta_pos_reaclib",  // 2,
        "O15_to_N15_beta_pos_reaclib",  // 3,
        "C12_p_to_N13_reaclib",  // 4,
        "C12_He4_to_O16_reaclib",  // 5,
        "C13_p_to_N14_reaclib",  // 6,
        "N13_p_to_O14_reaclib",  // 7,
        "N14_p_to_O15_reaclib",  // 8,
        "N14_He4_to_F18_reaclib",  // 9,
        "N15_p_to_O16_reaclib",  // 10,
        "N15_He4_to_F19_reaclib",  // 11,
        "O14_He4_to_Ne18_reaclib",  // 12,
        "O15_He4_to_Ne19_reaclib",  // 13,
        "O16_p_to_F17_reaclib",  // 14,
        "O16_He4_to_Ne20_reaclib",  // 15,
        "O17_p_to_F18_reaclib",  // 16,
        "O17_He4_to_Ne21_reaclib",  // 17,
        "O18_p_to_F19_reaclib",  // 18,
        "F17_p_to_Ne18_reaclib",  // 19,
        "F18_p_to_Ne19_reaclib",  // 20,
        "F18_He4_to_Na22_reaclib",  // 21,
        "F19_p_to_Ne20_reaclib",  // 22,
        "F19_He4_to_Na23_reaclib",  // 23,
        "Ne18_He4_to_Mg22_reaclib",  // 24,
        "Ne20_He4_to_Mg24_reaclib",  // 25,
        "Ne21_p_to_Na22_reaclib",  // 26,
        "Na23_p_to_Mg24_reaclib",  // 27,
        "Mg24_He4_to_Si28_reaclib",  // 28,
        "Al27_p_to_Si28_reaclib",  // 29,
        "Si28_He4_to_S32_reaclib",  // 30,
        "P31_p_to_S32_reaclib",  // 31,
        "C12_C12_to_p_Na23_reaclib",  // 32,
        "C12_C12_to_He4_Ne20_reaclib",  // 33,
        "N13_He4_to_p_O16_reaclib",  // 34,
        "N15_p_to_He4_C12_reaclib",  // 35,
        "O14_He4_to_p_F17_reaclib",  // 36,
        "O16_C12_to_p_Al27_reaclib",  // 37,
        "O16_C12_to_He4_Mg24_reaclib",  // 38,
        "O16_O16_to_p_P31_reaclib",  // 39,
        "O16_O16_to_He4_Si28_reaclib",  // 40,
        "O17_p_to_He4_N14_reaclib",  // 41,
        "O18_p_to_He4_N15_reaclib",  // 42,
        "F18_p_to_He4_O15_reaclib",  // 43,
        "F18_He4_to_p_Ne21_reaclib",  // 44,
        "F19_p_to_He4_O16_reaclib",  // 45,
        "Ne19_He4_to_p_Na22_reaclib",  // 46,
        "Ne20_p_to_He4_F17_reaclib",  // 47,
        "Na23_p_to_He4_Ne20_reaclib",  // 48,
        "Al27_p_to_He4_Mg24_reaclib",  // 49,
        "P31_p_to_He4_Si28_reaclib",  // 50,
        "He4_He4_He4_to_C12_reaclib",  // 51,
        "C12_C12_to_n_Mg23_reaclib",  // 52,
        "O16_O16_to_n_S31_reaclib",  // 53,
        "O16_C12_to_n_Si27_reaclib",  // 54,
        "S32_He4_to_Ar36_reaclib",  // 55,
        "Cl35_p_to_He4_S32_reaclib",  // 56,
        "Cl35_p_to_Ar36_reaclib",  // 57,
        "Ar36_He4_to_Ca40_reaclib",  // 58,
        "K39_p_to_He4_Ar36_reaclib",  // 59,
        "K39_p_to_Ca40_reaclib",  // 60,
        "Ca40_He4_to_Ti44_reaclib",  // 61,
        "Sc43_p_to_He4_Ca40_reaclib",  // 62,
        "Sc43_p_to_Ti44_reaclib",  // 63,
        "Ti44_He4_to_p_V47_reaclib",  // 64,
        "Ti44_He4_to_Cr48_reaclib",  // 65,
        "V47_p_to_Cr48_reaclib",  // 66,
        "Cr48_He4_to_p_Mn51_reaclib",  // 67,
        "Cr48_He4_to_Fe52_reaclib",  // 68,
        "Mn51_p_to_Fe52_reaclib",  // 69,
        "Fe52_He4_to_p_Co55_reaclib",  // 70,
        "Fe52_He4_to_Ni56_reaclib",  // 71,
        "Co55_p_to_Ni56_reaclib",  // 72,
        "F17_to_O17_electron_capture_weaktab",  // 73,
        "O17_to_F17_beta_neg_weaktab",  // 74,
        "F18_to_Ne18_beta_neg_weaktab",  // 75,
        "F18_to_O18_electron_capture_weaktab",  // 76,
        "Ne18_to_F18_electron_capture_weaktab",  // 77,
        "O18_to_F18_beta_neg_weaktab",  // 78,
        "F19_to_Ne19_beta_neg_weaktab",  // 79,
        "Ne19_to_F19_electron_capture_weaktab",  // 80,
        "Mg22_to_Na22_electron_capture_weaktab",  // 81,
        "Na22_to_Mg22_beta_neg_weaktab",  // 82,
        "S32_He4_to_Ar36_approx",  // 83,
        "Ar36_to_S32_He4_approx",  // 84,
        "Ar36_He4_to_Ca40_approx",  // 85,
        "Ca40_to_Ar36_He4_approx",  // 86,
        "Ca40_He4_to_Ti44_approx",  // 87,
        "Ti44_to_Ca40_He4_approx",  // 88,
        "Ti44_He4_to_Cr48_approx",  // 89,
        "Cr48_to_Ti44_He4_approx",  // 90,
        "Cr48_He4_to_Fe52_approx",  // 91,
        "Fe52_to_Cr48_He4_approx",  // 92,
        "Fe52_He4_to_Ni56_approx",  // 93,
        "Ni56_to_Fe52_He4_approx",  // 94,
        "C12_C12_to_Mg24_modified",  // 95,
        "O16_O16_to_S32_modified",  // 96,
        "O16_C12_to_Si28_modified",  // 97,
        "N13_to_p_C12_derived",  // 98,
        "N14_to_p_C13_derived",  // 99,
        "O14_to_p_N13_derived",  // 100,
        "O15_to_p_N14_derived",  // 101,
        "O16_to_p_N15_derived",  // 102,
        "O16_to_He4_C12_derived",  // 103,
        "F17_to_p_O16_derived",  // 104,
        "F18_to_p_O17_derived",  // 105,
        "F18_to_He4_N14_derived",  // 106,
        "F19_to_p_O18_derived",  // 107,
        "F19_to_He4_N15_derived",  // 108,
        "Ne18_to_p_F17_derived",  // 109,
        "Ne18_to_He4_O14_derived",  // 110,
        "Ne19_to_p_F18_derived",  // 111,
        "Ne19_to_He4_O15_derived",  // 112,
        "Ne20_to_p_F19_derived",  // 113,
        "Ne20_to_He4_O16_derived",  // 114,
        "Ne21_to_He4_O17_derived",  // 115,
        "Na22_to_p_Ne21_derived",  // 116,
        "Na22_to_He4_F18_derived",  // 117,
        "Na23_to_He4_F19_derived",  // 118,
        "Mg22_to_He4_Ne18_derived",  // 119,
        "Mg24_to_p_Na23_derived",  // 120,
        "Mg24_to_He4_Ne20_derived",  // 121,
        "Si28_to_p_Al27_derived",  // 122,
        "Si28_to_He4_Mg24_derived",  // 123,
        "S32_to_p_P31_derived",  // 124,
        "S32_to_He4_Si28_derived",  // 125,
        "C12_to_3He4_derived",  // 126,
        "C12_He4_to_p_N15_derived",  // 127,
        "N14_He4_to_p_O17_derived",  // 128,
        "N15_He4_to_p_O18_derived",  // 129,
        "O15_He4_to_p_F18_derived",  // 130,
        "O16_p_to_He4_N13_derived",  // 131,
        "O16_He4_to_p_F19_derived",  // 132,
        "F17_p_to_He4_O14_derived",  // 133,
        "F17_He4_to_p_Ne20_derived",  // 134,
        "Ne20_He4_to_p_Na23_derived",  // 135,
        "Ne21_p_to_He4_F18_derived",  // 136,
        "Na22_p_to_He4_Ne19_derived",  // 137,
        "Mg24_He4_to_p_Al27_derived",  // 138,
        "Si28_He4_to_p_P31_derived",  // 139,
        "S32_He4_to_p_Cl35_derived",  // 140,
        "Ar36_to_He4_S32_derived",  // 141,
        "Ar36_to_p_Cl35_derived",  // 142,
        "Ar36_He4_to_p_K39_derived",  // 143,
        "Ca40_to_He4_Ar36_derived",  // 144,
        "Ca40_to_p_K39_derived",  // 145,
        "Ca40_He4_to_p_Sc43_derived",  // 146,
        "Ti44_to_He4_Ca40_derived",  // 147,
        "Ti44_to_p_Sc43_derived",  // 148,
        "V47_p_to_He4_Ti44_derived",  // 149,
        "Cr48_to_He4_Ti44_derived",  // 150,
        "Cr48_to_p_V47_derived",  // 151,
        "Mn51_p_to_He4_Cr48_derived",  // 152,
        "Fe52_to_He4_Cr48_derived",  // 153,
        "Fe52_to_p_Mn51_derived",  // 154,
        "Co55_p_to_He4_Fe52_derived",  // 155,
        "Ni56_to_He4_Fe52_derived",  // 156,
        "Ni56_to_p_Co55_derived"  // 157,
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

    constexpr int H1_index = 1;
    constexpr int N_index = -1;
    constexpr int He4_index = 2;
    constexpr int NumNSERatePairs = 48;

    MICROPHYSICS_NETWORK_CONSTANT amrex::Array2D<short, 1, NumNSERatePairs, 1, 10, amrex::Order::C> rate_pair_data {
        H1, C12, -1, N13, -1, -1, C12, N13, k_C12_p_to_N13_reaclib, k_N13_to_p_C12_derived,
        He4, C12, -1, O16, -1, -1, C12, O16, k_C12_He4_to_O16_reaclib, k_O16_to_He4_C12_derived,
        H1, C13, -1, N14, -1, -1, C13, N14, k_C13_p_to_N14_reaclib, k_N14_to_p_C13_derived,
        H1, N13, -1, O14, -1, -1, N13, O14, k_N13_p_to_O14_reaclib, k_O14_to_p_N13_derived,
        H1, N14, -1, O15, -1, -1, N14, O15, k_N14_p_to_O15_reaclib, k_O15_to_p_N14_derived,
        He4, N14, -1, F18, -1, -1, N14, F18, k_N14_He4_to_F18_reaclib, k_F18_to_He4_N14_derived,
        H1, N15, -1, O16, -1, -1, N15, O16, k_N15_p_to_O16_reaclib, k_O16_to_p_N15_derived,
        He4, N15, -1, F19, -1, -1, N15, F19, k_N15_He4_to_F19_reaclib, k_F19_to_He4_N15_derived,
        He4, O14, -1, Ne18, -1, -1, O14, Ne18, k_O14_He4_to_Ne18_reaclib, k_Ne18_to_He4_O14_derived,
        He4, O15, -1, Ne19, -1, -1, O15, Ne19, k_O15_He4_to_Ne19_reaclib, k_Ne19_to_He4_O15_derived,
        H1, O16, -1, F17, -1, -1, O16, F17, k_O16_p_to_F17_reaclib, k_F17_to_p_O16_derived,
        He4, O16, -1, Ne20, -1, -1, O16, Ne20, k_O16_He4_to_Ne20_reaclib, k_Ne20_to_He4_O16_derived,
        H1, O17, -1, F18, -1, -1, O17, F18, k_O17_p_to_F18_reaclib, k_F18_to_p_O17_derived,
        He4, O17, -1, Ne21, -1, -1, O17, Ne21, k_O17_He4_to_Ne21_reaclib, k_Ne21_to_He4_O17_derived,
        H1, O18, -1, F19, -1, -1, O18, F19, k_O18_p_to_F19_reaclib, k_F19_to_p_O18_derived,
        H1, F17, -1, Ne18, -1, -1, F17, Ne18, k_F17_p_to_Ne18_reaclib, k_Ne18_to_p_F17_derived,
        H1, F18, -1, Ne19, -1, -1, F18, Ne19, k_F18_p_to_Ne19_reaclib, k_Ne19_to_p_F18_derived,
        He4, F18, -1, Na22, -1, -1, F18, Na22, k_F18_He4_to_Na22_reaclib, k_Na22_to_He4_F18_derived,
        H1, F19, -1, Ne20, -1, -1, F19, Ne20, k_F19_p_to_Ne20_reaclib, k_Ne20_to_p_F19_derived,
        He4, F19, -1, Na23, -1, -1, F19, Na23, k_F19_He4_to_Na23_reaclib, k_Na23_to_He4_F19_derived,
        He4, Ne18, -1, Mg22, -1, -1, Ne18, Mg22, k_Ne18_He4_to_Mg22_reaclib, k_Mg22_to_He4_Ne18_derived,
        He4, Ne20, -1, Mg24, -1, -1, Ne20, Mg24, k_Ne20_He4_to_Mg24_reaclib, k_Mg24_to_He4_Ne20_derived,
        H1, Ne21, -1, Na22, -1, -1, Ne21, Na22, k_Ne21_p_to_Na22_reaclib, k_Na22_to_p_Ne21_derived,
        H1, Na23, -1, Mg24, -1, -1, Na23, Mg24, k_Na23_p_to_Mg24_reaclib, k_Mg24_to_p_Na23_derived,
        He4, Mg24, -1, Si28, -1, -1, Mg24, Si28, k_Mg24_He4_to_Si28_reaclib, k_Si28_to_He4_Mg24_derived,
        H1, Al27, -1, Si28, -1, -1, Al27, Si28, k_Al27_p_to_Si28_reaclib, k_Si28_to_p_Al27_derived,
        He4, Si28, -1, S32, -1, -1, Si28, S32, k_Si28_He4_to_S32_reaclib, k_S32_to_He4_Si28_derived,
        H1, P31, -1, S32, -1, -1, P31, S32, k_P31_p_to_S32_reaclib, k_S32_to_p_P31_derived,
        He4, N13, -1, H1, O16, -1, N13, O16, k_N13_He4_to_p_O16_reaclib, k_O16_p_to_He4_N13_derived,
        H1, N15, -1, He4, C12, -1, N15, C12, k_N15_p_to_He4_C12_reaclib, k_C12_He4_to_p_N15_derived,
        He4, O14, -1, H1, F17, -1, O14, F17, k_O14_He4_to_p_F17_reaclib, k_F17_p_to_He4_O14_derived,
        H1, O17, -1, He4, N14, -1, O17, N14, k_O17_p_to_He4_N14_reaclib, k_N14_He4_to_p_O17_derived,
        H1, O18, -1, He4, N15, -1, O18, N15, k_O18_p_to_He4_N15_reaclib, k_N15_He4_to_p_O18_derived,
        H1, F18, -1, He4, O15, -1, F18, O15, k_F18_p_to_He4_O15_reaclib, k_O15_He4_to_p_F18_derived,
        He4, F18, -1, H1, Ne21, -1, F18, Ne21, k_F18_He4_to_p_Ne21_reaclib, k_Ne21_p_to_He4_F18_derived,
        H1, F19, -1, He4, O16, -1, F19, O16, k_F19_p_to_He4_O16_reaclib, k_O16_He4_to_p_F19_derived,
        He4, Ne19, -1, H1, Na22, -1, Ne19, Na22, k_Ne19_He4_to_p_Na22_reaclib, k_Na22_p_to_He4_Ne19_derived,
        H1, Na23, -1, He4, Ne20, -1, Na23, Ne20, k_Na23_p_to_He4_Ne20_reaclib, k_Ne20_He4_to_p_Na23_derived,
        H1, Al27, -1, He4, Mg24, -1, Al27, Mg24, k_Al27_p_to_He4_Mg24_reaclib, k_Mg24_He4_to_p_Al27_derived,
        H1, P31, -1, He4, Si28, -1, P31, Si28, k_P31_p_to_He4_Si28_reaclib, k_Si28_He4_to_p_P31_derived,
        He4, He4, He4, C12, -1, -1, C12, -1, k_He4_He4_He4_to_C12_reaclib, k_C12_to_3He4_derived,
        He4, F17, -1, H1, Ne20, -1, F17, Ne20, k_F17_He4_to_p_Ne20_derived, k_Ne20_p_to_He4_F17_reaclib,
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
