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
        else if constexpr (spec == O16) {
            return 127.6193154119992_rt;
        }
        else if constexpr (spec == O20) {
            return 151.37138571200194_rt;
        }
        else if constexpr (spec == F20) {
            return 154.40270167600102_rt;
        }
        else if constexpr (spec == Ne20) {
            return 160.64482384000075_rt;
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
        else if constexpr (spec == O16) {
            return 2.6560180592333686e-23_rt;
        }
        else if constexpr (spec == O20) {
            return 3.3217548673186867e-23_rt;
        }
        else if constexpr (spec == F20) {
            return 3.321075020137486e-23_rt;
        }
        else if constexpr (spec == Ne20) {
            return 3.3198227947612416e-23_rt;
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
        k_Ne20_to_He4_O16_reaclib = 1,
        k_O16_He4_to_Ne20_reaclib = 2,
        k_Ne20_He4_to_Mg24_reaclib = 3,
        k_Mg24_He4_to_Si28_reaclib = 4,
        k_Al27_p_to_Si28_reaclib = 5,
        k_Al27_He4_to_P31_reaclib = 6,
        k_Si28_He4_to_S32_reaclib = 7,
        k_P31_p_to_S32_reaclib = 8,
        k_O16_O16_to_p_P31_reaclib = 9,
        k_O16_O16_to_He4_Si28_reaclib = 10,
        k_Mg24_He4_to_p_Al27_reaclib = 11,
        k_Al27_p_to_He4_Mg24_reaclib = 12,
        k_Si28_He4_to_p_P31_reaclib = 13,
        k_P31_p_to_He4_Si28_reaclib = 14,
        k_F20_to_Ne20_beta_neg_weaktab = 15,
        k_F20_to_O20_electron_capture_weaktab = 16,
        k_Ne20_to_F20_electron_capture_weaktab = 17,
        k_O20_to_F20_beta_neg_weaktab = 18,
        NumRates = k_O20_to_F20_beta_neg_weaktab
    };

    enum ScreenPairs :
    std::uint8_t
    {
        k_p_P31 = 1,
        k_He4_O16 = 2,
        k_He4_Ne20 = 3,
        k_He4_Al27 = 4,
        k_p_Al27 = 5,
        k_He4_Mg24 = 6,
        k_He4_Si28 = 7,
        k_O16_O16 = 8,
        NumScreenPairs = k_O16_O16
    };

    // rate names -- note: the rates are 1-based, not zero-based, so we pad
    // this vector with rate_names[0] = "" so the indices line up with the
    // NetworkRates enum

    static const std::vector<std::string> rate_names = {
        "",   // 0
        "Ne20_to_He4_O16_reaclib",  // 1,
        "O16_He4_to_Ne20_reaclib",  // 2,
        "Ne20_He4_to_Mg24_reaclib",  // 3,
        "Mg24_He4_to_Si28_reaclib",  // 4,
        "Al27_p_to_Si28_reaclib",  // 5,
        "Al27_He4_to_P31_reaclib",  // 6,
        "Si28_He4_to_S32_reaclib",  // 7,
        "P31_p_to_S32_reaclib",  // 8,
        "O16_O16_to_p_P31_reaclib",  // 9,
        "O16_O16_to_He4_Si28_reaclib",  // 10,
        "Mg24_He4_to_p_Al27_reaclib",  // 11,
        "Al27_p_to_He4_Mg24_reaclib",  // 12,
        "Si28_He4_to_p_P31_reaclib",  // 13,
        "P31_p_to_He4_Si28_reaclib",  // 14,
        "F20_to_Ne20_beta_neg_weaktab",  // 15,
        "F20_to_O20_electron_capture_weaktab",  // 16,
        "Ne20_to_F20_electron_capture_weaktab",  // 17,
        "O20_to_F20_beta_neg_weaktab"  // 18,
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
    constexpr int NumNSERatePairs = 3;

    MICROPHYSICS_NETWORK_CONSTANT amrex::Array2D<std::int8_t, 1, NumNSERatePairs, 1, 10, amrex::Order::C> rate_pair_data {
        He4, O16, -1, Ne20, -1, -1, O16, Ne20, k_O16_He4_to_Ne20_reaclib, k_Ne20_to_He4_O16_reaclib,
        H1, Al27, -1, He4, Mg24, -1, Al27, Mg24, k_Al27_p_to_He4_Mg24_reaclib, k_Mg24_He4_to_p_Al27_reaclib,
        H1, P31, -1, He4, Si28, -1, P31, Si28, k_P31_p_to_He4_Si28_reaclib, k_Si28_He4_to_p_P31_reaclib
    };
}
#endif

#endif
