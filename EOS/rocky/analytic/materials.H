#ifndef ROCKY_MATERIALS_H
#define ROCKY_MATERIALS_H

#include "rocky_types.H"
#include <span>

namespace rocky
{

using amrex::Real;

// Reference convention throughout the material fits. Temperature is in eV
// internally. All specific energies are in erg/g and densities in g/cm^3.
inline constexpr Real erg_per_ev = 1.60207e-12;
// ANEOS2 converted the deck temperatures with TCONV, including
// the reference, melt and Debye temperatures. Preserve that scale
// for the fitted model. The separate regression driver used 11604.5.
inline constexpr Real kelvin_per_ev = 11605.64;
inline constexpr Real driver_kelvin_per_ev = 11604.5;

struct species_t {
    Real number_fraction;
    std::span<const Real> ionization;
};

struct saturation_t {
    Real T, condensed, vapor;
};

struct material_t {
    std::span<const species_t> species;
    std::span<const saturation_t> saturation;

    // Atomic inventory and cold reference state.
    Real atoms_per_gram;
    Real mean_Z;
    Real rho_ref;
    Real rho_cold;
    Real cohesive_energy;

    // Expansion below rho_cold and screened compression above it.
    Real tension_scale;
    Real repulsive_power;
    Real attractive_power;
    bool power_law;
    Real compression_scale;
    Real screening;
    Real compression_0;
    Real compression_1;
    Real compression_2;
    Real energy_origin;

    // Debye temperature, Gruneisen law and molecular partition function.
    Real thermal_scale;
    Real debye_scale;
    Real gamma_ref;
    Real gamma_quadratic;
    Real gamma_linear;
    Real gamma_offset;
    Real gamma_limit;
    Real debye_ref;
    Real heat_factor;
    Real dissociation;
    Real bond_energy;
    Real vibration_energy;

    // Reference melting fit and the original solver's search bounds.
    Real triple_T;
    Real melt_sqrt;
    Real melt_low;
    Real melt_high;
    Real solid_ref;
    Real liquid_ref;
    Real melt_min_rho;
    Real melt_max_T;
    Real melt_min_T;
    Real liquid_slope;
    Real solid_slope;
    Real solid_limit_T;
    Real dilute_limit;

    // Density interval for the equilibrium vapor continuation (g/cm^3).
    Real gas_density;
    Real fit_density;
};

namespace data
{

// Successive ionization potentials from ANDATA, indexed by charge.
inline constexpr Real oxygen[] = {
    13.614, 35.108, 54.886, 77.394, 113.87, 138.08, 739.11, 871.12,
};
inline constexpr Real magnesium[] = {
    7.644, 15.031, 80.12, 109.29, 141.23, 186.49, 224.9, 265.96, 327.9, 367.36, 1761.2, 1959.0,
};
inline constexpr Real silicon[] = {
    8.149,  16.34,  33.46, 45.13, 166.73, 205.11, 246.41,
    303.07, 350.96, 401.3, 476.0, 523.2,  2436.0, 2666.0,
};
inline constexpr Real iron[] = {
    7.87,  16.18, 30.643, 57.0,   79.0,   103.0,  130.0,  151.0,  235.0,  262.0,  290.0,  330.0,  355.0,
    390.0, 457.0, 489.0,  1266.0, 1354.0, 1450.0, 1583.0, 1687.0, 1837.0, 1938.0, 2029.0, 8599.0, 9281.0,
};

inline constexpr species_t mantle[] = {{0.571, oxygen}, {0.286, magnesium}, {0.143, silicon}};
inline constexpr species_t core[] = {{0.85, iron}, {0.15, silicon}};

} // namespace data
} // namespace rocky
#endif
