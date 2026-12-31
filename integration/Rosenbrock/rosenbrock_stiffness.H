#ifndef ROSENBROCK_STIFFNESS_H
#define ROSENBROCK_STIFFNESS_H

#include <algorithm>
#include <AMReX_GpuPrint.H>
#include <limits>
#include <extern_parameters.H>
#include <gershgorin.H>
#include <network_properties.H>

namespace rosenbrock {

// Save a summary of the most recent Jacobian before LU overwrites it.
// A timestep cut can trigger underflow before we evaluate another Jacobian.
struct stiffness_t {
    amrex::Real time{};  // elapsed burn time at Jacobian evaluation (s)
    amrex::Real h{};     // timestep attempted with this Jacobian (s)

    // Absolute row sums include all columns of the scaled system.
    // The larger of these two values bounds the spectral radius.
    amrex::Real species_bound{};  // maximum over the species rows (1/s)
    amrex::Real energy_bound{};   // energy row sum (1/s)
    amrex::Real depletion_rate{}; // max(0, -J_ii) over species (1/s)

    // Species indices are 1-based. Zero means no positive maximum was found.
    int largest_row{};      // species attaining species_bound
    int fastest_species{};  // species attaining depletion_rate

    template <int neq, typename MatrixType>
    AMREX_GPU_HOST_DEVICE
    void update (const MatrixType& jacobian, amrex::Real t, amrex::Real dt)
    {
        *this = {};
        time = t;
        h = dt;

        for (int i = 1; i <= neq; ++i) {
            const auto sum = gershgorin_row_sum<neq>(jacobian, i);
            if (!std::isfinite(sum)) {
                species_bound = sum;
                return;
            }
            if (i > NumSpec) {
                energy_bound = sum;
                continue;
            }
            if (sum > species_bound) {
                species_bound = sum;
                largest_row = i;
            }
            if (-jacobian(i, i) > depletion_rate) {
                depletion_rate = -jacobian(i, i);
                fastest_species = i;
            }
        }
    }

    AMREX_GPU_HOST_DEVICE
    void print_on_failure (int n_jac) const
    {
        if (n_jac == 0) {
            AMREX_DEVICE_PRINTF("\nRosenbrock stiffness unavailable: no Jacobian evaluated\n\n");
        } else if (!integrator_rp::stiffness_diagnostics()) {
            print();
        }
    }

    AMREX_GPU_HOST_DEVICE
    void print () const
    {
        if (!std::isfinite(species_bound)) {
            AMREX_DEVICE_PRINTF("\nRosenbrock stiffness:\n"
                                "    t = %.6e  h = %.6e\n"
                                "    non-finite Jacobian row sum\n\n",
                                time, h);
            return;
        }

        const auto bound = std::max(species_bound, energy_bound);
        constexpr auto inf = std::numeric_limits<amrex::Real>::infinity();
        AMREX_DEVICE_PRINTF(
            "\nRosenbrock stiffness:\n"
            "    t                   = %.6e\n"
            "    h                   = %.6e\n"
            "    ρ_bound             = %.6e\n"
            "    τ_bound             = %.6e\n"
            "    |h|*ρ_bound         = %.6e\n"
            "    largest_species_row = %s\n"
            "    species_bound       = %.6e\n"
            "    energy_bound        = %.6e\n"
            "    fastest_depletion   = %s\n"
            "    τ_depletion         = %.6e\n\n",
            time, h, bound, bound > 0 ? amrex::Real(1) / bound : inf, std::abs(h) * bound,
            NetworkProperties::short_spec_name(largest_row), species_bound,
            energy_bound, NetworkProperties::short_spec_name(fastest_species),
            depletion_rate > 0 ? amrex::Real(1) / depletion_rate : inf);
    }
};

}
#endif
