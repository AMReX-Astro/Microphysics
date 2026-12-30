#ifndef MICROPHYSICS_GAMMA_LAW_MODEL_H
#define MICROPHYSICS_GAMMA_LAW_MODEL_H

#include <free_energy_autodiff.H>
#include <fundamental_constants.H>
#include <numbers>

namespace gamma_law {

struct ideal_gas {
    amrex::Real R;
    amrex::Real cv_over_R;
    amrex::Real entropy_offset;

    // Set s at T_ref to the monatomic Sackur-Tetrode value at the
    // same density. Take logs in CGS before multiplying small constants.
    AMREX_GPU_HOST_DEVICE
    ideal_gas (amrex::Real mass, amrex::Real gamma, amrex::Real T_ref)
        : R(C::k_B / mass), cv_over_R(1.0_rt / (gamma - 1.0_rt))
    {
        const auto log_mass = std::log(mass);
        entropy_offset = 2.5_rt + log_mass +
            1.5_rt * (log_mass + std::log(C::k_B) -
                      std::log(2.0_rt * std::numbers::pi_v<amrex::Real>) - 2.0_rt * std::log(C::hbar)) +
            (1.5_rt - cv_over_R) * std::log(T_ref);
    }

    template <typename Number>
    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    Number specific_free_energy (const Number& rho, const Number& T) const
    {
        return T * (R * (cv_over_R - entropy_offset + admath::log(rho) - cv_over_R * admath::log(T)));
    }
};

} // namespace gamma_law
#endif
