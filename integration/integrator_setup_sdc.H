#ifndef INTEGRATOR_SETUP_SDC_H
#define INTEGRATOR_SETUP_SDC_H

#include <AMReX_REAL.H>
#include <AMReX_ANSIEscCode.H>
#include <AMReX_GpuPrint.H>

#include <iomanip>

#include <network.H>
#include <burn_type.H>
#include <eos_type.H>
#include <eos.H>
#include <integrator_data.H>

#include <extern_parameters.H>

#include <AMReX_GpuAtomic.H>

#if defined(ALLOW_GPU_PRINTF) && (defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP))
inline AMREX_GPU_DEVICE int failure_printing = 0;
#endif

struct state_backup_t {
    amrex::Real T_in{};
    amrex::Real rhoe_in{};
#if !defined(AMREX_USE_GPU) || defined(ALLOW_GPU_PRINTF)
    amrex::Real xn_in[NumSpec]{};
#ifdef AUX_THERMO
    amrex::Real aux_in[NumAux]{};
#endif
#endif
};

template <typename BurnT, typename IntegratorT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
IntegratorT integrator_setup (BurnT& state, amrex::Real dt, bool is_retry)
{

    IntegratorT int_state{};

    // Start off by assuming a successful burn.

    state.success = true;

    // Initialize the integration time.

    int_state.t = 0.0_rt;
    int_state.tout = dt;


    // set the Jacobian type
    if (is_retry && integrator_rp::retry_swap_jacobian()) {
        int_state.jacobian_type = (integrator_rp::jacobian() == 1) ? 2 : 1;
    } else {
        int_state.jacobian_type = integrator_rp::jacobian();
    }

    // Fill in the initial integration state.

    burn_to_int(state, int_state);

    // Set the tolerances.

    amrex::Real sdc_min_density =
        amrex::min(state.rho,
                   state.rho_orig + state.ydot_a[SRHO] * dt);

    if (!is_retry) {

        int_state.atol_enuc = sdc_min_density * integrator_rp::atol_enuc();
        int_state.rtol_enuc = integrator_rp::rtol_enuc();

        // Note: we define the input atol for species to refer only to the
        // mass fraction part, and we multiply by a representative density
        // so that atol becomes an absolutely tolerance on (rho X)

        int_state.atol_spec = sdc_min_density * integrator_rp::atol_spec();
        int_state.rtol_spec = integrator_rp::rtol_spec();

    } else {

        int_state.atol_enuc = integrator_rp::retry_atol_enuc() > 0 ?
            sdc_min_density * integrator_rp::retry_atol_enuc() :
            sdc_min_density * integrator_rp::atol_enuc();

        int_state.rtol_enuc = integrator_rp::retry_rtol_enuc() > 0 ?
            integrator_rp::retry_rtol_enuc() : integrator_rp::rtol_enuc();

        // Note: we define the input atol for species to refer only to the
        // mass fraction part, and we multiply by a representative density
        // so that atol becomes an absolutely tolerance on (rho X)

        int_state.atol_spec = integrator_rp::retry_atol_spec() > 0 ?
            sdc_min_density * integrator_rp::retry_atol_spec() :
            sdc_min_density * integrator_rp::atol_spec();

        int_state.rtol_spec = integrator_rp::retry_rtol_spec() > 0 ?
            integrator_rp::retry_rtol_spec() : integrator_rp::rtol_spec();

    }

    if (integrator_rp::scale_system()) {
        // the absolute tol for energy needs to reflect the scaled
        // energy the integrator sees
        int_state.atol_enuc /= state.e_scale;
    }

    return int_state;
}

///
/// Save the initial composition and thermodynamic state for
/// diagnostics.
///
template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
state_backup_t integrator_backup (const BurnT& state) {

    state_backup_t state_save;

#if !defined(AMREX_USE_GPU) || defined(ALLOW_GPU_PRINTF)
    for (int n = 0; n < NumSpec; ++n) {
        state_save.xn_in[n] = state.y[SFS+n] / state.y[SRHO];
    }
#ifdef AUX_THERMO
    for (int n = 0; n < NumAux; ++n) {
        state_save.aux_in[n] = state.y[SFX+n] / state.y[SRHO];
    }
#endif
#endif
    // we are assuming that the temperature was valid on input
    state_save.T_in = state.T;
    state_save.rhoe_in = state.y[SEINT];

    return state_save;

}


template <typename BurnT, typename IntegratorT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void integrator_cleanup (IntegratorT& int_state, BurnT& state,
                         int istate, const state_backup_t& state_save, amrex::Real dt,
                         const amrex::Real final_state_species_failure_tolerance_factor = 1.0_rt)
{

    // Copy the integration data back to the burn state.

    // Get the number of RHS and Jacobian evaluations.

    state.n_rhs = int_state.n_rhs;
    state.n_jac = int_state.n_jac;
    state.n_step = int_state.n_step;

    // Copy the integration data back to the burn state.
    // This will also update the aux state from X if we are using NSE

    int_to_burn(int_state.t, int_state, state);

    // we only evolved (rho e), not (rho E), so we need to update the
    // total energy now to ensure we are conservative

    amrex::Real rho_Sdot = 0.0_rt;
    if (state.time > 0) {
        rho_Sdot = (state.y[SEINT] - state.rhoe_orig) / state.time - state.ydot_a[SEINT];
    }

    state.y[SEDEN] += state.time * (state.ydot_a[SEDEN] + rho_Sdot);

    // also momentum

    state.y[SMX] += state.time * state.ydot_a[SMX];
    state.y[SMY] += state.time * state.ydot_a[SMY];
    state.y[SMZ] += state.time * state.ydot_a[SMZ];

    // The integrator may not always fail even though it can lead to
    // unphysical states.  Add some checks that indicate a burn fail
    // even if the integrator thinks the integration was successful.

    if (istate != IERR_SUCCESS) {
        state.success = false;
    }

    if (state.y[SEINT] < 0.0_rt) {
        state.success = false;
    }

    const amrex::Real final_state_species_failure_tolerance =
        final_state_species_failure_tolerance_factor * state.rho * integrator_rp::species_failure_tolerance();

    for (int n = 0; n < NumSpec; ++n) {
        if (state.y[SFS+n] < -final_state_species_failure_tolerance) {
            state.success = false;
        }

        if (state.y[SFS+n] > state.rho * (1.0_rt + integrator_rp::species_failure_tolerance())) {
            state.success = false;
        }
    }

#ifndef AMREX_USE_GPU
    if (integrator_rp::burner_verbose()) {
        // Print out some integration statistics, if desired.
        std::cout <<  "integration summary: " << std::endl;
        std::cout <<  "dens: " << state.rho << " temp: " << state.T << std::endl;
        std::cout << " energy released: " << state.e << std::endl;
        std::cout <<  "number of steps taken: " << state.n_step << std::endl;
        std::cout <<  "number of f evaluations: " << state.n_rhs << std::endl;
    }
#endif

    // If we failed, print out the current state of the integration.

    if (!state.success) {
        if (istate != IERR_ENTERED_NSE) {
#ifndef AMREX_USE_GPU
            std::cout << amrex::Font::Bold << amrex::FGColor::Red << "[ERROR] integration failed in net" << amrex::ResetDisplay << std::endl;
            std::cout << "istate = " << istate << std::endl;
            if (istate == IERR_SUCCESS) {
                std::cout << "  integrator exited successfully, but a check on the data values failed" << std::endl;
            }
            std::cout << "zone = (" << state.i << ", " << state.j << ", " << state.k << ")" << std::endl;
            std::cout << "time = " << state.time << std::endl;
            std::cout << "dt = " << std::setprecision(OUTDIGITS) << dt << std::endl;
            std::cout << "dens start = " << std::setprecision(OUTDIGITS) << state.rho_orig << std::endl;
            std::cout << "temp start = " << std::setprecision(OUTDIGITS) << state_save.T_in << std::endl;
            std::cout << "rhoe start = " << std::setprecision(OUTDIGITS) << state_save.rhoe_in << std::endl;
            std::cout << "xn start = ";
            for (const auto X : state_save.xn_in) {
                std::cout << std::setprecision(OUTDIGITS) << X << " ";
            }
            std::cout << std::endl;
#ifdef AUX_THERMO
            std::cout << "aux start = ";
            for (const auto aux : state_save.aux_in) {
                std::cout << std::setprecision(OUTDIGITS) << aux << " ";
            }
            std::cout << std::endl;
#endif
            std::cout << "dens current = " << std::setprecision(OUTDIGITS) << state.rho << std::endl;
            std::cout << "temp current = " << std::setprecision(OUTDIGITS) << state.T << std::endl;
            std::cout << "xn current = ";
            for (int n = 0; n < NumSpec; ++n) {
                std::cout << std::setprecision(OUTDIGITS) << state.xn[n] << " ";
            }
            std::cout << std::endl;
#ifdef AUX_THERMO
            std::cout << "aux current = ";
            for (int n = 0; n < NumAux; ++n) {
                std::cout << std::setprecision(OUTDIGITS) << state.aux[n] << " ";
            }
            std::cout << std::endl;
#endif
            std::cout << "A(rho) = " << std::setprecision(OUTDIGITS) << state.ydot_a[SRHO] << std::endl;
            std::cout << "A(rho e) = " << std::setprecision(OUTDIGITS) << state.ydot_a[SEINT] << std::endl;
            std::cout << "A(rho X_k) = ";
            for (int n = 0; n < NumSpec; n++) {
                std::cout << std::setprecision(OUTDIGITS) << state.ydot_a[SFS+n] << " ";
            }
            std::cout << std::endl;
#ifdef AUX_THERMO
            std::cout << "A(rho aux_k) = ";
            for (int n = 0; n < NumAux; n++) {
                std::cout << std::setprecision(OUTDIGITS) << state.ydot_a[SFX+n] << " ";
            }
            std::cout << std::endl;
#endif
#elif defined(ALLOW_GPU_PRINTF)
            bool print_failure = true;

#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
            AMREX_IF_ON_DEVICE((
                print_failure = (amrex::Gpu::Atomic::CAS(&failure_printing, 0, 1) == 0);
            ))
#endif

            if (print_failure) {
                AMREX_DEVICE_PRINTF(
                    "[ERROR] integration failed in net\n"
                    "istate = %d\nzone = (%d, %d, %d)\n"
                    "time = %.17g\ndt = %.17g\n"
                    "dens start = %.17g\ntemp start = %.17g\nrhoe start = %.17g\n",
                    istate, state.i, state.j, state.k,
                    state.time, dt,
                    state.rho_orig, state_save.T_in,
                    state_save.rhoe_in);

                AMREX_DEVICE_PRINTF("xn start =%c", ' ');
                for (int n = 0; n < NumSpec; ++n) {
                    AMREX_DEVICE_PRINTF("%.17g%c", state_save.xn_in[n],
                                        n + 1 == NumSpec ? '\n' : ' ');
                }

#ifdef AUX_THERMO
                AMREX_DEVICE_PRINTF("aux start =%c", ' ');
                for (int n = 0; n < NumAux; ++n) {
                    AMREX_DEVICE_PRINTF("%.17g%c", state_save.aux_in[n],
                                        n + 1 == NumAux ? '\n' : ' ');
                }
#endif

                AMREX_DEVICE_PRINTF("A(rho) = %.17g\nA(rho e) = %.17g\n",
                                    state.ydot_a[SRHO],
                                    state.ydot_a[SEINT]);

                AMREX_DEVICE_PRINTF("A(rho X_k) =%c", ' ');
                for (int n = 0; n < NumSpec; ++n) {
                    AMREX_DEVICE_PRINTF("%.17g%c", state.ydot_a[SFS+n],
                                        n + 1 == NumSpec ? '\n' : ' ');
                }

#ifdef AUX_THERMO
                AMREX_DEVICE_PRINTF("A(rho aux_k) =%c", ' ');
                for (int n = 0; n < NumAux; ++n) {
                    AMREX_DEVICE_PRINTF("%.17g%c", state.ydot_a[SFX+n],
                                        n + 1 == NumAux ? '\n' : ' ');
                }
#endif
#if defined(AMREX_USE_CUDA) || defined(AMREX_USE_HIP)
                AMREX_IF_ON_DEVICE((
                    amrex::Gpu::Atomic::Exch(&failure_printing, 0);
                ))
#endif
            }
#endif
        } else {
#ifndef AMREX_USE_GPU
            std::cout << "burn entered NSE during integration (after " << state.n_step << " steps), zone = (" << state.i << ", " << state.j << ", " << state.k << ")" << std::endl;
#endif
        }

    }

    // normalize the abundances on exit.  We'll assume that the driver
    // calling this is making use of the conserved state (state.y[]),
    // so that is what will be normalized.

    normalize_abundances_sdc_burn(state);

}
#endif
