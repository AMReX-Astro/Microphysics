#ifndef actual_integrator_H
#define actual_integrator_H

#include <network.H>
#include <actual_network.H>
#ifdef NEW_NETWORK_IMPLEMENTATION
#include <rhs.H>
#else
#include <actual_rhs.H>
#endif
#include <burn_type.H>
#include <eos_type.H>
#include <eos.H>
#include <extern_parameters.H>
#include <integrator_data.H>

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void clean_state (BurnT& state)
{
    // Renormalize the abundances.

    normalize_abundances_burn(state);

    // Evaluate the EOS to get T from e.

    if (integrator_rp::call_eos_in_rhs) {
        eos(eos_input_re, state);
    }

    // Ensure that the temperature always stays within reasonable limits.

    state.T = amrex::min(integrator_rp::MAX_TEMP, amrex::max(state.T, EOSData::mintemp));
}

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void initialize_state (BurnT& state)
{
    // We assume that (rho, T) coming in are valid, do an EOS call
    // to fill the rest of the thermodynamic variables.

    eos(eos_input_rt, state);

    state.e_scale = state.e;

    state.success = true;
    state.error_code = IERR_SUCCESS;

    state.time = 0.0;
    state.n_rhs = 0;
    state.n_step = 0;

    // Initialize ydot to zero for Strang burn.

    for (int n = 0; n < SVAR; ++n) {
        state.ydot_a[n] = 0;
    }
}

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void evaluate_rhs (BurnT& state, amrex::Array1D<amrex::Real, 1, NumSpec>& f_minus, amrex::Array1D<amrex::Real, 1, NumSpec>& f_plus,
                   amrex::Real& dedt)
{
    // Call the RHS with a special array that will record both the positive and negative
    // contributions to each integration quantity.

    constexpr int int_neqs = integrator_neqs<BurnT>();

    amrex::Array1D<amrex::Real, 1, 2 * int_neqs> ydot;
    RHS::rhs(state, ydot);

    // Now unpack the positive and negative contributions.

    for (int n = 1; n <= NumSpec; ++n) {
        f_plus(n) = ydot(2 * n - 1) * aion[n-1];
        f_minus(n) = ydot(2 * n) * aion[n-1];
    }

    if (integrator_rp::integrate_energy) {
        dedt = ydot(2 * net_ienuc - 1) - ydot(2 * net_ienuc);
        if (integrator_rp::scale_system) {
            dedt /= state.e_scale;
        }
    }
    else {
        dedt = 0.0_rt;
    }

    state.n_rhs += 1;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real alpha (const amrex::Real& r)
{
    // Evaluate alpha (Guidry et al. paper II, Equation 4)
    // Note the first term in the numerator has a typo,
    // compare to Equation 39 of Mott et al. 2000.

    if (std::abs(r) <= 1.e-30_rt) { // Protect against underflow
        return 1.0_rt; // Limit for r -> 0
    }
    else if (std::abs(r) >= 1.e30_rt) { // Protect against overflow
        return 0.5_rt; // Limit for r -> infinity
    }
    else {
        amrex::Real r2 = r * r;
        amrex::Real r3 = r2 * r;
        amrex::Real a = (180.0_rt * r3 + 60.0_rt * r2 + 11.0_rt * r + 1.0_rt);
        a /= (360.0_rt * r3 + 60.0_rt * r2 + 12.0_rt * r + 1.0_rt);
        return a;
    }
}

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool predictor (BurnT& state_0, amrex::Array1D<amrex::Real, 1, NumSpec>& f_minus_0,
                amrex::Array1D<amrex::Real, 1, NumSpec>& f_plus_0, amrex::Real& dedt_0,
                const amrex::Real& t, const amrex::Real& dt, BurnT& state)
{
    evaluate_rhs(state_0, f_minus_0, f_plus_0, dedt_0);

    // Compute the predictor state.

    for (int n = 1; n <= NumSpec; ++n)
    {
        amrex::Real X_0 = state_0.xn[n-1];
        amrex::Real k_0 = f_minus_0(n) / X_0;
        amrex::Real r_0 = 1.0_rt / amrex::max(k_0 * dt, 1.0e-50_rt);
        amrex::Real alpha_0 = alpha(r_0);

        amrex::Real dXdt = (f_plus_0(n) - k_0 * X_0) / (1.0_rt + alpha_0 * k_0 * dt);
        state.xn[n-1] = X_0 + dt * dXdt;

        if (X_0 >= integrator_rp::atol_spec && (state.xn[n-1] < -integrator_rp::species_tolerance || state.xn[n-1] > 1.0_rt + integrator_rp::species_tolerance)) {
            return false;
        }
    }

    // Update the ODE energy in scaled units, then restore physical units
    // for the EOS and subsequent reaction-network evaluations.
    amrex::Real e_0 = state_0.e;
    if (integrator_rp::scale_system) {
        e_0 /= state_0.e_scale;
    }
    state.e = e_0 + dt * dedt_0;
    if (integrator_rp::scale_system) {
        state.e *= state_0.e_scale;
    }

    clean_state(state);

    return true;
}

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool corrector (const BurnT& state_0, const amrex::Array1D<amrex::Real, 1, NumSpec>& f_minus_0,
                const amrex::Array1D<amrex::Real, 1, NumSpec>& f_plus_0, const amrex::Real& dedt_0,
                const amrex::Real& t, const amrex::Real& dt, BurnT& state)
{
    // Note that the corrector involves a re-evaluation of the rates. This seems
    // safe given how temperature sensitive our rates are. Mott et al. recommend
    // this for cases where the integration is sensitive to T (second to last
    // paragraph of section 4).

    amrex::Array1D<amrex::Real, 1, NumSpec> f_minus_p, f_plus_p;
    amrex::Real dedt_p;

    // We assume state coming in represents the predictor.

    evaluate_rhs(state, f_minus_p, f_plus_p, dedt_p);

    // Compute the corrector state as an in-place update on the predictor.

    for (int n = 1; n <= NumSpec; ++n)
    {
        amrex::Real X_0 = state_0.xn[n-1];
        amrex::Real X_p = state.xn[n-1];
        amrex::Real k_0 = f_minus_0(n) / X_0;
        amrex::Real k_p = f_minus_p(n) / X_p;
        amrex::Real k_bar = 0.5_rt * (k_p + k_0);
        amrex::Real r_bar = 1.0_rt / amrex::max(k_bar * dt, 1.0e-50_rt);
        amrex::Real alpha_bar = alpha(r_bar);
        amrex::Real f_plus_tilde = alpha_bar * f_plus_p(n) + (1.0_rt - alpha_bar) * f_plus_0(n);

        amrex::Real dXdt = (f_plus_tilde - k_bar * X_0) / (1.0_rt + alpha_bar * k_bar * dt);
        amrex::Real X_c = X_0 + dt * dXdt;

        state.xn[n-1] = X_c;

        if (X_0 >= integrator_rp::atol_spec && (state.xn[n-1] < -integrator_rp::species_tolerance || state.xn[n-1] > 1.0_rt + integrator_rp::species_tolerance)) {
            return false;
        }
    }

    amrex::Real e_0 = state_0.e;
    if (integrator_rp::scale_system) {
        e_0 /= state_0.e_scale;
    }

    amrex::Real dedt = 0.5_rt * (dedt_0 + dedt_p);
    amrex::Real e_c = e_0 + dt * dedt;

    state.e = e_c;
    if (integrator_rp::scale_system) {
        state.e *= state_0.e_scale;
    }

    clean_state(state);

    return true;
}

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void actual_integrator (BurnT& state, amrex::Real dt, const bool is_retry=false)
{
    initialize_state(state);

    amrex::Real T_in = state.T;
    amrex::Real e_in = state.e;
    amrex::Real xn_in[NumSpec];
    for (int n = 0; n < NumSpec; ++n) {
        xn_in[n] = state.xn[n];
    }

    amrex::Real t = 0.0;

    // Start the guess for the timestepping by evaluating the RHS and
    // choose a dt that is some fraction of (X / dX/dt). The exception
    // will be cases where F_plus >> F_minus (see Mott 1999, Equation 3.40).

    amrex::Array1D<amrex::Real, 1, NumSpec> f_minus_init, f_plus_init;
    amrex::Real dedt_init;

    evaluate_rhs(state, f_minus_init, f_plus_init, dedt_init);

    amrex::Real dt_sub = dt;

    for (int n = 1; n <= NumSpec; ++n) {
        if (xn_in[n-1] >= integrator_rp::atol_spec) {
            dt_sub = amrex::min(dt_sub, xn_in[n - 1] / amrex::max(std::abs(f_plus_init(n) - f_minus_init(n)), 1.e-50_rt));
        }
    }

    dt_sub *= integrator_rp::dt_init_fraction;

    dt_sub = amrex::min(dt_sub, integrator_rp::ode_max_dt);

    // When checking the integration time to see if we're done,
    // be careful with roundoff issues.

    const amrex::Real timestep_safety_factor = 1.0e-12_rt;

    int num_timesteps = 0;

    while (t < (1.0_rt - timestep_safety_factor) * dt && num_timesteps < integrator_rp::ode_max_steps)
    {
        // Start the step with a guess that is a small factor above the previous timestep.

        dt_sub *= integrator_rp::dt_max_change_factor;

        dt_sub = amrex::min(dt_sub, integrator_rp::ode_max_dt);

        // Prevent the timestep from overshooting the final time.

        if (t + dt_sub > dt) {
            dt_sub = dt - t;
        }

        // Make a copy of the old-time state, which does not change in the iterations.

        BurnT state_0 = state;

        // Calculate the quasi-steady-state update. This is based on Guidry et al. paper II.
        // (The actual implementation largely follows Mott et al. (2000, 2001) from CHEMEQ2.)
        // Section 2 spells out the update for the species using a predictor-corrector method.
        // The RHS for any term is split into terms f_plus and f_minus, where generally the
        // terms in f_plus add to X, while f_minus contains all terms that deplete X.
        // (In practice, we have some two-body reactions like C12 + C12 and three-body reactions
        // like triple alpha where k is a function of X. The method ignores this subtlety.)
        //
        // dX/dt = f_plus - f_minus = f_plus - k * X
        //
        // In the QSS method we define the following variables:
        //
        // r = 1 / (k * dt)
        // alpha(r) = (180 * r**3 + 60 * r**2 + 11 * r + 1) / (360 * r**3 + 60 * r**2 + 12 * r + 1)
        //
        // and then do a predictor step defined by Guidry Equation 5
        //
        // X_p = X_0 + dt * (f_plus - k_0 * X_0) / (1 + alpha_0 * k_0 * dt)
        //
        // Then we recompute f_plus and f_minus (and therefore k) from the RHS using the predictor state,
        // and compute time-centered variables
        //
        // k_bar = (k_0 + k_p) / 2
        // alpha_bar = (alpha_0 + alpha_p) / 2
        //
        // and then compute the corrector state
        //
        // X_c = X_0 + (f_plus_tilde - k_bar * X_0) / (1 + alpha_bar * k_bar * dt)
        //
        // where f_plus_tilde is a weighted average of the old and new terms:
        //
        // f_plus_tilde = alpha_bar * f_plus_p + (1 - alpha) * f_plus_0
        //
        // We can also do predictor-corrector on the energy update, which has the more familiar form
        //
        // e_p = e_0 + dt * f_0
        // e_c = e_0 + dt * (f_0 + f_p) / 2
        //
        // This is actually a special case of the QSS update for k == 0 (no "self-depletion" term) and
        // alpha = 1/2.
        //
        // We do not integrate temperature, and instead get it from the EOS.

        // Iterate over dt.

        int timestep_iter = 0;

        for (timestep_iter = 0; timestep_iter < integrator_rp::num_timestep_iters; ++timestep_iter)
        {
            // Evaluate the predictor. The return value indicates whether we consider it
            // a successful prediction; if it was unsuccessful, we'll cut the timestep by
            // an arbitrary factor and try again.

            amrex::Array1D<amrex::Real, 1, NumSpec> f_plus_0, f_minus_0;
            amrex::Real dedt_0;

            bool success = predictor(state_0, f_minus_0, f_plus_0, dedt_0, t, dt_sub, state);

            // Save the initial predictor state.

            BurnT predictor_state = state;

            if (!success) {
                dt_sub *= integrator_rp::dt_cut_factor;
                continue;
            }

            // Do a fixed number of iterations on the corrector state. In each iteration
            // after the first, we use the corrector from the previous iteration as the
            // predictor for the next. The return value is the maximum relative diff between
            // the predictor and the corrector.

            for (int corrector_iter = 0; corrector_iter < integrator_rp::num_corrector_iters; ++corrector_iter)
            {
                success = corrector(state_0, f_minus_0, f_plus_0, dedt_0, t, dt_sub, state);

                if (!success) {
                    break;
                }
            }

            if (!success) {
                dt_sub *= integrator_rp::dt_cut_factor;
                continue;
            }

            // Compute the maximum diff between the initial predictor and the final corrector.

            amrex::Real max_diff = 0.0_rt;

            for (int n = 1; n <= NumSpec; ++n)
            {
                amrex::Real dX = std::abs(state.xn[n-1] - predictor_state.xn[n-1]);
                if (state_0.xn[n-1] >= integrator_rp::atol_spec) {
                    max_diff = amrex::max(max_diff, dX / state.xn[n-1]);
                }
            }

            // If the relative diff was smaller than the requested tolerance factor, we're done.
            // Otherwise, cut dt and try again.

            if (max_diff <= integrator_rp::predictor_corrector_tolerance) {
                break;
            }
            else {
                // Determine a new timestep as indicated in Mott and Oran (2001), Equation 50.
                // In our notation, \epsilon == predictor_corrector_tolerance and
                // \varepsilon == \epsilon * tolerance_safety_factor, with tolerance_safety_factor > 1.
                // Note that Mott seems to suggest approximating the square root using Newton's
                // method; given the expense of our RHS it seems unlikely that this would make
                // a performance difference, but it is a potential optimization.

                amrex::Real sigma = max_diff / (integrator_rp::predictor_corrector_tolerance / integrator_rp::tolerance_safety_factor);
                dt_sub *= (1.0_rt / std::sqrt(sigma) + 0.005);
            }
        }

        // If we didn't get a converged timestep in the fixed number of iterations, the integration failed.

        if (timestep_iter >= integrator_rp::num_timestep_iters) {
            state.success = false;
            state.error_code = IERR_CORRECTOR_CONVERGENCE;
            break;
        }

        t += dt_sub;
        state.time = t;

        ++num_timesteps;
        state.n_step = num_timesteps;
    }

    if (num_timesteps >= integrator_rp::ode_max_steps) {
        state.success = false;
        state.error_code = IERR_TOO_MANY_STEPS;
    }

    state.time = t;
    state.n_step = num_timesteps;

    // Subtract off the initial energy (the application codes expect
    // to get back only the generated energy during the burn).

    if (integrator_rp::subtract_internal_energy) {
        state.e -= e_in;
    }

#ifndef AMREX_USE_GPU
    if (integrator_rp::burner_verbose) {
        // Print out some integration statistics, if desired.
        std::cout <<  "integration summary: " << std::endl;
        std::cout <<  "dens: " << state.rho << " temp: " << state.T << std::endl;
        if (integrator_rp::subtract_internal_energy) {
            std::cout <<  "energy released: " << state.e << std::endl;
        } else {
            std::cout <<  "energy released: " << state.e - e_in << std::endl;
        }
        std::cout <<  "number of steps taken: " << num_timesteps << std::endl;
        std::cout <<  "number of f evaluations: " << state.n_rhs << std::endl;
    }
#endif

    // If we failed, print out the current state of the integration.

    if (!state.success) {
#ifndef AMREX_USE_GPU
        std::cout << "ERROR: integration failed in net" << std::endl;
        std::cout << "time = " << t << std::endl;
        std::cout << "dens = " << state.rho << std::endl;
        std::cout << "temp start = " << T_in << std::endl;
        std::cout << "xn start = ";
        for (int n = 0; n < NumSpec; ++n) {
            std::cout << xn_in[n] << " ";
        }
        std::cout << std::endl;
        std::cout << "temp current = " << state.T << std::endl;
        std::cout << "xn current = ";
        for (int n = 0; n < NumSpec; ++n) {
            std::cout << state.xn[n] << " ";
        }
        std::cout << std::endl;
        if (integrator_rp::subtract_internal_energy) {
            std::cout << "energy generated = " << state.e << std::endl;
        } else {
            std::cout << "energy generated = " << state.e - e_in << std::endl;
        }
#endif
    }
}

#endif
