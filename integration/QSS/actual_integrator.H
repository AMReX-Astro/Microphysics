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
#ifdef NEW_NETWORK_IMPLEMENTATION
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

    dedt = ydot(2 * net_ienuc - 1) - ydot(2 * net_ienuc);
#else
    // A net rate admits a minimal nonnegative split. It preserves the
    // instantaneous derivative but loses simultaneous production and loss.
    amrex::Array1D<amrex::Real, 1, neqs> ydot{};
    actual_rhs(state, ydot);
    for (int n = 1; n <= NumSpec; ++n) {
        const amrex::Real dxdt = aion[n-1] * ydot(n);
        f_plus(n) = amrex::max(dxdt, 0.0_rt);
        f_minus(n) = amrex::max(-dxdt, 0.0_rt);
    }
    dedt = ydot(net_ienuc);
#endif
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
bool predict_from_rates (const BurnT& state_0,
                         const amrex::Array1D<amrex::Real, 1, NumSpec>& f_minus_0,
                         const amrex::Array1D<amrex::Real, 1, NumSpec>& f_plus_0,
                         amrex::Real dedt_0, amrex::Real dt, BurnT& state)
{
    // Guidry et al. II, Eq. 5. Write dX/dt = f_plus - k X, where
    // k = f_minus / X is held fixed during the predictor. The corrector
    // reevaluates both rates at the damped predicted composition.

    for (int n = 1; n <= NumSpec; ++n)
    {
        amrex::Real X_0 = state_0.xn[n-1];
        amrex::Real k_0 = f_minus_0(n) / amrex::max(X_0, integrator_rp::SMALL_X_SAFE);
        amrex::Real r_0 = 1.0_rt / amrex::max(k_0 * dt, 1.0e-50_rt);
        amrex::Real alpha_0 = alpha(r_0);

        amrex::Real dXdt = (f_plus_0(n) - k_0 * X_0) / (1.0_rt + alpha_0 * k_0 * dt);
        state.xn[n-1] = X_0 + dt * dXdt;

        if (X_0 >= integrator_rp::atol_spec && (state.xn[n-1] < -integrator_rp::species_tolerance || state.xn[n-1] > 1.0_rt + integrator_rp::species_tolerance)) {
            return false;
        }
    }

    state.e = state_0.e + dt * dedt_0;

    clean_state(state);

    return true;
}

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool corrector (const BurnT& state_0, const amrex::Array1D<amrex::Real, 1, NumSpec>& f_minus_0,
                const amrex::Array1D<amrex::Real, 1, NumSpec>& f_plus_0, const amrex::Real& dedt_0,
                const amrex::Real& dt, BurnT& state)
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
        amrex::Real k_0 = f_minus_0(n) / amrex::max(X_0, integrator_rp::SMALL_X_SAFE);
        amrex::Real k_p = f_minus_p(n) / amrex::max(X_p, integrator_rp::SMALL_X_SAFE);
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

    amrex::Real dedt = 0.5_rt * (dedt_0 + dedt_p);
    amrex::Real e_c = e_0 + dt * dedt;

    // Normalization can shift mass between species with different Z/A.
    // Use the squared variance of Z/A as an empirical weight. This
    // tightens the check for heterogeneous mixtures while suppressing
    // sensitivity to trace species in nearly uniform Z/A material.
    amrex::Real drift = -1.0_rt;
    amrex::Real mean = 0.0_rt;
    amrex::Real second = 0.0_rt;
    for (int j = 0; j < NumSpec; ++j) {
        drift += state.xn[j];
        const amrex::Real za = zion[j] / aion[j];
        mean += state_0.xn[j] * za;
        second += state_0.xn[j] * za * za;
    }
    const amrex::Real variance = second - mean * mean;
    if (std::abs(drift) * variance * variance > 2.5e-11_rt) {
        return false;
    }
    state.e = e_c;

    clean_state(state);

    return true;
}

#include <adaptive_qss.H>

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

    amrex::Array1D<amrex::Real, 1, NumSpec> loss, gain;
    amrex::Real heat;

    evaluate_rhs(state, loss, gain, heat);
    int calls = 1;

    amrex::Real dt_sub = dt;

    for (int n = 1; n <= NumSpec; ++n) {
        if (xn_in[n-1] >= integrator_rp::atol_spec) {
            dt_sub = amrex::min(dt_sub, xn_in[n - 1] / amrex::max(std::abs(gain(n) - loss(n)), 1.e-50_rt));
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

        // Reuse the initial split RHS on the first step. Keep work
        // counters independent of the transient predictor states.
        if (num_timesteps > 0) {
            evaluate_rhs(state_0, loss, gain, heat);
            ++calls;
        }
        bool accepted = adaptive_qss::advance(state, state_0, t, dt, dt_sub,
                                              loss, gain, heat, calls);
        if (!accepted) {
            state = state_0;
            state.success = false;
            state.error_code = IERR_CORRECTOR_CONVERGENCE;
            break;
        }
        t += dt_sub;
        state.time = t;
        state.n_step = ++num_timesteps;
    }

    if (num_timesteps >= integrator_rp::ode_max_steps && t < (1.0_rt - timestep_safety_factor) * dt) {
        state.success = false;
        state.error_code = IERR_TOO_MANY_STEPS;
    }

    state.time = t;
    state.n_step = num_timesteps;
    state.n_rhs = calls;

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
