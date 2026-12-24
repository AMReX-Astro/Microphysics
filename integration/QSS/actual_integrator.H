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

using qss_rates_t = amrex::Array1D<amrex::Real, 1, NumSpec>;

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
void evaluate_rhs (BurnT& state, qss_rates_t& f_minus, qss_rates_t& f_plus,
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
                         const qss_rates_t& f_minus_0,
                         const qss_rates_t& f_plus_0,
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

    return true;
}

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool corrector (const BurnT& state_0, const qss_rates_t& f_minus_0,
                const qss_rates_t& f_plus_0, const amrex::Real& dedt_0,
                const amrex::Real& dt, BurnT& state)
{
    // Note that the corrector involves a re-evaluation of the rates. This seems
    // safe given how temperature sensitive our rates are. Mott et al. recommend
    // this for cases where the integration is sensitive to T (second to last
    // paragraph of section 4).

    qss_rates_t f_minus_p, f_plus_p;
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

// Only a split RHS gives a turnover frequency before cancellation.
#ifdef NEW_NETWORK_IMPLEMENTATION
constexpr bool qss_has_split_rates = true;
#else
constexpr bool qss_has_split_rates = false;
#endif
constexpr int qss_components = NumSpec + (qss_has_split_rates ? 0 : 1);
// For a net-only RHS the energy increment includes any weak losses.
// Carry it through the same linear combinations as X, but keep dot
// products in composition space so the units of energy do not matter.
using qss_vector_t = amrex::GpuArray<amrex::Real, qss_components>;
constexpr int qss_stages = 18;
constexpr int qss_wide_stride = 32;

AMREX_GPU_HOST_DEVICE AMREX_INLINE
amrex::Real composition_dot (const qss_vector_t& x, const qss_vector_t& y)
{
    amrex::Real sum = 0;
    for (int j = 0; j < NumSpec; ++j) {
        sum += x[j] * y[j];
    }
    return sum;
}

// Subtract the physical change predicted by the starting weak source.
// Normalizing the mass fractions alone cannot detect charge drift.
template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
amrex::Real charge_defect (const BurnT& before, const BurnT& after,
                           const qss_rates_t& gain, const qss_rates_t& loss, amrex::Real interval)
{
    amrex::Real defect = 0;
    for (int j = 0; j < NumSpec; ++j) {
        amrex::Real dx = after.xn[j] - before.xn[j];
        defect += (zion[j] / aion[j]) * (dx - interval * (gain(j+1) - loss(j+1)));
    }
    return std::abs(defect);
}

// One forward QSS pair. Count RHS calls even when discarding a trial.
// The first pair can reuse the rates at the beginning of the outer step.
template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool forward_pair (BurnT& state, amrex::Real step, amrex::Real tolerance, bool startup,
                   bool cached, qss_rates_t loss, qss_rates_t gain, amrex::Real heat, int& calls)
{
    auto old = state;
    if (!cached) {
        evaluate_rhs(old, loss, gain, heat);
        ++calls;
    }
    if (!predict_from_rates(old, loss, gain, heat, step, state)) {
        return false;
    }

    // A low-turnover startup pair only needs an EOS inversion after
    // damping. During stiff sampling, use the undamped temperature as
    // the initial guess to reduce sensitivity in the extrapolation.
    if (startup) {
        normalize_abundances_burn(state);
    } else {
        clean_state(state);
    }

    // Damping goes to zero with step and tends to 1/2 for stiff sinks.
    for (int j = 0; j < NumSpec; ++j) {
        amrex::Real z = step * loss(j+1) / amrex::max(old.xn[j], integrator_rp::SMALL_X_SAFE);
        state.xn[j] += 0.5_rt * z / (1 + z) * (old.xn[j] - state.xn[j]);
    }
    clean_state(state);
    const auto pred = state;
    ++calls;
    if (!corrector(old, loss, gain, heat, step, state) ||
        charge_defect(old, state, gain, loss, step) > 2.e-6_rt) {
        return false;
    }

    for (int j = 0; j < NumSpec; ++j) {
        amrex::Real x = state.xn[j];
        amrex::Real diff = std::abs(pred.xn[j] - x);
        if (!amrex::Math::isfinite(diff) || x < 0) {
            return false;
        }
        if (old.xn[j] >= integrator_rp::atol_spec) {
            if (diff / amrex::max(x, 1.e-5_rt) > tolerance) {
                return false;
            }
        } else if ((startup && diff > integrator_rp::atol_spec) || (!qss_has_split_rates && diff > 1.e-9_rt)) {
            // Newly produced species can ignite during startup. For net
            // rates the missing turnover also warrants an absolute check
            // on trace species throughout each forward trajectory.
            return false;
        }
    }
    return true;
}

// Extrapolate the samples to a common endpoint. Use modified Gram-Schmidt
// on differences of second differences to remove curvature from the last
// estimate. Apply each orthogonalization operation to the corresponding
// endpoint differences as well. No rates are evaluated at the unknown state.
template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool extrapolate (BurnT& state, const qss_vector_t* samples, const qss_vector_t* increments, amrex::Real ratio)
{
    constexpr amrex::Real cutoff = 1.e-11_rt;
    constexpr int last = qss_stages - 1;
    qss_vector_t basis[qss_stages-2], images[qss_stages-2], curvature, anchor, endpoint;
    for (int j = 0; j < qss_components; ++j) {
        curvature[j] = increments[last][j] - increments[last-1][j];
        anchor[j] = samples[last][j] + (ratio - last - 1) * increments[last][j];
    }
    endpoint = anchor;
    int k = 0;
    for (int i = last - 1; i >= 1; --i) {
        for (int j = 0; j < qss_components; ++j) {
            basis[k][j] = increments[i][j] - increments[i-1][j] -
                          increments[last][j] + increments[last-1][j];
            amrex::Real projected = samples[i][j] + (ratio - i - 1) * increments[i][j];
            images[k][j] = projected - anchor[j];
        }
        for (int l = 0; l < k; ++l) {
            amrex::Real w = composition_dot(basis[k], basis[l]);
            for (int j = 0; j < qss_components; ++j) {
                basis[k][j] -= w * basis[l][j];
                images[k][j] -= w * images[l][j];
            }
        }
        amrex::Real len = std::sqrt(composition_dot(basis[k], basis[k]));
        if (len < cutoff) {
            continue;
        }
        for (int j = 0; j < qss_components; ++j) {
            basis[k][j] /= len;
            images[k][j] /= len;
        }
        amrex::Real w = composition_dot(curvature, basis[k]);
        for (int j = 0; j < qss_components; ++j) {
            endpoint[j] -= w * images[k][j];
        }
        ++k;
    }

    if constexpr (!qss_has_split_rates) {
        state.e = endpoint[NumSpec];
    }
    for (int j = 0; j < NumSpec; ++j) {
        if (!amrex::Math::isfinite(endpoint[j]) || endpoint[j] < -1.e-10_rt ||
            std::abs(endpoint[j] - state.xn[j]) > 0.2_rt * (state.xn[j] + 1.e-4_rt)) {
            return false;
        }
        state.xn[j] = amrex::max(endpoint[j], 1.e-30_rt);
    }
    return true;
}

#ifdef NEW_NETWORK_IMPLEMENTATION
// Match the initial state in RHS::rhs so energy conversion can depend
// on the starting thermodynamic state as well as composition.
template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void fill_energy_state (const BurnT& burn_state, RHS::rhs_state_t<amrex::Real>& rhs_state)
{
    using namespace RHS;

    rhs_state.rho = burn_state.rho;
    rhs_state.eta = burn_state.eta;
    rhs_state.y_e = burn_state.y_e;

    // Convert X to Y.
    for (int n = 1; n <= NumSpec; ++n) {
        rhs_state.y(n) = burn_state.xn[n-1] * aion_inv[n-1];
    }

#ifdef SCREENING
    // Set up the state data, which is the same for all screening factors.
    fill_plasma_state(rhs_state.pstate, burn_state.T, burn_state.rho, rhs_state.y);
#endif

    // Initialize the rate temperature term.
    rhs_state.tf = get_tfactors(burn_state.T);
    if (use_tables) {
        rhs_state.tab.initialize(burn_state.T);
    }
}
#endif

// Recompute the nuclear energy from the accepted composition increment.
// Integrating the sampled energy rate over the projected interval can
// otherwise leave temperature inconsistent with the composition.
template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool update_energy (const BurnT& start, BurnT& state, [[maybe_unused]] amrex::Real interval,
                    bool use_corrector)
{
#ifdef NEW_NETWORK_IMPLEMENTATION
    // At very low turnover the corrector avoids subtracting nearly
    // identical mass fractions. For a net RHS always retain the integrated
    // energy source, which can include network-specific weak losses.
    if (!use_corrector) {
        amrex::Real nu = 0;
#ifdef NEUTRINOS
        amrex::Real dT = 0, drho = 0, dA = 0, dZ = 0;
        neutrino_cooling<0>(state.T, state.rho, state.abar, state.zbar, nu, dT, drho, dA, dZ);
#endif
        state.e = start.e - interval * nu;
        // Ask the network for energy per unit molar abundance change.
        // Some networks prescribe a density-dependent Q value.
        RHS::rhs_state_t<amrex::Real> rhs_state;
        fill_energy_state(start, rhs_state);
        amrex::constexpr_for<1, NumSpec+1>([&] (auto n) {
            constexpr int species = n;
            amrex::Real q = RHS::ener_gener_rate<species>(rhs_state, 1.0_rt);
            state.e += q / aion[species-1] * (state.xn[species-1] - start.xn[species-1]);
        });
    }
#endif
    if (!amrex::Math::isfinite(state.e)) {
        return false;
    }
    if (integrator_rp::call_eos_in_rhs) {
        if (std::abs(state.e - start.e) > 0.1_rt * std::abs(start.e)) {
            return false;
        }
        if (!use_corrector) {
            eos(eos_input_re, state);
        }
        if (!amrex::Math::isfinite(state.T) || state.T > integrator_rp::MAX_TEMP ||
            std::abs(state.T - start.T) > 0.02_rt * start.T) {
            return false;
        }
    }
    return true;
}

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool qss_step (BurnT& state, const BurnT& start, amrex::Real time, amrex::Real duration, amrex::Real& interval,
               const qss_rates_t& loss, const qss_rates_t& gain, amrex::Real heat, int& calls)
{
    // A split RHS retains turnover information near equilibrium.
    // A net-only RHS gives a lower bound, so the trial window must
    // also adapt to rejected forward pairs.
    amrex::Real turnover = 0;
    for (int n = 1; n <= NumSpec; ++n) {
        turnover += loss(n);
    }
    if (!amrex::Math::isfinite(turnover) || turnover < 0) {
        return false;
    }
    amrex::Real spacing = 1.4_rt / amrex::max(turnover, 1.e-40_rt);
    const amrex::Real initial = interval;
    bool startup = time == 0 && duration <= integrator_rp::ode_max_dt &&
                   turnover * duration <= 1.e-3_rt;
    if (startup) {
        interval = duration;
    }

    // Direct steps cover the whole interval. For long intervals sample
    // just the beginning, then extrapolate the slow composition change.
    int parts = startup ? 1 : 2;
    int stride = 1;
    qss_vector_t increments[qss_stages], samples[qss_stages];
    auto sampled = start;
    amrex::Real cached_spacing = 0;
    int cached_split = 0;
    for (int attempt = 0; attempt < integrator_rp::num_timestep_iters; ++attempt) {
        if (startup && attempt > 0) {
            startup = false;
            interval = initial;
            parts = 2;
        }
        if (time + interval <= time || spacing <= 0.0_rt) {
            return false;
        }
        state = start;
        const amrex::Real sample = spacing * stride;
        const bool project = interval > qss_stages * sample;
        const int count = project ? qss_stages :
            amrex::max(1, amrex::min(qss_stages, static_cast<int>(std::ceil(interval / sample))));
        const amrex::Real h = project ? sample : interval / count;
        const int split = amrex::max(parts, stride);
        const amrex::Real step = h / split;
        const amrex::Real tolerance = (project ? 0.75_rt : 0.15_rt) * integrator_rp::predictor_corrector_tolerance;

        // A shorter projection with the same sample times and subdivision
        // can reuse the trajectory. Always recompute the endpoint filter.
        bool ok = true;
        if (project && h == cached_spacing && split == cached_split) {
            state = sampled;
        } else {
            cached_spacing = 0;
            for (int i = 0; i < count && ok; ++i) {
                const auto before = state;
                for (int part = 0; part < split && ok; ++part) {
                    ok = forward_pair(state, step, tolerance, startup, i == 0 && part == 0,
                                      loss, gain, heat, calls);
                }
                if (project && ok) {
                    for (int j = 0; j < NumSpec; ++j) {
                        increments[i][j] = state.xn[j] - before.xn[j];
                        samples[i][j] = state.xn[j];
                    }
                    if constexpr (!qss_has_split_rates) {
                        increments[i][NumSpec] = state.e - before.e;
                        samples[i][NumSpec] = state.e;
                    }
                }
            }
        }
        if (!ok) {
            // With net rates, cancellation can hide an arbitrarily short
            // lifetime. Shorten the forward window instead of repeatedly
            // shrinking the interval we are trying to advance.
            if (!qss_has_split_rates && !startup) {
                spacing = 0.5_rt * h;
                continue;
            }
            // Refine a failed forward sample before shortening the outer step.
            if (split < 128 && turnover * h > 1.e-3_rt) {
                parts = 2 * split;
                continue;
            }
            if (stride > 1) {
                stride = 1;
                parts = 2;
            }
            interval *= integrator_rp::dt_cut_factor;
            continue;
        }
        if (project) {
            // Small residuals of large fluxes need a longer observation window.
            if (qss_has_split_rates && stride == 1 && interval > qss_stages * qss_wide_stride * spacing) {
                amrex::Real change = 0;
                for (int j = 0; j < NumSpec; ++j) {
                    change += std::abs(increments[qss_stages-1][j]);
                }
                if (change < 3.e-7_rt) {
                    stride = qss_wide_stride;
                    continue;
                }
            }
            sampled = state;
            cached_spacing = h;
            cached_split = split;
            if (!extrapolate(state, samples, increments, interval / h)) {
                if (stride > 1 && interval * integrator_rp::dt_cut_factor <= qss_stages * stride * spacing) {
                    stride = 1;
                    parts = 2;
                }
                interval *= integrator_rp::dt_cut_factor;
                continue;
            }
            amrex::Real drift = -1;
            for (int j = 0; j < NumSpec; ++j) {
                drift += state.xn[j];
            }
            normalize_abundances_burn(state);
            if (std::abs(drift) > 1.e-4_rt ||
                charge_defect(start, state, gain, loss, interval) > 2.e-5_rt) {
                interval *= integrator_rp::dt_cut_factor;
                continue;
            }
        }
        const bool use_corrector = qss_has_split_rates ?
            (startup && turnover * interval < 1.e-10_rt) : !project;
        if (update_energy(start, state, interval, use_corrector)) {
            return true;
        }
        interval *= integrator_rp::dt_cut_factor;
    }
    return false;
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

    qss_rates_t loss, gain;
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
        bool accepted = qss_step(state, state_0, t, dt, dt_sub,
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
