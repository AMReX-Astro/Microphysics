#ifndef ROSENBROCK_INTEGRATOR_H
#define ROSENBROCK_INTEGRATOR_H

#include <AMReX_Algorithm.H>
#include <AMReX_ConstexprFor.H>

#include <cmath>
#include <limits>
#include <type_traits>

#include <network.H>
#include <burn_type.H>
#include <linpack.H>

#ifdef STRANG
#include <integrator_rhs_strang.H>
#endif
#ifdef SDC
#include <integrator_rhs_sdc.H>
#endif
#ifdef NSE_TABLE
#include <nse_table_check.H>
#endif
#ifdef NSE_NET
#include <nse_check.H>
#endif

#include <integrator_data.H>
#include <rosenbrock_type.H>
#include <rosenbrock_tableau.H>

namespace rosenbrock {

// A compile-time stage index avoids runtime selection between stage vectors.
template <int i, int int_neqs>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Array1D<amrex::Real, 1, int_neqs>& stage_vector (rosenbrock_t<int_neqs>& rstate)
{
    static_assert(i >= 1 && i <= 8, "Invalid Rosenbrock stage");

    if constexpr (i == 1) {
        return rstate.ak1;
    } else if constexpr (i == 2) {
        return rstate.ak2;
    } else if constexpr (i == 3) {
        return rstate.ak3;
    } else if constexpr (i == 4) {
        return rstate.ak4;
    } else if constexpr (i == 5) {
        return rstate.ak5;
    } else if constexpr (i == 6) {
        return rstate.ak6;
    } else if constexpr (i == 7) {
        return rstate.ak7;
    } else {
        return rstate.ak8;
    }
}

// Runtime stage selection keeps the RHS and solve in a shared stage loop.
template <int int_neqs>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Array1D<amrex::Real, 1, int_neqs>& stage_vector (rosenbrock_t<int_neqs>& rstate,
                                                    const int i)
{
    switch (i) {
    case 1: return rstate.ak1;
    case 2: return rstate.ak2;
    case 3: return rstate.ak3;
    case 4: return rstate.ak4;
    case 5: return rstate.ak5;
    case 6: return rstate.ak6;
    case 7: return rstate.ak7;
    case 8: return rstate.ak8;
    default: return rstate.work;
    }
}

// A compile-time stage index lets the compiler select stage vectors and
// tableau coefficients directly, eliminating runtime selection in the sums.
// Specialize only these sums: unrolling the entire stage loop also duplicates
// the inlined RHS and linear solve, which slowed the GPU benchmark.  The
// caller keeps those operations in a runtime loop with one shared stage body.
template <int istage, typename C, int int_neqs>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void prepare_stage (rosenbrock_t<int_neqs>& rstate, const amrex::Real h)
{
    auto& aki = stage_vector<istage>(rstate);
    for (int n = 1; n <= int_neqs; ++n) {
        amrex::Real y = rstate.y(n);
        amrex::Real k = 0.0_rt;
        amrex::constexpr_for<1, istage>([&] (auto jstage) {
            const amrex::Real akj = stage_vector<jstage>(rstate)(n);
            if constexpr (C::a(istage, jstage) != 0.0_rt) {
                y += C::a(istage, jstage) * akj;
            }
            if constexpr (C::c(istage, jstage) != 0.0_rt) {
                k += (C::c(istage, jstage) / h) * akj;
            }
        });
        rstate.ynew(n) = y;
        aki(n) = k;
    }
}

template <typename RosenbrockT>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real rtol_for (const RosenbrockT& rstate, const int n)
{
    return n == net_ienuc ? rstate.rtol_enuc : rstate.rtol_spec;
}

template <typename RosenbrockT>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real atol_for (const RosenbrockT& rstate, const int n)
{
    return n == net_ienuc ? rstate.atol_enuc : rstate.atol_spec;
}

template <int int_neqs>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
amrex::Real error_norm (rosenbrock_t<int_neqs>& rstate)
{
#if !defined(AMREX_USE_GPU) || defined(ALLOW_GPU_PRINTF)
    const bool diagnose = integrator_rp::detailed_failure_report();
    amrex::Real largest = 0.0_rt;
    int component = 1;
#endif
    amrex::Real err = 0.0_rt;
    for (int n = 1; n <= int_neqs; ++n) {
        const amrex::Real sk = atol_for(rstate, n) +
            rtol_for(rstate, n) * amrex::max(std::abs(rstate.y(n)), std::abs(rstate.ynew(n)));
        const amrex::Real term = rstate.work(n) / sk;
        err += term * term;
#if !defined(AMREX_USE_GPU) || defined(ALLOW_GPU_PRINTF)
        if (diagnose && (std::abs(term) > largest || std::isnan(term))) {
            largest = std::abs(term);
            component = n;
        }
#endif
    }
    const auto norm = std::sqrt(err / static_cast<amrex::Real>(int_neqs));
#if !defined(AMREX_USE_GPU) || defined(ALLOW_GPU_PRINTF)
    if (diagnose) {
        rstate.rejections.last_error = norm;
        rstate.rejections.error_component = component;
        rstate.rejections.max_weighted_error = largest;
    }
#endif
    return norm;
}

template <int int_neqs>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool species_change_valid ([[maybe_unused]] rosenbrock_t<int_neqs>& rstate)
{
#ifdef STRANG
    constexpr amrex::Real increase_change_factor = 4.0_rt;
    constexpr amrex::Real decrease_change_factor = 0.25_rt;
    const amrex::Real reject_threshold = integrator_rp::X_reject_buffer() * rstate.atol_spec;

    for (int i = 1; i <= NumSpec; ++i) {
        const amrex::Real y_abs = std::abs(rstate.y(i));
        const amrex::Real ynew_abs = std::abs(rstate.ynew(i));
        if (y_abs > reject_threshold && ynew_abs > reject_threshold &&
            (ynew_abs > increase_change_factor * y_abs ||
             ynew_abs < decrease_change_factor * y_abs)) {
#if !defined(AMREX_USE_GPU) || defined(ALLOW_GPU_PRINTF)
            const auto factor = ynew_abs > y_abs ? increase_change_factor : decrease_change_factor;
            rstate.rejections.last = {rejection::species_change, i, factor * y_abs};
#endif
            return false;
        }
    }
#endif

    return true;
}

template <typename MatrixType, int int_neqs>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool matrix_is_finite (const MatrixType& matrix)
{
    for (int j = 1; j <= int_neqs; ++j) {
        for (int i = 1; i <= int_neqs; ++i) {
            const amrex::Real value = matrix(i, j);
            if (std::isnan(value) || std::isinf(value)) {
                return false;
            }
        }
    }

    return true;
}

template <typename BurnT, int int_neqs>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool valid_integrator_state ([[maybe_unused]] amrex::Real time, [[maybe_unused]] const BurnT& state,
                             rosenbrock_t<int_neqs>& rstate)
{
    const auto& y = rstate.ynew;
    for (int n = 1; n <= int_neqs; ++n) {
        const amrex::Real yn = y(n);
        if (std::isnan(yn) || std::isinf(yn)) {
#if !defined(AMREX_USE_GPU) || defined(ALLOW_GPU_PRINTF)
            rstate.rejections.last = {rejection::nonfinite, n};
#endif
            return false;
        }
    }

    const amrex::Real mod_tol = integrator_rp::reject_scale() * integrator_rp::atol_spec();
#ifdef SDC
    const amrex::Real rho_current = state.rho_orig + time * state.ydot_a[SRHO];
    const amrex::Real upper = 1.0_rt + mod_tol;
#else
    constexpr amrex::Real rho_current = 1.0_rt;
    constexpr amrex::Real upper = 1.0_rt;
#endif

    for (int n = 1; n <= NumSpec; ++n) {
        if (y(n) < -mod_tol * rho_current) {
#if !defined(AMREX_USE_GPU) || defined(ALLOW_GPU_PRINTF)
            rstate.rejections.last = {rejection::lower_bound, n, -mod_tol};
#endif
            return false;
        }
        if (y(n) > upper * rho_current) {
#if !defined(AMREX_USE_GPU) || defined(ALLOW_GPU_PRINTF)
            rstate.rejections.last = {rejection::upper_bound, n, upper};
#endif
            return false;
        }
    }

    if (y(net_ienuc) <= 0.0_rt) {
#if !defined(AMREX_USE_GPU) || defined(ALLOW_GPU_PRINTF)
        rstate.rejections.last = {rejection::energy, net_ienuc};
#endif
        return false;
    }

    return true;
}

#if !defined(AMREX_USE_GPU) || defined(ALLOW_GPU_PRINTF)
template <typename BurnT, int int_neqs>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void record_rejection (rosenbrock_t<int_neqs>& rstate, const BurnT& state,
                       amrex::Real time, amrex::Real trial_time, int stage = 0)
{
    amrex::ignore_unused(state, trial_time);
    if (integrator_rp::detailed_failure_report()) {
        auto& stats = rstate.rejections;
        auto& check = stats.last;
        if (check.reason == rejection::error) {
            check.component = stats.error_component;
            stats.rejected_norm = stats.last_error;
            stats.rejected_term = stats.max_weighted_error;
        }
        stats.counts[static_cast<int>(check.reason)]++;
        stats.stage = stage;
        stats.time = time;
        stats.h = rstate.dt;
        const int n = check.component;
        if (n > 0) {
            stats.current = rstate.y(n);
            stats.trial = rstate.ynew(n);
#ifdef SDC
            // The two conserved states correspond to different densities.
            if (n <= NumSpec) {
                const auto rho = state.rho_orig + time * state.ydot_a[SRHO];
                const auto rho_trial = state.rho_orig + trial_time * state.ydot_a[SRHO];
                constexpr auto nan = std::numeric_limits<amrex::Real>::quiet_NaN();
                stats.current = rho > 0 ? stats.current / rho : nan;
                stats.trial = rho_trial > 0 ? stats.trial / rho_trial : nan;
            }
#endif
        }
    }
}
#endif

template <typename BurnT, int int_neqs>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void evaluate_jacobian (BurnT& state, rosenbrock_t<int_neqs>& rstate, const amrex::Real time)
{
    constexpr bool in_jacobian = true;

    rhs(time, state, rstate, rstate.ak1, in_jacobian);
    rstate.n_rhs += 1;

    if (rstate.jacobian_type == 1) {
        jac(time, state, rstate, rstate.jac);
        rstate.n_jac += 1;

        if (matrix_is_finite<decltype(rstate.jac), int_neqs>(rstate.jac)) {
            return;
        }
    }

    constexpr amrex::Real UROUND = std::numeric_limits<amrex::Real>::epsilon();
    const amrex::Real sqrt_roundoff = std::sqrt(UROUND);
    amrex::Array1D<amrex::Real, 1, int_neqs> ewt;
    amrex::Array1D<amrex::Real, 1, int_neqs> ybase;

    // rhs() may clean or renormalize all components of rstate.y.
    for (int i = 1; i <= int_neqs; ++i) {
        ybase(i) = rstate.y(i);
    }

    amrex::Real fac = 0.0_rt;
    for (int i = 1; i <= int_neqs; ++i) {
        ewt(i) = 1.0_rt / (rtol_for(rstate, i) * std::abs(rstate.y(i)) + atol_for(rstate, i));
        fac += (rstate.ak1(i) * ewt(i)) * (rstate.ak1(i) * ewt(i));
    }
    fac = std::sqrt(fac / static_cast<amrex::Real>(int_neqs));

    amrex::Real R0 = 1000.0_rt * std::abs(rstate.dt) *
        UROUND * static_cast<amrex::Real>(int_neqs) * fac;
    if (R0 == 0.0_rt) {
        R0 = 1.0_rt;
    }

    for (int j = 1; j <= int_neqs; ++j) {
        const amrex::Real yj = ybase(j);
        const amrex::Real R = amrex::max(sqrt_roundoff * std::abs(yj), R0 / ewt(j));
        for (int n = 1; n <= int_neqs; ++n) {
            rstate.y(n) = ybase(n);
        }
        rstate.y(j) += R;

        rhs(time, state, rstate, rstate.work, in_jacobian);

        fac = 1.0_rt / R;
        for (int i = 1; i <= int_neqs; ++i) {
            rstate.jac.set(i, j, (rstate.work(i) - rstate.ak1(i)) * fac);
        }

        for (int n = 1; n <= int_neqs; ++n) {
            rstate.y(n) = ybase(n);
        }
    }

    rstate.n_rhs += int_neqs;
    rstate.n_jac += 1;
}

template <typename BurnT, int int_neqs>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void rhs_at (const amrex::Real time, BurnT& state, rosenbrock_t<int_neqs>& rstate,
             const amrex::Array1D<amrex::Real, 1, int_neqs>& y,
             amrex::Array1D<amrex::Real, 1, int_neqs>& ydot)
{
    amrex::Array1D<amrex::Real, 1, int_neqs> ysave;

    for (int n = 1; n <= int_neqs; ++n) {
        ysave(n) = rstate.y(n);
        rstate.y(n) = y(n);
    }

    rhs(time, state, rstate, ydot);

    for (int n = 1; n <= int_neqs; ++n) {
        rstate.y(n) = ysave(n);
    }
}

#ifdef SDC
// Evaluate the partial time derivative at fixed integrator variables.
// Probe toward tout so prescribed density evolution stays inside the burn
// interval. Use a second-order difference where two probe times are available.
template <typename BurnT, int int_neqs>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool time_derivative (const amrex::Real time, const BurnT& state,
                      rosenbrock_t<int_neqs>& rstate,
                      amrex::Array1D<amrex::Real, 1, int_neqs>& dfdt)
{
    const amrex::Real remaining = rstate.tout - time;
    const amrex::Real direction = remaining >= 0.0_rt ? 1.0_rt : -1.0_rt;
    const amrex::Real scale = amrex::max(std::abs(time), std::abs(remaining));
    const amrex::Real delta = amrex::min(
        std::cbrt(std::numeric_limits<amrex::Real>::epsilon()) * scale,
        0.5_rt * std::abs(remaining));
    amrex::Real t1 = time + direction * delta;
    if (t1 == time) {
        t1 = std::nextafter(time, rstate.tout);
    }
    const amrex::Real dt1 = t1 - time;
    if (dt1 == 0.0_rt) {
        return false;
    }
    const amrex::Real t2 = direction > 0.0_rt ?
        amrex::min(time + direction * (2.0_rt * delta), rstate.tout) :
        amrex::max(time + direction * (2.0_rt * delta), rstate.tout);
    const amrex::Real dt2 = t2 - time;

    // rhs() cleans rstate.y and updates burn-state thermodynamics. Keep each
    // probe independent and leave the caller's baseline state untouched.
    const auto ybase = rstate.y;
    BurnT probe_state = state;
    amrex::Array1D<amrex::Real, 1, int_neqs> fbase;
    amrex::Array1D<amrex::Real, 1, int_neqs> fprobe;
    constexpr bool in_jacobian = true;
    // Evaluate the baseline with the same EOS initial guess as the probes.
    // Reusing ak1 would differentiate EOS iteration/cleaning differences
    // introduced by the intervening Jacobian evaluation as well as time.
    rhs(time, probe_state, rstate, fbase, in_jacobian);
    rstate.y = ybase;
    ++rstate.n_rhs;
    probe_state = state;
    rhs(t1, probe_state, rstate, fprobe, in_jacobian);
    rstate.y = ybase;
    ++rstate.n_rhs;
    for (int n = 1; n <= int_neqs; ++n) {
        dfdt(n) = (fprobe(n) - fbase(n)) / dt1;
    }

    if (std::abs(dt2) > std::abs(dt1)) {
        probe_state = state;
        rhs(t2, probe_state, rstate, fprobe, in_jacobian);
        rstate.y = ybase;
        ++rstate.n_rhs;
        for (int n = 1; n <= int_neqs; ++n) {
            const amrex::Real slope2 = (fprobe(n) - fbase(n)) / dt2;
            dfdt(n) += (dfdt(n) - slope2) * dt1 / (dt2 - dt1);
        }
    }

    for (int n = 1; n <= int_neqs; ++n) {
        if (!std::isfinite(dfdt(n))) {
            return false;
        }
    }
    return true;
}
#endif

template <int int_neqs>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
int decompose (rosenbrock_t<int_neqs>& rstate, const amrex::Real fac)
{
    for (int j = 1; j <= int_neqs; ++j) {
        for (int i = 1; i <= int_neqs; ++i) {
            rstate.jac(i, j) = -rstate.jac(i, j);
        }
        rstate.jac(j, j) += fac;
    }

    int ierr_linpack = 0;
    if (integrator_rp::linalg_do_pivoting() == 1) {
        constexpr bool allow_pivot{true};
        dgefa<int_neqs, allow_pivot>(rstate.jac, rstate.pivot, ierr_linpack);
    } else {
        constexpr bool allow_pivot{false};
        dgefa<int_neqs, allow_pivot>(rstate.jac, rstate.pivot, ierr_linpack);
    }

    return ierr_linpack;
}

template <int int_neqs>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void solve (rosenbrock_t<int_neqs>& rstate, RArray1D& b)
{
    if (integrator_rp::linalg_do_pivoting() == 1) {
        constexpr bool allow_pivot{true};
        dgesl<int_neqs, allow_pivot>(rstate.jac, rstate.pivot, b);
    } else {
        constexpr bool allow_pivot{false};
        dgesl<int_neqs, allow_pivot>(rstate.jac, rstate.pivot, b);
    }
}

} // namespace rosenbrock

template <typename BurnT, typename Tableau>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
int rosenbrock_integrator (BurnT& state, rosenbrock_t<integrator_neqs<BurnT>()>& rstate)
{
    using C = Tableau;
    constexpr int int_neqs = integrator_neqs<BurnT>();
    static_assert(C::stages <= 8, "Rosenbrock integrator stores up to 8 stages");

    if (rstate.tout == rstate.t) {
        return IERR_SUCCESS;
    }

    for (int n = 1; n <= int_neqs; ++n) {
        if (rosenbrock::atol_for(rstate, n) <= 0.0_rt ||
            rosenbrock::rtol_for(rstate, n) <= 10.0_rt * std::numeric_limits<amrex::Real>::epsilon()) {
            return IERR_TOO_MUCH_ACCURACY_REQUESTED;
        }
    }

    rstate.n_rhs = 0;
    rstate.n_jac = 0;
    rstate.n_step = 0;

    rstate.dt = rstate.tout - rstate.t;

    const amrex::Real posneg = rstate.tout >= rstate.t ? 1.0_rt : -1.0_rt;
    const amrex::Real hmax = amrex::min(integrator_rp::ode_max_dt(),
                                        std::abs(rstate.tout - rstate.t));
    amrex::Real h = amrex::min(std::abs(rstate.dt), hmax) * posneg;

    bool reject = false;
    bool last = false;
    int nsing = 0;
    int n_reject = 0;
    amrex::Real facold = 1.0_rt;
    amrex::Real errold = 1.0_rt;
    amrex::Real hopt = h;
    amrex::Real x = rstate.t;
    amrex::Array1D<amrex::Real, 1, int_neqs> rhs_tmp;
#ifdef SDC
    amrex::Array1D<amrex::Real, 1, int_neqs> dfdt;
#endif

    const amrex::Real error_exponent = 1.0_rt / (integrator_rp::h211b_b() * integrator_rp::h211b_k());
    const amrex::Real history_exponent = -1.0_rt / integrator_rp::h211b_b();

    // main evolution loop

    // within this loop, x will be the current time and h will be the
    // step size we are attempting.  The solution at the current time
    // is rstate.y().

    while (true) {

        if (rstate.n_step > integrator_rp::ode_max_steps()) {
            rstate.t = x;
            rstate.dt = h;
            return IERR_TOO_MANY_STEPS;
        }

        if (0.1_rt * std::abs(h) <= std::abs(x) * std::numeric_limits<amrex::Real>::epsilon()) {
            rstate.t = x;
            rstate.dt = h;
            return IERR_DT_UNDERFLOW;
        }

        if (last) {
            rstate.t = x;
            rstate.dt = hopt;
            return IERR_SUCCESS;
        }

        hopt = h;
        const amrex::Real remaining = rstate.tout - x;
        if ((x + h * (1.0_rt + timestep_safety_factor) - rstate.tout) * posneg >= 0.0_rt) {
            if (std::abs(remaining) <= hmax) {
                h = remaining;
                last = true;
            } else {
                // Split the remaining interval to avoid a tiny final step.
                h = posneg * amrex::min(std::abs(h), 0.5_rt * std::abs(remaining));
            }
        }

#ifdef NSE
        // check if, during the course of integration, we hit NSE, and
        // if so, bail out.

        // we only do this after MIN_NSE_BAILOUT_STEPS to prevent us
        // from hitting this right at the start when the integrator
        // might do so wild exploration.  Also ensure we are not
        // working > tmax, so we don't need to worry about
        // extrapolating back in time.

        if (rstate.n_step > MIN_NSE_BAILOUT_STEPS && x <= rstate.tout) {
            // first we need to make the burn_t in sync

            int_to_burn(x, rstate, state);

            if (in_nse(state)) {
                rstate.t = x;
                return IERR_ENTERED_NSE;
            }
        }
#endif


        // take a step -- this loop will keep trying until a step is
        // successful or a catastrophic error is encountered.

        while (true) {
            rstate.dt = h;

            if (0.1_rt * std::abs(h) <= std::abs(x) * std::numeric_limits<amrex::Real>::epsilon()) {
                rstate.t = x;
                rstate.dt = h;
                return IERR_DT_UNDERFLOW;
            }

            const amrex::Real fac = 1.0_rt / (h * C::gamma);
            rosenbrock::evaluate_jacobian(state, rstate, x);
#if !defined(AMREX_USE_GPU) || defined(ALLOW_GPU_PRINTF)
            if (integrator_rp::stiffness_diagnostics() || integrator_rp::detailed_failure_report()) {
                rstate.stiffness.template update<int_neqs>(rstate.jac, x, h);
                if (integrator_rp::stiffness_diagnostics()) {
                    rstate.stiffness.print();
                }
            }
#endif
#ifdef SDC
            if constexpr (std::is_same_v<C, rosenbrock::rodas5p_tableau>) {
                if (!rosenbrock::time_derivative(x, state, rstate, dfdt)) {
                    rstate.t = x;
                    return IERR_BAD_STATE_IN_CORRECTOR;
                }
                for (int n = 1; n <= int_neqs; ++n) {
                    rstate.ak1(n) += h * C::d(1) * dfdt(n);
                }
            }
#endif
            int ierr_linpack = rosenbrock::decompose(rstate, fac);

            if (ierr_linpack != 0) {
#if !defined(AMREX_USE_GPU) || defined(ALLOW_GPU_PRINTF)
                rstate.rejections.last = {rosenbrock::rejection::lu};
                rosenbrock::record_rejection(rstate, state, x, x);
#endif
                nsing += 1;
                if (nsing >= 5) {
                    rstate.t = x;
                    rstate.dt = h;
                    return IERR_LU_DECOMPOSITION_ERROR;
                }
                h *= 0.5_rt;
                reject = true;
                last = false;
                continue;
            }

            rosenbrock::solve(rstate, rstate.ak1);

            bool valid_stage_state = true;
            for (int istage = 2; istage <= C::stages; ++istage) {
                auto& aki = rosenbrock::stage_vector(rstate, istage);

                amrex::constexpr_for<2, C::stages + 1>([&] (auto stage_index) {
                    if (istage == stage_index) {
                        rosenbrock::prepare_stage<stage_index, C>(rstate, h);
                    }
                });

                // intermediate stage time
                amrex::Real _time = x + C::ct(istage) * h;

                if (!rosenbrock::valid_integrator_state(_time, state, rstate)) {
#if !defined(AMREX_USE_GPU) || defined(ALLOW_GPU_PRINTF)
                    rosenbrock::record_rejection(rstate, state, x, _time, istage);
#endif
                    h *= 0.25_rt;
                    reject = true;
                    n_reject += 1;
                    last = false;
                    valid_stage_state = false;
                    break;
                }

                rosenbrock::rhs_at(x + C::ct(istage) * h, state, rstate, rstate.ynew, rhs_tmp);
                rstate.n_rhs += 1;

                for (int n = 1; n <= int_neqs; ++n) {
                    aki(n) += rhs_tmp(n);
#ifdef SDC
                    if constexpr (std::is_same_v<C, rosenbrock::rodas5p_tableau>) {
                        aki(n) += h * C::d(istage) * dfdt(n);
                    }
#endif
                }
                rosenbrock::solve(rstate, aki);
            }

            if (! valid_stage_state) {
                continue;
            }

            for (int n = 1; n <= int_neqs; ++n) {
                amrex::Real y_update = 0.0_rt;
                amrex::Real err = 0.0_rt;

                amrex::constexpr_for<1, C::stages + 1>([&] (auto istage) {
                    const amrex::Real aki = rosenbrock::stage_vector<istage>(rstate)(n);
                    if constexpr (C::b(istage) != 0.0_rt) {
                        y_update += C::b(istage) * aki;
                    }
                    if constexpr (C::e(istage) != 0.0_rt) {
                        err += C::e(istage) * aki;
                    }
                });

                rstate.ynew(n) = rstate.y(n) + y_update;
                rstate.work(n) = err;
            }

            rstate.n_step += 1;

            amrex::Real _time = x + h;
            if (!rosenbrock::valid_integrator_state(_time, state, rstate)) {
#if !defined(AMREX_USE_GPU) || defined(ALLOW_GPU_PRINTF)
                rosenbrock::record_rejection(rstate, state, x, _time);
#endif
                reject = true;
                n_reject += 1;
                last = false;
                h *= 0.25_rt;
                continue;
            }

            const bool valid_update = rosenbrock::species_change_valid(rstate);
            constexpr amrex::Real err_min = 1.e-10_rt;
            amrex::Real err = rosenbrock::error_norm(rstate);
            amrex::Real controller_fac = amrex::Clamp(
                std::pow(1.0_rt / amrex::max(err, err_min), error_exponent) *
                std::pow(1.0_rt / amrex::max(errold, err_min), error_exponent) *
                std::pow(facold, history_exponent),
                integrator_rp::h211b_fac_min(), integrator_rp::h211b_fac_max());
            facold = controller_fac;
            errold = err;

            amrex::Real hnew = h * controller_fac;

            // update the starting time and state for the next step
            // and predict the next timestep

            if (err <= 1.0_rt && valid_update) {
#if !defined(AMREX_USE_GPU) || defined(ALLOW_GPU_PRINTF)
                if (integrator_rp::detailed_failure_report()) {
                    rstate.rejections.accepted_error = err;
                }
#endif
                for (int n = 1; n <= int_neqs; ++n) {
                    rstate.y(n) = rstate.ynew(n);
                }
                x += h;

                if (std::abs(hnew) > hmax) {
                    hnew = posneg * hmax;
                }
                if (reject) {
                    hnew = posneg * amrex::min(std::abs(hnew), std::abs(h));
                }
                reject = false;
                n_reject = 0;
                h = hnew;
                break;
            }

            // if we made it here, then we've failed
            // cut the timestep in prep for trying again

#if !defined(AMREX_USE_GPU) || defined(ALLOW_GPU_PRINTF)
            if (valid_update) {
                rstate.rejections.last = {rosenbrock::rejection::error};
            }
            rosenbrock::record_rejection(rstate, state, x, _time);
#endif
            reject = true;
            n_reject += 1;
            last = false;
            if (n_reject >= 2) {
                hnew *= integrator_rp::h211b_reduction_fac();
            }
            if (valid_update) {
                h = posneg * amrex::min(std::abs(hnew),
                                         integrator_rp::h211b_reduction_fac() * std::abs(h));
            } else {
                h *= 0.25_rt;
            }
        }
    }
}

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
int rosenbrock_integrator (BurnT& state, rosenbrock_t<integrator_neqs<BurnT>()>& rstate)
{
    if (integrator_rp::rosenbrock_tableau() == 1) {
        return rosenbrock_integrator<BurnT, rosenbrock::ros2s_tableau>(state, rstate);
    }

    return rosenbrock_integrator<BurnT, rosenbrock::rodas5p_tableau>(state, rstate);
}

#endif
