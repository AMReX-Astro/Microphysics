#ifndef ADAPTIVE_QSS_H
#define ADAPTIVE_QSS_H

// Included after the shared QSS predictor and corrector.
namespace adaptive_qss {

using Real = amrex::Real;
using Rates = amrex::Array1D<Real, 1, NumSpec>;

// Only a split RHS gives a turnover frequency before cancellation.
#ifdef NEW_NETWORK_IMPLEMENTATION
constexpr bool has_split_rates = true;
#else
constexpr bool has_split_rates = false;
#endif
constexpr int components = NumSpec + (has_split_rates ? 0 : 1);
// For a net-only RHS the energy increment includes any weak losses.
// Carry it through the same linear combinations as X, but keep dot
// products in composition space so the units of energy do not matter.
using Vector = amrex::GpuArray<Real, components>;
constexpr int stages = 18;
constexpr int wide_stride = 32;

AMREX_GPU_HOST_DEVICE AMREX_INLINE
Real dot (const Vector& x, const Vector& y)
{
    Real sum = 0;
    for (int j = 0; j < NumSpec; ++j) {
        sum += x[j] * y[j];
    }
    return sum;
}

// Subtract the physical change predicted by the starting weak source.
// Normalizing the mass fractions alone cannot detect charge drift.
template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
Real charge_defect (const BurnT& before, const BurnT& after,
                    const Rates& gain, const Rates& loss, Real interval)
{
    Real defect = 0;
    for (int j = 0; j < NumSpec; ++j) {
        Real dx = after.xn[j] - before.xn[j];
        defect += (zion[j] / aion[j]) * (dx - interval * (gain(j+1) - loss(j+1)));
    }
    return std::abs(defect);
}

// One forward QSS pair. Count RHS calls even when discarding a trial.
// The first pair can reuse the rates at the beginning of the outer step.
template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool forward_pair (BurnT& state, Real step, Real tolerance, bool startup,
                   bool cached, Rates loss, Rates gain, Real heat, int& calls)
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
        Real z = step * loss(j+1) / amrex::max(old.xn[j], integrator_rp::SMALL_X_SAFE);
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
        Real x = state.xn[j];
        Real diff = std::abs(pred.xn[j] - x);
        if (!amrex::Math::isfinite(diff) || x < 0) {
            return false;
        }
        if (old.xn[j] >= integrator_rp::atol_spec) {
            if (diff / amrex::max(x, 1.e-5_rt) > tolerance) {
                return false;
            }
        } else if ((startup && diff > integrator_rp::atol_spec) || (!has_split_rates && diff > 1.e-9_rt)) {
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
bool extrapolate (BurnT& state, const Vector* samples, const Vector* increments, Real ratio)
{
    constexpr Real cutoff = 1.e-11_rt;
    constexpr int last = stages - 1;
    Vector basis[stages-2], images[stages-2], curvature, anchor, endpoint;
    for (int j = 0; j < components; ++j) {
        curvature[j] = increments[last][j] - increments[last-1][j];
        anchor[j] = samples[last][j] + (ratio - last - 1) * increments[last][j];
    }
    endpoint = anchor;
    int k = 0;
    for (int i = last - 1; i >= 1; --i) {
        for (int j = 0; j < components; ++j) {
            basis[k][j] = increments[i][j] - increments[i-1][j] -
                          increments[last][j] + increments[last-1][j];
            Real projected = samples[i][j] + (ratio - i - 1) * increments[i][j];
            images[k][j] = projected - anchor[j];
        }
        for (int l = 0; l < k; ++l) {
            Real w = dot(basis[k], basis[l]);
            for (int j = 0; j < components; ++j) {
                basis[k][j] -= w * basis[l][j];
                images[k][j] -= w * images[l][j];
            }
        }
        Real len = std::sqrt(dot(basis[k], basis[k]));
        if (len < cutoff) {
            continue;
        }
        for (int j = 0; j < components; ++j) {
            basis[k][j] /= len;
            images[k][j] /= len;
        }
        Real w = dot(curvature, basis[k]);
        for (int j = 0; j < components; ++j) {
            endpoint[j] -= w * images[k][j];
        }
        ++k;
    }

    if constexpr (!has_split_rates) {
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

// Recompute the nuclear energy from the accepted composition increment.
// Integrating the sampled energy rate over the projected interval can
// otherwise leave temperature inconsistent with the composition.
template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool update_energy (const BurnT& start, BurnT& state, [[maybe_unused]] Real interval,
                    bool use_corrector)
{
#ifdef NEW_NETWORK_IMPLEMENTATION
    // At very low turnover the corrector avoids subtracting nearly
    // identical mass fractions. For a net RHS always retain the integrated
    // energy source, which can include network-specific weak losses.
    if (!use_corrector) {
        Real nu = 0;
#ifdef NEUTRINOS
        Real dT = 0, drho = 0, dA = 0, dZ = 0;
        neutrino_cooling<0>(state.T, state.rho, state.abar, state.zbar, nu, dT, drho, dA, dZ);
#endif
        state.e = start.e - interval * nu;
        // Ask the network for energy per unit molar abundance change.
        // Some networks prescribe a density-dependent Q value.
        RHS::rhs_state_t<Real> rhs_state;
        RHS::fill_rhs_state(start, rhs_state);
        amrex::constexpr_for<1, NumSpec+1>([&] (auto n) {
            constexpr int species = n;
            Real q = RHS::ener_gener_rate<species>(rhs_state, 1.0_rt);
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
bool advance (BurnT& state, const BurnT& start, Real time, Real duration, Real& interval,
              const Rates& loss, const Rates& gain, Real heat, int& calls)
{
    // A split RHS retains turnover information near equilibrium.
    // A net-only RHS gives a lower bound, so the trial window must
    // also adapt to rejected forward pairs.
    Real turnover = 0;
    for (int n = 1; n <= NumSpec; ++n) {
        turnover += loss(n);
    }
    if (!amrex::Math::isfinite(turnover) || turnover < 0) {
        return false;
    }
    Real spacing = 1.4_rt / amrex::max(turnover, 1.e-40_rt);
    const Real initial = interval;
    bool startup = time == 0 && duration <= integrator_rp::ode_max_dt &&
                   turnover * duration <= 1.e-3_rt;
    if (startup) {
        interval = duration;
    }

    // Direct steps cover the whole interval. For long intervals sample
    // just the beginning, then extrapolate the slow composition change.
    int parts = startup ? 1 : 2;
    int stride = 1;
    Vector increments[stages], samples[stages];
    auto sampled = start;
    Real cached_spacing = 0;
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
        const Real sample = spacing * stride;
        const bool project = interval > stages * sample;
        const int count = project ? stages :
            amrex::max(1, amrex::min(stages, static_cast<int>(std::ceil(interval / sample))));
        const Real h = project ? sample : interval / count;
        const int split = amrex::max(parts, stride);
        const Real step = h / split;
        const Real tolerance = (project ? 0.75_rt : 0.15_rt) * integrator_rp::predictor_corrector_tolerance;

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
                    if constexpr (!has_split_rates) {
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
            if (!has_split_rates && !startup) {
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
            if (has_split_rates && stride == 1 && interval > stages * wide_stride * spacing) {
                Real change = 0;
                for (int j = 0; j < NumSpec; ++j) {
                    change += std::abs(increments[stages-1][j]);
                }
                if (change < 3.e-7_rt) {
                    stride = wide_stride;
                    continue;
                }
            }
            sampled = state;
            cached_spacing = h;
            cached_split = split;
            if (!extrapolate(state, samples, increments, interval / h)) {
                if (stride > 1 && interval * integrator_rp::dt_cut_factor <= stages * stride * spacing) {
                    stride = 1;
                    parts = 2;
                }
                interval *= integrator_rp::dt_cut_factor;
                continue;
            }
            Real drift = -1;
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
        const bool use_corrector = has_split_rates ?
            (startup && turnover * interval < 1.e-10_rt) : !project;
        if (update_energy(start, state, interval, use_corrector)) {
            return true;
        }
        interval *= integrator_rp::dt_cut_factor;
    }
    return false;
}

} // namespace adaptive_qss
#endif
