#ifndef ACTUAL_EOS_H
#define ACTUAL_EOS_H

// Tillotson EOS for a single strengthless material. The pressure law
// uses the full specific energy. Temperature is estimated from the
// energy above the cold compression curve using a constant c_v.

#include <cmath>
#include <limits>
#include <string_view>
#include <type_traits>

#include <AMReX.H>
#include <AMReX_Algorithm.H>
#include <AMReX_Print.H>
#include <extern_parameters.H>
#include <eos_data.H>
#include <eos_type.H>

constexpr std::string_view eos_name = "tillotson";
constexpr bool EOS_NEEDS_INVERSION{};

namespace tillotson {

// Tabulate G = E/x^2, where E = e_cold/e_0 and x = rho/rho_0 - 1.
// Factoring out the double zero preserves relative accuracy near x = 0.
struct Node {
    amrex::Real g;
    amrex::Real dg;
};

constexpr int max_intervals = 1024;
inline AMREX_GPU_MANAGED Node nodes[max_intervals+1];
inline AMREX_GPU_MANAGED int intervals;
inline AMREX_GPU_MANAGED amrex::Real dx;

template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void cold_curve (T& state)
{
    const amrex::Real rho = state.rho;
    if (rho <= eos_rp::eos_rho_0 || intervals == 0) {
        state.e = 0.0_rt;
        state.dedr = 0.0_rt;
        return;
    }

    const amrex::Real x = (rho - eos_rp::eos_rho_0) / eos_rp::eos_rho_0;
    const amrex::Real end = intervals * dx;
    if (x > end) {
        // Tangent continuation preserves energy and slope at the join.
        // Beyond the table it is no longer a solution of the cold ODE.
        const auto last = nodes[intervals];
        const amrex::Real E = end * end * last.g;
        const amrex::Real slope = end * (2.0_rt * last.g + end * last.dg);
        state.e = eos_rp::eos_e_0 * (E + (x - end) * slope);
        state.dedr = eos_rp::eos_e_0 * slope / eos_rp::eos_rho_0;
        return;
    }
    const int i = amrex::min(static_cast<int>(x / dx), intervals - 1);
    const amrex::Real t = (x - i * dx) / dx;

    // Hermite interpolation with slopes in units of the grid spacing.
    const amrex::Real delta = nodes[i+1].g - nodes[i].g;
    const amrex::Real a = dx * nodes[i].dg;
    const amrex::Real b = 3.0_rt * delta - 2.0_rt * a - dx * nodes[i+1].dg;
    const amrex::Real c = a + dx * nodes[i+1].dg - 2.0_rt * delta;
    const amrex::Real g = nodes[i].g + t * (a + t * (b + t * c));
    const amrex::Real dg = (a + t * (2.0_rt * b + 3.0_rt * t * c)) / dx;

    state.e = eos_rp::eos_e_0 * x * x * g;
    state.dedr = eos_rp::eos_e_0 * x * (2.0_rt * g + x * dg) / eos_rp::eos_rho_0;
}

// Integrate de_cold/drho = P/rho^2 using the unfloored compressed law.
// Only initialization uses the integrator.
inline
void init_cold_curve ()
{
    const eos_param_t defaults{};
    auto positive = [] (amrex::Real v) { return std::isfinite(v) && v > 0; };
    auto nonnegative = [] (amrex::Real v) { return std::isfinite(v) && v >= 0; };
    if (!(positive(eos_rp::eos_rho_0) && positive(eos_rp::eos_e_0) && positive(eos_rp::eos_c_v) &&
          positive(eos_rp::eos_A) && nonnegative(eos_rp::eos_B) &&
          positive(eos_rp::eos_la) && nonnegative(eos_rp::eos_lb) &&
          nonnegative(eos_rp::eos_alpha) && nonnegative(eos_rp::eos_beta) && positive(eos_rp::eos_e_s) &&
          positive(eos_rp::eos_e_s_prime) && eos_rp::eos_e_s_prime > eos_rp::eos_e_s)) {
        // Invalid material data have no physical extrapolation. Avoid mixing
        // coefficients from different materials to repair a singular law.
        amrex::Print() << "WARNING: invalid Tillotson material. Using granite defaults.\n";
        eos_rp::eos_rho_0 = defaults.eos_rho_0;
        eos_rp::eos_e_0 = defaults.eos_e_0;
        eos_rp::eos_c_v = defaults.eos_c_v;
        eos_rp::eos_A = defaults.eos_A;
        eos_rp::eos_B = defaults.eos_B;
        eos_rp::eos_la = defaults.eos_la;
        eos_rp::eos_lb = defaults.eos_lb;
        eos_rp::eos_alpha = defaults.eos_alpha;
        eos_rp::eos_beta = defaults.eos_beta;
        eos_rp::eos_e_s = defaults.eos_e_s;
        eos_rp::eos_e_s_prime = defaults.eos_e_s_prime;
    }
    if (!positive(eos_rp::tillotson_cold_curve_max_eta - 1.0_rt) ||
        !positive(eos_rp::tillotson_cold_curve_rtol) || !positive(eos_rp::tillotson_cold_curve_temp_atol)) {
        amrex::Print() << "WARNING: invalid Tillotson table controls. Using defaults.\n";
        eos_rp::tillotson_cold_curve_max_eta = defaults.tillotson_cold_curve_max_eta;
        eos_rp::tillotson_cold_curve_rtol = defaults.tillotson_cold_curve_rtol;
        eos_rp::tillotson_cold_curve_temp_atol = defaults.tillotson_cold_curve_temp_atol;
    }

    const amrex::Real C = eos_rp::eos_A / (eos_rp::eos_rho_0 * eos_rp::eos_e_0);
    const amrex::Real D = eos_rp::eos_B / (eos_rp::eos_rho_0 * eos_rp::eos_e_0);
    auto slope = [=] (amrex::Real x, amrex::Real E) {
        const amrex::Real eta = 1.0_rt + x;
        return (eos_rp::eos_la + eos_rp::eos_lb / (1.0_rt + E / (eta * eta))) * E / eta
             + x * (C + D * x) / (eta * eta);
    };

    nodes[0] = {C / 2.0_rt, ((eos_rp::eos_la + eos_rp::eos_lb) * C / 2.0_rt + D - 2.0_rt * C) / 3.0_rt};

    for (intervals = 64; intervals <= max_intervals; intervals *= 2) {
        dx = (eos_rp::tillotson_cold_curve_max_eta - 1.0_rt) / intervals;

        // Build the table, then check energy and slope against a finer
        // integration at the quarter points and endpoints of each cell.
        bool accurate = true;
        for (int pass = 0; pass < 2; ++pass) {
            const int steps = pass == 0 ? 64 : 128;
            const amrex::Real h = dx / steps;
            amrex::Real E = 0.0_rt;
            for (int j = 1; j <= intervals * steps; ++j) {
                const amrex::Real x = j * h;
                const amrex::Real k1 = slope(x-h, E);
                const amrex::Real k2 = slope(x-h/2, E+h*k1/2);
                const amrex::Real k3 = slope(x-h/2, E+h*k2/2);
                const amrex::Real k4 = slope(x, E+h*k3);
                E += h * (k1 + 2*k2 + 2*k3 + k4) / 6;
                if (pass == 0 && j % steps == 0) {
                    const Node node{E / (x*x), (slope(x, E) - 2*E/x) / (x*x)};
                    if (!std::isfinite(node.g) || !std::isfinite(node.dg)) {
                        // No usable endpoint for extrapolation. Retain the
                        // thermal energy only, with no claim to accuracy.
                        intervals = 0;
                        amrex::Print() << "WARNING: nonfinite Tillotson table. Using zero cold energy.\n";
                        return;
                    }
                    nodes[j/steps] = node;
                } else if (pass == 1 && j % (steps/4) == 0) {
                    eos_re_t approx{};
                    approx.rho = eos_rp::eos_rho_0 * (1.0_rt + x);
                    cold_curve(approx);
                    const amrex::Real energy = eos_rp::eos_e_0 * E;
                    const amrex::Real derivative = eos_rp::eos_e_0 * slope(x, E) / eos_rp::eos_rho_0;
                    const amrex::Real error = std::abs(approx.e - energy);
                    accurate = accurate && error <= eos_rp::tillotson_cold_curve_rtol * energy &&
                        error <= eos_rp::eos_c_v * eos_rp::tillotson_cold_curve_temp_atol &&
                        std::abs(approx.dedr - derivative) <= eos_rp::tillotson_cold_curve_rtol * derivative;
                }
            }
        }
        if (intervals == max_intervals && !accurate) {
            amrex::Print() << "WARNING: Tillotson cold curve missed tolerance. Keeping finest table.\n";
        }
        if (accurate || intervals == max_intervals) {
            amrex::Print() << "Tillotson cold curve: " << intervals << " intervals through rho/rho_0 = "
                           << eos_rp::tillotson_cold_curve_max_eta << "\n";
            return;
        }
    }
}


// Both pressure branches have the form
// p = offset + rho e (a + b / omega), with omega = 1 + e / scale.
// The expanded branch has a density-dependent b.
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void branch_pressure (T& state, amrex::Real scale, amrex::Real offset,
                      amrex::Real doffset_drho, amrex::Real b, amrex::Real rho_db_drho)
{
    const amrex::Real inv_omega = scale / (scale + state.e);
    const amrex::Real g = eos_rp::eos_la + b * inv_omega;

    state.p = offset + state.rho * state.e * g;
    state.dpdr_e = doffset_drho + state.e * (g + inv_omega *
                   (rho_db_drho + 2.0_rt * b * (1.0_rt - inv_omega)));
    state.dpde = state.rho * (eos_rp::eos_la + b * inv_omega * inv_omega);

    if (state.p <= EOSData::minp) {
        state.p = EOSData::minp;
        state.dpdr_e = 0.0_rt;
        state.dpde = 0.0_rt;
    }
}


// Pressure inversion at fixed density. Each pure branch reduces to
// a quadratic in e after multiplying by (scale + e).
AMREX_GPU_HOST_DEVICE AMREX_INLINE
amrex::Real branch_energy (amrex::Real rho, amrex::Real target, amrex::Real scale,
                           amrex::Real offset, amrex::Real b)
{
    const amrex::Real a = eos_rp::eos_la;
    const amrex::Real q = (target - offset) / rho;
    if (q <= 0.0_rt) {
        return 0.0_rt;
    }
    const amrex::Real linear = (a + b) * scale - q;
    const amrex::Real disc = std::hypot(linear, 2.0_rt * std::sqrt(a * scale) * std::sqrt(q));
    return linear > 0.0_rt ? q * (2.0_rt * scale / (disc + linear)) :
                             (disc - linear) / (2.0_rt * a);
}

constexpr amrex::Real tol = 128.0_rt * std::numeric_limits<amrex::Real>::epsilon();

// Count distinct solutions, including shared endpoints and tangencies.
struct Roots {
    amrex::Real energy{};
    int count{};

    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    void add (amrex::Real e)
    {
        if (count == 0 || std::abs(e - energy) > tol * amrex::max(e, energy)) {
            energy = count == 0 ? e : amrex::min(energy, e);
            ++count;
        }
    }
};

// On each interval of fixed clipping, F = (scale + e) (p - target)
// is at most cubic. Split at its stationary points to bracket all roots,
// including tangencies. Recover the cubic about the midpoint from its
// endpoint values, midpoint value and midpoint slope.
template <typename Evaluate>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void mixed_roots (const Evaluate& evaluate, amrex::Real target, amrex::Real scale,
                  amrex::Real lo, amrex::Real hi, Roots& roots)
{
    if (hi <= lo) {
        return;
    }

    const amrex::Real half_width = (hi - lo) / 2.0_rt;
    const amrex::Real mid = lo + half_width;
    const auto center = evaluate(mid);

    // In t = (e - mid) / half_width, F = f0 + f1*t + f2*t^2 + f3*t^3.
    const amrex::Real left_value = (scale + lo) * (evaluate(lo).p - target);
    const amrex::Real right_value = (scale + hi) * (evaluate(hi).p - target);
    const amrex::Real f0 = (scale + mid) * (center.p - target);
    const amrex::Real f1 = half_width * (center.p - target + (scale + mid) * center.dpde);
    const amrex::Real f2 = (left_value + right_value) / 2.0_rt - f0;
    const amrex::Real f3 = (right_value - left_value) / 2.0_rt - f1;

    // Solve dF/dt = a*t^2 + b*t + d.
    const amrex::Real a = 3.0_rt * f3;
    const amrex::Real b = 2.0_rt * f2;
    const amrex::Real d = f1;
    amrex::Real cuts[4] = {lo};
    int n = 1;
    auto split = [&] (amrex::Real t) {
        if (t > -1.0_rt && t < 1.0_rt) {
            cuts[n++] = mid + half_width * t;
        }
    };
    const amrex::Real disc = b * b - 4.0_rt * a * d;
    if (a == 0.0_rt) {
        if (b != 0.0_rt) {
            split(-d/b);
        }
    } else if (disc > 0.0_rt) {
        const amrex::Real q = -0.5_rt * (b + std::copysign(std::sqrt(disc), b));
        split(amrex::min(q / a, d / q));
        split(amrex::max(q / a, d / q));
    }
    cuts[n++] = hi;

    for (int j = 1; j < n; ++j) {
        amrex::Real left = cuts[j-1];
        amrex::Real right = cuts[j];
        const amrex::Real fl = evaluate(left).p - target;
        const amrex::Real fr = evaluate(right).p - target;
        if (std::abs(fl) <= tol * target) {
            roots.add(left);
        }
        if (std::abs(fr) <= tol * target) {
            roots.add(right);
        }
        if ((fl < 0) == (fr < 0) || std::abs(fl) <= tol * target || std::abs(fr) <= tol * target) {
            continue;
        }
        for (int k = 0; k < 64; ++k) {
            const amrex::Real e = left + (right - left)/2;
            if (e == left || e == right) {
                break;
            }
            if ((evaluate(e).p < target) == (fl < 0)) {
                left = e;
            } else {
                right = e;
            }
        }
        roots.add(left + (right - left)/2);
    }
}

template <typename T, typename Evaluate>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool invert_pressure (T& state, const Evaluate& evaluate, amrex::Real emin,
                      amrex::Real offset_c, amrex::Real offset_e, amrex::Real b_e)
{
    const amrex::Real target = state.p;
    const amrex::Real rho = state.rho;
    const amrex::Real eta = rho / eos_rp::eos_rho_0;
    const amrex::Real scale = eos_rp::eos_e_0 * eta * eta;

    if (target == EOSData::minp) {
        // The coldest admissible plateau starts at emin or the upper
        // vaporization endpoint (where the compressed weight vanishes).
        state.e = emin;
        if (evaluate(emin).p != target && eta < 1.0_rt && emin < eos_rp::eos_e_s_prime &&
            evaluate(eos_rp::eos_e_s_prime).p == target) {
            state.e = eos_rp::eos_e_s_prime;
        }
        return evaluate(state.e).p == target;
    }
    Roots roots;
    const amrex::Real ec = (eta >= 1.0_rt || emin <= eos_rp::eos_e_s) && evaluate(emin).p == target ?
                    emin : branch_energy(rho, target, scale, offset_c, eos_rp::eos_lb);
    if (ec >= emin*(1.0_rt - tol) && (eta >= 1.0_rt || ec <= eos_rp::eos_e_s)) {
        roots.add(amrex::max(ec, emin));
    }
    if (eta < 1.0_rt) {
        const amrex::Real lo = amrex::max(emin, eos_rp::eos_e_s);
        const amrex::Real hi = eos_rp::eos_e_s_prime;
        if (lo < hi) {
            // A branch can enter or leave its pressure floor inside the mixture.
            const amrex::Real u = branch_energy(rho, EOSData::minp, scale, offset_c, eos_rp::eos_lb);
            const amrex::Real v = branch_energy(rho, EOSData::minp, scale, offset_e, b_e);
            const amrex::Real l = amrex::max(lo, amrex::min(hi, amrex::min(u, v)));
            const amrex::Real r = amrex::max(lo, amrex::min(hi, amrex::max(u, v)));
            mixed_roots(evaluate, target, scale, lo, l, roots);
            mixed_roots(evaluate, target, scale, l, r, roots);
            mixed_roots(evaluate, target, scale, r, hi, roots);
        }
        const amrex::Real ex = branch_energy(rho, target, scale, offset_e, b_e);
        if (ex >= hi && ex >= emin*(1.0_rt - tol)) {
            roots.add(amrex::max(ex, emin));
        }
    }
    // Use the coldest matching root if several exist. For unreachable
    // targets return the local floor state, never a stale input guess.
    const bool matched = roots.count > 0 && std::isfinite(roots.energy) &&
                         std::abs(evaluate(roots.energy).p - target) <= tol * target;
    state.e = matched ? roots.energy : emin;
    return matched && roots.count == 1;
}

} // namespace tillotson


inline
void actual_eos_init ()
{
    tillotson::init_cold_curve();
    EOSData::mine = 0.0_rt;
}


template <typename I>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool is_input_valid (I input)
{
    static_assert(std::is_same_v<I, eos_input_t>, "input must be an eos_input_t");

    return input == eos_input_rt || input == eos_input_re || input == eos_input_rp;
}

// Defer input conditioning to actual_eos. The generic reset would
// substitute an incoming temperature guess for invalid energy or pressure.
template <typename T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void reset_inputs (eos_input_t, T&, bool&) {}


template <typename I, typename T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void actual_eos (I input, T& state)
{
    static_assert(std::is_same_v<I, eos_input_t>, "input must be an eos_input_t");

    // Keep the caller's density for extrapolation. The extra numerical
    // bounds leave room for squared density and inverse density factors.
    const amrex::Real limit = std::sqrt(std::sqrt(std::numeric_limits<amrex::Real>::max()));
    const amrex::Real min_rho = amrex::max(EOSData::mindens, eos_rp::eos_rho_0 / (limit * limit));
    const amrex::Real max_rho = amrex::min(EOSData::maxdens, eos_rp::eos_rho_0 * limit);
    const amrex::Real rho = std::isfinite(state.rho) ?
        amrex::min(max_rho, amrex::max(min_rho, state.rho)) : min_rho;
    bool valid = rho == state.rho && tillotson::intervals > 0;
    state.rho = rho;

    // Separate cold compression energy from thermal energy.
    eos_re_t cold{};
    cold.rho = rho;
    tillotson::cold_curve(cold);
    state.cv = eos_rp::eos_c_v;
    state.dedT = state.cv;
    state.dedr = cold.dedr;
    const amrex::Real emin = cold.e + state.cv * EOSData::mintemp;

    // Density-dependent terms in the compressed and expanded pressures.
    const amrex::Real eta = rho / eos_rp::eos_rho_0;
    const amrex::Real mu = (rho - eos_rp::eos_rho_0) / eos_rp::eos_rho_0;
    const amrex::Real scale = eos_rp::eos_e_0 * eta * eta;

    // Write A*mu + B*mu^2 this way to avoid cancellation when A = B.
    amrex::Real offset_c = mu * ((eos_rp::eos_A - eos_rp::eos_B) + eos_rp::eos_B * eta);
    amrex::Real doffset_c = (eos_rp::eos_A + 2.0_rt * eos_rp::eos_B * mu) / eos_rp::eos_rho_0;
    amrex::Real offset_e = 0.0_rt;
    amrex::Real doffset_e = 0.0_rt;
    amrex::Real b_e = 0.0_rt;
    amrex::Real rho_db_e = 0.0_rt;

    valid = valid && eta <= eos_rp::tillotson_cold_curve_max_eta;
    if (eta < 1.0_rt) {
        // For B > A the polynomial becomes positive again at low density.
        // Extrapolate the separated state with zero cold stress.
        if (offset_c > 0.0_rt) {
            offset_c = 0.0_rt;
            doffset_c = 0.0_rt;
            valid = false;
        }
        const amrex::Real z = -mu / eta;
        const amrex::Real damp = std::exp(-eos_rp::eos_beta * z * z);
        const amrex::Real h = damp * std::exp(-eos_rp::eos_alpha * z);
        offset_e = eos_rp::eos_A * mu * h;
        doffset_e = eos_rp::eos_A / eos_rp::eos_rho_0 *
            (h + mu * h * (eos_rp::eos_alpha + 2.0_rt * eos_rp::eos_beta * z) / eta / eta);
        b_e = eos_rp::eos_lb * damp;
        rho_db_e = 2.0_rt * b_e * eos_rp::eos_beta * z / eta;
    }

    // Use the same pressure and partials for trial energies and the final state.
    auto pressure = [&] (amrex::Real e) {
        eos_rep_t compressed{};
        compressed.rho = rho;
        compressed.e = e;
        tillotson::branch_pressure(compressed, scale, offset_c, doffset_c, eos_rp::eos_lb, 0.0_rt);
        if (eta >= 1.0_rt || e < eos_rp::eos_e_s) {
            return compressed;
        }

        eos_rep_t expanded{};
        expanded.rho = rho;
        expanded.e = e;
        tillotson::branch_pressure(expanded, scale, offset_e, doffset_e, b_e, rho_db_e);
        if (e > eos_rp::eos_e_s_prime) {
            return expanded;
        }

        // Partial vaporization. The energy derivative also differentiates
        // the interpolation weights. Both pressures include the floor.
        const amrex::Real width = eos_rp::eos_e_s_prime - eos_rp::eos_e_s;
        const amrex::Real w = (e - eos_rp::eos_e_s) / width;
        eos_rep_t mixed{};
        mixed.rho = rho;
        mixed.e = e;
        mixed.p = EOSData::minp + (1.0_rt - w) * (compressed.p - EOSData::minp)
                               + w * (expanded.p - EOSData::minp);
        mixed.dpdr_e = (1.0_rt - w) * compressed.dpdr_e + w * expanded.dpdr_e;
        mixed.dpde = (1.0_rt - w) * compressed.dpde + w * expanded.dpde
                   + (expanded.p - compressed.p) / width;
        return mixed;
    };

    // A pressure input first determines the energy. In all other modes
    // the temperature and energy are related directly by e = e_cold + cv T.
    if (input == eos_input_rp) {
        state.e = emin;
        if constexpr (has_pressure<T>) {
            const bool unique = state.p >= EOSData::minp && state.p <= EOSData::maxp &&
                tillotson::invert_pressure(state, pressure, emin, offset_c, offset_e, b_e);
            valid = valid && unique;
        } else {
            valid = false;
        }
    }

    // Reserve headroom for p ~ rho*e and dh/drho ~ e/rho.
    const amrex::Real emax = amrex::min(EOSData::maxe,
        (std::numeric_limits<amrex::Real>::max() / 64.0_rt) * amrex::min(rho, 1.0_rt / rho));

    if (input == eos_input_rt && std::isfinite(state.T)) {
        const amrex::Real tmax = amrex::min(EOSData::maxtemp, (emax - cold.e) / state.cv);
        const amrex::Real temp = amrex::max(EOSData::mintemp, amrex::min(tmax, state.T));
        valid = valid && temp == state.T;
        state.T = temp;
        state.e = cold.e + state.cv * state.T;
    } else if ((input == eos_input_re || input == eos_input_rp) && std::isfinite(state.e)) {
        valid = valid && emin - state.e <= tillotson::tol * emin && state.e <= emax;
        state.e = amrex::max(emin, amrex::min(state.e, emax));
        state.T = state.e == emin ? EOSData::mintemp :
                  amrex::max(EOSData::mintemp, (state.e - cold.e) / state.cv);
    } else {
        // Unsupported input pairs and nonfinite values use the floor state.
        state.e = emin;
        state.T = EOSData::mintemp;
        valid = false;
    }

    if constexpr (has_pressure<T>) {
        const auto result = pressure(state.e);
        state.p = result.p;
        state.dpdr_e = result.dpdr_e;
        state.dpde = result.dpde;
        state.dpdr = state.dpdr_e + state.dpde * state.dedr;
        state.dpdT = state.dpde * state.dedT;

        // Along an adiabat de/drho = p/rho^2. Apply the numerical
        // acoustic floor only after computing the full derivative.
        const amrex::Real p_over_rho = state.p / state.rho;
        const amrex::Real work = p_over_rho / state.rho;
        const amrex::Real adiabatic = state.dpdr_e + work * state.dpde;
        // A nonpositive stiffness has no physical acoustic speed. Keep
        // the numerical floor consistent with gamma_1 for the hydro solver.
        const bool stable = std::isfinite(adiabatic) && adiabatic >= 0.0_rt;
        valid = valid && stable;
        const amrex::Real cs2 = amrex::max(stable ? adiabatic : 0.0_rt, EOSData::minp / rho);
        state.cs = std::sqrt(cs2);
        state.gam1 = cs2 / p_over_rho;

        // cp = (dh/dT)_p. Use cv as a fallback where the isotherm
        // has no locally stable pressure inversion.
        state.cp = state.cv;
        if (state.dpdr > 0.0_rt) {
            state.cp += (work - state.dedr) * state.dpdT / state.dpdr;
        }

        if constexpr (has_enthalpy<T>) {
            state.h = state.e + p_over_rho;
            state.dhdT = state.dedT + state.dpdT / state.rho;
            state.dhdr = state.dedr + state.dpdr / state.rho - work;
        }
    }

    if constexpr (has_converged<T>) {
        state.converged = valid;
    }

    // The approximate temperature model has no entropy closure.
    if constexpr (has_entropy<T>) {
        state.s = 0.0_rt;
        state.dsdT = 0.0_rt;
        state.dsdr = 0.0_rt;
    }
}

// Preserve the status of sub-floor corrections and failed inversions.
// The default direct EOS driver sets converged unconditionally.
template <has_converged T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void eos_driver (eos_input_t input, T& state)
{
    actual_eos(input, state);
}


inline
void actual_eos_finalize ()
{
}

#endif
