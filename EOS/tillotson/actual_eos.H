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
#include <AMReX_Array.H>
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

struct ColdState {
    amrex::Real e;
    amrex::Real dedr;
};

AMREX_GPU_HOST_DEVICE AMREX_INLINE
ColdState cold_curve (amrex::Real rho)
{
    if (rho <= eos_rp::eos_rho_0 || intervals == 0) {
        return {0.0_rt, 0.0_rt};
    }

    const amrex::Real x = (rho - eos_rp::eos_rho_0) / eos_rp::eos_rho_0;
    const amrex::Real end = intervals * dx;
    if (x > end) {
        // Tangent continuation preserves energy and slope at the join.
        // Beyond the table it is no longer a solution of the cold ODE.
        const auto last = nodes[intervals];
        const amrex::Real E = end * end * last.g;
        const amrex::Real slope = end * (2.0_rt * last.g + end * last.dg);
        return {eos_rp::eos_e_0 * (E + (x-end) * slope), eos_rp::eos_e_0 * slope / eos_rp::eos_rho_0};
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

    return {eos_rp::eos_e_0 * x * x * g, eos_rp::eos_e_0 * x * (2.0_rt * g + x * dg) / eos_rp::eos_rho_0};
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
                    const auto approx = cold_curve(eos_rp::eos_rho_0 * (1.0_rt + x));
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


struct Pressure {
    amrex::Real p;
    amrex::Real dpdr_e;
    amrex::Real dpde;
};

// At fixed density each pure branch is
// p = offset + rho e (a + b scale / (scale + e)).
struct Branch {
    amrex::Real offset;
    amrex::Real b;

    // Positive root of the quadratic for p = target. The caller checks
    // the energy range and handles plateaus separately.
    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    amrex::Real inverse (amrex::Real target, amrex::Real rho, amrex::Real scale) const
    {
        const amrex::Real a = eos_rp::eos_la;
        const amrex::Real q = (target - offset) / rho;
        if (q <= 0.0_rt) {
            return 0.0_rt;
        }
        const amrex::Real l = (a+b)*scale - q;
        const amrex::Real disc = std::hypot(l, 2.0_rt * std::sqrt(a * scale) * std::sqrt(q));
        return l > 0.0_rt ? q * (2.0_rt * scale / (disc + l)) : (disc - l) / (2.0_rt * a);
    }
};

struct PressureLaw {
    amrex::Real rho;
    amrex::Real eta;
    amrex::Real scale;
    Branch compressed;
    Branch expanded;
    amrex::Real dc;
    amrex::Real dexpanded;
    amrex::Real db;

    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    explicit PressureLaw (amrex::Real density)
    {
        rho = density;
        eta = rho / eos_rp::eos_rho_0;
        const amrex::Real mu = (rho - eos_rp::eos_rho_0) / eos_rp::eos_rho_0;
        scale = eos_rp::eos_e_0 * eta * eta;
        // Avoid cancellation of A and B at low density for A = B.
        compressed = {mu * ((eos_rp::eos_A - eos_rp::eos_B) + eos_rp::eos_B * eta), eos_rp::eos_lb};
        dc = (eos_rp::eos_A + 2.0_rt * eos_rp::eos_B * mu) / eos_rp::eos_rho_0;
        if (eta < 1.0_rt) {
            // For B > A the polynomial becomes positive again at low
            // density. Continue the separated state with zero cold stress
            // instead. This extrapolation is outside the material model.
            if (compressed.offset > 0.0_rt) {
                compressed.offset = 0.0_rt;
                dc = 0.0_rt;
            }
            const amrex::Real z = -mu / eta;
            const amrex::Real damp = std::exp(-eos_rp::eos_beta * z * z);
            const amrex::Real h = damp * std::exp(-eos_rp::eos_alpha * z);
            expanded = {eos_rp::eos_A * mu * h, eos_rp::eos_lb * damp};
            dexpanded = eos_rp::eos_A / eos_rp::eos_rho_0 *
                (h + mu * h * (eos_rp::eos_alpha + 2.0_rt * eos_rp::eos_beta * z) / eta / eta);
            db = 2.0_rt * expanded.b * eos_rp::eos_beta * z / eta;
        }
    }

    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    Pressure branch (const Branch& law, amrex::Real doffset, amrex::Real rho_db, amrex::Real e) const
    {
        const amrex::Real w = scale / (scale + e);
        const amrex::Real g = eos_rp::eos_la + law.b * w;
        const amrex::Real p = law.offset + rho * e * g;
        if (p <= EOSData::minp) {
            return {EOSData::minp, 0.0_rt, 0.0_rt};
        }
        return {p, doffset + e * (g + w * (rho_db + 2.0_rt * law.b * (1.0_rt-w))),
                rho * (eos_rp::eos_la + law.b * w * w)};
    }

    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    Pressure operator() (amrex::Real e) const
    {
        if (eta >= 1.0_rt || e < eos_rp::eos_e_s) {
            return branch(compressed, dc, 0.0_rt, e);
        }
        if (e > eos_rp::eos_e_s_prime) {
            return branch(expanded, dexpanded, db, e);
        }
        const auto c = branch(compressed, dc, 0.0_rt, e);
        const auto x = branch(expanded, dexpanded, db, e);
        const amrex::Real width = eos_rp::eos_e_s_prime - eos_rp::eos_e_s;
        const amrex::Real w = (e - eos_rp::eos_e_s) / width;
        return {EOSData::minp + (1.0_rt-w)*(c.p-EOSData::minp) + w*(x.p-EOSData::minp),
                (1.0_rt-w)*c.dpdr_e + w*x.dpdr_e,
                (1.0_rt-w)*c.dpde + w*x.dpde + (x.p-c.p)/width};
    }

    AMREX_GPU_HOST_DEVICE
    bool invert (amrex::Real target, amrex::Real emin, amrex::Real& e) const;
};

constexpr amrex::Real tol = 128.0_rt * std::numeric_limits<amrex::Real>::epsilon();

// Count distinct solutions, including shared endpoints and tangencies.
struct Roots {
    amrex::Real energy{};
    int count{};

    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    void add (amrex::Real e)
    {
        if (count == 0 || std::abs(e-energy) > tol * amrex::max(e, energy)) {
            energy = count == 0 ? e : amrex::min(energy, e);
            ++count;
        }
    }
};

// On each mixed interval with fixed clipping, (scale+e)*(p-target)
// is at most cubic. Split it at stationary points before bracketing.
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void mixed_roots (const PressureLaw& law, amrex::Real target, amrex::Real lo, amrex::Real hi, Roots& roots)
{
    const amrex::Real width = hi-lo;
    if (width <= 0.0_rt) {
        return;
    }
    const amrex::Real mid = lo + width/2;
    // Select the clipped or analytic expression throughout this piece.
    const auto c = law.branch(law.compressed, law.dc, 0.0_rt, mid);
    const auto x = law.branch(law.expanded, law.dexpanded, law.db, mid);
    auto coefficients = [&] (const Branch& b, bool clipped) {
        const amrex::Real p0 = (clipped ? EOSData::minp : b.offset) - target;
        const amrex::Real a = clipped ? 0.0_rt : law.rho * eos_rp::eos_la;
        const amrex::Real linear = p0 + law.scale * (a + (clipped ? 0.0_rt : law.rho*b.b));
        return amrex::GpuArray<amrex::Real,3>{{p0 * law.scale + lo * (linear + lo*a),
                                         width * (linear + 2.0_rt*lo*a), width*width*a}};
    };
    const auto C = coefficients(law.compressed, c.p == EOSData::minp);
    const auto X = coefficients(law.expanded, x.p == EOSData::minp);
    const amrex::Real range = eos_rp::eos_e_s_prime - eos_rp::eos_e_s;
    const amrex::Real w = (lo-eos_rp::eos_e_s)/range;
    const amrex::Real dw = width/range;
    // Derivative with respect to t = (e-lo)/width.
    const amrex::Real a = 3.0_rt*dw*(X[2]-C[2]);
    const amrex::Real b = 2.0_rt*(C[2]+w*(X[2]-C[2])+dw*(X[1]-C[1]));
    const amrex::Real d = C[1]+w*(X[1]-C[1])+dw*(X[0]-C[0]);
    amrex::Real cuts[4] = {lo};
    int n = 1;
    auto split = [&] (amrex::Real t) {
        if (t > 0.0_rt && t < 1.0_rt) {
            cuts[n++] = lo + width*t;
        }
    };
    const amrex::Real disc = b*b-4.0_rt*a*d;
    if (a == 0.0_rt) {
        if (b != 0.0_rt) {
            split(-d/b);
        }
    } else if (disc > 0.0_rt) {
        const amrex::Real q = -0.5_rt*(b+std::copysign(std::sqrt(disc), b));
        split(amrex::min(q/a, d/q));
        split(amrex::max(q/a, d/q));
    }
    cuts[n++] = hi;

    for (int j = 1; j < n; ++j) {
        amrex::Real left = cuts[j-1];
        amrex::Real right = cuts[j];
        const amrex::Real fl = law(left).p-target;
        const amrex::Real fr = law(right).p-target;
        if (std::abs(fl) <= tol*target) {
            roots.add(left);
        }
        if (std::abs(fr) <= tol*target) {
            roots.add(right);
        }
        if ((fl < 0) == (fr < 0) || std::abs(fl) <= tol*target || std::abs(fr) <= tol*target) {
            continue;
        }
        for (int k = 0; k < 64; ++k) {
            const amrex::Real e = left + (right-left)/2;
            if (e == left || e == right) {
                break;
            }
            if ((law(e).p < target) == (fl < 0)) {
                left = e;
            } else {
                right = e;
            }
        }
        roots.add(left + (right-left)/2);
    }
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool PressureLaw::invert (amrex::Real target, amrex::Real emin, amrex::Real& e) const
{
    if (target == EOSData::minp) {
        // The coldest admissible plateau starts at emin or the upper
        // vaporization endpoint (where the compressed weight vanishes).
        e = emin;
        if ((*this)(e).p != target && eta < 1.0_rt && emin < eos_rp::eos_e_s_prime &&
            (*this)(eos_rp::eos_e_s_prime).p == target) {
            e = eos_rp::eos_e_s_prime;
        }
        return (*this)(e).p == target;
    }
    Roots roots;
    const amrex::Real ec = (eta >= 1.0_rt || emin <= eos_rp::eos_e_s) && (*this)(emin).p == target ?
                    emin : compressed.inverse(target, rho, scale);
    if (ec >= emin*(1.0_rt-tol) && (eta >= 1.0_rt || ec <= eos_rp::eos_e_s)) {
        roots.add(amrex::max(ec, emin));
    }
    if (eta < 1.0_rt) {
        const amrex::Real lo = amrex::max(emin, eos_rp::eos_e_s);
        const amrex::Real hi = eos_rp::eos_e_s_prime;
        if (lo < hi) {
            const amrex::Real u = compressed.inverse(EOSData::minp, rho, scale);
            const amrex::Real v = expanded.inverse(EOSData::minp, rho, scale);
            const amrex::Real l = amrex::max(lo, amrex::min(hi, amrex::min(u,v)));
            const amrex::Real r = amrex::max(lo, amrex::min(hi, amrex::max(u,v)));
            mixed_roots(*this, target, lo, l, roots);
            mixed_roots(*this, target, l, r, roots);
            mixed_roots(*this, target, r, hi, roots);
        }
        const amrex::Real ex = expanded.inverse(target, rho, scale);
        if (ex >= hi && ex >= emin*(1.0_rt-tol)) {
            roots.add(amrex::max(ex, emin));
        }
    }
    // Use the coldest matching root if several exist. For unreachable
    // targets return the local floor state, never a stale input guess.
    const bool matched = roots.count > 0 && std::isfinite(roots.energy) &&
                         std::abs((*this)(roots.energy).p-target) <= tol*target;
    e = matched ? roots.energy : emin;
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

    const auto cold = tillotson::cold_curve(rho);
    const amrex::Real emin = cold.e + eos_rp::eos_c_v * EOSData::mintemp;
    const tillotson::PressureLaw pressure(rho);
    // Extrapolations are usable numerical states, not validated material data.
    valid = valid && pressure.eta <= eos_rp::tillotson_cold_curve_max_eta &&
            (eos_rp::eos_B <= eos_rp::eos_A || pressure.eta >= 1.0_rt - eos_rp::eos_A / eos_rp::eos_B);

    // Reserve headroom for p ~ rho*e and dh/drho ~ e/rho.
    const amrex::Real emax = amrex::min(EOSData::maxe,
        (std::numeric_limits<amrex::Real>::max() / 64.0_rt) * amrex::min(rho, 1.0_rt/rho));
    if (input == eos_input_rt && std::isfinite(state.T)) {
        const amrex::Real tmax = amrex::min(EOSData::maxtemp, (emax - cold.e) / eos_rp::eos_c_v);
        const amrex::Real temp = amrex::max(EOSData::mintemp, amrex::min(tmax, state.T));
        valid = valid && temp == state.T;
        state.T = temp;
        state.e = cold.e + eos_rp::eos_c_v * temp;
    } else {
        // Always finish the forward evaluation, even if inversion cannot
        // match the target. Unsupported pairs and nonfinite inputs use Tmin.
        amrex::Real energy = emin;
        if (input == eos_input_re && std::isfinite(state.e)) {
            energy = state.e;
        } else if constexpr (has_pressure<T>) {
            if (input == eos_input_rp && std::isfinite(state.p) &&
                state.p >= EOSData::minp && state.p <= EOSData::maxp) {
                const bool unique = pressure.invert(state.p, emin, energy);
                valid = valid && unique;
            } else {
                valid = false;
            }
        } else {
            valid = false;
        }
        valid = valid && emin - energy <= tillotson::tol * emin && energy <= emax;
        state.e = amrex::max(emin, amrex::min(energy, emax));
        state.T = state.e == emin ? EOSData::mintemp :
                  amrex::max(EOSData::mintemp, (state.e - cold.e) / eos_rp::eos_c_v);
    }

    state.cv = eos_rp::eos_c_v;
    state.dedT = state.cv;
    state.dedr = cold.dedr;

    if constexpr (has_pressure<T>) {
        const auto [pres, dpdr_e, dpde] = pressure(state.e);
        state.p = pres;
        state.dpdr_e = dpdr_e;
        state.dpde = dpde;
        state.dpdr = dpdr_e + dpde * state.dedr;
        state.dpdT = dpde * state.dedT;

        // Along an adiabat de/drho = p/rho^2. Apply the numerical
        // acoustic floor only after computing the full derivative.
        const amrex::Real p_over_rho = pres / state.rho;
        const amrex::Real work = p_over_rho / state.rho;
        const amrex::Real adiabatic = dpdr_e + work * dpde;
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
