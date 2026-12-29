#ifndef TILLOTSON_PRESSURE_H
#define TILLOTSON_PRESSURE_H

#include <AMReX_Algorithm.H>
#include <AMReX_Array.H>
#include <eos_data.H>
#include <extern_parameters.H>
#include <cmath>
#include <limits>

namespace tillotson {
using amrex::Real;

struct Pressure {
    Real p;
    Real dpdr_e;
    Real dpde;
};

// At fixed density each pure branch is
// p = offset + rho e (a + b scale / (scale + e)).
struct Branch {
    Real offset;
    Real b;

    // Positive root of the quadratic for p = target. The caller checks
    // the energy range and handles plateaus separately.
    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    Real inverse (Real target, Real rho, Real scale) const
    {
        const Real a = eos_rp::eos_la;
        const Real q = (target - offset) / rho;
        if (q <= 0.0_rt) {
            return 0.0_rt;
        }
        const Real l = (a+b)*scale - q;
        const Real disc = std::hypot(l, 2.0_rt * std::sqrt(a * scale) * std::sqrt(q));
        return l > 0.0_rt ? q * (2.0_rt * scale / (disc + l)) : (disc - l) / (2.0_rt * a);
    }
};

struct PressureLaw {
    Real rho;
    Real eta;
    Real scale;
    Branch compressed;
    Branch expanded;
    Real dc;
    Real dexpanded;
    Real db;

    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    explicit PressureLaw (Real density)
    {
        using namespace eos_rp;
        rho = density;
        eta = rho / eos_rho_0;
        const Real mu = (rho - eos_rho_0) / eos_rho_0;
        scale = eos_e_0 * eta * eta;
        // Avoid cancellation of A and B at low density for A = B.
        compressed = {mu * ((eos_A - eos_B) + eos_B * eta), eos_lb};
        dc = (eos_A + 2.0_rt * eos_B * mu) / eos_rho_0;
        if (eta < 1.0_rt) {
            // For B > A the polynomial becomes positive again at low
            // density. Continue the separated state with zero cold stress
            // instead. This extrapolation is outside the material model.
            if (compressed.offset > 0.0_rt) {
                compressed.offset = 0.0_rt;
                dc = 0.0_rt;
            }
            const Real z = -mu / eta;
            const Real damp = std::exp(-eos_beta * z * z);
            const Real h = damp * std::exp(-eos_alpha * z);
            expanded = {eos_A * mu * h, eos_lb * damp};
            dexpanded = eos_A / eos_rho_0 * (h + mu * h * (eos_alpha + 2.0_rt * eos_beta * z) / eta / eta);
            db = 2.0_rt * expanded.b * eos_beta * z / eta;
        }
    }

    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    Pressure branch (const Branch& law, Real doffset, Real rho_db, Real e) const
    {
        const Real w = scale / (scale + e);
        const Real g = eos_rp::eos_la + law.b * w;
        const Real p = law.offset + rho * e * g;
        if (p <= EOSData::minp) {
            return {EOSData::minp, 0.0_rt, 0.0_rt};
        }
        return {p, doffset + e * (g + w * (rho_db + 2.0_rt * law.b * (1.0_rt-w))),
                rho * (eos_rp::eos_la + law.b * w * w)};
    }

    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    Pressure operator() (Real e) const
    {
        using namespace eos_rp;
        if (eta >= 1.0_rt || e < eos_e_s) {
            return branch(compressed, dc, 0.0_rt, e);
        }
        if (e > eos_e_s_prime) {
            return branch(expanded, dexpanded, db, e);
        }
        const auto c = branch(compressed, dc, 0.0_rt, e);
        const auto x = branch(expanded, dexpanded, db, e);
        const Real width = eos_e_s_prime - eos_e_s;
        const Real w = (e - eos_e_s) / width;
        return {EOSData::minp + (1.0_rt-w)*(c.p-EOSData::minp) + w*(x.p-EOSData::minp),
                (1.0_rt-w)*c.dpdr_e + w*x.dpdr_e,
                (1.0_rt-w)*c.dpde + w*x.dpde + (x.p-c.p)/width};
    }

    AMREX_GPU_HOST_DEVICE
    bool invert (Real target, Real emin, Real& e) const;
};

constexpr Real tol = 128.0_rt * std::numeric_limits<Real>::epsilon();

// Count distinct solutions, including shared endpoints and tangencies.
struct Roots {
    Real energy{};
    int count{};

    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    void add (Real e)
    {
        if (count == 0 || std::abs(e-energy) > tol * amrex::max(e, energy)) {
            energy = count == 0 ? e : amrex::min(energy, e);
            ++count;
        }
    }
};

// On each mixed interval with fixed clipping, (scale+e)*(p-target)
// is at most cubic. Split it at stationary points before bracketing.
AMREX_GPU_HOST_DEVICE inline
void mixed_roots (const PressureLaw& law, Real target, Real lo, Real hi, Roots& roots)
{
    const Real width = hi-lo;
    if (width <= 0.0_rt) {
        return;
    }
    const Real mid = lo + width/2;
    // Select the clipped or analytic expression throughout this piece.
    const auto c = law.branch(law.compressed, law.dc, 0.0_rt, mid);
    const auto x = law.branch(law.expanded, law.dexpanded, law.db, mid);
    auto coefficients = [&] (const Branch& b, bool clipped) {
        const Real p0 = (clipped ? EOSData::minp : b.offset) - target;
        const Real a = clipped ? 0.0_rt : law.rho * eos_rp::eos_la;
        const Real linear = p0 + law.scale * (a + (clipped ? 0.0_rt : law.rho*b.b));
        return amrex::GpuArray<Real,3>{{p0 * law.scale + lo * (linear + lo*a),
                                         width * (linear + 2.0_rt*lo*a), width*width*a}};
    };
    const auto C = coefficients(law.compressed, c.p == EOSData::minp);
    const auto X = coefficients(law.expanded, x.p == EOSData::minp);
    const Real range = eos_rp::eos_e_s_prime - eos_rp::eos_e_s;
    const Real w = (lo-eos_rp::eos_e_s)/range;
    const Real dw = width/range;
    // Derivative with respect to t = (e-lo)/width.
    const Real a = 3.0_rt*dw*(X[2]-C[2]);
    const Real b = 2.0_rt*(C[2]+w*(X[2]-C[2])+dw*(X[1]-C[1]));
    const Real d = C[1]+w*(X[1]-C[1])+dw*(X[0]-C[0]);
    Real cuts[4] = {lo};
    int n = 1;
    auto split = [&] (Real t) {
        if (t > 0.0_rt && t < 1.0_rt) {
            cuts[n++] = lo + width*t;
        }
    };
    const Real disc = b*b-4.0_rt*a*d;
    if (a == 0.0_rt) {
        if (b != 0.0_rt) {
            split(-d/b);
        }
    } else if (disc > 0.0_rt) {
        const Real q = -0.5_rt*(b+std::copysign(std::sqrt(disc), b));
        split(amrex::min(q/a, d/q));
        split(amrex::max(q/a, d/q));
    }
    cuts[n++] = hi;

    for (int j = 1; j < n; ++j) {
        Real left = cuts[j-1];
        Real right = cuts[j];
        const Real fl = law(left).p-target;
        const Real fr = law(right).p-target;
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
            const Real e = left + (right-left)/2;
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

AMREX_GPU_HOST_DEVICE inline
bool PressureLaw::invert (Real target, Real emin, Real& e) const
{
    using namespace eos_rp;
    if (target == EOSData::minp) {
        // The coldest admissible plateau starts at emin or the upper
        // vaporization endpoint (where the compressed weight vanishes).
        e = emin;
        if ((*this)(e).p != target && eta < 1.0_rt && emin < eos_e_s_prime &&
            (*this)(eos_e_s_prime).p == target) {
            e = eos_e_s_prime;
        }
        return (*this)(e).p == target;
    }
    Roots roots;
    const Real ec = (eta >= 1.0_rt || emin <= eos_e_s) && (*this)(emin).p == target ?
                    emin : compressed.inverse(target, rho, scale);
    if (ec >= emin*(1.0_rt-tol) && (eta >= 1.0_rt || ec <= eos_e_s)) {
        roots.add(amrex::max(ec, emin));
    }
    if (eta < 1.0_rt) {
        const Real lo = amrex::max(emin, eos_e_s);
        const Real hi = eos_e_s_prime;
        if (lo < hi) {
            const Real u = compressed.inverse(EOSData::minp, rho, scale);
            const Real v = expanded.inverse(EOSData::minp, rho, scale);
            const Real l = amrex::max(lo, amrex::min(hi, amrex::min(u,v)));
            const Real r = amrex::max(lo, amrex::min(hi, amrex::max(u,v)));
            mixed_roots(*this, target, lo, l, roots);
            mixed_roots(*this, target, l, r, roots);
            mixed_roots(*this, target, r, hi, roots);
        }
        const Real ex = expanded.inverse(target, rho, scale);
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
}
#endif
