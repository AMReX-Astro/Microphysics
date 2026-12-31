#ifndef ROCKY_INVERSION_H
#define ROCKY_INVERSION_H

#include <limits>
#include <eos_type.H>
#include "mixture.H"

namespace rocky {

// The equilibrium potential has a corner in T at invariant phase transitions.
// At fixed volume, interpolate entropy between the two limiting phase
// combinations, preserving f and p while absorbing latent heat.
struct solution_t {
    Real T;
    mixture_state state;
    bool latent = false;
};

template <typename Backend>
AMREX_GPU_HOST_DEVICE inline solution_t invert(const mixture<Backend>& model, eos_input_t input, Real rho, Real target,
                         Real guess, Real Tmin, Real Tmax, Real tolerance, Real regularization)
{
    if (!(std::isfinite(target) && Tmin > 0 && Tmin <= Tmax && tolerance > 0)) {
        fail<std::invalid_argument>("rocky: invalid inversion inputs");
    }
    const auto at = [&](Real t) {
        return solution_t{t, model.evaluate(rho,t)};
    };
    const auto energy = [](const solution_t& q) {
        return q.state.energy.f - q.T*q.state.energy.dfdT;
    };
    Real lo = Tmin;
    Real hi = Tmax;
    Real t = guess >= lo && guess <= hi ? guess : (lo+hi)/2;
    const bool pressure = input == eos_input_rp;
    // The bulk term adds rho R T to pressure and zero to energy.
    const Real extra_dpdT = rho * regularization;
    for (int iter = 0; iter < 160; ++iter) {
        auto q = at(t);
        const auto& a = q.state.energy;
        const Real cv = -t*a.d2fdT2;
        const Real slope = pressure ? rho*rho*a.d2fdrdT + extra_dpdT : cv;
        const Real residual = (pressure ? rho*rho*a.dfdr + extra_dpdT*t : energy(q))-target;
        if (!(cv > 0 && slope > 0 && std::isfinite(slope) && std::isfinite(residual))) {
            fail<std::domain_error>("rocky: invalid thermal state during inversion");
        }
        // A very large cv during melting can hide an order-unity
        // energy residual behind a tiny Newton temperature step.
        Real scale = t*slope;
        if (pressure) {
            // A stiff branch can give a tiny Newton step even when the
            // pressure target lies far away on a vapor branch.
            scale = std::min(scale, std::abs(target));
        } else if (q.state.flat) {
            scale = std::min(scale, std::abs(a.f) + std::abs(t*a.dfdT));
        }
        if (std::abs(residual) <= tolerance*scale) { return q; }
        // Once the bracket spans only a few representable temperatures,
        // pressure resolution is limited by the local slope.
        if (pressure && hi-lo <= 8*std::numeric_limits<Real>::epsilon()*t &&
            std::abs(residual) <= tolerance*t*slope) { return q; }
        if (residual > 0) {
            if (t == Tmin) { return q; }
            hi = t;
        } else {
            if (t == Tmax) { return q; }
            lo = t;
        }

        // At a pure triple point or crossing of two material tie
        // lines, the equilibrium energy jumps at fixed volume. Resolve
        // the one-sided limits of the bracket rather than assuming
        // that only the two pure triple temperatures can occur.
        if (!pressure && hi-lo <= 1.e-12*t && lo < hi) {
            auto cold = at(lo);
            const auto hot = at(hi);
            const Real jump = energy(hot)-energy(cold);
            if (energy(cold) < target && target < energy(hot)) {
                // An unresolved melt interval can look like a jump even
                // though the other material is still compressible.
                const Real fraction = (target-energy(cold))/jump;
                solution_t melt{lo + fraction*(hi-lo), {}};
                // The bracket can be so narrow that the allowed fraction
                // error corresponds to less than roundoff in e = f - T f_T.
                const Real noise = 32*std::numeric_limits<Real>::epsilon()*
                    (std::abs(a.f) + std::abs(t*a.dfdT));
                if (model.resolve_melt(rho, melt.T, hi-lo, fraction, cold.state, hot.state, melt.state) &&
                    std::abs(energy(melt)-target) <= tolerance*jump + noise) {
                    return melt;
                }

                if (cold.state.flat && hot.state.flat && jump > 16*(hi-lo)*cv) {
                    cold.T = (lo+hi)/2;
                    auto& f = cold.state.energy;
                    f.f += (cold.T-lo)*f.dfdT;
                    f.dfdT = (f.f-target)/cold.T;
                    cold.latent = true;
                    return cold;
                }
            }
        }
        // A Newton step outside the bracket is unsafe across a phase
        // transition. Periodic bisection also bounds progress on kinks.
        // Cold saturation pressures can be exponentially small. Avoid
        // dividing by a tiny slope when the step cannot fit anyway.
        Real next = (lo+hi)/2;
        if (std::abs(residual) < (hi-lo)*slope) { next = t-residual/slope; }
        t = next > lo && next < hi && iter%3 != 2 ? next : (lo+hi)/2;
        if (t == lo || t == hi) {
            if (t == Tmin || t == Tmax) { return at(t); }
            break;
        }
    }
    fail<std::domain_error>("rocky: temperature inversion did not converge");
}

} // namespace rocky
#endif
