#ifndef ROCKY_MIXTURE_H
#define ROCKY_MIXTURE_H

#include "analytic/rocky.H"

namespace rocky {

struct mixture_state : phase_energy_t {
    Real mantle_rho{}, core_rho{};
    Real dpdx{}, dedx{};
};

// Guess log(rho_a/rho_b) when both materials have a vapor boundary
// and their saturated condensates leave space for vapor. Material a has
// the lower saturation pressure. Only the initial guess uses a linear
// vapor pressure law. The iteration evaluates both full isotherms.
AMREX_GPU_HOST_DEVICE inline Real vapor_guess(
    Real rho, Real xa, Real xb, const coexistence_t& a, const coexistence_t& b)
{
    // At the saturation pressure of a, estimate the density of vapor b.
    const Real rb = b.low.rho * (a.pressure / b.pressure);
    const Real remaining = 1 - xb*rho/rb;
    if (remaining > xa*rho/a.high.rho) {
        // If all of a evaporates, extrapolate both vapor densities
        // by the same pressure factor. Otherwise a fills the rest.
        if (remaining > xa*rho/a.low.rho) {
            return std::log(a.low.rho/rb);
        }
        return std::log(xa*rho/(remaining*rb));
    }

    // At higher pressure a condenses. Start just inside its dense
    // branch so rounding log and exp cannot put us on the plateau.
    constexpr Real pad = 1 + 128*std::numeric_limits<Real>::epsilon();
    return std::log(pad*a.high.rho/rho - xa) - std::log(xb);
}

// Immiscible materials at common pressure and temperature. At fixed
// specific volume v minimize x f1(v1,T) + y f2(v2,T) subject to
// x v1 + y v2 = v. No configurational entropy or chemical exchange.
template <typename Backend>
struct mixture {
    Real x, y; // mantle and core mass fractions

    const Backend& mantle_model;
    const Backend& core_model;

    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    mixture_state combine(Real rho, Real T, Real r, Real s,
                          const phase_energy_t& fa, const phase_energy_t& fb,
                          const Result& a, const Result& b, Real p) const
    {
        const Real A = r*r*a.dpdr;
        const Real B = s*s*b.dpdr;
        const Real D = y*A+x*B;
        // Eliminate the volume response from the Hessian.
        // These expressions remain regular with one flat phase.
        // In dilute vapor A*B and B*dpdT can underflow even when
        // each stiffness and its normalized weight are well resolved.
        const Real k = A < B ? (A/D)*B : (B/D)*A;
        const Real pt = ((x*B)/D)*a.dpdT + ((y*A)/D)*b.dpdT;
        const Real delta = a.dpdT-b.dpdT;
        const Real cv = x*a.cv+y*b.cv+T*x*y*delta*delta/D;
        const Real f = x*fa.energy.f+y*fb.energy.f;
        const Real entropy = x*a.s+y*b.s;
        const Real dv = 1/r-1/s;
        return {{potential(rho,T,f,entropy,p,cv,k/(rho*rho),pt), Phase::undetermined, k == 0},
                r, s, k*dv, a.e-b.e+(p-T*pt)*dv};
    }

    // At fixed bulk volume a melting component can exchange volume
    // with a dilute gas over less than one ulp in temperature. Recover
    // its melt fraction from energy, retaining the gas stiffness.
    AMREX_GPU_HOST_DEVICE AMREX_NO_INLINE
    bool resolve_melt(Real rho, Real T, Real dT, Real fraction, const mixture_state& cold,
                      const mixture_state& hot, mixture_state& state) const
    {
        if (x == 0 || y == 0) { return false; }
        const Real r = 1/((1-fraction)/cold.mantle_rho + fraction/hot.mantle_rho);
        const Real s = 1/((1-fraction)/cold.core_rho + fraction/hot.core_rho);
        const auto fa = mantle_model.isotherm(T).helmholtz_free_energy(r);
        const auto fb = core_model.isotherm(T).helmholtz_free_energy(s);
        const bool mantle_melt = fa.phase == Phase::melting && !fb.flat;
        const bool core_melt = fb.phase == Phase::melting && !fa.flat;
        if (!mantle_melt && !core_melt) { return false; }
        const auto a = equilibrium_result(fa, r, T);
        const auto b = equilibrium_result(fb, s, T);
        // Require pressure balance within the temperature bracket and
        // roundoff in the dense free energies. Use the gas pressure,
        // which is well resolved even very near the triple point.
        const Real noise = 512*std::numeric_limits<Real>::epsilon()*
            (r*std::abs(fa.energy.f) + s*std::abs(fb.energy.f));
        if (std::abs(a.p-b.p) > dT*std::abs(a.dpdT-b.dpdT) + noise) { return false; }
        const Real pressure = mantle_melt ? b.p : a.p;
        state = combine(rho, T, r, s, fa, fb, a, b, pressure);
        return true;
    }

    // Reuse one volume solver across the temperature inversion call sites.
    AMREX_GPU_HOST_DEVICE AMREX_NO_INLINE
    mixture_state evaluate(Real rho, Real T) const
    {
        // Build only the active isotherm in a pure cell. For a mixture
        // the first isotherm is always the mantle.
        const auto first = (x == 0 ? core_model : mantle_model).isotherm(T);
        if (x == 0 || y == 0) {
            return {first.helmholtz_free_energy(rho)};
        }
        const auto& mantle = first;
        const auto core = core_model.isotherm(T);

        // u = log(rho1/rho2). Both densities remain well resolved
        // even when one volume fraction is below machine epsilon.
        // Bound trial component densities, not the bulk density.
        // This numerical bracket extends well past the audited bulk range.
        constexpr Real max_trial_density = 128;
        // Tiny tracer abundances can send a bisection trial far below
        // either saturated vapor density. The ideal gas Hessian scales
        // as 1/rho^2 there. Bound the search, preserving both abundances.
        // At 250 K even the more dilute vapor exceeds 1.e-111 g/cm^3.
        constexpr Real min_trial_density = 1.e-120;
        const Real limit = std::log(rho/min_trial_density);
        Real lo = std::max(-limit, std::log(x)-std::log(max_trial_density/rho-y));
        Real hi = std::min( limit, std::log(max_trial_density/rho-x)-std::log(y));
        Real u = std::log(mantle.reference_density()/core.reference_density());
        const auto* va = mantle.vapor_line();
        const auto* vb = core.vapor_line();
        if (va && vb && rho*(x/va->high.rho + y/vb->high.rho) < 1) {
            const Real guess = va->pressure < vb->pressure ?
                vapor_guess(rho, x, y, *va, *vb) : -vapor_guess(rho, y, x, *vb, *va);
            if (guess > lo && guess < hi) { u = guess; }
        }
        for (int iter = 0; iter < 100; ++iter) {
            const Real ratio = std::exp(u);
            const Real r = rho*(x+y*ratio);
            const Real s = rho*(y+x/ratio);
            const auto fa = mantle.helmholtz_free_energy(r);
            const auto fb = core.helmholtz_free_energy(s);
            const auto a = equilibrium_result(fa, r, T);
            const auto b = equilibrium_result(fb, s, T);
            // At low T the difference between saturation pressures can
            // be much smaller than roundoff in a condensed pressure.
            // A dense phase cannot equilibrate below its vapor pressure.
            if (va && vb && r < va->high.rho && s >= vb->high.rho && a.p < vb->pressure) {
                lo = u;
                u = (lo+hi)/2;
                continue;
            }
            if (va && vb && s < vb->high.rho && r >= va->high.rho && b.p < va->pressure) {
                hi = u;
                u = (lo+hi)/2;
                continue;
            }
            const Real residual = a.p-b.p;
            const Real A = r*r*a.dpdr;
            const Real B = s*s*b.dpdr;
            const Real D = y*A+x*B;
            // Dense phases resolve pressure to roundoff in their bulk
            // modulus. Across two distinct plateaus keep bracketing.
            const Real noise = 256*std::numeric_limits<Real>::epsilon()*
                (std::abs(a.p)+std::abs(b.p)+r*a.dpdr+s*b.dpdr);
            if (D > 0 && std::abs(residual) <= noise) {
                const Real p = r*a.dpdr < s*b.dpdr ? a.p : b.p;
                return combine(rho, T, r, s, fa, fb, a, b, p);
            }
            if (residual > 0) { hi = u; } else { lo = u; }
            const Real slope = rho*D/(r*s);
            const Real mid = (lo+hi)/2;
            Real next = mid;
            // Give Newton time to converge before forcing periodic bisection.
            if ((iter < 8 || iter%4 != 3) && std::abs(residual) < slope*(hi-lo)) {
                const Real trial = u-residual/slope;
                if (trial > lo && trial < hi) { next = trial; }
            }
            u = next;
        }
        fail<std::domain_error>("rocky: no resolved pressure-balanced volume split");
    }
};

} // namespace rocky
#endif
