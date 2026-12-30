#ifndef TEST_GAMMA_LAW_H
#define TEST_GAMMA_LAW_H

#include <eos.H>
#include <test_eos.H>

inline void check_gamma_law ()
{
    using amrex::Real;
    auto close = [](Real x, Real y, Real scale) {
        return std::abs(x-y) <= 1024 * std::numeric_limits<Real>::epsilon() * scale;
    };
    test_eos_t<eos_t> ref{};
    ref.xn[0] = 1;
    ref.rho = 1.e4_rt;
    ref.T = 1.e7_rt;
    eos(eos_input_rt, ref);
    const Real m = ref.mu * C::m_u;
    const Real R = C::k_B / m;
    const Real gamma = eos_rp::eos_gamma;
    const Real cv = R / (gamma - 1);
    const Real tref = eos_rp::eos_entropy_reference_temp;
    // Thermal wavelength at the reference temperature, in cm.
    const Real lambda = std::sqrt(2 * std::numbers::pi_v<Real> * (C::hbar / m) *
                                  (C::hbar / C::k_B) / tref);
    const Real s = R * (2.5_rt - std::log((ref.rho / m) * lambda * lambda * lambda))
                   + cv * std::log(ref.T / tref);
    AMREX_ALWAYS_ASSERT(close(ref.s, s, R + std::abs(s)));
    AMREX_ALWAYS_ASSERT(close(ref.p, ref.rho * R * ref.T, ref.p));
    AMREX_ALWAYS_ASSERT(close(ref.e, cv * ref.T, ref.e));
    AMREX_ALWAYS_ASSERT(close(ref.cv, cv, cv) && close(ref.cp, cv + R, cv + R));
    AMREX_ALWAYS_ASSERT(close(ref.cs * ref.cs, gamma * R * ref.T, ref.cs * ref.cs));
    AMREX_ALWAYS_ASSERT(close(ref.dsdr, -R / ref.rho, R / ref.rho));
    AMREX_ALWAYS_ASSERT(close(ref.dsdT, cv / ref.T, cv / ref.T));
    AMREX_ALWAYS_ASSERT(close(ref.dedr, 0, ref.e / ref.rho));
    AMREX_ALWAYS_ASSERT(close(ref.dhdr, 0, ref.h / ref.rho));

    // Sample cell interiors, edges and corners. Compare against the
    // analytic ideal gas independently of the derivatives used to build it.
    const gamma_law::ideal_gas gas(m, gamma, tref);
    const auto tab = free_energy::make_table({1.e2_rt, 1.e6_rt, 1.e5_rt, 1.e9_rt, 129, 257}, gas);
    const auto view = tab.view();
    free_energy::sample sample{};
    AMREX_ALWAYS_ASSERT(!view.lookup(99, ref.T, sample));
    AMREX_ALWAYS_ASSERT(!view.lookup(ref.rho, 1.e10_rt, sample));
    for (int i = 0; i <= 100; ++i) {
        const Real r = i == 100 ? 1.e6_rt : 1.e2_rt * std::exp(std::log(1.e4_rt)*i/100);
        const Real t = i == 100 ? 1.e9_rt : 1.e5_rt * std::exp(std::log(1.e4_rt)*((37*i)%100)/100);
        AMREX_ALWAYS_ASSERT(view.lookup(r, t, sample));
        eos_t q{};
        q.rho = r;
        q.T = t;
        free_energy::thermodynamics(sample.energy, r, t, q);
        free_energy::finalize(q);
        const Real tol = 2.e-5_rt;
        AMREX_ALWAYS_ASSERT(std::abs(q.p/(r*R*t)-1) < tol);
        AMREX_ALWAYS_ASSERT(std::abs(q.e/(cv*t)-1) < tol);
        AMREX_ALWAYS_ASSERT(std::abs(q.cv/cv-1) < tol);
        AMREX_ALWAYS_ASSERT(std::abs(q.dpdr/(R*t)-1) < tol);
        AMREX_ALWAYS_ASSERT(std::abs(q.dpdT/(R*r)-1) < tol);
        AMREX_ALWAYS_ASSERT(std::abs(q.gam1/gamma-1) < tol);
    }

    for (const Real target : {-R, 0.0_rt, R}) {
        auto state = ref;
        // At the reference temperature the density for a given entropy
        // is independent of gamma, even when gamma approaches one.
        state.h = (cv + R) * tref;
        state.s = target;
        eos(eos_input_sh, state);
        AMREX_ALWAYS_ASSERT(state.converged && close(state.s, target, R));
        AMREX_ALWAYS_ASSERT(close(state.T, tref, tref));
        const Real rho = state.rho;
        state.s = target;
        state.T *= 2;
        state.rho *= 2;
        eos(eos_input_ps, state);
        AMREX_ALWAYS_ASSERT(state.converged && close(state.s, target, R));
        AMREX_ALWAYS_ASSERT(close(state.T, tref, tref) && close(state.rho, rho, rho));
    }
}
#endif
