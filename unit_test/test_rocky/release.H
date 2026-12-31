#ifndef TEST_ROCKY_RELEASE_H
#define TEST_ROCKY_RELEASE_H

#include <rocky.H>
#include <cmath>
#include <iostream>

namespace release {

using amrex::Real;

// Solve for temperature independently at each density. Along an isentrope
// de = -p dv and dp = cs^2 d(rho). Compare the integrated work and pressure
// drop with the endpoint differences, including across phase boundaries.
inline bool check(rocky::Material id, Real shock_GPa, Real rho0, Real T0, bool expect_melt)
{
    const rocky::Analytic model(id);
    const auto initial = model.evaluate(rho0, T0);
    const Real ambient_rho = id == rocky::Material::forsterite ? 3.22 : 7.51;
    const auto ambient = model.evaluate(ambient_rho, 298);
    const Real shock_work = 0.5*(initial.p+ambient.p)*(1/ambient_rho-1/rho0);
    if (!(initial.s > ambient.s && std::abs(initial.p/(shock_GPa*1.e10)-1) < 1.e-8 &&
          std::abs((initial.e-ambient.e)/shock_work-1) < 1.e-8)) {
        std::cerr << "Invalid starting state for release from " << shock_GPa << " GPa\n";
        return false;
    }

    auto previous = initial;
    Real previous_rho = rho0;
    Real work = 0;
    Real drop = 0;
    bool melted = false;
    constexpr int steps = 2048;
    for (int i = 1; i <= steps; ++i) {
        const Real rho = rho0 * std::pow(1.e-4, Real(i)/steps);
        Real lo = 250;
        Real hi = T0;
        for (int j = 0; j < 48; ++j) {
            const Real mid = (lo+hi)/2;
            if (model.evaluate(rho, mid).s < initial.s) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        auto q = model.evaluate(rho, lo);
        if (std::abs(q.s-initial.s) > 1.e-9*std::abs(initial.s)) {
            // At a triple point the entropy can lie between the two
            // one-sided limits. Interpolate the energy by the lever rule.
            const auto hot = model.evaluate(rho, hi);
            if (!(q.s < initial.s && initial.s < hot.s && q.dpdr == 0 && hot.dpdr == 0 &&
                  std::abs(hot.e-q.e-lo*(hot.s-q.s)) < 1.e-9*std::abs(q.e))) {
                std::cerr << "Release entropy mismatch at " << rho << " g/cm^3, " << lo << " K\n";
                return false;
            }
            q.e += (hot.e-q.e)*(initial.s-q.s)/(hot.s-q.s);
            q.cs = 0;
        }
        melted = melted || q.phase == rocky::Phase::melting;
        work += 0.5*(previous.p+q.p)*(1/rho-1/previous_rho);
        drop += 0.5*(previous.cs*previous.cs+q.cs*q.cs)*(previous_rho-rho);
        previous_rho = rho;
        previous = q;
    }
    const Real work_error = std::abs(work/(initial.e-previous.e)-1);
    const Real drop_error = std::abs(drop/(initial.p-previous.p)-1);
    std::cout << "Release from " << initial.p/1.e10 << " GPa, relative work and pressure errors "
              << work_error << " " << drop_error << "\n";
    return melted == expect_melt && previous.phase == rocky::Phase::condensed_vapor &&
           work_error < 1.e-4 && drop_error < 1.e-3;
}

// Principal Hugoniot states from --hugoniot. The weaker shock samples
// melting during release and the stronger one starts in the fluid.
inline bool check_paths(rocky::Material id)
{
    if (id == rocky::Material::forsterite) {
        return check(id, 200, 5.69664444112, 4752.53548576, true) &&
               check(id, 500, 6.76019469551, 16920.2128411, false);
    }
    return check(id, 220, 11.2405224788, 4157.86295122, true) &&
           check(id, 500, 12.9697045217, 13464.5901487, false);
}

}
#endif
