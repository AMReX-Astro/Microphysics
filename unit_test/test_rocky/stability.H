#ifndef TEST_ROCKY_STABILITY_H
#define TEST_ROCKY_STABILITY_H

#include <rocky.H>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <vector>

namespace stability
{
using amrex::Real;

// At each grid point compare the selected free energy to all applicable
// homogeneous phases. Bound secants by the endpoint tangents in both
// coordinates, including across phase transitions where a local Hessian
// test does not apply. F is convex in volume and concave in temperature.
struct sample_t {
    Real rho{}, T{}, f{}, p{}, s{};
};

inline bool check_envelope(const rocky::material_t& m, const sample_t& q,
                           const sample_t& left, const sample_t& below)
{
    const auto tolerance = [&](Real f) {
        return 256 * std::numeric_limits<Real>::epsilon() *
               std::max({Real(1.e11), std::abs(q.f), std::abs(f)});
    };
    for (bool solid : {false, true}) {
        if (solid && q.rho < m.melt_min_rho) { continue; }
        const auto branch = rocky::single_energy(m, q.rho, q.T / rocky::kelvin_per_ev,
                                                 rocky::Model::equilibrium, solid);
        if (!(q.f <= branch.f + tolerance(branch.f))) {
            std::cerr << "Homogeneous branch below equilibrium by " << q.f - branch.f << "\n";
            return false;
        }
    }
    if (left.rho > 0) {
        const Real dv = 1 / left.rho - 1 / q.rho;
        const Real df = q.f - left.f;
        if (!(left.p * dv <= df + tolerance(left.f) && df <= q.p * dv + tolerance(left.f))) {
            std::cerr << "Volume tangent gaps " << df - left.p * dv << " " << q.p * dv - df << "\n";
            return false;
        }
    }
    if (below.T > 0) {
        const Real dt = q.T - below.T;
        const Real df = below.f - q.f;
        if (!(below.s * dt <= df + tolerance(below.f) && df <= q.s * dt + tolerance(below.f) &&
              below.s <= q.s)) {
            std::cerr << "Temperature tangent gaps " << df - below.s * dt << " " << q.s * dt - df << "\n";
            return false;
        }
    }
    return true;
}

// Exercise narrow coexistence intervals missed by a rectangular grid.
// Sample temperatures on both sides of the critical and triple points.
inline bool check_off_grid(rocky::Material id, std::mt19937_64& rng)
{
    const bool mantle = id == rocky::Material::forsterite;
    const auto& m = mantle ? rocky::data::mantle_fit : rocky::data::core_fit;
    const auto& limits = mantle ? rocky::mantle_limits : rocky::core_limits;
    const rocky::Analytic model(id);
    std::uniform_real_distribution<Real> uniform(0, 1);
    int count = 0;
    for (int i = 0; i < 8000; ++i) {
        Real T = 250 * std::pow(180., uniform(rng));
        if (i % 5 == 1 || i % 5 == 2) {
            const Real center = i % 5 == 1 ? limits.critical_T : limits.triple_T;
            const Real sign = uniform(rng) < 0.5 ? -1 : 1;
            const Real offset = std::pow(10., -14 + 11 * uniform(rng));
            T = (center + sign * offset) * rocky::kelvin_per_ev;
        }
        const auto row = model.isotherm(T);
        const rocky::isotherm_t line(m, limits, T / rocky::kelvin_per_ev);
        for (int j = 0; j < 128; ++j) {
            Real rho = 1.e-6 * std::pow(1.5e7, uniform(rng));
            if (j % 4 == 1 && line.vapor) {
                rho = std::lerp(line.vapor->low.rho, line.vapor->high.rho, uniform(rng));
            } else if (j % 4 == 2 && line.melt) {
                rho = std::lerp(line.melt->low.rho, line.melt->high.rho, uniform(rng));
            } else if (j % 4 == 3) {
                const Real sign = uniform(rng) < 0.5 ? -1 : 1;
                rho = m.rho_cold * (1 + sign * std::pow(10., -15 + 14 * uniform(rng)));
            }
            if (rho < 1.e-6 || rho > 15) { continue; }
            const auto q = row.evaluate(rho);
            const sample_t point{rho, T, row.helmholtz_free_energy(rho).energy.f, q.p, q.s};
            if (!(q.p > 0 && q.cs > 0 && check_envelope(m, point, {}, {}))) {
                std::cerr << "Off-grid failure at " << std::setprecision(17) << rho << " " << T << "\n";
                return false;
            }
            ++count;
        }
    }
    std::cout << count << " off-grid states passed\n";
    return true;
}

// Below the impact grid the dilute gas can coexist with a much
// denser phase. Audit the selected branch, including both joins.
inline bool check_vapor(const rocky::material_t& m, const rocky::Isotherm& row, Real T)
{
    Real last = 0;
    for (int i = 0; i <= 128; ++i) {
        const Real rho = m.gas_density * std::pow(m.fit_density / m.gas_density, i / 128.);
        const auto q = row.evaluate(rho);
        const auto f = row.helmholtz_free_energy(rho).energy.f;
        const auto fluid = rocky::single_energy(m, rho, T / rocky::kelvin_per_ev,
                                                rocky::Model::equilibrium, false);
        if (!(q.p > 0 && q.p >= last * (1 - 1.e-12) && q.cv > 0 && q.dpdr >= 0 &&
              q.cs > 0 && f <= fluid.f + 1.e-12 * std::max(Real(1.e11), std::abs(f)))) {
            std::cerr << "Dilute stability failure at " << rho << " " << T << "\n";
            return false;
        }
        last = q.p;
    }
    return true;
}

// Solve s(rho,T) = s0 without using the analytic entropy derivatives.
// Compare the pressure change along that path to the reported sound speed.
inline bool check_isentrope(const rocky::Analytic& model, Real rho, Real T, rocky::Phase phase)
{
    const auto center = model.evaluate(rho, T);
    if (center.phase != phase) { return false; }
    const auto pressure = [&](Real r) {
        Real lo = T * 0.99;
        Real hi = T * 1.01;
        for (int i = 0; i < 50; ++i) {
            const Real mid = (lo + hi) / 2;
            if (model.evaluate(r, mid).s < center.s) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        const auto q = model.evaluate(r, (lo + hi) / 2);
        if (q.phase != phase || std::abs(q.s - center.s) > 1.e-10 * std::abs(center.s)) {
            return std::numeric_limits<Real>::quiet_NaN();
        }
        return q.p;
    };
    const Real dr = 1.e-5 * rho;
    const Real slope = (pressure(rho + dr) - pressure(rho - dr)) / (2 * dr);
    const Real cs2 = center.cs * center.cs;
    if (!(std::abs(slope - cs2) < 2.e-5 * cs2)) {
        std::cerr << "Isentropic slope mismatch at " << rho << " " << T << ": "
                  << slope << " versus " << cs2 << "\n";
        return false;
    }
    return true;
}

} // namespace stability
#endif
