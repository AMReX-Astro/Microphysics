#include <rocky.H>
#include <tabulated.H>
#include "hugoniot.H"
#include "release.H"
#include "stability.H"
#include "test_free_energy.H"
#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string_view>

using amrex::Real;

// Difference the potential and both first derivatives independently.
template <typename Potential>
bool check_gradient_and_hessian(const Potential& energy, Real rho, Real T, Real h = 1.e-5)
{
    auto close = [](Real estimate, Real exact) {
        return std::abs(estimate - exact) <= 2.e-6 * std::abs(exact);
    };
    const Real dr = h * rho;
    const Real dT = h * T;
    const auto a = energy(rho, T);
    const auto rp = energy(rho + dr, T);
    const auto rm = energy(rho - dr, T);
    const auto tp = energy(rho, T + dT);
    const auto tm = energy(rho, T - dT);
    if (!(close((rp.f - rm.f) / (2 * dr), a.dfdr) &&
          close((tp.f - tm.f) / (2 * dT), a.dfdT) &&
          close((rp.dfdr - rm.dfdr) / (2 * dr), a.d2fdr2) &&
          close((tp.dfdT - tm.dfdT) / (2 * dT), a.d2fdT2) &&
          close((rp.dfdT - rm.dfdT) / (2 * dr), a.d2fdrdT) &&
          close((tp.dfdr - tm.dfdr) / (2 * dT), a.d2fdrdT))) {
        std::cerr << "Derivative mismatch at rho = " << rho << ", T = " << T << "\n";
        return false;
    }
    return true;
}

// One ionization threshold reduces the variational model to the
// closed-form Saha equation z^2/(1-z) = A exp(-I/T). Test both limits
// and the interior without using the iterative charge solver as oracle.
bool check_one_electron()
{
    constexpr Real threshold = 8;
    const Real levels[] = {threshold};
    const rocky::species_t species[] = {{1, levels}};
    auto m = rocky::data::mantle_fit;
    m.species = species;
    m.mean_Z = 1;
    const Real scale = rocky::erg_per_ev * m.atoms_per_gram;
    constexpr Real rho = 0.05;
    for (Real T : {0.01, 0.1, 1., 3., 10., 100.}) {
        const Real A = 6.e21 * std::pow(T, 1.5) / (rho * m.atoms_per_gram);
        const Real root = std::exp(0.5 * (std::log(A) - threshold / T));
        const Real z = 2 * root / (root + std::hypot(root, Real(2)));
        const Real dz = z * (1 - z) / (2 - z) * (1.5 + threshold / T) / T;
        const auto a = rocky::electronic(m, rho, T, rocky::Model::equilibrium);
        const Real cv = 1.5 * z + (1.5 * T + threshold) * dz;
        // At stationarity F/(RT) = ln(1-z) - z.
        if (!(std::abs(a.dfdr * rho / (scale * T * z) - 1) < 1.e-11 &&
              std::abs(a.f / (scale * T * (std::log1p(-z) - z)) - 1) < 1.e-11 &&
              std::abs(-T * a.d2fdT2 / (scale * cv) - 1) < 1.e-11)) {
            std::cerr << "One-electron equilibrium failure at " << T << " eV\n";
            return false;
        }
    }
    return true;
}

bool check_derivatives(rocky::Material material)
{
    // Exercise the gas contribution directly, including molecular dissociation.
    // Equilibrium phase selection can hide this branch inside the vapor dome.
    const auto& m = material == rocky::Material::forsterite ? rocky::data::mantle_fit : rocky::data::core_fit;
    const auto gas = [&](Real rho, Real T) {
        return rocky::ideal_gas(m, rho, T, rocky::dissociation(m, rho, T, false));
    };
    for (Real rho : {1.e-13, 1.e-9, 1.e-6}) {
        for (Real T : {0.1, 0.3, 1.0}) { // eV
            if (!check_gradient_and_hessian(gas, rho, T)) { return false; }
        }
    }

    // Check the electronic potential in isolation so that the lattice
    // cannot mask derivative errors when the mean charge is tiny.
    const auto electrons = [&](Real rho, Real T) {
        return rocky::electronic(m, rho, T, rocky::Model::equilibrium);
    };
    for (Real T : {0.01, 0.1, 1., 3., 10., 100., 1000.}) {
        if (!check_gradient_and_hessian(electrons, 0.05, T, 1.e-6)) { return false; }
    }

    // Smooth, partially ionized states away from phase boundaries.
    const rocky::Analytic model(material);
    const auto equilibrium = [&](Real rho, Real T) { return model.helmholtz_free_energy(rho, T); };
    for (Real rho : {0.01, 0.1}) {
        for (Real T : {1.e5, 1.e6}) { // K
            if (!check_gradient_and_hessian(equilibrium, rho, T)) { return false; }
        }
    }
    return true;
}

// At fixed T and vanishing density the atoms dissociate. Check the
// translational contribution separately because the electron gas has
// its own charge-dependent pressure and heat capacity.
bool check_dilute_limit(const rocky::material_t& m)
{
    const auto nuclear = [&](Real rho, Real T) {
        return rocky::nuclear_energy(m, rho, T, rocky::Model::equilibrium, false);
    };
    const Real R = rocky::erg_per_ev * m.atoms_per_gram;
    for (Real T : {0.2, 0.5, 2.0}) {
        constexpr Real rho = 1.e-50;
        // With w -> 1, ln Z -> bond_energy / (3 T). Dissociation
        // costs half a molecular bond per atom.
        const Real binding = m.cohesive_energy + 0.5 * R * m.bond_energy;
        const auto q = rocky::properties(nuclear(rho, T), rho, T, rocky::Phase::fluid);
        if (!(std::abs(q.p / (rho * R * T) - 1) < 1.e-11 &&
              std::abs(q.dpdr / (R * T) - 1) < 1.e-11 &&
              std::abs(q.dpdT / (rho * R) - 1) < 1.e-11 &&
              std::abs(q.cv / R - 1.5) < 1.e-11 &&
              std::abs((q.e - binding) / (R * T) - 1.5) < 1.e-11)) {
            std::cerr << "Incorrect atomic gas limit at " << T << " eV\n";
            return false;
        }
        for (Real r : {m.gas_density, std::sqrt(m.gas_density * m.fit_density), m.fit_density}) {
            if (!check_gradient_and_hessian(nuclear, r, T)) { return false; }
        }
    }
    return true;
}

bool check_cold_curve(const rocky::material_t& m)
{
    const Real r0 = m.rho_cold;
    const auto origin = rocky::cold_energy(m, r0, false);
    if (origin.f != 0 || origin.dfdr != 0 || !(origin.d2fdr2 > 0)) { return false; }
    for (Real side : {0., 2 * r0}) {
        // At one representable density step the minimum is quadratic.
        const Real rho = std::nextafter(r0, side);
        const Real dr = rho - r0;
        const auto a = rocky::cold_energy(m, rho, false);
        if (!(std::abs(a.dfdr / (origin.d2fdr2 * dr) - 1) < 1.e-11 &&
              std::abs(a.f / (0.5 * origin.d2fdr2 * dr * dr) - 1) < 1.e-11)) {
            std::cerr << "Cold minimum lost at " << r0 << " g/cm^3\n";
            return false;
        }
    }

    // Integrate the original pressure law independently of the local
    // series and the antiderivative used on the compressed branch.
    for (Real ratio : {0.5, 0.969, 0.971, 0.999, 1.001, 1.029, 1.031, 1.5, 2.0, 3.5, 4.99, 5.01}) {
        const Real rho = ratio * r0;
        constexpr int n = 1024;
        const Real h = (rho - r0) / n;
        Real sum = 0;
        for (int j = 0; j <= n; ++j) {
            const Real r = r0 + j * h;
            const auto state = r <= r0 ? rocky::expansion(m, r) : rocky::compression(m, r, false);
            const int weight = j == 0 || j == n ? 1 : (j % 2 == 0 ? 2 : 4);
            sum += weight * state.dfdr;
        }
        const Real work = sum * h / 3;
        const auto cold = rocky::cold_energy(m, rho, false);
        if (!(std::abs(cold.f - work) < 1.e-9 * std::abs(work))) {
            std::cerr << "Cold work mismatch at density ratio " << ratio << "\n";
            return false;
        }
    }
    return true;
}

// Probe the compressed solid separately from phase selection. At low T
// the leading Debye term gives cv = 3 s = (12 pi^4/5) R heat_factor (T/theta)^3.
bool check_cold_solid(const rocky::material_t& m)
{
    constexpr Real pi2 = std::numbers::pi_v<Real> * std::numbers::pi_v<Real>;
    const Real scale = (12 * pi2 * pi2 / 5) *
                       rocky::erg_per_ev * m.atoms_per_gram * m.heat_factor;
    for (Real rho : {m.rho_cold, 1.5 * m.rho_cold, 15.}) {
        const Real theta = rocky::lattice(m, rho).theta;
        for (int i = 0; i <= 300; ++i) {
            const Real ratio = std::pow(10., -6 + i / 50.);
            const Real T = theta * ratio;
            const auto q = rocky::endpoint(m, rho, T, rocky::Phase::solid).q;
            if (!(q.s > 0 && q.cv > 0 && q.dpdr > 0)) { return false; }
            if (i == 0) {
                const Real leading = scale * ratio * ratio * ratio;
                if (!(std::abs(q.cv / leading - 1) < 2.e-4 &&
                      std::abs(3 * q.s / leading - 1) < 2.e-4)) {
                    std::cerr << "Debye limit failed at " << rho << " g/cm^3\n";
                    return false;
                }
            }
        }
    }
    return true;
}

bool consistent(const rocky::Result& q, const rocky::Result& l, const rocky::Result& r,
                const rocky::Result& b, const rocky::Result& a, Real rho, Real T, Real h)
{
    const auto close = [](Real estimate, Real exact, Real scale) {
        return std::abs(estimate - exact) <= 1.e-4 * std::max(scale, std::abs(exact));
    };
    const Real fr = (r.helmholtz_free_energy(T) - l.helmholtz_free_energy(T)) / (2 * rho * h);
    const Real ft = (a.helmholtz_free_energy(T * (1 + h)) -
             b.helmholtz_free_energy(T * (1 - h))) / (2 * T * h);
    // Subtracting two cold pressures to recover a small thermal
    // derivative loses about epsilon * p / (h T) in absolute precision.
    const Real pt_noise = 8 * std::numeric_limits<Real>::epsilon() * q.p / (h * T);
    return close(rho * rho * fr, q.p, 1.e7) &&
          close(-ft, q.s, 1.e5) &&
          close((a.e - b.e) / (2 * T * h), q.cv, 1.e4) &&
          std::abs((a.p - b.p) / (2 * T * h) - q.dpdT) <= pt_noise + 1.e-4 * std::max(Real(1.e3), std::abs(q.dpdT)) &&
          close((l.s - r.s) * rho / (2 * h), q.dpdT, 1.e3) &&
          close((r.p - l.p) / (2 * rho * h), q.dpdr, 1.e7);
}

// Check the Hessian via thermodynamic observables in each phase. Scaling
// by a dimensional floor avoids dividing by zero on a flat tie line.
bool check_equilibrium(rocky::Material id, int nr, int nt)
{
    const rocky::Analytic model(id);
    std::array<int, 7> counts{};
    constexpr Real h = 1.e-5;
    int refined = 0;
    const auto& m = id == rocky::Material::forsterite ? rocky::data::mantle_fit : rocky::data::core_fit;
    std::vector<stability::sample_t> previous(nr);
    for (int j = 0; j < nt; ++j) {
        const Real T = 250 * std::pow(180., Real(j) / (nt - 1));
        const auto row = model.isotherm(T);
        const auto cooler = model.isotherm(T * (1 - h));
        const auto hotter = model.isotherm(T * (1 + h));
        if (!stability::check_vapor(m, row, T)) { return false; }
        stability::sample_t left{};
        for (int i = 0; i < nr; ++i) {
            const Real rho = 1.e-6 * std::pow(1.5e7, Real(i) / (nr - 1));
            const auto q = row.evaluate(rho);
            if (!(q.p > 0 && q.p >= left.p * (1 - 1.e-12) && q.cv > 0 &&
                  q.dpdr >= 0 && q.cs > 0 && std::isfinite(q.cs))) {
                std::cerr << "Stability failure at " << rho << " " << T << "\n";
                return false;
            }
            const stability::sample_t point{rho, T, row.helmholtz_free_energy(rho).energy.f, q.p, q.s};
            if (!stability::check_envelope(m, point, left, previous[i])) {
                std::cerr << "Free energy envelope failure at " << rho << " " << T << "\n";
                return false;
            }
            previous[i] = point;
            left = point;
            const auto l = row.evaluate(rho * (1 - h));
            const auto r = row.evaluate(rho * (1 + h));
            const auto b = cooler.evaluate(rho);
            const auto a = hotter.evaluate(rho);
            // At phase changes the two-sided Hessian need not exist.
            if (q.phase != l.phase || q.phase != r.phase || q.phase != b.phase || q.phase != a.phase) {
                continue;
            }
            ++counts[q.phase];
            if (consistent(q, l, r, b, a, rho, T, h)) { continue; }

            // The charge law has continuous first derivatives of F but
            // kinks in its gradient at half-integer occupations. Refine
            // around the center rather than averaging two heat capacities.
            ++refined;
            bool resolved = false;
            for (Real step : {1.e-6, 1.e-7, 1.e-8}) {
                if (consistent(q, row.evaluate(rho * (1 - step)), row.evaluate(rho * (1 + step)),
                               model.evaluate(rho, T * (1 - step)), model.evaluate(rho, T * (1 + step)),
                               rho, T, step)) {
                    resolved = true;
                    break;
                }
            }
            if (!resolved) {
                std::cerr << "Thermodynamic identity failure at " << rho << " " << T
                          << " phase " << q.phase << "\n";
                return false;
            }
        }
    }
    std::cout << nr * nt << " states, derivative stencils in vapor coexistence, solid, melt, fluid "
              << counts[2] << " " << counts[4] << " " << counts[5] << " " << counts[6] << ", refined " << refined << "\n";
    return counts[2] && counts[4] && counts[5] && counts[6];
}

// At low T a common tangent's change in F across the entire hydro
// density range is below one ulp. Test pressure and acoustics on their
// own scales using the neutral, dissociated ideal vapor limit instead.
bool check_cold_coexistence(rocky::Material id, const rocky::material_t& m)
{
    const rocky::Analytic model(id);
    const Real R = rocky::erg_per_ev * m.atoms_per_gram;  // per eV
    const Real binding = m.cohesive_energy + 0.5 * R * m.bond_energy;

    for (Real T : {250., 300., 350.}) {
        const Real theta = T / rocky::kelvin_per_ev;
        // Saturation pressure is negligible on the scale of the bulk
        // modulus. Find the zero-pressure solid without the phase solver.
        Real lo = 0.98 * m.rho_ref;
        Real hi = 1.02 * m.rho_ref;
        for (int i = 0; i < 50; ++i) {
            const Real rho = (lo + hi) / 2;
            if (rocky::endpoint(m, rho, theta, rocky::Phase::solid).q.p > 0) {
                hi = rho;
            } else {
                lo = rho;
            }
        }
        const auto solid = rocky::endpoint(m, hi, theta, rocky::Phase::solid);
        const auto& q = solid.q;
        if (!(std::abs(q.p) < 1.e-12 * hi * q.dpdr)) { return false; }

        // Equate the gas chemical potential to the solid free energy.
        // The gas enthalpy gives the Clapeyron slope in kelvin. At fixed
        // bulk volume the vanishing vapor mass leaves the solid's cp.
        const Real vapor_rho = std::pow(theta / m.thermal_scale, 1.5) *
                               std::exp((solid.f - binding) / (R * theta));
        const Real pressure = vapor_rho * R * theta;
        const Real latent = binding + 2.5 * R * theta - q.e;
        const Real slope = vapor_rho * latent / T;
        const Real cp = (q.cv + theta * (q.dpdT / hi) * (q.dpdT / hi) / q.dpdr) / rocky::kelvin_per_ev;
        for (Real rho : {2.e-6, 1., 0.99 * hi}) {
            const auto state = model.evaluate(rho, T);
            const Real cs = slope * std::sqrt(T / cp) / rho;
            if (!(state.phase == rocky::Phase::condensed_vapor && state.dpdr == 0 &&
                  std::abs(state.p / pressure - 1) < 1.e-9 &&
                  std::abs(state.dpdT / slope - 1) < 1.e-9 &&
                  std::abs(state.cv / cp - 1) < 1.e-9 &&
                  std::abs(state.cs / cs - 1) < 1.e-9)) {
                std::cerr << "Cold coexistence mismatch at " << rho << " g/cm^3, " << T << " K\n";
                return false;
            }
        }
    }
    return true;
}

// Both coexistence solves must find the same liquid at the triple point.
// The ordinary boundary test scales pressure errors for compressed matter,
// which would hide a mismatch larger than the entire saturation pressure.
bool check_triple_point(const rocky::material_t& m, const rocky::phase_limits_t& limits)
{
    const rocky::isotherm_t row(m, limits, limits.triple_T);
    if (!row.vapor || !row.melt || row.vapor->dense_phase != rocky::Phase::fluid) {
        return false;
    }
    // Reevaluate the homogeneous branches independently of the stored
    // tangent so the pressure and Gibbs comparisons probe the actual fit.
    const auto vapor = rocky::endpoint(m, row.vapor->low.rho, row.T, rocky::Phase::fluid);
    const auto liquid = rocky::endpoint(m, row.vapor->high.rho, row.T, rocky::Phase::fluid);
    const auto melt = rocky::endpoint(m, row.melt->low.rho, row.T, rocky::Phase::fluid);
    const auto solid = rocky::endpoint(m, row.melt->high.rho, row.T, rocky::Phase::solid);
    // The pressure resolution at each dense endpoint scales with its
    // bulk modulus. Allow for rounding in the cold and thermal terms.
    constexpr Real tolerance = 64 * std::numeric_limits<Real>::epsilon();
    for (const auto& state : {melt, solid, liquid}) {
        const Real dp = state.q.p - vapor.q.p;
        const Real dg = state.gibbs() - vapor.gibbs();
        if (!(state.q.p > 0 && std::abs(dp) < tolerance * state.rho * state.q.dpdr &&
              std::abs(dg) < tolerance * state.q.dpdr)) {
            std::cerr << "Triple point mismatch at " << row.T << " eV, dp = " << dp
                      << ", dg = " << dg << "\n";
            return false;
        }
    }
    // On either side of the triple point the stable tie lines change.
    // Above it, a liquid interval must separate the two coexistence regions.
    constexpr Real offset = 1.e-10; // eV
    const rocky::isotherm_t below(m, limits, limits.triple_T - offset);
    const rocky::isotherm_t above(m, limits, limits.triple_T + offset);
    return below.vapor && below.vapor->dense_phase == rocky::Phase::solid && !below.melt &&
           above.vapor && above.melt && above.vapor->high.rho < above.melt->low.rho &&
           vapor.rho < liquid.rho && liquid.rho < solid.rho &&
           std::abs(liquid.rho - melt.rho) < tolerance * liquid.rho;
}

// Recover the critical point from the unmodified fluid potential. Starting
// at the upstream knot avoids feeding the calibrated solution to the test.
// For K = dp/drho, solve K = K_rho = 0. The first Newton equation decouples
// at the root because K_rho vanishes there.
bool check_critical_point(const rocky::material_t& m, const rocky::phase_limits_t& limits)
{
    Real rho = m.saturation.front().condensed;
    Real T = m.saturation.front().T;
    const auto stiffness = [&](Real r, Real t) {
        return rocky::endpoint(m, r, t, rocky::Phase::fluid).q.dpdr;
    };
    for (int i = 0; i < 5; ++i) {
        const Real dt = T * 1.e-5;
        const Real dT = -2 * dt * stiffness(rho, T) /
                        (stiffness(rho, T + dt) - stiffness(rho, T - dt));
        T += dT;
        const Real h = rho * 1.e-4;
        const Real left = stiffness(rho - h, T);
        const Real right = stiffness(rho + h, T);
        const Real slope = (8 * (right - left) - stiffness(rho + 2 * h, T) +
                            stiffness(rho - 2 * h, T)) / (12 * h);
        const Real curvature = (left - 2 * stiffness(rho, T) + right) / (h * h);
        const Real dr = -slope / curvature;
        rho += dr;
        if (curvature > 0 && std::abs(dT) < 1.e-14 && std::abs(dr) < 1.e-9) {
            return std::abs(T - limits.critical_T) < 1.e-14 &&
                   std::abs(rho - limits.critical_rho) < 1.e-9;
        }
    }
    return false;
}

// Independent inputs from ANEOS2, ANEOS3 and ANEOS4 in the two
// Stewart decks. These are calibration targets, not experimental errors.
bool check_material_fit(rocky::Material id, const rocky::phase_limits_t& limits)
{
    const bool mantle = id == rocky::Material::forsterite;
    const Real rho = mantle ? 3.22 : 7.51;
    const Real bulk = mantle ? 1.10e12 : 1.51e12;
    const Real melt_T = mantle ? 2163 : 1600;
    const Real latent = mantle ? 1.e10 : 2.47e9;
    const Real ratio = mantle ? 0.935 : 0.962;
    const rocky::Analytic model(id);
    const auto ambient = model.evaluate(rho, 298);
    // Express the residual pressure as a relative density correction.
    // The equilibrium model uses a more accurate Debye integral than
    // the approximation used to fit the original coefficients.
    const Real strain = (ambient.p - 1.e6) / bulk;
    const auto& m = mantle ? rocky::data::mantle_fit : rocky::data::core_fit;
    const Real T = limits.triple_T;
    const auto pair = rocky::melt_boundary(m, T, rocky::melt_crossing(m, T));
    const Real heat = T * (pair.low.q.s - pair.high.q.s);
    if (!(ambient.phase == rocky::Phase::solid && std::abs(strain) < 2.e-8 &&
          std::abs(ambient.dpdr * rho / bulk - 1) < 2.e-7 &&
          std::abs(T * rocky::kelvin_per_ev - melt_T) < 1.e-4 &&
          std::abs(heat / latent - 1) < 1.e-6 &&
          std::abs(pair.low.rho / pair.high.rho - ratio) < 1.e-7)) {
        std::cerr << "Material fit mismatch at reference density " << rho
                  << ", residual strain " << strain << ", latent heat " << heat << "\n";
        return false;
    }
    return true;
}

bool check_boundaries(rocky::Material id)
{
    const auto& m = id == rocky::Material::forsterite ? rocky::data::mantle_fit : rocky::data::core_fit;
    const auto& limits = id == rocky::Material::forsterite ? rocky::mantle_limits : rocky::core_limits;
    const rocky::Analytic model(id);
    if (!check_material_fit(id, limits)) { return false; }
    if (!check_cold_curve(m) || !check_cold_solid(m) || !check_dilute_limit(m)) { return false; }
    if (!check_cold_coexistence(id, m)) { return false; }
    if (!check_triple_point(m, limits) || !check_critical_point(m, limits)) {
        std::cerr << "Phase limits failed for material " << static_cast<int>(id) << "\n";
        return false;
    }
    if (!stability::check_isentrope(model, 1.3 * m.rho_ref, 1000, rocky::Phase::solid) ||
        !stability::check_isentrope(model, 0.1, 15000, rocky::Phase::fluid)) { return false; }
    // A near-endpoint sample from the off-grid stress test. Subtracting
    // two screened cold primitives put the melt above the liquid here.
    if (id == rocky::Material::forsterite) {
        constexpr Real rho = 7.2657059322910476;
        constexpr Real T = 6032.6114187943704;
        const auto point = model.isotherm(T).helmholtz_free_energy(rho);
        const auto q = model.evaluate(rho, T);
        if (point.phase != rocky::Phase::melting ||
            !stability::check_envelope(m, {rho, T, point.energy.f, q.p, q.s}, {}, {})) {
            return false;
        }
    }
    for (Real T : {250., 1500., 2500., 4000., 5500., 7000., 9000.}) {
        const auto row = model.isotherm(T);
        const Real theta = T / rocky::kelvin_per_ev;
        const rocky::isotherm_t line(m, limits, theta);
        for (const auto& pair : {line.vapor, line.melt}) {
            if (!pair || pair->high.rho > 15) { continue; }
            const auto lo = rocky::endpoint(m, pair->low.rho, theta, rocky::Phase::fluid);
            const auto hi = rocky::endpoint(m, pair->high.rho, theta, pair->dense_phase);
            const Real midpoint = (lo.rho + hi.rho) / 2;
            const auto mid = row.evaluate(midpoint);
            if (T == 4000 && !stability::check_isentrope(model, midpoint, T,
                    lo.q.phase == hi.q.phase ? rocky::Phase::condensed_vapor : rocky::Phase::melting)) {
                return false;
            }
            // Check the saturation slope on its own scale. At low T
            // absolute pressure tolerances can hide orders of magnitude.
            const Real dt = 1.e-6 * T;
            const Real slope = (model.evaluate(midpoint, T + dt).p -
                                model.evaluate(midpoint, T - dt).p) / (2 * dt);
            const Real latent = lo.q.e - hi.q.e + lo.q.p * (1 / lo.rho - 1 / hi.rho);
            const Real clapeyron = latent / (T * (1 / lo.rho - 1 / hi.rho));
            if (!(latent > 0 && std::abs(slope / clapeyron - 1) < 2.e-5 &&
                  std::abs(mid.dpdT / clapeyron - 1) < 1.e-7)) {
                std::cerr << "Clapeyron slope mismatch at " << T << " K\n";
                return false;
            }
            const Real pressure_scale = std::max(Real(1.e8), std::abs(lo.q.p));
            if (!(std::abs(hi.q.p - lo.q.p) < 1.e-6 * pressure_scale &&
                  std::abs(hi.gibbs() - lo.gibbs()) < 1.e-8 * std::max(Real(1.e10), std::abs(lo.gibbs())) &&
                  mid.dpdr == 0 && mid.cs > 0)) {
                std::cerr << "Common tangent failure at " << T << " K\n";
                return false;
            }
            for (Real rho : {lo.rho, hi.rho}) {
                const auto left = row.evaluate(rho * (1 - 1.e-9));
                const auto right = row.evaluate(rho * (1 + 1.e-9));
                if (!(left.p > 0 && right.p > 0 &&
                      std::abs(left.e - right.e) < 1.e-6 * std::max(Real(1.e10), std::abs(left.e)))) {
                    std::cerr << "Discontinuous energy at " << rho << " " << T << "\n";
                    return false;
                }
            }
        }
    }
    for (Real sign : {-1., 0., 1.}) {
        for (Real delta : {1.e-5, 1.e-9, 1.e-13, 1.e-15}) {
            const Real T = (limits.critical_T + sign * delta) * rocky::kelvin_per_ev;
            const auto q = model.evaluate(limits.critical_rho, T);
            if (!(q.cv > 0 && q.dpdr >= 0 && q.cs > 0)) { return false; }
        }
    }
    return true;
}

bool check_table(rocky::Material id)
{
    const rocky::Analytic direct(id);
    const rocky::Tabulated tab(id, {0.01, 20, 1000, 30000, 257, 193});
    int hits = 0;
    Real worst_term = 0;
    int flat = 0;
    Real worst = 0;
    for (int j = 0; j < 80; ++j) {
        const Real T = 1000*std::pow(30., (j+0.37)/80);
        const auto row = direct.isotherm(T);
        for (int i = 0; i < 120; ++i) {
            const Real r = 0.01*std::pow(2000., (i+0.61)/120);
            const auto ref = row.evaluate(r);
            rocky::free_energy::sample s{};
            if (!tab.view().lookup(r,T,s)) {
                if (ref.dpdr == 0) { ++flat; }
                if (i % 13 == 0) {
                    const auto q = tab.evaluate(r,T);
                    if (q.phase != ref.phase || q.dpdr != ref.dpdr || q.e != ref.e) { return false; }
                }
                continue;
            }
            ++hits;
            const auto q = tab.evaluate(r,T);
            if (q.phase != ref.phase || ref.dpdr == 0) { return false; }
            // The pressure and internal energy may pass through zero.
            const Real scale = ref.cs*ref.cs + T*ref.cv;
            rocky::contributions_t terms{};
            const auto direct_state = row.helmholtz_free_energy(r, &terms);
            if (direct_state.flat) { return false; }
            for (int c = 0; c < rocky::contributions_t::count; ++c) {
                const auto& a = s.parts.term[c];
                const auto& b = terms.term[c];
                if (c == rocky::contributions_t::cold &&
                    (a.dfdT != 0 || a.d2fdrdT != 0 || a.d2fdT2 != 0)) { return false; }
                // Scale the individual errors by the same local energy
                // scale, including terms which vanish on this branch.
                const Real err = std::max({std::abs(a.f-b.f), r*std::abs(a.dfdr-b.dfdr),
                    T*std::abs(a.dfdT-b.dfdT), r*r*std::abs(a.d2fdr2-b.d2fdr2),
                    r*T*std::abs(a.d2fdrdT-b.d2fdrdT), T*T*std::abs(a.d2fdT2-b.d2fdT2)})/scale;
                if (!std::isfinite(err)) { return false; }
                worst_term = std::max(worst_term,err);
            }
            const Real error = std::max({std::abs(q.p-ref.p)/(r*scale),
                std::abs(q.e-ref.e)/scale, std::abs(q.s-ref.s)*T/scale,
                std::abs(q.dpdr-ref.dpdr)/scale, std::abs(q.dpdT-ref.dpdT)*T/(r*scale),
                std::abs(q.cv/ref.cv-1), std::abs(q.cs/ref.cs-1)});
            worst = std::max(worst, error);
        }
    }
    std::cout << hits << " table hits, " << flat << " flat states, max scaled error " << worst << "\n";
    std::cout << "max scaled contribution error " << worst_term << "\n";
    return worst_term < 3.e-4 && hits > 4000 && flat > 0 && worst < 0.0003;
}

int main(int argc, char** argv)
{
    if (argc == 3 && std::string_view(argv[1]) == "--hugoniot") {
        const std::string_view material(argv[2]);
        if (material == "forsterite") { return shock_curve(rocky::Material::forsterite); }
        if (material == "Fe85Si15") { return shock_curve(rocky::Material::Fe85Si15); }
        return 1;
    }
    const bool audit = argc == 2 && std::string_view(argv[1]) == "--audit";
    if (argc != 1 && !audit) {
        std::cerr << "Usage: test_rocky [--audit | --hugoniot forsterite|Fe85Si15]\n";
        return 1;
    }
    rocky::Analytic mantle(rocky::Material::forsterite, rocky::Model::upstream);
    rocky::Analytic core(rocky::Material::Fe85Si15, rocky::Model::upstream);
    std::ifstream data("reference.dat");
    int material;
    Real rho, T;
    std::array<Real, 8> ref{};
    int counts[2]{};
    while (data >> material) {
        if (material < 0 || material > 1 || !(data >> rho >> T)) { return 1; }
        for (auto& value : ref) {
            if (!(data >> value)) { return 1; }
        }
        ++counts[material];
        auto state = (material == 0 ? mantle : core).evaluate(rho, T);
        std::array<Real, 7> values{state.p, state.e, state.s, state.cv, state.dpdT, state.dpdr, state.cs};
        if (static_cast<int>(state.phase) != ref[7]) {
            std::cerr << "Phase mismatch at " << rho << " " << T << "\n";
            return 1;
        }
        for (std::size_t i = 0; i < values.size(); ++i) {
            if (!(std::abs(values[i] - ref[i]) <= 1.e-7 * std::max(Real(1), std::abs(ref[i])))) {
                std::cerr << "Mismatch at " << rho << " " << T << " column " << i
                          << " expected " << ref[i] << " got " << values[i] << "\n";
                return 1;
            }
        }
    }
    if (!data.eof() || counts[0] < 8 || counts[1] < 8) { return 1; }
    std::feclearexcept(FE_ALL_EXCEPT);
    if (!test_free_energy::check() || !check_one_electron() || !check_derivatives(rocky::Material::forsterite) ||
        !check_derivatives(rocky::Material::Fe85Si15)) { return 1; }
    std::mt19937_64 rng(2172);
    for (const auto id : {rocky::Material::forsterite, rocky::Material::Fe85Si15}) {
        if (!check_table(id)) { return 1; }
        if (audit && !release::check_paths(id)) { return 1; }
        if (audit && !stability::check_off_grid(id, rng)) { return 1; }
        if (!check_boundaries(id) || !check_equilibrium(id, audit ? 800 : 256, audit ? 500 : 100)) {
            return 1;
        }
    }
    // Decaying Boltzmann factors can underflow harmlessly. Overflow,
    // invalid operations and zero divisors must not be hidden by a
    // subsequently finite result.
    if (std::fetestexcept(FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW)) {
        std::cerr << "Floating-point exception in rocky equilibrium audit\n";
        return 1;
    }
    try {
        (void) mantle.evaluate(0, 300);
        return 1;
    } catch (const std::invalid_argument&) {
        std::cout << counts[0] + counts[1] << " rocky reference states passed\n";
    }
}
