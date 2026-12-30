#include <rocky.H>
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>

using amrex::Real;

// Smooth, partially ionized states away from phase boundaries. Differentiate
// the potential and both first derivatives independently of the EOS formulas.
bool check_derivatives(rocky::Material material)
{
    rocky::Analytic model(material);
    constexpr Real h = 1.e-5;
    auto close = [](Real estimate, Real exact) {
        return std::abs(estimate - exact) <= 2.e-6 * std::abs(exact);
    };
    for (Real rho : {0.01, 0.1}) {
        for (Real T : {1.e5, 1.e6}) {
            const Real dr = h * rho;
            const Real dT = h * T;
            const auto a = model.helmholtz_free_energy(rho, T);
            const auto rp = model.helmholtz_free_energy(rho + dr, T);
            const auto rm = model.helmholtz_free_energy(rho - dr, T);
            const auto tp = model.helmholtz_free_energy(rho, T + dT);
            const auto tm = model.helmholtz_free_energy(rho, T - dT);
            if (!(close((rp.f - rm.f) / (2 * dr), a.dfdr) &&
                  close((tp.f - tm.f) / (2 * dT), a.dfdT) &&
                  close((rp.dfdr - rm.dfdr) / (2 * dr), a.d2fdr2) &&
                  close((tp.dfdT - tm.dfdT) / (2 * dT), a.d2fdT2) &&
                  close((rp.dfdT - rm.dfdT) / (2 * dr), a.d2fdrdT) &&
                  close((tp.dfdr - tm.dfdr) / (2 * dT), a.d2fdrdT))) {
                std::cerr << "Derivative mismatch for material " << static_cast<int>(material)
                          << " at " << rho << " g/cm^3 and " << T << " K\n";
                return false;
            }
        }
    }
    return true;
}

// Neither material loads a melt table. Construct three entries directly from
// equilibrium solves and compare at the middle knot, including latent heat.
bool check_melt_table(rocky::Material material, Real rho, Real T)
{
    auto model = std::make_unique<rocky::Engine>(material, rocky::Ionization::free_energy);
    auto& table = model->state.melttrans;
    const int offset = model->state.anes.locsv[0];
    constexpr Real kelvin_per_ev = 11604.5;
    table.numtmc[0] = 3;
    for (int i = 0; i < 3; ++i) {
        const Real temperature = T + (i - 1);
        const auto q = model->evaluate(rho, temperature);
        if (q.phase != rocky::Phase::melting) { return false; }
        table.tmc[i] = temperature / kelvin_per_ev;
        const auto melt = model->solve_melt(rho, table.tmc[i], offset);
        table.rsmc[i] = melt.solid_density;
        table.rlmc[i] = melt.liquid_density;
    }
    const auto direct = model->evaluate(rho, T);
    // Check the Clapeyron slope and latent heat independently of the
    // shared mixture formulas, staying inside the two-phase interval.
    constexpr Real dT = 0.1;
    const auto minus = model->evaluate(rho, T - dT);
    const auto plus = model->evaluate(rho, T + dT);
    if (minus.phase != rocky::Phase::melting || plus.phase != rocky::Phase::melting ||
        !(std::abs((plus.e - minus.e) / (2 * dT * direct.cv) - 1) < 1.e-6) ||
        !(std::abs((plus.p - minus.p) / (2 * dT * direct.dpdT) - 1) < 1.e-6)) {
        std::cerr << "Melt derivatives disagree with finite differences at " << T << " K\n";
        return false;
    }

    table.melt_curve_table = 1;
    const auto interpolated = model->evaluate(rho, T);
    auto close = [](Real a, Real b) { return std::abs(a - b) <= 1.e-7 * std::abs(b); };
    return interpolated.phase == rocky::Phase::melting && close(interpolated.dpdT, direct.dpdT) &&
           close(interpolated.cv, direct.cv) && close(interpolated.e, direct.e);
}

int main()
{
    rocky::Analytic mantle(rocky::Material::forsterite, rocky::Ionization::upstream);
    rocky::Analytic core(rocky::Material::Fe85Si15, rocky::Ionization::upstream);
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
    if (!check_derivatives(rocky::Material::forsterite) ||
        !check_derivatives(rocky::Material::Fe85Si15)) { return 1; }
    if (!check_melt_table(rocky::Material::forsterite, 3.065, 2273) ||
        !check_melt_table(rocky::Material::Fe85Si15, 6.894059, 1724)) {
        std::cerr << "Melt equilibrium check failed\n";
        return 1;
    }
    try {
        (void) mantle.evaluate(0, 300);
        return 1;
    } catch (const std::invalid_argument&) {
        std::cout << counts[0] + counts[1] << " rocky reference states passed\n";
    }
}
