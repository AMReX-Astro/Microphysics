#include <rocky.H>
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>

using amrex::Real;

int main()
{
    rocky::Analytic mantle(rocky::Material::forsterite);
    rocky::Analytic core(rocky::Material::Fe85Si15);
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
        if (state.phase != ref[7]) {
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
    try {
        (void) mantle.evaluate(0, 300);
        return 1;
    } catch (const std::invalid_argument&) {
        std::cout << counts[0] + counts[1] << " rocky reference states passed\n";
    }
}
