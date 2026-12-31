#ifndef TEST_ROCKY_HUGONIOT_H
#define TEST_ROCKY_HUGONIOT_H

#include <rocky.H>
#include <iostream>
#include <iomanip>

// Independent pressure and energy bisections for the principal shock
// Hugoniot. Keep this slow diagnostic separate from the EOS itself.
// Inputs are shock pressures in GPa, one per line.
inline int shock_curve(rocky::Material id)
{
    using amrex::Real;
    const rocky::Analytic model(id);
    const Real rho0 = id == rocky::Material::forsterite ? 3.22 : 7.51;
    const auto initial = model.evaluate(rho0, 298);
    std::cout << "pressure_GPa,density_g_cm3,temperature_K,entropy_change_erg_g_K\n"
              << std::setprecision(12);
    bool success = true;
    Real pressure;
    while (std::cin >> pressure) {
        const Real target = pressure * 1.e10;
        Real cold = 298;
        Real hot = 45000;
        bool found = false;
        for (int i = 0; i < 60; ++i) {
            const Real T = (cold + hot) / 2;
            const auto row = model.isotherm(T);
            Real low = rho0;
            Real high = 15;
            if (row.evaluate(low).p > target) {
                hot = T;
                continue;
            }
            if (row.evaluate(high).p < target) {
                cold = T;
                continue;
            }
            for (int j = 0; j < 52; ++j) {
                const Real mid = (low + high) / 2;
                if (row.evaluate(mid).p < target) {
                    low = mid;
                } else {
                    high = mid;
                }
            }
            const Real rho = (low + high) / 2;
            const auto q = row.evaluate(rho);
            const Real work = 0.5 * (target + initial.p) * (1 / rho0 - 1 / rho);
            const Real residual = q.e - initial.e - work;
            if (std::abs(residual) < 1.e-10 * work && std::abs(q.p - target) < 1.e-10 * target &&
                q.s > initial.s) {
                std::cout << pressure << ',' << rho << ',' << T << ',' << q.s - initial.s << '\n';
                found = true;
                break;
            }
            if (residual > 0) {
                hot = T;
            } else {
                cold = T;
            }
        }
        if (!found) {
            std::cout << pressure << ",nan,nan,nan\n";
            success = false;
        }
    }
    return success && std::cin.eof() ? 0 : 1;
}
#endif
