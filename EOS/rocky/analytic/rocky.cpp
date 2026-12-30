#include "engine.H"

namespace rocky {

Engine::Engine(Material id) : material(id)
{
    if (id != Material::forsterite && id != Material::Fe85Si15) {
        throw std::invalid_argument("unknown rocky material");
    }
    int mode = 1, count = 1, requested = -1;
    aneos2(&mode, &count, &requested);
}

Result Engine::evaluate(Real rho, Real temperature)
{
    if (!(rho > 0 && temperature > 0 && std::isfinite(rho) && std::isfinite(temperature))) {
        throw std::invalid_argument("rocky requires positive, finite density and temperature");
    }

    // Keep the conversion used by the reference SESAME driver.
    constexpr Real kelvin_per_ev = 11604.5;
    Result q = aneosv(rho, temperature / kelvin_per_ev);
    q.s /= kelvin_per_ev;
    q.cv /= kelvin_per_ev;
    q.dpdT /= kelvin_per_ev;
    return q;
}

Analytic::Analytic(Material id) : engine(std::make_unique<Engine>(id)) {}
Analytic::~Analytic() = default;

Result Analytic::evaluate(Real rho, Real temperature)
{
    return engine->evaluate(rho, temperature);
}

}
