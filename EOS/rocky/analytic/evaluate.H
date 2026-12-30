#ifndef ROCKY_EVALUATE_H
#define ROCKY_EVALUATE_H
namespace rocky {

inline Engine::Engine(Material id, Ionization model) : material(id), ionization(model)
{
    if (id != Material::forsterite && id != Material::Fe85Si15) {
        throw std::invalid_argument("unknown rocky material");
    }
    int mode = 1, count = 1, requested = -1;
    aneos2(&mode, &count, &requested);
}

inline Result Engine::evaluate(Real rho, Real temperature)
{
    if (!(rho > 0 && temperature > 0 && std::isfinite(rho) && std::isfinite(temperature))) {
        throw std::invalid_argument("rocky requires positive, finite density and temperature");
    }

    // Keep the conversion used by the reference SESAME driver.
    constexpr Real kelvin_per_ev = 11604.5;
    Result q = select_phase(rho, temperature / kelvin_per_ev);
    q.s /= kelvin_per_ev;
    q.cv /= kelvin_per_ev;
    q.dpdT /= kelvin_per_ev;
    return q;
}

}
#endif
