#include <actual_eos_data.H>
#include <extern_parameters.H>
#include "tabular/table_io.H"
#include <algorithm>

namespace rocky {

AMREX_GPU_MANAGED int mantle_index, core_index;
AMREX_GPU_MANAGED materials<Hybrid::View> models;

namespace {

constexpr std::size_t level_count(const material_t& fit)
{
    std::size_t n = 0;
    for (const auto& ion : fit.species) { n += ion.ionization.size(); }
    return n;
}

// As in helmholtz, the dimensions are known at compile time. Keep all
// storage at fixed addresses and populate it on the host after broadcast.
template <const material_t& Fit>
struct storage {
    material_t material;
    phase_limits_t limits;
    saturation_t saturation[Fit.saturation.size()];
    species_t species[Fit.species.size()];
    Real levels[level_count(Fit)];
    boundary_curve sublimation, vaporization, melting;
    electronic_node nodes[Hybrid::grid.nrho * Hybrid::grid.nT];

    Hybrid::View initialize(const phase_limits_t& bounds, const Hybrid* table)
    {
        // Replace every span into host constexpr data, including the
        // ionization energies referenced by individual species.
        material = Fit;
        limits = bounds;
        std::copy(Fit.saturation.begin(), Fit.saturation.end(), saturation);
        std::copy(Fit.species.begin(), Fit.species.end(), species);
        auto* next = levels;
        for (auto& ion : species) {
            const auto source = ion.ionization;
            ion.ionization = {next, source.size()};
            next = std::copy(source.begin(), source.end(), next);
        }
        material.species = species;
        material.saturation = saturation;

        Hybrid::View view{&material, &limits, nullptr, nullptr, nullptr, {}};
        if (table) {
            sublimation = table->sublimation;
            vaporization = table->vaporization;
            melting = table->melting;
            std::copy(table->nodes.begin(), table->nodes.end(), nodes);
            view.sublimation = &sublimation;
            view.vaporization = &vaporization;
            view.melting = &melting;
            view.electrons = table->electrons();
            view.electrons.nodes = nodes;
        }
        return view;
    }
};

AMREX_GPU_MANAGED storage<data::mantle_fit> mantle{};
AMREX_GPU_MANAGED storage<data::core_fit> core{};

} // namespace

void initialize_models()
{
    if (eos_rp::rocky_use_tables()) {
        Hybrid mantle_table(Material::forsterite);
        Hybrid core_table(Material::Fe85Si15);
        table_io::load(eos_rp::rocky_table_file(), mantle_table, core_table);
        models.mantle = mantle.initialize(mantle_limits, &mantle_table);
        models.core = core.initialize(core_limits, &core_table);
    } else {
        models.mantle = mantle.initialize(mantle_limits, nullptr);
        models.core = core.initialize(core_limits, nullptr);
    }
}

} // namespace rocky
