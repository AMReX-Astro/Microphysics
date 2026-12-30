#include <actual_eos_data.H>
#include <extern_parameters.H>
#include "tabular/table_io.H"
#include <algorithm>
#include <optional>
#include <AMReX.H>
#include <AMReX_GpuContainers.H>

namespace rocky {

model_data detail::host{};

namespace {

constexpr std::size_t level_count(const material_t& fit)
{
    std::size_t n = 0;
    for (const auto& ion : fit.species) { n += ion.ionization.size(); }
    return n;
}

// All arrays referenced by a material view live in one contiguous allocation.
template <const material_t& Fit>
struct storage {
    material_t material;
    phase_limits_t limits;
    saturation_t saturation[Fit.saturation.size()];
    species_t species[Fit.species.size()];
    Real levels[level_count(Fit)];
    boundary_curve sublimation, vaporization, melting;
    electronic_node nodes[Hybrid::grid.nrho * Hybrid::grid.nT];

    // Build the nested spans for the destination address space. Only
    // the host copy is written here, even when dest is on the GPU.
    Hybrid::View bind(storage* dest, const Hybrid* table)
    {
        std::size_t offset = 0;
        for (auto& ion : species) {
            const auto count = ion.ionization.size();
            ion.ionization = {dest->levels + offset, count};
            offset += count;
        }
        material.species = dest->species;
        material.saturation = dest->saturation;

        Hybrid::View view{&dest->material, &dest->limits, nullptr, nullptr, nullptr, {}};
        if (table) {
            view.sublimation = &dest->sublimation;
            view.vaporization = &dest->vaporization;
            view.melting = &dest->melting;
            view.electrons = table->electrons();
            view.electrons.nodes = dest->nodes;
        }
        return view;
    }
};

template <const material_t& Fit>
void initialize_material(const phase_limits_t& limits, const Hybrid* table,
                         Hybrid::View& host_view, Hybrid::View& device_view)
{
    static storage<Fit> host{};
    host.material = Fit;
    host.limits = limits;
    std::copy(Fit.saturation.begin(), Fit.saturation.end(), host.saturation);
    std::copy(Fit.species.begin(), Fit.species.end(), host.species);
    auto* next = host.levels;
    for (const auto& ion : Fit.species) {
        next = std::copy(ion.ionization.begin(), ion.ionization.end(), next);
    }
    if (table) {
        host.sublimation = table->sublimation;
        host.vaporization = table->vaporization;
        host.melting = table->melting;
        std::copy(table->nodes.begin(), table->nodes.end(), host.nodes);
    }

#ifdef AMREX_USE_GPU
    static amrex::Gpu::NonManagedDeviceVector<storage<Fit>> device;
    if (device.empty()) {
        device.resize(1);
        amrex::ExecOnFinalize([] { device.clear(); device.shrink_to_fit(); });
    }
    device_view = host.bind(device.data(), table);
    amrex::Gpu::htod_memcpy(device.data(), &host, sizeof(host));
#else
    amrex::ignore_unused(device_view);
#endif
    host_view = host.bind(&host, table);
}

} // namespace

void initialize_models(int mantle_index, int core_index)
{
    std::optional<Hybrid> mantle, core;
    if (eos_rp::rocky_use_tables()) {
        mantle.emplace(Material::forsterite);
        core.emplace(Material::Fe85Si15);
        table_io::load(eos_rp::rocky_table_file(), *mantle, *core);
    }

    detail::host = {mantle_index, core_index, {}};
    microphysics::Data<model_data>::initialize([&] (model_data& device) {
        device = {mantle_index, core_index, {}};
        initialize_material<data::mantle_fit>(mantle_limits, mantle ? &*mantle : nullptr,
                                              detail::host.models.mantle, device.models.mantle);
        initialize_material<data::core_fit>(core_limits, core ? &*core : nullptr,
                                            detail::host.models.core, device.models.core);
    });
}

} // namespace rocky
