#include <eos.H>
#include "tabular/table_io.H"
#include <AMReX_GpuContainers.H>
#include <algorithm>
#include <optional>

namespace rocky {

AMREX_GPU_MANAGED int mantle_index, core_index;
AMREX_GPU_MANAGED const materials<Hybrid::View>* models = nullptr;

namespace {

// The calibrated fits contain spans into host constexpr arrays. Rebind
// each span, including the nested ionization levels, before publishing
// the views. No per-call copies or allocations occur in the EOS.
struct storage {
    amrex::Gpu::ManagedVector<material_t> fit;
    amrex::Gpu::ManagedVector<phase_limits_t> bounds;
    amrex::Gpu::ManagedVector<saturation_t> saturation;
    amrex::Gpu::ManagedVector<species_t> species;
    amrex::Gpu::ManagedVector<Real> levels;
    amrex::Gpu::ManagedVector<boundary_curve> curves;
    amrex::Gpu::ManagedVector<electronic_node> nodes;

    Hybrid::View initialize(const material_t& m, const phase_limits_t& limits, const Hybrid* table)
    {
        // ManagedVector range assignment can launch a kernel. These
        // sources live in ordinary host memory, so copy them on the host.
        fit.resize(1);
        fit[0] = m;
        bounds.resize(1);
        bounds[0] = limits;
        saturation.resize(m.saturation.size());
        std::copy(m.saturation.begin(), m.saturation.end(), saturation.begin());
        species.resize(m.species.size());
        std::copy(m.species.begin(), m.species.end(), species.begin());
        std::size_t count = 0;
        for (const auto& ion : species) { count += ion.ionization.size(); }
        levels.resize(count);
        auto* next = levels.data();
        for (auto& ion : species) {
            const auto source = ion.ionization;
            ion.ionization = {next, source.size()};
            next = std::copy(source.begin(), source.end(), next);
        }
        fit[0].species = {species.data(), species.size()};
        fit[0].saturation = {saturation.data(), saturation.size()};
        Hybrid::View view{fit.data(), bounds.data(), nullptr, nullptr, nullptr, {}};
        if (table) {
            curves.resize(3);
            curves[0] = table->sublimation;
            curves[1] = table->vaporization;
            curves[2] = table->melting;
            view.sublimation = &curves[0];
            view.vaporization = &curves[1];
            view.melting = &curves[2];
            nodes.resize(table->nodes.size());
            std::copy(table->nodes.begin(), table->nodes.end(), nodes.begin());
            view.electrons = table->electrons();
            view.electrons.nodes = nodes.data();
        }
        return view;
    }
};

struct runtime_data {
    materials<storage> data;
    amrex::Gpu::ManagedVector<materials<Hybrid::View>> views;
};

std::optional<runtime_data> runtime;

} // namespace

void initialize_models()
{
    // Decode on the host and release the staging copy after publication.
    std::optional<materials<Hybrid>> tables;
    if (eos_rp::rocky_use_tables) {
        tables.emplace(Hybrid(Material::forsterite), Hybrid(Material::Fe85Si15));
        table_io::load(eos_rp::rocky_table_file, tables->mantle, tables->core);
    }
    auto& state = runtime.emplace();
    state.views.resize(1);
    state.views[0] = {
        state.data.mantle.initialize(data::mantle_fit, mantle_limits, tables ? &tables->mantle : nullptr),
        state.data.core.initialize(data::core_fit, core_limits, tables ? &tables->core : nullptr)};
    models = state.views.data();
}

void release_models()
{
    if (runtime) {
        amrex::Gpu::synchronize();
        models = nullptr;
        runtime.reset();
    }
}

} // namespace rocky
