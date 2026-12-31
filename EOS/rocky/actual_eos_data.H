#ifndef ROCKY_ACTUAL_EOS_DATA_H
#define ROCKY_ACTUAL_EOS_DATA_H

#include "tabular/hybrid.H"
#include <microphysics_data.H>

namespace rocky {

template <typename Backend>
struct materials {
    Backend mantle, core;
};

struct model_data {
    int mantle_index, core_index;
    materials<Hybrid::View> models;
};

// The two views refer to different address spaces. Publish only the
// device view through Data, keeping the host view for CPU evaluations.
namespace detail {
    extern model_data host;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
const model_data& model_data_view() noexcept
{
    AMREX_IF_ON_HOST((return detail::host;))
    AMREX_IF_ON_DEVICE((return microphysics::Data<model_data>::get();))
}

void initialize_models(int mantle_index, int core_index);

} // namespace rocky
#endif
