#ifndef ROCKY_ACTUAL_EOS_DATA_H
#define ROCKY_ACTUAL_EOS_DATA_H

#include "tabular/hybrid.H"

namespace rocky {

template <typename Backend>
struct materials {
    Backend mantle, core;
};

extern AMREX_GPU_MANAGED int mantle_index, core_index;
extern AMREX_GPU_MANAGED materials<Hybrid::View> models;

void initialize_models();

} // namespace rocky
#endif
