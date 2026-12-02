#ifndef actual_integrator_H
#define actual_integrator_H

#include <AMReX_REAL.H>

#include <network.H>
#include <burn_type.H>

#include <integrator_data.H>
#include <integrator_setup_sdc.H>
#include <rosenbrock_integrator.H>
#include <rosenbrock_type.H>

template <typename BurnT>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void actual_integrator (BurnT& state, amrex::Real dt, bool is_retry=false)
{
    constexpr int int_neqs = integrator_neqs<BurnT>();

    auto rosenbrock_state = integrator_setup<BurnT, rosenbrock_t<int_neqs>>(state, dt, is_retry);
    constexpr int neutron_index = [] {
        for (int n = 1; n <= NumSpec; ++n) {
            if (NetworkProperties::aion(n) == 1.0_rt &&
                NetworkProperties::zion(n) == 0.0_rt) {
                return n - 1;
            }
        }
        return -1;
    }();

    if (neutron_index >= 0 && is_retry && integrator_rp::retry_clip_neutrons) {
        rosenbrock_state.neutron_clip_index = neutron_index;
        // Differentiate the same floored RHS used by the retry.
        rosenbrock_state.jacobian_type = 2;
    }

    auto state_save = integrator_backup(state);

    int istate = rosenbrock_integrator(state, rosenbrock_state);
    if (istate == IERR_SUCCESS && rosenbrock_state.neutron_clip_index >= 0 &&
        rosenbrock_state.y(SFS + neutron_index + 1) < 0.0_rt) {
        istate = IERR_NEGATIVE_NEUTRON_ABUNDANCE;
    }

    integrator_cleanup(rosenbrock_state, state, istate, state_save, dt);
}

#endif
