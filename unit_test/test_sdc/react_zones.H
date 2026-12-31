#ifndef REACT_ZONES_H
#define REACT_ZONES_H

#include <variables.H>
#include <network.H>
#include <eos_type.H>
#include <eos.H>
#include <burn_type.H>
#include <burner.H>
#include <extern_parameters.H>

AMREX_GPU_DEVICE AMREX_FORCE_INLINE
bool do_react (const plot_t& p, const int i, const int j, const int k,
               Array4<amrex::Real> const& state, Array4<int> const& n_rhs)
{

    burn_t burn_state;

    // populate the SDC state.  Our strategy for the unit test is to choose
    // the advective terms to all be zero and to choose the velocity to be
    // Mach = 0.1

    // call the EOS first to get the sound speed

    eos_extra_t eos_state;
    eos_state.rho = state(i, j, k, p.irho);
    eos_state.T = state(i, j, k, p.itemp);
    for (int n = 0; n < NumSpec; n++) {
      eos_state.xn[n] = state(i, j, k, p.ispec_old+n);
    }
#ifdef AUX_THERMO
    set_aux_comp_from_X(eos_state);
#endif
#ifdef NSE_NET
    // if we are doing self-consistent NSE, then set Ye manually
    eos_state.y_e = 0.0_rt;
    for (int n = 0; n < NumSpec; ++n) {
        eos_state.y_e = eos_state.xn[n] * zion[n] * aion_inv[n];
    }
#endif

    eos(eos_input_rt, eos_state);

    // now fill the burn state

    burn_state.rho = eos_state.rho;
    burn_state.T = eos_state.T;
    burn_state.T_fixed = -1.e200_rt;

    for (int n = 0; n < NumSpec; n++) {
      burn_state.y[SFS+n] = burn_state.rho * eos_state.xn[n];
    }

#if NAUX_NET > 0
    for (int n = 0; n < NumAux; n++) {
        burn_state.y[SFX+n] = burn_state.rho * eos_state.aux[n];
    }
#endif
#ifdef NSE_NET
    burn_state.y_e = eos_state.y_e;

    burn_state.mu_p = unit_test_rp::mu_p();
    burn_state.mu_n = unit_test_rp::mu_n();
#endif

    burn_state.y[SRHO] = state(i, j, k, p.irho);

    // we will pick velocities to be 10% of the sound speed
    burn_state.y[SMX] = burn_state.y[SRHO] * 0.1_rt * eos_state.cs;
    burn_state.y[SMY] = burn_state.y[SRHO] * 0.1_rt * eos_state.cs;
    burn_state.y[SMZ] = burn_state.y[SRHO] * 0.1_rt * eos_state.cs;

    burn_state.y[SEINT] = burn_state.y[SRHO] * eos_state.e;
    burn_state.y[SEDEN] = burn_state.y[SEINT] +
      0.5_rt * (burn_state.y[SMX] * burn_state.y[SMX] +
                burn_state.y[SMY] * burn_state.y[SMY] +
                burn_state.y[SMZ] * burn_state.y[SMZ]) / burn_state.y[SRHO];

    // normalize
    amrex::Real sum_spec = 0.0_rt;
    for (int n = 0; n < NumSpec; n++) {
      sum_spec += burn_state.y[SFS+n] / burn_state.rho;
    }
    for (int n = 0; n < NumSpec; n++) {
      burn_state.y[SFS+n] /= sum_spec;
    }

    amrex::Real rhoe_old = burn_state.y[SEINT];

    // zero out the advective terms

    for (auto& e : burn_state.ydot_a) {
        e = 0.0;
    }


    // for diagnostics
    burn_state.i = i;
    burn_state.j = j;
    burn_state.k = k;
#ifdef NONAKA_PLOT
    burn_state.level = 0;
    burn_state.reference_time = 0.0;
#endif

    // these need to be initialized

    burn_state.sdc_iter = 1;
    burn_state.num_sdc_iters = 1;

    burner(burn_state, unit_test_rp::tmax());

    for (int n = 0; n < NumSpec; ++n) {
        state(i, j, k, p.ispec + n) = burn_state.y[SFS+n]/burn_state.rho;
        state(i, j, k, p.irodot + n) = (burn_state.y[SFS+n] -
                                        state(i, j, k, p.irho) * state(i, j, k, p.ispec_old + n)) / unit_test_rp::tmax();
    }

#if NAUX_NET > 0
    for (int n = 0; n < NumAux; ++n) {
        state(i, j, k, p.iaux + n) = burn_state.y[SFX+n]/burn_state.rho;
    }
#endif

#ifdef NSE
    state(i, j, k, p.inse) = burn_state.nse;
#endif

    state(i, j, k, p.irho_Hnuc) = (burn_state.y[SEINT] - rhoe_old) / unit_test_rp::tmax();

    n_rhs(i, j, k, 0) = burn_state.n_rhs;
#ifdef NSE
    n_rhs(i, j, k, 1) = static_cast<int>(burn_state.nse);
#else
    n_rhs(i, j, k, 1) = 0;
#endif

    return burn_state.success;

}

#endif
