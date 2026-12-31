#ifndef NSE_EOS_H
#define NSE_EOS_H

#include <AMReX_REAL.H>
#include <AMReX_Algorithm.H>

#include <eos.H>

#include <extern_parameters.H>
#include <nse_table_type.H>
#include <nse_table.H>


///
/// This function inverts this form of the EOS to find the T
/// that satisfies the EOS and NSE given an input e and rho.
///
/// if we are in NSE, then the entire thermodynamic state is just
/// a function of rho, T, Ye.  We can write the energy as:
///
///    e = e(rho, T, Y_e, Abar(rho, T, Ye))
///
/// where we note that Abar is a function of those same inputs.
///
/// The basic idea is that Abar and Zbar are both functions of
/// rho, T, Ye through the NSE table, so we express the energy
/// as:
///
///      e = e(rho, T, Abar(rho, T, Ye), Zbar(rho, T, Ye)
///
/// and NR on that.  Note that Zbar = Ye Abar, so we can group
/// those derivative terms together.
///
/// T and abar come in as initial guesses and are updated
/// on output
///
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void
nse_T_abar_from_e(const amrex::Real rho, const amrex::Real e_in, const amrex::Real Ye,
                  amrex::Real& T, amrex::Real& abar) {

    using namespace amrex::literals;
    using namespace AuxZero;

    const amrex::Real ttol{1.e-6_rt};
    const int max_iter{100};

    // we need the full EOS type, since we need de/dA
    //eos_extra_t eos_state;

    bool converged{false};

    int iter{};

    nse_table_t nse_state;

    while (not converged && iter < max_iter) {

        // call NSE table to get Abar
        nse_state.T = T;
        nse_state.rho = rho;
        nse_state.Ye = Ye;

        constexpr bool skip_X_fill{true};
        nse_interp(nse_state, skip_X_fill);
        amrex::Real abar_old = nse_state.abar;

        // call the EOS with the initial guess for T
        eos_re_extra_t eos_state;
        eos_state.rho = rho;
        eos_state.T = T;
        eos_state.aux[iye] = Ye;
        eos_state.aux[iabar] = abar_old;
        eos(eos_input_rt, eos_state);

        // f is the quantity we want to zero

        amrex::Real f = eos_state.e - e_in;

        amrex::Real dabar_dT = nse_interp_dT(T, rho, Ye, nse_table::get().abartab);

        // compute the correction to our guess

        amrex::Real dT = -f / (eos_state.dedT + eos_state.dedA * dabar_dT
                                  + Ye * eos_state.dedZ * dabar_dT);

        // update the temperature
        T = amrex::Clamp(T + dT, 0.25 * T, 4.0 * T);

        // check convergence

        if (std::abs(dT) < ttol * T) {
            converged = true;
        }
        iter++;
    }

    if (! converged) {
        amrex::Abort("convergence failure in nse_T_abar_from_e");
    }

    // T is set to the last T
    // we just need to save abar for output
    abar = nse_state.abar;

}


///
/// This function inverts this form of the EOS to find the rho
/// that satisfies the EOS and NSE given an input e and T.
///
/// if we are in NSE, then the entire thermodynamic state is just
/// a function of rho, T, Ye.  We can write the energy as:
///
///    e = e(rho, T, Y_e, Abar(rho, T, Ye))
///
/// where we note that Abar is a function of those same inputs.
///
/// The basic idea is that Abar and Zbar are both functions of
/// rho, T, Ye through the NSE table, so we express the energy
/// as:
///
///      e = e(rho, T, Abar(rho, T, Ye), Zbar(rho, T, Ye)
///
/// and NR on that.  Note that Zbar = Ye Abar, so we can group
/// those derivative terms together.
///
/// rho and abar come in as initial guesses and are updated
/// on output
///
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void
nse_rho_abar_from_e(const amrex::Real T, const amrex::Real e_in, const amrex::Real Ye,
                    amrex::Real& rho, amrex::Real& abar) {

    using namespace amrex::literals;
    using namespace AuxZero;

    const amrex::Real dtol{1.e-6_rt};
    const int max_iter{100};

    // we need the full EOS type, since we need de/dA
    //eos_extra_t eos_state;

    bool converged{false};

    int iter{};

    nse_table_t nse_state;

    while (not converged && iter < max_iter) {

        // call NSE table to get Abar
        nse_state.T = T;
        nse_state.rho = rho;
        nse_state.Ye = Ye;

        constexpr bool skip_X_fill{true};
        nse_interp(nse_state, skip_X_fill);
        amrex::Real abar_old = nse_state.abar;

        // call the EOS with the initial guess for rho
        eos_re_extra_t eos_state;
        eos_state.rho = rho;
        eos_state.T = T;
        eos_state.aux[iye] = Ye;
        eos_state.aux[iabar] = abar_old;
        eos(eos_input_rt, eos_state);

        // f is the quantity we want to zero

        amrex::Real f = eos_state.e - e_in;

        amrex::Real dabar_drho = nse_interp_drho(T, rho, Ye, nse_table::get().abartab);

        // compute the correction to our guess

        amrex::Real drho = -f / (eos_state.dedr + eos_state.dedA * dabar_drho
                                    + Ye * eos_state.dedZ * dabar_drho);

        // update the density
        rho = amrex::Clamp(rho + drho, 0.25 * rho, 4.0 * rho);

        // check convergence

        if (std::abs(drho) < dtol * rho) {
            converged = true;
        }
        iter++;
    }

    if (! converged) {
        amrex::Abort("convergence failure in nse_rho_abar_from_e");
    }

    // rho is set to the last rho
    // we just need to save abar for output
    abar = nse_state.abar;

}


///
/// This function inverts this form of the EOS to find the T
/// that satisfies the EOS and NSE given an input p and rho.
///
/// if we are in NSE, then the entire thermodynamic state is just
/// a function of rho, T, Ye.  We can write the pressure as:
///
///    p = [(rho, T, Y_e, Abar(rho, T, Ye))
///
/// where we note that Abar is a function of those same inputs.
///
/// The basic idea is that Abar and Zbar are both functions of
/// rho, T, Ye through the NSE table, so we express the pressure
/// as:
///
///      p = p(rho, T, Abar(rho, T, Ye), Zbar(rho, T, Ye)
///
/// and NR on that.  Note that Zbar = Ye Abar, so we can group
/// those derivative terms together.
///
/// T and abar come in as initial guesses and are updated
/// on output
///
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void
nse_T_abar_from_p(const amrex::Real rho, const amrex::Real p_in, const amrex::Real Ye,
                  amrex::Real& T, amrex::Real& abar) {

    using namespace amrex::literals;
    using namespace AuxZero;

    const amrex::Real ttol{1.e-6_rt};
    const int max_iter{100};

    // we need the full EOS type, since we need de/dA
    //eos_extra_t eos_state;

    bool converged{false};

    int iter{};

    nse_table_t nse_state;

    while (not converged && iter < max_iter) {

        // call NSE table to get Abar
        nse_state.T = T;
        nse_state.rho = rho;
        nse_state.Ye = Ye;

        constexpr bool skip_X_fill{true};
        nse_interp(nse_state, skip_X_fill);
        amrex::Real abar_old = nse_state.abar;

        // call the EOS with the initial guess for T
        eos_rep_extra_t eos_state;
        eos_state.rho = rho;
        eos_state.T = T;
        eos_state.aux[iye] = Ye;
        eos_state.aux[iabar] = abar_old;
        eos(eos_input_rt, eos_state);

        // f is the quantity we want to zero

        amrex::Real f = eos_state.p - p_in;

        amrex::Real dabar_dT = nse_interp_dT(T, rho, Ye, nse_table::get().abartab);

        // compute the correction to our guess

        amrex::Real dT = -f / (eos_state.dpdT + eos_state.dpdA * dabar_dT
                                  + Ye * eos_state.dpdZ * dabar_dT);

        // update the temperature
        T = amrex::Clamp(T + dT, 0.25 * T, 4.0 * T);

        // check convergence

        if (std::abs(dT) < ttol * T) {
            converged = true;
        }
        iter++;
    }

    if (! converged) {
        amrex::Abort("convergence failure in nse_T_abar_from_p");
    }

    // T is set to the last T
    // we just need to save abar for output
    abar = nse_state.abar;

}


///
/// This function inverts this form of the EOS to find the rho
/// that satisfies the EOS and NSE given an input p and T.
///
/// if we are in NSE, then the entire thermodynamic state is just
/// a function of rho, T, Ye.  We can write the pressure as:
///
///    p = [(rho, T, Y_e, Abar(rho, T, Ye))
///
/// where we note that Abar is a function of those same inputs.
///
/// The basic idea is that Abar and Zbar are both functions of
/// rho, T, Ye through the NSE table, so we express the pressure
/// as:
///
///      p = p(rho, T, Abar(rho, T, Ye), Zbar(rho, T, Ye)
///
/// and NR on that.  Note that Zbar = Ye Abar, so we can group
/// those derivative terms together.
///
/// rho and abar come in as initial guesses and are updated
/// on output
///
AMREX_GPU_HOST_DEVICE AMREX_INLINE
void
nse_rho_abar_from_p(const amrex::Real T, const amrex::Real p_in, const amrex::Real Ye,
                    amrex::Real& rho, amrex::Real& abar) {

    using namespace amrex::literals;
    using namespace AuxZero;

    const amrex::Real dtol{1.e-6_rt};
    const int max_iter{100};

    // we need the full EOS type, since we need de/dA
    //eos_extra_t eos_state;

    bool converged{false};

    int iter{};

    nse_table_t nse_state;

    while (not converged && iter < max_iter) {

        // call NSE table to get Abar
        nse_state.T = T;
        nse_state.rho = rho;
        nse_state.Ye = Ye;

        constexpr bool skip_X_fill{true};
        nse_interp(nse_state, skip_X_fill);
        amrex::Real abar_old = nse_state.abar;

        // call the EOS with the initial guess for rho
        eos_rep_extra_t eos_state;
        eos_state.rho = rho;
        eos_state.T = T;
        eos_state.aux[iye] = Ye;
        eos_state.aux[iabar] = abar_old;
        eos(eos_input_rt, eos_state);

        // f is the quantity we want to zero

        amrex::Real f = eos_state.p - p_in;

        amrex::Real dabar_drho = nse_interp_drho(T, rho, Ye, nse_table::get().abartab);

        // compute the correction to our guess

        amrex::Real drho = -f / (eos_state.dpdr + eos_state.dpdA * dabar_drho
                                    + Ye * eos_state.dpdZ * dabar_drho);

        // update the density
        rho = amrex::Clamp(rho + drho, 0.25 * rho, 4.0 * rho);

        // check convergence

        if (std::abs(drho) < dtol * rho) {
            converged = true;
        }
        iter++;
    }

    if (! converged) {
        amrex::Abort("convergence failure in nse_rho_abar_from_p");
    }

    // rho is set to the last rho
    // we just need to save abar for output
    abar = nse_state.abar;

}

#endif
