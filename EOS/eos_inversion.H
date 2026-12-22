#ifndef EOS_INVERSION_H
#define EOS_INVERSION_H

#include <AMReX.H>
#include <AMReX_REAL.H>
#include <actual_eos.H>
#include <eos_type.H>

namespace eos_inversion {

    constexpr int max_newton = 100;

    // Map each input mode to the supplied thermodynamic targets and the
    // independent variables Newton updates. The rho-T mode uses neither.
    template <eos_input_t Input>
    struct inversion_traits {
        static constexpr bool double_iter =
            Input == eos_input_ps || Input == eos_input_ph || Input == eos_input_sh;
        static constexpr EOS::eos_iter var = [] {
            if constexpr (Input == eos_input_rh || Input == eos_input_th) {
                return EOS::ienth;
            } else if constexpr (Input == eos_input_tg) {
                return EOS::igibbs;
            } else if constexpr (Input == eos_input_sh) {
                return EOS::ientr;
            } else if constexpr (Input == eos_input_re) {
                return EOS::iener;
            } else {
                return EOS::ipres;
            }
        }();

        // Only the two-variable modes use var2. Only the one-variable modes use dvar.
        static constexpr EOS::eos_iter var2 = Input == eos_input_ps ? EOS::ientr : EOS::ienth;
        static constexpr EOS::eos_iter dvar =
            Input == eos_input_tp || Input == eos_input_th || Input == eos_input_tg ? EOS::idens : EOS::itemp;
    };

    // A reduced EOS state can omit properties and their derivatives.
    template <EOS::eos_iter Var, typename T>
    inline constexpr bool has_quantity =
        (Var == EOS::ipres && has_pressure<T>) ||
        (Var == EOS::iener && has_energy<T>) ||
        (Var == EOS::ientr && has_entropy<T>) ||
        (Var == EOS::ienth && has_enthalpy<T>) ||
        (Var == EOS::igibbs && has_gibbs<T> && has_entropy<T> && has_pressure<T>);

    struct eos_quantity {
        amrex::Real value;
        amrex::Real dT;
        amrex::Real drho;
    };

    // Select a target property and its rho and T derivatives at compile time.
    template <EOS::eos_iter Var, typename T>
    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    eos_quantity quantity (const T& state)
    {
        static_assert(has_quantity<Var, T>, "EOS state is missing the inversion target");

        if constexpr (Var == EOS::ipres) {
            return {state.p, state.dpdT, state.dpdr};
        } else if constexpr (Var == EOS::iener) {
            return {state.e, state.dedT, state.dedr};
        } else if constexpr (Var == EOS::ientr) {
            return {state.s, state.dsdT, state.dsdr};
        } else if constexpr (Var == EOS::ienth) {
            return {state.h, state.dhdT, state.dhdr};
        } else if constexpr (Var == EOS::igibbs) {
            // At fixed composition, dg = dP/rho - s dT.
            return {state.g, state.dpdT / state.rho - state.s, state.dpdr / state.rho};
        }
    }


    // Both update routines return false if the iteration cannot proceed.
    // Test the unconstrained correction for convergence, since clipping to a
    // floor can leave the iterate unchanged even far from the target.
    // Match Var by varying DVar and holding the other independent variable fixed.
    template <EOS::eos_iter Var, EOS::eos_iter DVar, typename T>
    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    bool single_iter_update (T& state, amrex::Real v_want, bool& converged)
    {
        static_assert(DVar == EOS::itemp || DVar == EOS::idens);

        const auto q = quantity<Var>(state);
        amrex::Real x, dvdx, xtol, smallx;

        if constexpr (DVar == EOS::itemp) {
            x = state.T;
            dvdx = q.dT;
            smallx = EOSData::mintemp;
            xtol = eos_rp::eos_ttol;
        } else {
            x = state.rho;
            dvdx = q.drho;
            smallx = EOSData::mindens;
            xtol = eos_rp::eos_dtol;
        }

        // Take a Newton step using the derivative with respect to DVar.
        if (dvdx == 0.0_rt) {
            return false;
        }
        const amrex::Real dx = (v_want - q.value) / dvdx;
        if (!std::isfinite(dx)) {
            return false;
        }
        amrex::Real xnew = x + dx;

        // Don't let the temperature/density change by more than a factor of two
        xnew = amrex::Clamp(xnew, 0.5_rt * x, 2.0_rt * x);

        // Don't let us freeze/evacuate
        xnew = amrex::max(smallx, xnew);

        if constexpr (DVar == EOS::itemp) {
            state.T = xnew;
        } else {
            state.rho = xnew;
        }

        converged = std::abs(dx) < xtol * x;
        return converged || xnew != x;
    }


    template <EOS::eos_iter Var1, EOS::eos_iter Var2, typename T>
    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    bool double_iter_update (T& state, amrex::Real v1_want, amrex::Real v2_want,
                             bool& converged)
    {
        const auto [v1, dv1dt, dv1dr] = quantity<Var1>(state);
        const auto [v2, dv2dt, dv2dr] = quantity<Var2>(state);

        amrex::Real told = state.T;
        amrex::Real rold = state.rho;

        // Solve the linearized system for the density and temperature corrections:
        // dv1dr * delr + dv1dt * delt = v1_want - v1
        // dv2dr * delr + dv2dt * delt = v2_want - v2
        amrex::Real v1i = v1_want - v1;
        amrex::Real v2i = v2_want - v2;

        const amrex::Real det = dv1dr * dv2dt - dv2dr * dv1dt;
        if (det == 0.0_rt) {
            return false;
        }
        const amrex::Real delr = (v1i * dv2dt - v2i * dv1dt) / det;
        const amrex::Real delt = (v2i * dv1dr - v1i * dv2dr) / det;
        if (!std::isfinite(delr) || !std::isfinite(delt)) {
            return false;
        }
        amrex::Real rnew = rold + delr;
        amrex::Real tnew = told + delt;

        // Don't let the temperature or density change by more
        // than a factor of two
        tnew = amrex::Clamp(tnew, 0.5e0_rt * told, 2.0e0_rt * told);
        rnew = amrex::Clamp(rnew, 0.5e0_rt * rold, 2.0e0_rt * rold);

        // Don't let us freeze or evacuate
        tnew = amrex::max(EOSData::mintemp, tnew);
        rnew = amrex::max(EOSData::mindens, rnew);

        // Store the new temperature and density
        state.rho = rnew;
        state.T = tnew;

        converged = std::abs(delr) < eos_rp::eos_dtol * rold &&
                    std::abs(delt) < eos_rp::eos_ttol * told;
        return converged || rnew != rold || tnew != told;
    }


    // The EOS implementation supplies actual_eos() to evaluate properties and
    // derivatives at the current rho and T, and finalize_state() to finish
    // updating the state using the saved targets.
    template <eos_input_t Input, typename T>
    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    bool invert_eos_impl (T& state)
    {
        using traits = inversion_traits<Input>;

        // Runtime dispatch instantiates every mode. Discard unsupported bodies so
        // reduced states never instantiate accessors for fields they do not have.
        constexpr bool supported = Input == eos_input_rt ||
            (has_quantity<traits::var, T> &&
             (!traits::double_iter || has_quantity<traits::var2, T>));

        if constexpr (!supported) {
            return false;
        } else {
            // Save the input targets before actual_eos() overwrites those fields.
            amrex::Real v_want{}, v1_want{}, v2_want{};
            if constexpr (Input != eos_input_rt) {
                if constexpr (traits::double_iter) {
                    v1_want = quantity<traits::var>(state).value;
                    v2_want = quantity<traits::var2>(state).value;
                } else if constexpr (Input == eos_input_tg) {
                    v_want = state.g;
                } else {
                    v_want = quantity<traits::var>(state).value;
                }
            }

            // With rho and T supplied, evaluate the EOS only once.
            bool converged = Input == eos_input_rt;

            for (int iter = 1; iter <= max_newton; ++iter) {
                if constexpr (Input == eos_input_tg || Input == eos_input_sh) {
                    if (!(state.rho >= EOSData::mindens && state.rho <= EOSData::maxdens &&
                          state.T >= EOSData::mintemp && state.T <= EOSData::maxtemp)) {
                        return false;
                    }
                }
                actual_eos(state);

                // Calculate enthalpy the usual way, h = e + p / rho.
                if constexpr (has_enthalpy<T>) {
                    state.h = state.e + state.p / state.rho;
                    state.dhdr = state.dedr + state.dpdr / state.rho - state.p / (state.rho * state.rho);
                    state.dhdT = state.dedT + state.dpdT / state.rho;
                }

                if constexpr (Input == eos_input_tg) {
                    state.g = state.h - state.T * state.s;
                }

                // Evaluate the EOS at the converged guess before finalizing.
                if (converged || iter == max_newton) {
                    break;
                }
                if constexpr (Input != eos_input_rt) {
                    if constexpr (traits::double_iter) {
                        if (!double_iter_update<traits::var, traits::var2>(state, v1_want, v2_want, converged)) {
                            break;
                        }
                    } else {
                        if (!single_iter_update<traits::var, traits::dvar>(state, v_want, converged)) {
                            break;
                        }
                    }
                }
            }

            finalize_state(Input, state, v_want, v1_want, v2_want);

            if constexpr (has_gibbs<T> && Input != eos_input_tg) {
                state.g = state.h - state.T * state.s;
            }
            return converged;
        }
    }


    // Dispatch once on the runtime input mode so the Newton loop is specialized
    // for both that mode and the state type. Return whether the solve converged.
    template <typename T>
    AMREX_GPU_HOST_DEVICE AMREX_INLINE
    bool invert_eos (eos_input_t input, T& state)
    {
        using namespace eos_inversion;

        switch (input) {
        case eos_input_rt:
            return invert_eos_impl<eos_input_rt>(state);
        case eos_input_rh:
            return invert_eos_impl<eos_input_rh>(state);
        case eos_input_tp:
            return invert_eos_impl<eos_input_tp>(state);
        case eos_input_rp:
            return invert_eos_impl<eos_input_rp>(state);
        case eos_input_re:
            return invert_eos_impl<eos_input_re>(state);
        case eos_input_ps:
            return invert_eos_impl<eos_input_ps>(state);
        case eos_input_ph:
            return invert_eos_impl<eos_input_ph>(state);
        case eos_input_th:
            return invert_eos_impl<eos_input_th>(state);
        case eos_input_tg:
            return invert_eos_impl<eos_input_tg>(state);
        case eos_input_sh:
            return invert_eos_impl<eos_input_sh>(state);
        }

#ifndef AMREX_USE_GPU
        amrex::Error("Unknown EOS input");
#endif
        return false;
    }

} // namespace eos_inversion


///
/// A driver to manage EOS inversion, if necessary.  Some EOS
/// implementations handle the inversion algebraically
/// (EOS_NEEDS_INVERSION = false), in which case we just pass to their
/// driver.
///
template <typename I, typename T>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
bool eos_driver (I input, T& state)
{
    static_assert(std::is_same_v<I, eos_input_t>, "input must be an eos_input_t");

    if constexpr (EOS_NEEDS_INVERSION) {
        return eos_inversion::invert_eos(input, state);
    } else {
        actual_eos(input, state);
        return true;
    }

}

#endif
