#ifndef ROSENBROCK_REJECTION_H
#define ROSENBROCK_REJECTION_H

#include <cmath>
#include <limits>
#include <integrator_data.H>

#include <AMReX_GpuPrint.H>
#include <network_properties.H>

namespace rosenbrock {

enum class rejection {
    none, lower_bound, upper_bound, energy, nonfinite, species_change, error, lu, count
};

struct step_check {
    rejection reason{rejection::none};
    int component{};      // 1-based equation index, or 0 if no single equation applies
    amrex::Real limit{};  // bound crossed by X, |X| for a change check, or energy
};

AMREX_GPU_HOST_DEVICE AMREX_INLINE
const char* rejection_name (rejection reason)
{
    switch (reason) {
    case rejection::lower_bound:    return "species lower bound";
    case rejection::upper_bound:    return "species upper bound";
    case rejection::energy:         return "nonpositive energy";
    case rejection::nonfinite:      return "non-finite state";
    case rejection::species_change: return "species change";
    case rejection::error:          return "error estimate";
    case rejection::lu:             return "LU factorization";
    default:                        return "none";
    }
}

AMREX_GPU_HOST_DEVICE AMREX_INLINE
const char* component_name (int n)
{
    return n == net_ienuc ? "energy" : NetworkProperties::short_spec_name(n);
}

// Accumulate across the entire solve, including rejected intermediate stages.
// A burn retry gets its own integrator state and starts with fresh counters.
struct rejection_stats {
    // Count each rejected attempt once, indexed by its rejection reason.
    int counts[static_cast<int>(rejection::count)]{};

    // Keep the last rejection even if subsequent steps succeed.
    step_check last{};
    int stage{};         // intermediate stage number, or 0 for final update or LU failure
    amrex::Real time{};  // elapsed burn time at the start of the rejected step (s)
    amrex::Real h{};     // attempted timestep before reduction (s)

    // Values of last.component at step start and at the rejected stage or
    // final update. Species use mass fractions even for SDC. Energy retains
    // the integrator's scaling.
    amrex::Real current{};
    amrex::Real trial{};

    // For an error-test rejection, preserve the weighted RMS norm and
    // largest absolute weighted term before later steps overwrite them.
    amrex::Real rejected_norm{};
    amrex::Real rejected_term{};

    // A stage can fail before the error test, so these norms may refer
    // to earlier attempts. A negative norm means none is available yet.
    amrex::Real accepted_error{-1};    // norm on the last accepted step
    amrex::Real last_error{-1};        // most recently computed norm
    amrex::Real max_weighted_error{};  // largest |error_i| / (atol_i + rtol_i * max(|y_i|, |ynew_i|))
    int error_component{};              // 1-based index of that term, or 0 before the first test

    AMREX_GPU_HOST_DEVICE
    void print (int istate, amrex::Real exit_time, amrex::Real exit_h) const
    {
        if (last.reason == rejection::none) {
            AMREX_DEVICE_PRINTF("Rosenbrock: no rejected steps\n");
        } else {
            AMREX_DEVICE_PRINTF("Rosenbrock last rejected step:\n"
                                "    reason              = %s\n"
                                "    t                   = %.17g\n"
                                "    attempted h         = %.17g\n",
                                rejection_name(last.reason), time, h);
            if (stage > 0) {
                AMREX_DEVICE_PRINTF("    stage               = %d\n", stage);
            } else if (last.reason != rejection::lu) {
                AMREX_DEVICE_PRINTF("    stage               = final update\n");
            }
            if (last.component > 0) {
                const char* variable = last.component == net_ienuc ? "energy" : "X";
                AMREX_DEVICE_PRINTF("    component           = %s\n"
                                    "    current %-11s = %.17g\n"
                                    "    trial %-13s = %.17g\n",
                                    component_name(last.component), variable, current, variable, trial);
                if (last.reason == rejection::lower_bound || last.reason == rejection::upper_bound ||
                    last.reason == rejection::energy || last.reason == rejection::species_change) {
                    AMREX_DEVICE_PRINTF("    %-19s = %.17g\n",
                                        last.reason == rejection::species_change ? "|X| limit" : "limit",
                                        last.limit);
                }
            }
            if (last.reason == rejection::error) {
                AMREX_DEVICE_PRINTF("    rejected error norm = %.6e (limit 1)\n"
                                    "    largest error term  = %s (%.6e)\n",
                                    rejected_norm, component_name(last.component), rejected_term);
            }
        }
        if (istate == IERR_DT_UNDERFLOW) {
            AMREX_DEVICE_PRINTF("    h at underflow      = %.17g\n"
                                "    underflow threshold = %.17g\n",
                                exit_h, 10 * std::abs(exit_time) * std::numeric_limits<amrex::Real>::epsilon());
        }
        if (error_component > 0) {
            AMREX_DEVICE_PRINTF("\nRosenbrock error estimates:\n");
            if (accepted_error >= 0) {
                AMREX_DEVICE_PRINTF("    last accepted error = %.6e\n", accepted_error);
            }
            AMREX_DEVICE_PRINTF("    last computed error = %.6e\n"
                                "    largest error term  = %s (%.6e)\n",
                                last_error, component_name(error_component), max_weighted_error);
        }
        if (last.reason != rejection::none) {
            AMREX_DEVICE_PRINTF("\nRosenbrock rejection counts:\n");
            for (int i = 1; i < static_cast<int>(rejection::count); ++i) {
                AMREX_DEVICE_PRINTF("    %-19s = %d\n", rejection_name(static_cast<rejection>(i)), counts[i]);
            }
            AMREX_DEVICE_PRINTF("\n");
        }
    }
};

}
#endif
