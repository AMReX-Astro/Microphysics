#ifndef ROCKY_MELTING_H
#define ROCKY_MELTING_H

// Solid-liquid equilibrium, adapted from ANELSM. See README.md.
namespace rocky {

// Initialization also uses the boundary densities outside the mixed region.
// Keep its iteration counts and failure codes separate from the phase label.
inline melt_solution_t Engine::solve_melt(Real rho, Real T, int offset, int mode)
{
    const auto* a = state.anes.ack + offset;
    const bool fast = a[71] == 0;
    const int request = fast || mode < 1 || mode > 3 ? 0 : mode;
    melt_solution_t solution{};
    auto& rs = solution.solid_density;
    auto& rl = solution.liquid_density;
    auto finish = [&](Phase phase) {
        solution.state.phase = phase;
        solution.status = request == 2 ? solution.iterations : static_cast<int>(phase) - 3;
        return solution;
    };

    if (fast || mode <= 0) {
        const Phase phase = melt_region(rho, T, offset);
        if (phase != Phase::undetermined) { return finish(phase); }
    }

    // Start with the reference melt densities or their high-T extrapolation.
    // Retry once with a smaller fractional Newton step if the solve fails.
    for (Real limit : {0.02, 0.01}) {
        rl = a[46];
        rs = state.fnes.ack46;
        if (T > a[17] && (fast || mode <= 0 || mode == 2)) {
            rl += (T - a[17]) / a[49];
            if (rho <= rl) { return finish(Phase::fluid); }
            rs = rl * state.fnes.ack46 / a[46];
            if (fast) {
                if (T <= a[51] && T < a[17] + a[50] * (rho - a[10])) { return finish(Phase::solid); }
                if (rho > rs) {
                    limit = 0.05;
                    rl = rho * 0.99;
                    rs = rho * 1.01;
                }
            }
        }

        for (int iteration = 1; iteration <= 500; ++iteration) {
            solution.iterations = iteration;
            // Disable melting to evaluate the solid branch alone.
            state.fnes.ack46 = 0;
            const auto solid = single_phase(rs, T, offset, Phase::single);
            state.fnes.ack46 = a[45];
            if (solid.dpdr <= 0) {
                solution.status = request == 3 ? -3 : -4;
                break;
            }
            const auto liquid = single_phase(rl, T, offset, Phase::single);
            if (liquid.dpdr <= 0) {
                solution.status = request == 3 ? -3 : -4;
                break;
            }

            // Solve p_l = p_s and g_l = g_s together. At fixed temperature
            // dg = dp/rho, so the Jacobian needs only the two compressibilities.
            const Real dp = liquid.p - solid.p;
            const Real gl = liquid.e - T * liquid.s + liquid.p / rl;
            const Real gs = solid.e - T * solid.s + solid.p / rs;
            const Real denominator = solid.dpdr * (1 / rs - 1 / rl);
            if (denominator == 0) {
                solution.status = -1;
                break;
            }
            Real drs = (gl - gs - dp / rl) / denominator;
            Real drl = (drs * solid.dpdr - dp) / liquid.dpdr;
            if (fast) {
                if (rho > rs * 1.04 && drl < 0 && drs < 0) { return finish(Phase::solid); }
                if (rho * 1.04 < rl && drl > 0 && drs > 0) { return finish(Phase::fluid); }
            }
            if (std::abs(drl) <= rl * 1.e-7) {
                if (rho <= rl) { return finish(Phase::fluid); }
                if (rho >= rs) { return finish(Phase::solid); }
                solution.state = melt_mixture(rho, T, rs, rl, solid, liquid);
                return finish(Phase::melting);
            }
            if (iteration == 500) {
                solution.status = -2;
                break;
            }
            if (iteration >= 400) {
                drs *= 0.1;
                drl *= 0.1;
            }
            rs += std::clamp(drs, -limit * rs, limit * rs);
            rl += std::clamp(drl, -limit * rl, limit * rl);
            if (rs <= rl) { rs = rl * 1.00001; }
        }
    }
    if (request == 0) { throw std::runtime_error("rocky solid-liquid equilibrium failed"); }
    return solution;
}

}
#endif
