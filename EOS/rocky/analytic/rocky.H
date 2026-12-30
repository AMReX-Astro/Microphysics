#ifndef ROCKY_ANALYTIC_H
#define ROCKY_ANALYTIC_H

#include "engine.H"
#include <free_energy.H>
#include <memory>

namespace rocky {

// Host reference evaluator. Each instance owns its phase tables and scratch
// storage. Reuse it across calls, with one instance per concurrent worker.
class Analytic {
public:
    explicit Analytic(Material material, Ionization model = Ionization::free_energy)
        : engine(std::make_unique<Engine>(material, model)) {}

    [[nodiscard]] Result evaluate(amrex::Real rho, amrex::Real T)
    {
        return engine->evaluate(rho, T);
    }

    // At fixed composition, dF = p/rho^2 drho - s dT. These are the
    // model's thermodynamic derivatives, which can be checked against
    // finite differences of F away from phase boundaries.
    [[nodiscard]] free_energy_t helmholtz_free_energy(amrex::Real rho, amrex::Real T)
    {
        const auto q = evaluate(rho, T);
        const auto rho2 = rho * rho;
        return {q.helmholtz_free_energy(T), q.p / rho2, -q.s,
                (q.dpdr - 2 * q.p / rho) / rho2, q.dpdT / rho2, -q.cv / T};
    }

private:
    std::unique_ptr<Engine> engine;
};

}
#endif
