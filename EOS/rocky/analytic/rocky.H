#ifndef ROCKY_ANALYTIC_H
#define ROCKY_ANALYTIC_H

#include <AMReX_REAL.H>
#include <memory>

namespace rocky {

enum class Material { forsterite, Fe85Si15 };

// CGS, with temperature derivatives per kelvin. Phase numbers follow ANEOSV.
// 2 = condensed material and vapor, 4 = solid, 5 = melting, 6 = fluid.
struct Result {
    amrex::Real p, e, s, cv, dpdT, dpdr, cs;
    int phase;

    [[nodiscard]] amrex::Real helmholtz_free_energy(amrex::Real temperature) const
    {
        return e - temperature * s;
    }
};

struct Engine;

// Host reference evaluator. Each instance owns its phase tables and scratch
// storage. Reuse it across calls, with one instance per concurrent worker.
class Analytic {
public:
    explicit Analytic(Material material);
    ~Analytic();

    [[nodiscard]] Result evaluate(amrex::Real rho, amrex::Real temperature);

private:
    std::unique_ptr<Engine> engine;
};

}
#endif
