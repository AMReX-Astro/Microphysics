#ifndef ROCKY_TYPES_H
#define ROCKY_TYPES_H

#include <AMReX_REAL.H>


namespace rocky {

enum class Ionization { upstream, free_energy };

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

}
#endif
