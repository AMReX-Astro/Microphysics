#ifndef ROCKY_TYPES_H
#define ROCKY_TYPES_H

#include <AMReX_REAL.H>

namespace rocky
{

enum class Model { equilibrium, upstream };

enum class Material { forsterite, Fe85Si15 };

// Phase numbers follow ANEOSV.
enum Phase : int {
    undetermined = 0,
    single = 1,
    condensed_vapor = 2,
    solid = 4,
    melting = 5,
    fluid = 6
};

// CGS, with temperature derivatives per kelvin at the public interface.
struct Result {
    amrex::Real p, e, s, cv, dpdT, dpdr, cs;
    Phase phase;

    [[nodiscard]] amrex::Real helmholtz_free_energy(amrex::Real temperature) const
    {
        return e - temperature * s;
    }
};

} // namespace rocky
#endif
