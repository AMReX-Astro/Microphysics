#ifndef TEST_FREE_ENERGY_H
#define TEST_FREE_ENERGY_H

#include <free_energy_autodiff.H>
#include <rocky_types.H>

namespace test_free_energy {

using rocky::free_energy_t;
namespace free_energy = rocky::free_energy;

struct scalar_model {
    template <typename Number>
    AMREX_GPU_HOST_DEVICE
    Number specific_free_energy (const Number& r, const Number& t) const
    {
        return r*r*t - t*t*admath::log(r);
    }
};

struct explicit_model {
    AMREX_GPU_HOST_DEVICE
    free_energy_t specific_free_energy (amrex::Real r, amrex::Real t) const
    {
        return {r*r*t - t*t*std::log(r), 2*r*t - t*t/r, r*r - 2*t*std::log(r),
                2*t + t*t/(r*r), 2*r - 2*t/r, -2*std::log(r)};
    }
};

inline bool check ()
{
    // F rounds to the cold offset at every node. Differentiating a
    // table of totals would lose the thermal signal entirely.
    const free_energy::table shifted({2, 4, 1, 3, 33, 49}, [](amrex::Real t) {
        return [t](amrex::Real r) {
            free_energy::sample s{};
            s.parts.term[rocky::contributions_t::cold].f = 1.e30;
            s.parts.term[rocky::contributions_t::lattice] = free_energy::evaluate(scalar_model{}, r, t);
            return s;
        };
    });
    const auto a = free_energy::evaluate(scalar_model{}, 3, 5);
    const auto b = free_energy::evaluate(explicit_model{}, 3, 5);
    auto matches = [](amrex::Real x, amrex::Real y) {
        return std::abs(x-y) <= 32 * std::numeric_limits<amrex::Real>::epsilon() * std::abs(y);
    };
    // Check the complete scalar -> table -> thermodynamics path on
    // a stable patch of the same potential, including both endpoints.
    const auto tab = free_energy::make_table({2, 4, 1, 3, 33, 49}, scalar_model{});
    free_energy::sample point{};
    if (tab.view().lookup(1, 2, point) || tab.view().lookup(3, 4, point)) { return false; }
    for (const amrex::Real r : {2., 2.37, 3.19, 4.}) {
        for (const amrex::Real t : {1., 1.47, 2.83, 3.}) {
            if (!tab.view().lookup(r, t, point)) { return false; }
            free_energy::sample offset{};
            if (!shifted.view().lookup(r,t,offset)) { return false; }
            const auto shifted_f = offset.parts.total();
            const auto unshifted_f = point.parts.total();
            if (shifted_f.dfdr != unshifted_f.dfdr || shifted_f.dfdT != unshifted_f.dfdT ||
                shifted_f.d2fdr2 != unshifted_f.d2fdr2 || shifted_f.d2fdrdT != unshifted_f.d2fdrdT ||
                shifted_f.d2fdT2 != unshifted_f.d2fdT2) { return false; }
            rocky::Result state{};
            free_energy::thermodynamics(point.parts.total(), r, t, state);
            if (!(std::abs(state.p/(2*r*r*r*t-r*t*t)-1) < 1.e-6 &&
                  std::abs(state.cv/(2*t*std::log(r))-1) < 1.e-5 &&
                  std::abs(state.dpdr/(6*r*r*t-t*t)-1) < 1.e-5 &&
                  std::abs(state.dpdT/(2*r*r*r-2*r*t)-1) < 1.e-5)) { return false; }
        }
    }
    return matches(a.f, b.f) && matches(a.dfdr, b.dfdr) && matches(a.dfdT, b.dfdT) &&
           matches(a.d2fdr2, b.d2fdr2) && matches(a.d2fdrdT, b.d2fdrdT) &&
           matches(a.d2fdT2, b.d2fdT2);
}

} // namespace test_free_energy
#endif
