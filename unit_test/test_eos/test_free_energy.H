#ifndef TEST_FREE_ENERGY_H
#define TEST_FREE_ENERGY_H

#include <free_energy_autodiff.H>

namespace test_free_energy {

struct scalar_model {
    template <typename Number>
    AMREX_GPU_HOST_DEVICE
    Number specific_free_energy (const Number& r, const Number& t) const
    {
        return r*r*t + t*t*admath::log(r);
    }
};

struct explicit_model {
    AMREX_GPU_HOST_DEVICE
    free_energy_t specific_free_energy (amrex::Real r, amrex::Real t) const
    {
        return {r*r*t + t*t*std::log(r), 2*r*t + t*t/r, r*r + 2*t*std::log(r),
                2*t - t*t/(r*r), 2*r + 2*t/r, 2*std::log(r)};
    }
};

inline void check ()
{
    const auto a = free_energy::evaluate(scalar_model{}, 3, 5);
    const auto b = free_energy::evaluate(explicit_model{}, 3, 5);
    auto matches = [](amrex::Real x, amrex::Real y) {
        return std::abs(x-y) <= 32 * std::numeric_limits<amrex::Real>::epsilon() * std::abs(y);
    };
    AMREX_ALWAYS_ASSERT(matches(a.f, b.f) && matches(a.dfdr, b.dfdr) && matches(a.dfdT, b.dfdT));
    AMREX_ALWAYS_ASSERT(matches(a.d2fdr2, b.d2fdr2) && matches(a.d2fdrdT, b.d2fdrdT) &&
                        matches(a.d2fdT2, b.d2fdT2));
}

} // namespace test_free_energy
#endif
