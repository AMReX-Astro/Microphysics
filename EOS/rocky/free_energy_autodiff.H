#ifndef ROCKY_FREE_ENERGY_AUTODIFF_H
#define ROCKY_FREE_ENERGY_AUTODIFF_H

#include "tabular/free_energy_table.H"
#include <microphysics_autodiff.H>
#include <type_traits>

namespace rocky::free_energy {

// A model holds the fixed composition and parameters. Its only thermal
// input is (rho,T). Analytic models return a scalar of the input type.
// A phase solver or interpolant may instead return the complete Hessian.
template <typename Model>
AMREX_GPU_HOST_DEVICE AMREX_INLINE
free_energy_t evaluate (const Model& model, amrex::Real rho, amrex::Real T)
{
    if constexpr (std::is_same_v<decltype(model.specific_free_energy(rho, T)), free_energy_t>) {
        return model.specific_free_energy(rho, T);
    } else {
        // Differentiate a two-component gradient in the same two
        // directions. Both levels are seeded with the identity, so one
        // model evaluation gives the gradient and both Hessian rows.
        using gradient = autodiff::dual_array<0, 1>;
        using number = autodiff::Dual<gradient, microphysics_autodiff::GradArray<gradient, 0, 1>>;
        number r = rho;
        number t = T;
        r.val.grad(0) = 1;
        r.grad(0) = 1;
        t.val.grad(1) = 1;
        t.grad(1) = 1;
        static_assert(std::is_same_v<decltype(model.specific_free_energy(r, t)), number>,
                      "specific_free_energy must return the input scalar type by value");
        const number f = model.specific_free_energy(r, t);
        return {f.val.val, f.val.grad(0), f.val.grad(1),
                f.grad(0).grad(0), f.grad(0).grad(1), f.grad(1).grad(1)};
    }
}

// Ordinary scalar and explicit-derivative models need no table hooks.
template <typename Model>
table make_table(grid bounds, const Model& model, amrex::Real tolerance = amrex::Real(1.e-4))
{
    return table(bounds, [&](amrex::Real T) {
        return [&, T](amrex::Real rho) {
            sample s{};
            s.parts.term[contributions_t::lattice] = evaluate(model, rho, T);
            return s;
        };
    }, tolerance);
}

} // namespace rocky::free_energy

#endif
