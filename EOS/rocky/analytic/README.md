# Rocky analytic reference

This header-only directory implements the type 4 paths used by two planetary materials.
It builds independently of the production EOS dispatch. It has no Fortran
runtime dependency, input parser, general material support or table file
dependency.

Instantiate one double precision host evaluator per material per worker.
Construction builds phase boundaries. Calls reuse mutable scratch storage.

```cpp
rocky::Analytic mantle(rocky::Material::forsterite);
auto state = mantle.evaluate(rho, T);
auto energy = mantle.helmholtz_free_energy(rho, T);
```

Use density in g/cm³ and temperature in K. The public interface converts
the internal eV coordinate with 11604.5 K/eV to match the source driver.
The specific Helmholtz energy is e − Ts in erg/g. This is a reconstruction
from the reference outputs. Consistency of its derivatives with the returned
pressure and entropy is a separate physics test.

## Physics changes

Search the headers for `ROCKY_PHYSICS_CHANGE`. Each entry names the source
routine, the assumption being changed and the physical reason.

The default `Ionization::free_energy` preserves the ANION2 mean charge law
and completes its specific free energy with charge-state entropy and
the integral of the inverse charge law. This is a model assumption. It
does not establish consistency of the other EOS contributions or across
phase boundaries. Select `Ionization::upstream` as the second constructor
argument to reproduce the original model, including phase initialization.

## Source map

* [M-ANEOS](https://github.com/isale-code/M-ANEOS/tree/58d75bc499a371c98de28d5bd7f772b43f97037f)
  provides the routines and ANDATA atomic data. See license.txt.
* [Forsterite SLVTv1.0G1](https://github.com/ststewart/aneos-forsterite-2019/tree/24a19e22b413fa2fe488d9197ff696cfa8ac6aa2)
  supplies the mantle parameters. The input repository lacks an explicit
  license. Permissive use of the numerical parameters is assumed pending
  confirmation before redistribution.
* [Fe85Si15 SLVTv0.2G1](https://github.com/ststewart/aneos-Fe85Si15-2020/tree/1e7222746aabed9bb17fe9db1dba6222a0084d98)
  supplies the core parameters. See license.txt.

The translation used f2c as an intermediate step. Routine names, labels
and coefficient indices are retained for comparison. The C++ engine owns
the original COMMON data. materials.H supplies the input coefficients,
aneos2.H initializes the model, and aneosv.H performs scalar phase
selection. Follow aneos1.H for the single-phase calculation, ionization.H
for ionization and ane2ph.H for coexistence. Diagnostic output and
unrelated models are omitted.

## Regression

From unit_test/test_rocky run `make -j4 AMREX_HOME=/path/to/amrex` and
`./main3d.gnu.ex`. Each reference.dat row contains the material index
(0 for mantle, 1 for core), density, temperature, pressure, specific
internal energy, specific entropy, specific heat at constant volume,
pressure derivatives at fixed density and fixed temperature respectively,
sound speed and phase from the original double precision Fortran driver.
All quantities use CGS and kelvin. The test checks exact phase agreement
and scales each absolute difference by max(1, |reference|).

The reference rows exercise upstream mode. For the default model the test
also differences F and its gradient at eight smooth ionized states to
check the gradient, Hessian and both mixed derivative identities.
