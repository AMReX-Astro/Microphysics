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

The optional melt table evaluates the Clapeyron slope at the current
temperature for both phases. ANE2PH_MELT used a saved slope when computing
heat capacity. Both shipped materials use the direct equilibrium solve.

## Source code and material data

* [M-ANEOS](https://github.com/isale-code/M-ANEOS/tree/58d75bc499a371c98de28d5bd7f772b43f97037f)
  provides the reference algorithms. The atomic weights and successive
  ionization energies for O, Mg, Si and Fe in `materials.H` come from
  [ANDATA.f](https://github.com/isale-code/M-ANEOS/blob/58d75bc499a371c98de28d5bd7f772b43f97037f/src/ANDATA.f).
* [Forsterite SLVTv1.0G1](https://github.com/ststewart/aneos-forsterite-2019/tree/24a19e22b413fa2fe488d9197ff696cfa8ac6aa2)
  supplies the mantle composition and EOS coefficients in `materials.H`. The input repository lacks an explicit
  license. Permissive use of the numerical parameters is assumed pending
  confirmation before redistribution.
* [Fe85Si15 SLVTv0.2G1](https://github.com/ststewart/aneos-Fe85Si15-2020/tree/1e7222746aabed9bb17fe9db1dba6222a0084d98)
  supplies the core composition and EOS coefficients in `materials.H`.

The initial translation used f2c. The remaining translated routines retain
source labels and coefficient indices for comparison. Each engine owns the
workspace that replaces the original COMMON blocks.

* `aneos2.H` initializes the model from `materials.H`.
* `phase_selection.H` selects the phase before evaluating the sound speed.
* `aneos1.H` evaluates a single phase, including `ionization.H`.
* `melting.H` solves for equal pressure and specific Gibbs energy.
* `coexistence.H` combines solid and liquid states and evaluates the optional
  melt table. `vapor.H` interpolates the vapor dome.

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
check the gradient, Hessian and both mixed derivative identities. In the
melting region it compares heat capacity and the pressure slope against
centered differences and checks an artificial three-knot melt table against
the direct solver at its middle knot.

## MIT license notices

The following terms apply to the M-ANEOS code and the Fe85Si15 material
parameters, respectively credited to the two copyright holders below.

```text
MIT License

Copyright (c) 2019 M-ANEOS Developers
Copyright (c) 2020 Sarah T. Stewart

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```
