# Rocky analytic reference

This header-only directory implements the type 4 paths used by two planetary materials.
It builds independently of the production EOS dispatch. It has no Fortran
runtime dependency, input parser, general material support or table file
dependency.

Use the double-precision host evaluator with density in g/cm³ and
temperature in K. For a set of densities at one temperature, reuse an
immutable isotherm to solve for the coexistence endpoints only once.

```cpp
const rocky::Analytic mantle(rocky::Material::forsterite);
const auto row = mantle.isotherm(T);
const auto state = row.evaluate(rho);
const auto energy = row.helmholtz_free_energy(rho).energy;
// For an isolated point, mantle.helmholtz_free_energy(rho, T) returns
// the same rocky::free_energy_t directly.
```

The potential is specific Helmholtz free energy in erg/g. Its gradient
and Hessian use density and kelvin at fixed composition. The internal
temperature is in eV. Equilibrium uses the 11605.64 K/eV scale of
[ANEOS2](https://github.com/isale-code/M-ANEOS/blob/58d75bc499a371c98de28d5bd7f772b43f97037f/src/ANEOS2.f#L215)
to reproduce the fitted reference, Debye and melting temperatures.
Upstream comparisons retain the regression driver's 11604.5 K/eV.
The derivatives use the same conversion as the input in each mode.

At 298 K and the deck reference densities, the equilibrium pressures are
about 1.003 and 1.024 bar for forsterite and Fe85Si15. Compared with
the target of 1 bar these offsets correspond to relative density changes
below 2e-8. The test also checks bulk moduli, triple temperatures, fusion
enthalpies and liquid to solid density ratios against the material decks.
These checks measure recovery of the fit, not its experimental accuracy.

## Model choices

The default `Model::equilibrium` assembles the single-phase potential
from cold compression or expansion, lattice vibrations, a molecular
crossover, the liquid correction where applicable, and ionization.
It solves for equal pressure and specific Gibbs energy at coexistence.
Between endpoints the potential is linear in specific volume, so the
isothermal pressure derivative vanishes. The adiabatic sound speed
includes the thermal response of the coexistence curve.

Search for `ROCKY_PHYSICS_CHANGE` for departures from M-ANEOS. They
include charge-state entropy, revised energy integrals, suppression of
the classical crossover at low temperature and a continuation into
dilute gas for each material. These are modeling choices.
Numerical stability and derivative consistency alone do not establish
their experimental accuracy. Evaluation throws on unstable equilibrium
states. The test grid spans 250 to 45000 K and 1e-6 to 15 g/cm³.

### Cold condensed matter

The cold energy is the work integral from the zero-pressure density.
A series in inverse linear compression avoids subtracting nearly equal
primitives from 0.97 to 5 times the cold density. This covers the
compressed states on the entire impact grid. The test checks the quadratic minimum
at the nearest representable densities and integrates the pressure law
independently across the switch to the analytic primitives.
For larger compressions the screened repulsion uses a fixed-order
series for E₃ with its logarithmic term separated. The screening
arguments of both materials are below 3.34. This range sets the
truncation order and must be checked when adding a material.

In a compressed solid the Debye free energy relative to the cold curve
is proportional to −T⁴ at low temperature. The positive classical
crossover term would dominate it. The weight in `single_phase.H` is
unity up to θ/T = 4.5 and falls as (T/θ)³ at large θ/T. This makes the
weighted contribution higher order than T⁴. The onset and width are
empirical. The test checks the limiting coefficients of entropy and
heat capacity on the solid branch. This branch test does not extend
the temperature range of the equilibrium solver.

### Dilute vapor

The lattice fit extrapolated to zero density would retain a heat capacity
of 3.99 R in Fe85Si15. Forsterite can develop negative heat capacity in
cold molecular vapor. We join the fitted potential to the ideal vapor
potential with a quintic in log density, matching the value, gradient
and Hessian at each end. Forsterite transitions between 1e-6 and 1e-12
g/cm³. Fe85Si15 retains the fit down to its upstream dilute cutoff of
1e-20 g/cm³ and reaches the ideal limit at 1e-40 g/cm³. The broad interval
reduces the pressure correction from differentiating the weight. These
intervals are extrapolation choices, not measured material parameters.
Saturation pressures below the fitted domain are sensitive to this choice
even for bulk densities inside the grid.

At fixed positive temperature as density tends to zero the nuclear
contribution gives p = ρRT and cv = 3R/2. Here R is the gas constant per
unit mass of atoms in the temperature coordinate used. The energy
includes cohesion and, for dissociated forsterite, half the molecular
bond energy per atom. The electronic potential is added separately.

### Cold material in a partially filled cell

The equilibrium solver treats all available volume as shared by the
coexisting phases. It has no independent variable for empty volume or
stress carried by a connected solid. An average density below the solid
density can therefore place a cold cell on the sublimation curve. This
also happens in a dilute ambient medium made of the same material.

At 300 K the model predicts a saturated forsterite vapor density of
3.71e-92 g/cm³ and pressure of 4.60e-83 dyn/cm². Even a cube 50 km on a
side filled with this vapor would contain about 1.4e-49 atoms on average.
These figures describe an extrapolation to effectively empty space.
They have no experimental precision. The dense endpoint is about
3.22 g/cm³. At a bulk density of 1 g/cm³ nearly all mass is solid but
about 69% of the volume is on the vapor side of the lever rule.

At fixed temperature the pressure is independent of bulk density
inside the coexistence interval. The adiabatic sound speed is then

    c = |dp_sat/dT| sqrt(T/cv) / rho.

At 300 K and 1 g/cm³ this gives 2.17e-85 cm/s for pure forsterite.
This is the response to a volume change with instantaneous redistribution
between phases. Using it as the elastic wave speed in solid rock would
be inappropriate. A frozen mass fraction alone would still leave a
highly compressible void unless the model also specifies how the solid
carries stress.

The standalone test independently finds the zero-pressure solid by
bisection. In the neutral, dissociated gas limit, equality of specific
Gibbs energies gives

    rho_v = (theta / thermal_scale)^(3/2) exp((f_s - binding) / (R theta)).

Here theta is temperature in eV, R is the specific gas constant per eV,
and binding includes cohesion and half the molecular dissociation energy
per atom. The test uses the gas enthalpy for the Clapeyron slope and the
solid isobaric heat capacity for the limiting mixture cv. It checks both
materials at 250, 300 and 350 K without differencing exponentially small
changes in the mixture free energy.

There is a separate discrepancy near melting. At approximately 2163 K
the equilibrium model predicts a forsterite triple pressure of 3.90
dyn/cm². [Nagahara et al. (1994)](https://doi.org/10.1016/0016-7037(94)90426-X)
report 52 dyn/cm². The model vapor endpoint lies inside the interpolation
interval at about 1e-9 g/cm³. As a sensitivity check, changing only the
forsterite fit and gas densities to 1e-30 and 1e-40 g/cm³ in a local
material copy and reevaluating the solid–vapor tangent at the original
triple temperature gives about 31 dyn/cm². That extrapolation also gives
negative vapor heat capacity at 1000 K. The continuation needs independent
calibration. Both choices give the same limiting pressure at 300 K.

### Independent vapor chemistry comparison

The optional `unit_test/test_rocky/forsterite_vapor.py` diagnostic solves
for equilibrium between pure condensed Mg₂SiO₄ and an ideal gas of Mg,
MgO, Si, SiO, SiO₂, O and O₂. It assumes congruent evaporation, so the
**total** gas inventory has Mg:Si:O = 2:1:4. Each partial pressure in
bar follows from the element chemical potentials and the standard
formation Gibbs energy. The calculation neglects other species,
condensed-phase pressure corrections and any change in the residual
solid composition. It uses the rocky melting temperature (2163 K)
to choose the solid or liquid reference.

Download the eight [NIST-JANAF](https://janaf.nist.gov/) text tables to
a scratch directory and run from the repository root with Bash:

```sh
tables=$(mktemp -d)
for name in Mg-028 Mg-029 Mg-005 Mg-011 Si-005 O-012 O-040 O-001
do
    curl -fsSL "https://janaf.nist.gov/tables/$name.txt" -o "$tables/$name.txt"
done
python3 unit_test/test_rocky/forsterite_vapor.py "$tables"
```

The CSV gives total pressure and gas mole fractions. The following
comparison uses rocky's equilibrium pressure at 1 g/cm³ in coexistence.

| Temperature (K) | Ideal gas chemistry (dyn/cm²) | Rocky (dyn/cm²) |
| ---: | ---: | ---: |
| 300 | 5.77e-77 | 4.60e-83 |
| 1700 | 0.0252 | 0.000376 |
| 2000 | 5.77 | 0.130 |
| 2163 | 58.0 | 3.90 |
| 2500 | 2340 | 1790 |
| 3000 | 121000 | 116000 |

This comparison provides a check on the shape of the saturation curve.
The pressure discrepancy near melting merits attention even though both
models predict effectively empty space at 300 K. The diagnostic runs
independently of the EOS. Its molecular abundances are internal to this
calculation and add no network species or advected variables.

### Electronic equilibrium

At fixed density and temperature each charge state satisfies
U′(q) − T H′(q) = T ln(A/z), where U is the ionization cost, H is
the charge entropy, A is the electron translation factor and z is the
mean charge. The left side increases with q on each interval of the
fitted charge law. The right side decreases with z. This gives a unique
self-consistent charge for the two materials. The model interpolates
between ionization levels and does not resolve a full population of
excited states.

For one electron the neutral and stripped populations give the Saha
equation z²/(1−z) = A exp(−I/T). The test checks the analytic solution,
stationary free energy and heat capacity down to I/T = 800. Taking
the square root of the equilibrium constant before solving preserves
small representable charges even when the constant itself underflows.

### Reference calculations

Pass `rocky::Model::upstream` as the second constructor argument to
compare against the original prescriptions. Only this compatibility
path reconstructs the public potential from the reference energy and
entropy. Its derivatives encode the upstream observables and need not
agree with finite differences of that potential.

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

## Implementation

* `materials.H` and `calibration.H` define the fits and saturation knots.
* `single_phase.H` combines `cold.H`, `thermal.H` and `ionization.H`.
* `phase_selection.H` uses the saturation knots to seed the common
  tangent solves in `coexistence.H`. At fixed temperature the isotherm
  keeps each tie line’s pressure, Clapeyron slope, dense-phase free
  energy and endpoint data for the lever rule. The mixture solver
  reuses them as the trial densities change.
* `thermodynamics.H` derives observables from the potential and its
  derivatives. `rocky.H` converts units and evaluates the sound speed.
* `reference.H` contains the upstream phase and interpolation rules.

## Regression

From unit_test/test_rocky run `make -j4 AMREX_HOME=/path/to/amrex` and
`./main3d.gnu.ex`. Each reference.dat row contains the material index
(0 for mantle, 1 for core), density, temperature, pressure, specific
internal energy, specific entropy, specific heat at constant volume,
pressure derivatives at fixed density and fixed temperature respectively,
sound speed and phase from the original double precision Fortran driver.
All quantities use CGS and kelvin. The test checks exact phase agreement
and scales each absolute difference by max(1, |reference|).

The reference rows exercise upstream mode. For the equilibrium model,
the test differences the potential and gradient in the ideal-gas limit
and at partially ionized states. It checks common tangents, behavior
near the critical point, pressure monotonicity, stability and derivatives
within each phase. At the triple point both tangents must recover the
same liquid density and agree on pressure and Gibbs energy. Pressure
resolution in a dense phase scales with its bulk modulus times machine
epsilon. The critical-point test starts at the first upstream saturation
knot and solves for a stationary zero of the fluid pressure derivative
before comparing with the stored limits. Run `./main3d.gnu.ex --audit` for an 800 × 500 grid
per material. The audit also samples roughly two million off-grid
states with a fixed random seed, emphasizing the cold minimum, melt
intervals, vapor dome, and both sides of the triple and critical points.

For each pair of neighboring grid states the secant of F must lie
between its endpoint tangents in specific volume at fixed temperature
and in temperature at fixed volume. The selected potential may not
exceed either applicable homogeneous phase. Each isotherm also checks
129 points in the dilute continuation. These are sampled tests of
convexity and concavity, including intervals that cross phase boundaries.

The sound-speed check solves for two nearby states of equal entropy
by temperature bisection and compares their pressure slope with cs²
in each phase region. Along coexistence curves we independently
compare the finite difference of saturation pressure to the enthalpy
jump divided by temperature and the specific volume jump.

## Principal shock Hugoniot

From `unit_test/test_rocky`, pipe shock pressures in GPa into the
standalone test. For example, run
`echo '260 500 950' | ./main3d.gnu.ex --hugoniot forsterite`.
The other material name is `Fe85Si15`. Starting at the deck density
and 298 K, the diagnostic solves for density at each trial temperature
and then bisects in temperature to satisfy the energy jump

    e - e0 = (p + p0) (1/rho0 - 1/rho) / 2.

Both residuals must be below 1e-10 relative to the target pressure
and shock work, respectively, with positive entropy production.
Unresolved states give NaNs and a nonzero exit status. The search
ends at 15 g/cm³ and 45000 K.

For comparison at the reported central pressures, the mean absolute
fractional differences in the equilibrium model are

* 2.29% for 41 forsterite densities and 5.23% for 11 temperatures.
  Use columns 11 and 9 of `Root-2018-ForsteriteHugoniotData-03Nov2017.txt`
  and columns 1 and 3 of `Root-2018-Davies-2019-Forsterite_PT_hugDat.csv`
  in the [Stewart data directory](https://github.com/ststewart/aneos-forsterite-2019/tree/24a19e22b413fa2fe488d9197ff696cfa8ac6aa2/data).
  The largest temperature difference is 12.32% at 955.76 GPa.
  These data informed model development, so this is a check on the fit.
* 1.01% for 11 densities from [Table 1 of the Fe–8.6 wt% Si shock study](https://doi.org/10.1029/2019JB017983).
  This is an approximate comparison because the starting densities
  and silicon abundance differ from those of the model.

These differences do not propagate measurement uncertainties or
constrain the low-pressure vapor or the release adiabat.

## Isentropic release

The standalone `--audit` checks release from principal Hugoniot states at
200 and 500 GPa for forsterite and 220 and 500 GPa for Fe85Si15. It
verifies the initial shock jump, then solves for constant entropy by
temperature bisection over four decades of decreasing density. The weaker
shocks sample melting on release. All four paths reach condensed–vapor
coexistence. Across the entropy jump at a triple point the test uses the
lever rule for energy and zero adiabatic stiffness.

The trapezoidal integrals of pressure over specific volume and squared
sound speed over density must reproduce the energy and pressure drops to
relative tolerances of 1e-4 and 1e-3, respectively. These are numerical
consistency checks. They do not establish agreement with measured vapor
fractions or release temperatures.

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

## Local Helmholtz interface

For a homogeneous equilibrium state, pass a pointer to a
`rocky::contributions_t` as the second argument to
`row.helmholtz_free_energy(rho, &parts)`. Each entry of `parts.term`
contains the value, gradient and Hessian in CGS and kelvin.
Dissociation enters through the molecular partition function in the
gas and crossover terms. On a tie line the equilibrium derivatives
include the motion of both phase endpoints. Use the returned total
when `flat` is set, since the individual homogeneous terms do not
describe that response.

Include
`../free_energy_autodiff.H` to differentiate a model with a templated
`Number specific_free_energy(const Number& rho, const Number& T) const`
member. Return the scalar by value. The local `evaluate(model, rho, T)`
helper computes the gradient and Hessian using nested forward derivatives.
An explicit model can return `rocky::free_energy_t` from two real inputs.
The `make_table(grid, model)` helper accepts either form. See
`unit_test/test_rocky/test_free_energy.H` for both examples.

See the [tabular implementation](../tabular/README.md) for equilibrium tables.
