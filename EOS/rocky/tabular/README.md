# Equilibrium tables

The cold, lattice, crossover, gas, fusion and electronic terms each carry
their own value, gradient and Hessian. The cold curve uses density only.
The remaining terms use two-dimensional interpolation. The interpolator
subtracts a local energy zero per term before evaluating the polynomial
and sums the derivatives only after converting to physical coordinates.
Phase coexistence is solved analytically from the complete potentials.

For the Microphysics driver set `eos.rocky_use_tables = 1`. The defaults
are `eos.rocky_nrho = 385` and `eos.rocky_ntemp = 257`. The driver
constructs both tables at initialization and retains them until finalization.

Include `tabular/tabulated.H` for an optional host table at fixed material.
The last two grid arguments are the density and temperature node counts.

```cpp
const rocky::Tabulated mantle(rocky::Material::forsterite,
                              {0.01, 20, 1000, 30000, 257, 193});
const auto state = mantle.evaluate(rho, T);
```

Use at least five nodes per axis. The table interpolates each contribution to the potential
in log density and log temperature using biquintic Hermite patches.
Adjacent patches share nodal derivatives through second order in each
coordinate. Five-point differences of the Hessian supply the three
higher mixed derivatives. At construction four interior probes per
candidate cell check scaled errors against the model (default 1e-4).

Construction reuses the analytic isotherm at each sampling temperature.
The rocky interpolator rejects detected phase changes, tie lines and
poorly resolved cells. A miss, including a query outside the grid, calls
the equilibrium model directly. Use `mantle.view().lookup(rho, T, sample)`
to check for a hit without invoking the fallback. The view borrows the
table's host storage. The same lookup serves forward evaluations, pressure
equilibration and temperature inversion. The sampling checks cannot rule out narrow
features between samples or guarantee continuity at fallback interfaces.

The test compares 9,600 independent queries per material against the
analytic EOS. It scales pressure errors by density times
`cs² + T cv`, energy and stiffness errors by `cs² + T cv`, and checks
relative heat capacity and sound speed errors. Flat states must always
use the analytic solution in this sample.
