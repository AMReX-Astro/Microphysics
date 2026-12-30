# Rocky hybrid EOS

The default Microphysics driver reads `rocky_tables.dat` (3.49 MiB for
both materials). Set `eos.rocky_table_file` to select a different file
or `eos.rocky_use_tables = 0` to bypass it entirely.

* Charge equilibrium requires a variable number of iterations and
  charge-state branches. These can cause divergent execution on GPUs.
  A hit reads four nodes of a 129 × 193 logarithmic grid spanning
  1e-6 to 20 g/cm³ and 1000 to 45000 K. Each node stores nine scaled
  derivatives including the value of electronic Helmholtz free energy.
  Biquintic Hermite interpolation gives the value, gradient and Hessian
  from one polynomial. Failed cell checks, nonpositive electronic heat
  capacity or stiffness, and out-of-grid queries use the analytic solve.
* Three 257-point curves in log temperature store log densities for
  sublimation, vaporization and melting. They seed the common tangent
  iterations. The solver still enforces equal pressure and Gibbs energy
  analytically. It uses the original initial guesses outside the curves,
  including near the critical point. The single-phase evaluation also
  uses analytic electrons near coexistence endpoints and criticality.
* The remaining contributions are analytic. Each term is differentiated
  separately before summation. This limits table traffic. The full
  driver requires double precision. GPU execution is experimental.

## GPU validation

The host validates the file and copies the selected data to managed
memory at initialization. Both analytic and hybrid kernels borrow
read-only views. The analytic path still requires device-accessible
saturation knots and ionization levels. As in Helmholtz, fixed-size
managed arrays remain allocated for the life of the process. Analytic
mode leaves the table arrays unused and skips file access. Complete
all outstanding kernels before reinitializing the EOS.

For example, from `unit_test/test_rocky_eos` on an RTX 3080, run

```sh
make -j4 USE_CUDA=TRUE CUDA_ARCH=86
./main3d.gnu.CUDA.ex inputs
./main3d.gnu.CUDA.ex inputs eos.rocky_use_tables=0
```

Each run compares 384 host states with a parallel batch for each of
density–temperature, density–energy and density–pressure inputs.
Measure register pressure, local memory traffic and branch divergence
on representative mixed cells before choosing launch parameters.

## Updating the checked-in file

The build computes a SHA-256 fingerprint from the analytic headers,
free energy definitions, grid, generator and interpolation code.
Even comment changes in those files require regeneration. The binary
format uses the eight-byte `ROCKY01\n` marker, the 64-character fingerprint,
little-endian binary64 data with byte masks for mantle then core, and
a trailing FNV-1a checksum. Bump the format marker for layout changes.

The I/O rank publishes a missing file via a temporary sibling and a
hard link. Use a writable filesystem that supports hard links for
generation. Existing files are validated and never overwritten by the
solver. From `unit_test/test_rocky_eos`, after changing physics, run

```sh
make -j4
dir=$(mktemp -d)
./main3d.gnu.ex inputs eos.rocky_table_file="$dir/rocky_tables.dat" &&
    cp "$dir/rocky_tables.dat" ../../EOS/rocky/tabular/rocky_tables.dat
make -j4
./main3d.gnu.ex inputs
./main3d.gnu.ex inputs eos.rocky_use_tables=0
python3 check_table.py
```

Commit the verified data file with the physics changes. The interface
test compares 59,940 off-grid states per material to analytic results.
Sampling cannot guarantee accuracy or continuity at fallback interfaces.

## Standalone full-table comparison

The standalone audit also exercises a separate six-contribution table.
It interpolates cold compression in density only and the other terms
in density and temperature. Each polynomial uses a local energy zero.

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
