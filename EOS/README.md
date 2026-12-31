The following equations of state are provided:

* `breakout`: this is essentially the same as `gamma_law`, but it sets
  the mean molecular weight based on ``eos_t aux[]`` instead of the
  mass fractions.

* `gamma_law` : a general constant-gamma ideal gas.  You can set
  whether or not the gas is ionized via a runtime parameter.

* `helmholtz`: a general stellar equation of state consisting of ions,
  degenerate/relativitic electrons, and radiation.  This is Frank
  Timmes's EOS with a modified interface and thread-safety.

* `multigamma`: a gamma-law EOS where each species can have its own
  gamma (ratio of specific heats).

* `polytrope`: a simple polytropic EOS: `P = K rho**gamma`

* `rad_power_law`: an artificial EOS for radiation transport test
  problems.

* `ztwd`: a zero-temperature white dwarf equation of state

* [`rocky`](rocky/analytic/README.md) computes phase equilibrium for
  giant impacts from Helmholtz free energy. Use `EOS_DIR=rocky`,
  `NETWORK_DIR=general_null` and `NETWORK_INPUTS=rocky.net`. The two
  mass fractions represent forsterite and Fe85Si15. The double-precision
  implementation supports CPUs and experimental GPU kernels. It accepts
  density with temperature, specific internal energy or pressure.
  The default [hybrid solver](rocky/tabular/README.md)
  uses tables for ionization and phase boundary estimates. Set
  `eos.rocky_use_tables = 0` to run fully analytically. See [`unit_test/test_rocky_eos`](../unit_test/test_rocky_eos).
