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

## Experimental impact EOS

[`rocky`](rocky/analytic/README.md) evaluates phase equilibrium for
forsterite and Fe85Si15 from Helmholtz free energy. The standalone
CPU evaluator accepts density and temperature. See
[`unit_test/test_rocky`](../unit_test/test_rocky) for examples.
Integration with the production `eos()` interface is pending.
