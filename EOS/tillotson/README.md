# Tillotson EOS

This implementation of [Tillotson (1962)](https://ui.adsabs.harvard.edu/abs/1962geat.rept.3216T/abstract)
evaluates pressure for strengthless materials in impact simulations.
Use `eos_input_re` for hydrodynamics or `eos_input_rt` to initialize a
state from the auxiliary temperature. Density–pressure inversion and
entropy are unsupported.

The EOS selects materials by lowercase network species name. For example,
a `general_null` network for a differentiated planet can use

```text
iron iron 1.0 1.0
granite granite 1.0 1.0
```

Set `state.xn` to the material mass fractions in network order. The EOS
also recognizes `basalt`, `olivine`, `ice`, and `water`. Unrecognized
species share the runtime material with `granite`. The default parameters
and additional material presets follow [Reinhardt and Stadel, Table A1](https://academic.oup.com/view-large/63736136).
Only granite and iron have heat capacities listed there.

Mixed cells share pressure and auxiliary temperature. Their specific
volumes and energies add by mass fraction. Ice and water are independent
labels with no conversion between them. See the
[EOS guide](../../Docs/source/eos_implementations.rst#tillotson)
for the cold curve, mixture assumptions, and numerical limits.

## Low-pressure continuation

For each pressure branch, let `q` denote its raw pressure and `w` be
the positive energy-dependent term in that branch multiplied by
`eos.eos_pressure_smoothing` (default 0.001, valid range `(0, 1]`). Use
`q` for `q >= w` and `w² / (2w - q)` below the join. The values and
first derivatives match at the join. This leaves compression unchanged
and avoids a finite jump in stiffness as material loses pressure on
release. The usual EOS pressure floor still applies after smoothing.

The width is a numerical choice. The positive tail can affect the
motion of weakly confined material and does not model tensile strength.
Neither this continuation nor the mixture solve guarantees positive
adiabatic stiffness on every vaporization branch.
