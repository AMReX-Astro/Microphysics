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
