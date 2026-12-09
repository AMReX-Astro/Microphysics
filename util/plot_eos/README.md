# `plot_eos`

A simple driver that outputs EOS data as rows of format:

```
 T  rho  var
```

where `var` is a quantity from the EOS.

This can then be used for plotting.


## Thermodynamic conditions

The number of density and temperature points and their limits can be
set as parameters.

If an EOS quantity is not provided, you can add it by editing
the `string_to_member` function.

The composition is uniformly set across all species mass fractions.


## Plotting

### GNUplot

For GNUplot, run as:

```
./main3d.gnu.ex plot.skip_after_row=1 > eosdata.out
```

and then you can plot via:

```
set logscale
set format x "%.2h"
set autoscale fix
set xlabel "rho"
set ylabel "T"
plot 'out' using 2:1:3 with image
```

### python / matplotlib

The `make_plot.py` script can be used to visualize the EOS quantity.  For example,

```
./main3d.gnu.ex plot.var="gam1" > eosdata.out
./make_plot.py eosdata.out
```

produces a file `eos_gam1.png`.
