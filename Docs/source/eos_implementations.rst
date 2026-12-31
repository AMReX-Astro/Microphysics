****************************
Available Equations of State
****************************

.. index:: eos_t, EOS_DIR

The following equations of state are available in Microphysics.

.. note::

   The EOS is chosen at compile-time via the ``EOS_DIR`` make
   variable.

.. note::

   Except where noted, each of these EOSs will provide the full
   thermodynamic data (including all derivatives) in the :cpp-source:`eos_t`
   type.


``breakout``
============

The ``breakout`` EOS is essentially the same as ``gamma_law``, but it gets
its composition information from the auxiliary data.  In particular,
it expects an auxiliary quantity named ``invmu`` which is the inverse
of the mean molecular weight:

.. math::

   \frac{1}{\mu} = \sum_k \frac{Z_k X_k}{A_k}

The ``general_null`` network provides this when used with the ``breakout.net``
network inputs.

``gamma_law``
=============

.. index:: eos.eos_gamma, eos.assume_neutral

``gamma_law`` represents a gamma law gas, with
equation of state:

.. math:: p = (\gamma - 1) \rho e.

:math:`\gamma` is specified by the runtime parameter ``eos.eos_gamma``. For
an ideal gas, this represents the ratio of specific heats. The gas is
assumed to be ideal, with the pressure given by

.. math:: p = \frac{\rho k T}{\mu m_u}

where :math:`k` is Boltzmann’s constant and :math:`\mu` is the mean molecular
weight, calculated from the composition, :math:`X_k`. This EOS assumes
the gas is either completely neutral (``eos.assume_neutral = 1``),
giving:

.. math:: \mu^{-1} = \sum_k \frac{X_k}{A_k}

or completely ionized (``eos.assume_neutral = 0``), giving:

.. math:: \mu^{-1} = \sum_k \left ( 1 + Z_k \right ) \frac{X_k}{A_k}

The entropy comes from the Sackur-Tetrode equation. Because of the
complex way that composition enters into the entropy, the entropy
formulation here is only correct for a :math:`\gamma = 5/3` gas.


``helmholtz``
=============

``helmholtz`` contains a general, publicly available stellar
equation of state based on the Helmholtz free energy, with
contributions from ions, radiation, and electron degeneracy, as
described in :cite:`timmes:1999, timmes:2000, flash`.

.. note::

   Our implementation of the ``helmholtz`` EOS has been modified
   extensively from the original Fortran source.  It has been
   made threadsafe and makes heavy use of C++ templating to optimize
   the evaluation of thermodynamic quantities.

The ``helmholtz`` EOS has the ability to perform a Newton-Raphson
iteration so that if we call the EOS with, e.g., density and energy,
and iterate over temperature until we find the temperature
that matches this density–energy combination. If we cannot find an
appropriate temperature, we will reset it to ``small_temp``, which
needs to be set in the equation of state wrapper module in the code
calling this.

.. index:: eos.use_eos_coulomb, eos.eos_input_is_constant, eos.eos_ttol, eos.eos_dtol, eos.prad_limiter_rho_c, eos.prad_limiter_delta_rho

The following runtime parameters affect the EOS:

* ``eos.use_eos_coulomb`` : do we include Coulomb corrections?  This
  is enabled by default.  Coulomb corrections can cause problems in
  some regimes, because the implementation in ``helmholtz`` doesn't
  have the correct asymptotic behavior and can lead to negative
  pressures or energies.

* ``eos.eos_input_is_constant`` : when inverting the EOS for find the
  density and/or temperature that match the inputs, there is a choice
  of whether to update the inputs to match the final density /
  temperature, respecting thermodynamic consistency.  If
  ``eos_input_is_constant=1`` is set (the default), then we leave the
  input thermodynamic quantities unchanged, respecting energy
  conservation.

* ``eos.eos_ttol``, ``eos.eos_dtol`` : these are the tolerances
  for temperature and density used by the Newton solver when
  inverting the EOS.

* ``eos.prad_limiter_rho_c``, ``eos.prad_limiter_delta_rho`` : by
  default, radiation pressure is included in the optically-thick, LTE
  limit (with $p_\gamma = (1/3)a T^4$).  At low densities, this can
  cause issues, leading to an artificially high soundspeed dominated
  by radiation when, in fact, we should be optically thin.  These
  parameters allow us turn off the radiation component smoothly,
  starting at a density ``eos.prad_limiter_rho_c`` and transitioning
  via a $\tanh$ profile to zero over a scale
  ``eos.prad_limiter_delta_rho``.

The figure below shows $\Gamma_1$ in the density-temperature plane.

.. image:: helmholtz_eos_gam1.png
   :align: center

Coulomb corrections push it above 5/3 at high density / low
temperatures and electron-positron pairs push it below 4/3 at low
density / high temperatures.  The feature around $\log_{10}\rho \sim 2$
and low temperature is an artifact of the effect of Coulomb corrections
becoming invalid (:math:`P_\mathrm{Coul} \sim P_\mathrm{ion} + P_e + P_\gamma`).

We thank Frank Timmes for permitting us to modify his code and
publicly release it in this repository.

``multigamma``
==============

``multigamma`` is an ideal gas equation of state where each
species can have a different value of :math:`\gamma`. This mainly affects
how the internal energy is constructed as each species, represented
with a mass fraction :math:`X_k` will have its contribution to the total
specific internal energy take the form of :math:`e = p/\rho/(\gamma_k -  1)`.
The main thermodynamic quantities take the form:

.. math::

   \begin{aligned}
   p &= \frac{\rho k T}{m_u} \sum_k \frac{X_k}{A_k} \\
   e &= \frac{k T}{m_u} \sum_k \frac{1}{\gamma_k - 1} \frac{X_k}{A_k} \\
   h &= \frac{k T}{m_u} \sum_k \frac{\gamma_k}{\gamma_k - 1} \frac{X_k}{A_k}\end{aligned}

We recognize that the usual astrophysical :math:`\bar{A}^{-1} = \sum_k
X_k/A_k`, but now we have two other sums that involve different
:math:`\gamma_k` weightings.

The specific heats are constructed as usual,

.. math::

   \begin{aligned}
   c_v &= \left . \frac{\partial e}{\partial T} \right |_\rho =
       \frac{k}{m_u} \sum_k \frac{1}{\gamma_k - 1} \frac{X_k}{A_k} \\
   c_p &= \left . \frac{\partial h}{\partial T} \right |_p =
       \frac{k}{m_u} \sum_k \frac{\gamma_k}{\gamma_k - 1} \frac{X_k}{A_k}\end{aligned}

and it can be seen that the specific gas constant, :math:`R \equiv c_p -
c_v` is independent of the :math:`\gamma_i`, and is simply :math:`R =
k/m_u\bar{A}` giving the usual relation that :math:`p = R\rho T`.
Furthermore, we can show

.. math::

   \Gamma_1 \equiv \left . \frac{\partial \log p}{\partial \log \rho} \right |_s =
      \left ( \sum_k \frac{\gamma_k}{\gamma_k - 1} \frac{X_k}{A_k} \right ) \bigg /
      \left ( \sum_k \frac{1}{\gamma_k - 1} \frac{X_k}{A_k} \right ) =
   \frac{c_p}{c_v} \equiv \gamma_\mathrm{effective}

and :math:`p = \rho e (\gamma_\mathrm{effective} - 1)`.

This equation of state takes several runtime parameters that can set
the :math:`\gamma_i` for a specific species. The parameters are:

.. index:: eos.eos_gamma_default

-  ``eos.eos_gamma_default``: the default :math:`\gamma` to apply for all
   species

-  ``eos.species_X_name`` and ``eos.species_X_gamma``: set the
   :math:`\gamma_i` for the species whose name is given as
   ``eos.species_X_name`` to the value provided by ``eos.species_X_gamma``.
   Here, ``X`` can be one of the letters: ``a``, ``b``, or
   ``c``, allowing us to specify custom :math:`\gamma_i` for up to three
   different species.



``pc``
======

A port of the Potekhin-Chabrier EOS (described in :cite:`potekhinchabrier:2010`).
It models electrons and ions with Coulomb interactions. The ion model includes
the Baiko and Chugunov (2022) quantum liquid and anharmonic crystal corrections
from ``eos26.f``. The phase is selected using an effective ion Coulomb coupling
parameter of 175 at melting. Radiation is included with the same runtime
parameters as ``helmholtz``.

.. important::

   Coulomb corrections can make the total pressure negative in some
   regions of the thermodynamic plane.  Set ``eos.pc_coulomb_fallback
   = 1`` to use ideal electrons, classical ideal ions, and the
   configured radiation contribution whenever the corrected total
   pressure is zero or negative. This option defaults to 0. The EOS
   values can jump where the fallback switches on.

.. note::

   The contribution from positrons is not included here, so this EOS should
   not be used a low density and high temperature, when electron-positron
   pairs can be important.

.. note::

   This EOS is not designed to deal with large abundances of free neutrons.
   If the number abundance of free neutrons exceeds $10^{-7}$ then an
   error is raised.

Unlike the ``helmholtz`` EOS, this does not use a tabulation of the free
energy for the Fermi integrals, but instead uses fits internally.

The density bounds are :math:`10^{-19}`--:math:`10^{15}` g/cm\ :sup:`3`,
following the reference implementation. Temperature bounds are set by
``eos.pc_min_temp`` (default 1 K) and ``eos.pc_max_temp`` (default
:math:`10^{12}` K).

Species with a normalized number fraction of at least :math:`10^{-7}`
must have charge :math:`Z > 0.1`. Below that abundance, the per-species
ion calculation skips the species. The EOS has no free-neutron
thermodynamic contribution.

.. note::

   Composition derivatives are not currently supported.



``polytrope``
=============

.. index:: eos.polytrope_K, eos.polytrope_gamma, eos.polytrope_type, eos.polytrope_mu_e

``polytrope`` represents a polytropic fluid, with equation of
state:

.. math:: p = K \rho^\gamma.

The gas is also assumed to obey the above gamma law relation
connecting the pressure and internal energy. Therefore :math:`\rho` is the
only independent variable; there is no temperature dependence. The
user either selects from a set of predefined options reflecting
physical polytropes (e.g. a non-relativistic, fully degenerate
electron gas) or inputs their own values for :math:`K` and :math:`\gamma`
via ``eos.polytrope_K`` and ``eos.polytrope_gamma``.

The runtime parameter ``eos.polytrope_type`` selects the pre-defined
polytropic relations. The options are:

-  ``eos.polytrope_type = 1``: sets :math:`\gamma = 5/3` and

   .. math:: K = \left ( \frac{3}{\pi} \right)^{2/3} \frac{h^2}{20 m_e m_p^{5/3}} \frac{1}{\mu_e^{5/3}}

   where :math:`mu_e` is the mean molecular weight per electron, specified via ``eos.polytrope_mu_e``

   This is the form appropriate for a non-relativistic
   fully-degenerate electron gas.

-  ``eos.polytrope_type = 2``: sets :math:`\gamma = 4/3` and

   .. math:: K = \left ( \frac{3}{\pi} \right)^{1/3} \frac{hc}{8 m_p^{4/3}} \frac{1}{\mu_e^{4/3}}

   This is the form appropriate for a relativistic fully-degenerate
   electron gas.

``rad_power_law``
=================

This is an artificial equation of state for radiation transport test problems.  It uses
a parameterization of the specific heat at constant volume:

.. math::

   c_v = A \rho^m T^{-n}

and energy:

.. math::

   e = \frac{A}{1 - n} \rho^m T^{1-n}

where the runtime parameters provide the constants:

* ``eos.eos_const_c_v`` $= A$

* ``eos.eos_c_v_exp_m`` $= m$

* ``eos.eos_c_v_exp_n`` $= n$


``ztwd``
========

``ztwd`` is the zero-temperature degenerate electron equation
of state of :cite:t:`chandra:1939`, which is designed to describe
white dwarf material. The pressure satisfies the equation:

.. math:: p(x) = A \left( x(2x^2-3)(x^2 + 1)^{1/2} + 3\, \text{sinh}^{-1}(x) \right),

with :math:`A = \pi m_e^4 c^5 / (3 h^3)`. Here :math:`x` is a dimensionless
measure of the Fermi momentum, with :math:`\rho = B x^3` and :math:`B = 8\pi \mu_e
m_p m_e^3 c^3 / (3h^3)`, where :math:`\mu_e` is the mean molecular weight
per electron and :math:`h` is the Planck constant.

The enthalpy was worked out by :cite:t:`hachisu:1986`:

.. math:: h(x) = \frac{8A}{B}\left(x^2 + 1\right)^{1/2}.

(note the unfortunate notation here, but this :math:`h` is specific
enthalpy). The specific internal energy satisfies the standard
relationship to the specific enthalpy:

.. math:: e = h - p / \rho.

Since the pressure-density relationship does not admit a closed-form
solution for the density in terms of the pressure, if we call the EOS
with pressure as a primary input then we do Newton-Raphson iteration
to find the density that matches this pressure.

``rocky``
=========

For giant impacts, use the double-precision equilibrium model with
the nonreacting material network.

.. code:: make

   EOS_DIR := rocky
   NETWORK_DIR := general_null
   NETWORK_INPUTS := rocky.net

The public driver can be called inside an AMReX GPU kernel. GPU support
is experimental. Initialize the EOS on the host before launching kernels.
Initialization copies the material fits, saturation curves, ionization
levels and any enabled tables into separate host and device arrays.
Each view references the arrays in its own address space. AMReX releases
the device arrays at finalization. Finish outstanding kernels before
reinitializing the EOS. A failed device solve
traps even in optimized builds.

For GPU validation, build ``unit_test/test_rocky_eos`` with the target
accelerator flags. Run the executable with ``inputs`` and again with
``inputs eos.rocky_use_tables=0``. The test compares a batch of host
states against forward and inverse evaluations in ``amrex::ParallelFor``.

The two mass fractions in ``state.xn`` are forsterite and Fe85Si15.
The EOS identifies the tracers by their full names ``forsterite`` and
``fe85si15``. Use nonnegative fractions summing to one. A pure cell
evaluates only the active material. The network uses mean atomic masses
and charges for the material tracers. Electron and positron diagnostic
fields are unused.

Mixed cells contain immiscible materials at common temperature and
pressure. For mantle mass fraction :math:`x`, specific volume
:math:`v=1/\rho` and specific Helmholtz energies :math:`f_i`, minimize

.. math::

   f = x f_1(v_1,T) + (1-x) f_2(v_2,T), \qquad
   x v_1 + (1-x) v_2 = v.

Stationarity gives equal pressures. A bracketed solve determines the
density ratio. At each temperature the solver computes the phase
boundaries and their thermal response once per material and reuses them
throughout the volume solve. When both materials have a vapor boundary
and the saturated condensates leave room for vapor, the initial guess
uses the available volume and a linear estimate of vapor pressure.
Every iteration evaluates both full isotherms. The pressure of a vapor,
saturated or unsaturated, must be high enough to keep the other material
on the proposed condensed branch. The solver checks this condition
explicitly because roundoff in the pressure of a dense phase can exceed
both saturation pressures in cold cells.

The derivatives account for how the two
materials redistribute volume as the state changes. The model omits
chemical reactions and entropy of mixing.
In mixed cells the two tracers provide one independent composition
coordinate, represented through ``abar``. The pure-material path sets
composition derivatives to zero and does not evaluate a one-sided
trace-material response.

The ``eos()`` interface accepts ``eos_input_rt``, ``eos_input_re`` and
``eos_input_rp``. The tested domain is :math:`10^{-6}` to 15 g/cm³ and
250 to 45000 K. Use application density and temperature floors within
these bounds. The usual Microphysics input bounds apply first. At
fixed density, a bracketed Newton iteration uses the supplied temperature
as a guess and ``eos.eos_ttol`` as the relative temperature tolerance.
For ``eos_input_rp``, the solver also checks the relative pressure
residual. This prevents a small Newton step on a stiff branch from
ending the search prematurely. Once the temperature bracket spans
only a few floating-point increments, the local pressure derivative
sets the achievable pressure resolution.
A target outside the attainable energy or pressure interval returns the
state at the corresponding temperature bound. Check the returned energy
before using it to update conserved quantities.

By default, at two-phase coexistence the isothermal stiffness vanishes and
:math:`c_p` diverges. At a triple point or an intersection of material coexistence
curves, a range of energies at fixed volume shares one temperature
and pressure. For an energy inside this
interval, the EOS recovers entropy from :math:`s=(e-f)/T`. The adiabatic
sound speed and pressure derivatives in density–energy coordinates
vanish. Heat capacities are infinite and undefined density–temperature
derivatives are reported as NaN. Temperature or pressure alone cannot
recover the phase fractions. Use density and energy for such states.

When one material melts while the other remains a compressible gas,
the mixture can retain a finite adiabatic sound speed. In dilute cells,
the entire melting interval at fixed density can span less than one
floating-point increment in temperature. In this case the energy
inversion interpolates the component specific volumes across the
bracket using the target energy. It checks pressure balance and energy
and evaluates the mixture derivatives at the recovered densities.
The energy check allows for roundoff in :math:`e = f - T f_T` when
the energy difference across the bracket becomes very small.

.. index:: eos.rocky_regularization

For experiments with hydrodynamic solvers that require a positive
sound speed, ``eos.rocky_regularization`` sets a nonnegative coefficient
:math:`R` in erg/(g K). The default of zero preserves the equilibrium EOS.
A positive value adds a term to the specific Helmholtz free energy of
the equilibrated cell, independent of composition,

.. math::

   \Delta f = R T \ln(\rho/\rho_0), \qquad \rho_0 = 1\ {\rm g\,cm^{-3}}.

The resulting pressure increment is :math:`\rho R T` and the entropy
increment is :math:`-R\ln(\rho/\rho_0)`. Internal energy, heat capacity
at fixed volume and phase fractions at a given density and temperature
are unchanged. The pressure inversion includes the added thermal slope.
No tables need to be regenerated.

Inside a latent interval the squared sound speed becomes :math:`R T`
and :math:`\Gamma_1 = \rho R T / p`, with :math:`p` the modified pressure.
For example, ``eos.rocky_regularization = 5.e-4`` gives a sound speed
of about 1.04 cm/s at the forsterite triple temperature. The term is
a numerical modification of the EOS. It can dominate the cold vapor
pressure and alter pressure balance across material contacts. Compare
results across strengths and keep the coefficient fixed across restarts.

.. index:: eos.rocky_use_tables, eos.rocky_table_file

By default, rocky interpolates the electronic Helmholtz contribution
and uses tabulated densities to start phase equilibrium solves. It
enforces equality of pressure and Gibbs energy using the analytic
potential. Cold compression, lattice vibrations, thermal crossover,
gas and fusion are analytic. Each contribution supplies its own
energy, gradient and Hessian before summation. The electronic lookup
falls back to the charge solve outside its grid, near phase endpoints
and the critical point, and in cells that fail resolution or stability
checks. Small mismatches can occur where interpolation switches to
direct evaluation. Set ``eos.rocky_use_tables = 0`` for fully analytic
evaluation without file access. Both modes use the same mixture
equilibration and temperature inversions.

The build links ``rocky_tables.dat`` from ``EOS/rocky/tabular``.
Set ``eos.rocky_table_file`` to override this path at run time.
At initialization the I/O rank generates a missing file in a writable
directory and broadcasts the data. A stale physics fingerprint,
incompatible format or damaged payload stops initialization. To
regenerate after a physics change, rebuild and specify a new filename.
See ``EOS/rocky/tabular/README.md`` for the update procedure.

See
``unit_test/test_rocky_eos`` for interface and inversion checks and
``unit_test/test_rocky`` for comparisons with M-ANEOS. The former
Tillotson runtime parameters do not apply.

The default ``rocky::Model::equilibrium`` constructs the single-phase
Helmholtz potential and solves for coexisting phases at equal pressure
and specific Gibbs energy. Below the triple point, vapor coexists with
solid. Above it, the vapor and melting boundaries are solved separately
where they exist. The method ``helmholtz_free_energy(rho, T)``
returns specific free energy in erg/g and its gradient and Hessian in
density (g/cm³) and temperature (K). Reuse ``isotherm(T)`` to evaluate
multiple densities at the same temperature.

For standalone use, construct ``rocky::Analytic`` from
``analytic/rocky.H`` or ``rocky::Tabulated`` from
``tabular/tabulated.H``. The latter also takes a
``rocky::free_energy::grid``.

Both materials approach an ideal atomic gas plus the electronic
contribution at low density. The continuation outside the fit affects
low-temperature saturation pressures.

For a finite-volume cell, sum the species masses and internal energies
of stationary parcels before dividing by the total mass to obtain
composition and specific energy. Use the cell mass divided by the
cell volume for density. For parcels at a common pressure and temperature
in mutual equilibrium, the density-energy inversion should recover
that pressure and temperature. The surface tests in
``unit_test/test_rocky_eos`` exercise this property for a cold forsterite
tie line and for coexisting forsterite in contact with alloy gas.

.. warning::

   In a cold, partially filled cell, rocky can interpret the cell-average
   density as equilibrium between solid and an extremely dilute vapor.
   The resulting pressure and adiabatic sound speed can be nearly zero,
   even when almost all the mass is solid. This response can cause
   hydrodynamic methods that divide by the sound speed to fail.
   Even initially hot material can enter the triple-point interval
   during expansion. With the default EOS the sound speed there is zero
   because the phase fractions can change at constant pressure and
   temperature. Raising the temperature floor above the triple point
   excludes those states and can inject energy into the flow.

   The model does not track empty volume or the elastic response of a
   connected solid. See the cold coexistence discussion in
   ``EOS/rocky/analytic/README.md`` before using rocky at a free surface.

Pass ``rocky::Model::upstream`` as the second constructor argument for
comparison with the original M-ANEOS prescriptions. The equilibrium
model uses the material calibration scale (11605.64 K/eV). Upstream
mode preserves the reference driver scale (11604.5 K/eV). See the analytic
directory's README for the model changes and tested domain.
