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

.. index:: eos.eos_gamma, eos.eos_assume_neutral

``gamma_law`` represents a gamma law gas, with
equation of state:

.. math:: p = (\gamma - 1) \rho e.

:math:`\gamma` is specified by the runtime parameter ``eos.eos_gamma``. For
an ideal gas, this represents the ratio of specific heats. The gas is
assumed to be ideal, with the pressure given by

.. math:: p = \frac{\rho k T}{\mu m_u}

where :math:`k` is Boltzmann’s constant and :math:`\mu` is the mean molecular
weight, calculated from the composition, :math:`X_k`. This EOS assumes
the gas is either completely neutral (``eos.eos_assume_neutral = 1``),
giving:

.. math:: \mu^{-1} = \sum_k \frac{X_k}{A_k}

or completely ionized (``eos.eos_assume_neutral = 0``), giving:

.. math:: \mu^{-1} = \sum_k \left ( 1 + Z_k \right ) \frac{X_k}{A_k}

At fixed composition define :math:`R=k/(\mu m_u)` and
:math:`c_v=R/(\gamma-1)`, with finite :math:`\gamma>1`. The specific
Helmholtz free energy is :math:`f=c_v T-Ts`, where

.. math::

   s(\rho,T) = s_{\rm ST}(\rho,T_{\rm ref})
               + c_v \ln(T/T_{\rm ref}).

Here :math:`s_{\rm ST}` is the Sackur–Tetrode entropy of a single
effective species of mass :math:`\mu m_u`. This convention omits
species mixing and internal partition functions. For :math:`\gamma=5/3`
it recovers the original monatomic expression at every temperature.

.. index:: eos.eos_entropy_reference_temp

For other values of :math:`\gamma`, the finite positive parameter
``eos.eos_entropy_reference_temp`` (default 1 K) sets the entropy
reference. Changing it shifts entropy and Gibbs free energy while
preserving pressure, energy, heat capacities and sound speed. Use the
same reference when exchanging entropy or Gibbs inputs. The EOS accepts
signed entropy. A negative value alone does not imply instability.
For a monatomic gas, negative Sackur–Tetrode entropy indicates that
the classical dilute gas approximation has broken down.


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


``tillotson``
=============

This is an equation of state for hypervelocity impacts based on :cite:`tillotson:1962`.
It can be used to model planetary impacts.

The default parameters describe granite. The model treats expanded
material as strengthless and does not support tension. It
supports only ``eos_input_re`` and ``eos_input_rt``. Pressure depends
on density, specific internal energy and composition. Temperature is an
auxiliary measure of the energy above the cold compression curve,

.. math::

   e = e_c(\rho) + c_v T,\qquad
   \frac{d e_c}{d\rho} = \frac{p(\rho,e_c)}{\rho^2}
   \quad (\rho > \rho_0), \qquad e_c(\rho_0)=0.

Pure materials use the same equations as mixtures. With one material,
the volume fraction is unity and pressure equilibrium requires no Newton
updates. With ``eos_input_rt``, the
EOS computes the specific energy from the supplied temperature. With
``eos_input_re``, the EOS uses the supplied energy in the pressure law
and returns :math:`T=(e-e_c)/c_v`. No initial temperature guess is needed
for an admissible energy.

The pressure-law parameter ``eos.eos_e_0`` sets an energy scale. The
EOS raises nonnegative energies below :math:`e_c(\rho)+c_v T_{\min}`
to this local floor. The shared input checks run first and handle
negative energies by evaluating the EOS at the caller's bounded
temperature. Callers evolving conserved quantities must account for
changes to both internal and total energy.

Check ``is_input_valid()`` before requesting other modes. In particular,
density--pressure inversion (``eos_input_rp``) is unavailable. This
excludes Castro's MHD paths and initializers that require that mode.
The optional ``converged`` field does not indicate input-mode support
or whether the local energy floor was applied.

For :math:`\rho < \rho_0` both cold energy and its derivative vanish.
If :math:`B>A`, densities below :math:`\rho_0(1-A/B)` lie outside this
model because the analytical cold pressure becomes positive again.
Below this limit the EOS sets the polynomial cold pressure contribution
and its density derivative to zero while retaining the thermal contribution.
This numerical continuation has no physical validity there. The pressure
is continuous at the cutoff but its slope can jump.

At initialization the EOS integrates the compressed cold curve with
fourth-order Runge--Kutta and fits a degree-12 Chebyshev polynomial to
:math:`e_c/(e_0 x^2)`, where :math:`x=\rho/\rho_0-1`. Factoring out
:math:`x^2` preserves the quadratic behavior near the reference density.
The fit uses 13 samples spaced at Chebyshev roots in the transformed
coordinate :math:`x/(x+\sqrt{\eta_{\max}})`, rescaled to
:math:`[-1,1]`. The coefficients are computed separately for each material.

Set ``eos.eos_cold_curve_max_eta`` (default 4) to cover the largest
expected shock compression :math:`\eta_{\max}=\rho_{\max}/\rho_0`.
A larger interval can reduce the accuracy of the fixed-degree fit.
Above this limit the EOS extends the fitted cold energy linearly using
the endpoint slope. Energy and slope remain continuous, but this
extrapolation no longer follows the cold isentrope.

A negative or nonfinite adiabatic derivative activates the numerical
sound-speed floor.

.. warning::

   Check initialization warnings before interpreting a simulation.
   Each invalid coefficient reverts to its default. The vaporization
   energies revert together if either is invalid or they are out of
   order. The maximum density ratio must exceed one or it reverts to 4.
   If the fitted endpoint energy or slope is nonfinite, the EOS uses
   zero cold energy at all densities. Results from a substituted
   material or missing cold curve do not represent the requested model.

Below the reference density the pressure interpolates linearly from the
compressed branch at incipient vaporization to the expanded branch at
complete vaporization. Pressure is continuous across these boundaries,
although its derivatives can jump.

Before interpolation, each branch smoothly approaches zero pressure on
release. Let :math:`q` be the raw branch pressure and :math:`w` its
positive energy-dependent term multiplied by
``eos.eos_pressure_smoothing`` (default 0.001). The EOS uses
:math:`q` for :math:`q \ge w` and :math:`w^2/(2w-q)` below the join.
Pressure and its first derivatives match at the join. The usual pressure
floor still applies. The fraction must lie in :math:`(0,1]` to preserve
the compressed branch. Invalid values revert to the default. This
numerical width affects weakly confined material and does not represent
tensile strength.

The EOS uses :ref:`automatic differentiation <sec:autodiff>` to obtain
the slope of the cold energy and the two partial derivatives of
:math:`p(\rho,e)`. Density and energy are independent inputs to the
pressure law. The derivative at fixed temperature then includes the
change in cold energy with density.

The sound speed includes adiabatic compression work,

.. math::

   c_s^2 = \left(\frac{\partial p}{\partial \rho}\right)_e
         + \frac{p}{\rho^2}\left(\frac{\partial p}{\partial e}\right)_\rho .

The numerical lower bound on :math:`c_s^2` is the pressure floor divided
by density. If the pressure divided by density vanishes, the EOS uses
:math:`\Gamma_1=1` as a numerical fallback. The EOS reports
:math:`c_p = (\partial h/\partial T)_p` where the isothermal pressure
derivative with respect to density is positive and falls back to
:math:`c_v` elsewhere.

.. warning::

   Temperature is an approximate impact diagnostic. The constant heat
   capacity model does not in general satisfy thermodynamic integrability.
   Entropy and entropy-based inversions are unsupported. Do not assume
   these temperatures are suitable for reaction rates or phase equilibrium.


Material mixtures
-----------------

The EOS reads mass fractions from ``state.xn`` and matches the full
lowercase species names in the network. The runtime parameters apply to
``granite`` and any unrecognized species. With no significant mass fractions,
the EOS uses this same runtime material. The other presets are fixed.
The pressure coefficients follow
`Reinhardt and Stadel, Table A1 <https://academic.oup.com/view-large/63736136>`_.

.. list-table:: Material defaults in CGS units
   :header-rows: 1

   * - Species
     - :math:`\rho_0` (g/cm\ :sup:`3`)
     - :math:`c_v` (erg/g/K)
   * - ``granite``
     - 2.7
     - 7.9e6
   * - ``iron``
     - 7.86
     - 4.49e6
   * - ``basalt``
     - 2.7
     - 8.4e6
   * - ``olivine``
     - 3.5
     - 8.0e6
   * - ``ice``
     - 0.917
     - 2.1e7
   * - ``water``
     - 1.0
     - 4.18e7

The heat capacities for basalt, olivine, ice and water are provisional.
They affect energy partition and thus the pressure of a mixture.
Ice and water are independent species. The EOS does not convert between
them or model phase equilibrium.

For material mass fractions :math:`X_i` and volume fractions :math:`v_i`,
the intrinsic densities and specific energies obey

.. math::

   \rho_i = \rho X_i / v_i, \qquad \sum_i v_i = 1, \qquad
   e = \sum_i X_i \left[e_{c,i}(\rho_i) + c_{v,i} T\right].

A damped Newton iteration adjusts the volume fractions until the
materials share a common pressure. For density--energy inputs it
recomputes the common temperature from the energy constraint at each
iteration. The mixture derivatives include the change in volume fractions
at fixed composition. The returned :math:`c_v` is the derivative of
mixture energy with respect to temperature at fixed density.

Pressure plateaus can leave the volume split undetermined. On a plateau,
an unstable branch or a failed solve, the EOS uses a volume-weighted
pressure and estimates derivatives at fixed volume fractions. This
fallback does not guarantee pressure equilibrium.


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

Rocky analytic evaluator
========================

The experimental header-only C++ evaluator in ``EOS/rocky/analytic`` supports
forsterite and Fe85Si15 on the CPU in double precision. It is available
through ``rocky::Analytic`` in ``rocky.H`` for standalone tests only.
The production ``eos()`` interface and Tillotson implementation are
unchanged. See ``unit_test/test_rocky`` for a comparison with M-ANEOS.

The default ``rocky::Model::equilibrium`` constructs the single-phase
Helmholtz potential and solves for coexisting phases at equal pressure
and specific Gibbs energy. Below the triple point, vapor coexists with
solid. Above it, the vapor and melting boundaries are solved separately
where they exist. The method ``helmholtz_free_energy(rho, T)``
returns specific free energy in erg/g and its gradient and Hessian in
density (g/cm³) and temperature (K). Reuse ``isotherm(T)`` to evaluate
multiple densities at the same temperature.

Both materials approach an ideal atomic gas plus the electronic
contribution at low density. The continuation outside the fit affects
low-temperature saturation pressures.

Pass ``rocky::Model::upstream`` as the second constructor argument for
comparison with the original M-ANEOS prescriptions. The equilibrium
model uses the material calibration scale (11605.64 K/eV). Upstream
mode preserves the reference driver scale (11604.5 K/eV). See the analytic
directory's README for the model changes and tested domain.
