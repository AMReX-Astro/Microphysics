******************
Equations of State
******************

The general interface to the equation of state is:

.. code:: c++

   template <typename I, typename T>
   AMREX_GPU_HOST_DEVICE AMREX_INLINE
   void eos (const I input, T& state, bool use_raw_inputs = false)

where ``input`` specifies which thermodynamic quantities are taken as
the input and ``state`` is a C++ struct that holds all of the
thermodynamic information.


Interface and modes
===================

.. index:: eos_t, eos_re_t, eos_rep_t, eos_rh_t

The EOS is called as:

.. code:: c++

   eos(mode, eos_type)

where *mode* (:cpp-source:`eos_input_t`) determines which thermodynamic quantities are inputs,
and is one of:

* ``eos_input_rt`` : density and temperature are inputs

* ``eos_input_rh`` : density and specific enthalpy are inputs

* ``eos_input_tp`` : temperature and pressure are inputs

* ``eos_input_rp`` : density and pressure are inputs

* ``eos_input_re`` : density and specific internal energy are inputs

* ``eos_input_ps`` : pressure and entropy are inputs

* ``eos_input_ph`` : pressure and specific enthalpy are inputs

* ``eos_input_th`` : temperature and specific enthalpy are inputs

* ``eos_input_tg`` : temperature and specific Gibbs free energy are inputs

* ``eos_input_sh`` : specific entropy and specific enthalpy are inputs

The *eos_type* passed in is one of

* :cpp-source:`eos_t` : provides the standard thermodynamic quantities,
  including derivatives.

* :cpp-source:`eos_re_t` : only provides the energy-based thermodynamic information, including
  energy derivatives.

* :cpp-source:`eos_rep_t` : expands on :cpp-source:`eos_re_t` to include pressure information

* :cpp-source:`eos_rh_t` : expands on :cpp-source:`eos_rep_t` to include enthalpy information

.. tip::

   The EOS implementations make heavy use of templating to
   "compile-out" the thermodynamic quantities that are not needed
   (depending on the input type).  This can greatly increase
   performance.  As such, you should pick the smallest EOS structure
   (:cpp-source:`eos_re_t`, :cpp-source:`eos_rep_t`, ...) that contains the thermodynamic
   information you need.

.. tip::

   You can also pass a :cpp-source:`burn_t` struct into the EOS, although this
   will give you access to a much smaller range of data.


Gibbs and entropy inversions
-----------------------------

Check ``is_input_valid(mode)`` for the selected EOS.  Helmholtz and the
gamma-law EOS (:math:`\gamma > 1`) support both modes.
The Potekhin--Chabrier EOS supports ``eos_input_tg`` only.

At fixed composition, the specific Gibbs free energy is
:math:`g = h - Ts` and :math:`dg = dP/\rho - s\,dT`.  On an isotherm,
a difference in :math:`g` gives the integral of :math:`dP/\rho`.
On an isentrope, the same integral is a difference in :math:`h`.

* For ``eos_input_tg``, supply ``T`` and ``g`` (erg/g, either sign)
  and an initial guess for ``rho``.  Define ``amrex::Real g{}`` in a state
  derived from ``eos_t`` or ``eos_extra_t``.  The ``has_gibbs`` concept
  detects this field at compile time.  The base states do not store or
  compute ``g``.
* For ``eos_input_sh``, supply ``s`` and ``h`` and initial guesses for
  both ``rho`` and ``T``.  This mode works with ``eos_t`` or ``eos_extra_t``
  directly.  The EOS sets the valid entropy and enthalpy ranges.
  The gamma-law EOS accepts zero and negative entropy.

To inspect convergence, define an application state with a
``bool converged`` member.  The ``has_converged`` concept detects it at
compile time.

.. code:: c++

   struct scf_eos_t : eos_t {
       amrex::Real g{};
       bool converged{};
   };

   scf_eos_t state;
   // Set composition, temperature, Gibbs free energy and a density guess.
   eos(eos_input_tg, state);
   if (!state.converged) {
       // Handle the failed inversion.
   }

The optional ``converged`` field records the Newton solver's convergence
flag.  Direct evaluations set it to true.  A fallback to density and
temperature or an unsupported ``tg`` or ``sh`` request sets it to false.
Convergence does not guarantee a unique solution or a small residual
at an EOS floor.  Use a nearby initial guess and take particular care
with hot, dilute matter where subtracting :math:`Ts` from :math:`h`
can lose precision.

Composition
===========

All input modes for ``eos()`` require a composition.  Usually this is
via the ``xn[]`` mass fractions in :cpp-source:`eos_t`, but if ``USE_AUX_THERMO``
is set to ``TRUE``, then we instead use the auxiliary quantities
stored in its ``aux[]`` array.

.. _aux_eos_comp:

Auxiliary composition
---------------------

.. index:: USE_AUX_THERMO

.. note::

   The main use-case for the auxiliary composition is when using a reaction
   network together with the tabulated NSE state---see :ref:`tabulated_nse`.

With ``USE_AUX_THERMO=TRUE``, we interpret the composition from the auxiliary variables.
For an :cpp-source:`eos_t` named ``eos_state``, the auxiliary variables are


* ``eos_state.aux[AuxZero::iye]`` : electron fraction, defined as

  .. math::

     Y_e = \sum_k \frac{X_k Z_k}{A_k}

* ``eos_state.aux[AuxZero::iabar]`` : the average mass of the nuclei, :math:`\bar{A}`, defined as:

  .. math::

     \frac{1}{\bar{A}} = \sum_k \frac{X_k}{A_k}

  In many stellar evolutions texts, this would be written as :math:`\mu_I`.

* ``eos_state.aux[AuxZero::ibea]`` : the binding energy per nucleon (units of
  MeV), defined as

  .. math::

     \left \langle \frac{B}{A} \right \rangle  = \sum_k \frac{X_k B_k}{A_k}

  where :math:`B_k` is the binding energy of nucleus :math:`k`

Given a composition of mass fractions, the function:

.. code:: c++

   template <class state_t>
   AMREX_GPU_HOST_DEVICE AMREX_INLINE
   void set_aux_comp_from_X(state_t& state)

will initialize the auxiliary data.

Many equations of state also need :math:`\bar{Z}` which is easily computed as

.. math::

   \bar{Z} = \bar{A} Y_e


Composition derivatives
-----------------------

.. index:: eos_extra_t, eos_re_extra_t, eos_rep_extra_t

The derivatives $\partial p/\partial A$, $\partial p/\partial Z$,
and $\partial e/\partial A$, $\partial e/\partial Z$ are available via
the :cpp-source:`eos_extra_t`, :cpp-source:`eos_re_extra_t`, :cpp-source:`eos_rep_extra_t`, which
extends the non-"extra" variants with these additional fields.

The composition derivatives can be used via the ``composition_derivatives()`` function
in :cpp-source:`eos_composition.H <EOS/eos_composition.H>`
to compute :math:`\partial p/\partial X_k |_{\rho, T, X_j}`, :math:`\partial e/\partial X_k |_{\rho, T, X_j}`, and :math:`\partial h/\partial X_k |_{\rho, T, X_j}`.  This has the interface:

.. code:: c++

   template <typename T>
   AMREX_GPU_HOST_DEVICE AMREX_INLINE
   eos_xderivs_t composition_derivatives (const T& state)



Initialization and cutoff values
================================


The EOS will make sure that the inputs are within an acceptable range,
(e.g., ``small_temp`` :math:`< T <` ``maxT``). If they are not, then it
resets them silently—no error is thrown.

If you are calling the EOS with ``eos_input_re``, and if :math:`e <
10^{-200}`, then it calls the EOS with ``eos_input_rt`` with T =
max ( ``small_temp``, T ).

.. note::

   User’s are encourage to do their own validation of inputs before calling
   the EOS.

EOS structure
=============

Each EOS should have two main routines through which it interfaces to the
rest of Microphysics.

* ``actual_eos_init()`` :  At the beginning of the simulation,
  ``actual_eos_init`` will perform any initialization steps and save
  EOS variables (mainly ``smallt``, the temperature floor, and
  ``smalld``, the density floor). These variables are stored in the
  main EOS module of the code calling these routines.

  This is also where an EOS with tables would read in the tables
  and initialize the memory they are stored in.

* ``actual_eos()`` : this is the main evaluation routine.  It should
  accept an :cpp-source:`eos_input_t` specifying the thermodynamic inputs and a
  struct (like :cpp-source:`eos_t`) that stores the thermodynamic quantities.

Fixed-composition Helmholtz models
==================================

For a differentiable model, store composition and parameters in the model
and implement one device-callable member function.

.. code:: c++

   template <typename Number>
   AMREX_GPU_HOST_DEVICE
   Number specific_free_energy (const Number& rho, const Number& T) const;

Return the specific Helmholtz free energy in erg/g for density in
g/cm³ and temperature in K. Use the input scalar type for intermediate
values and return by value. See ``EOS/gamma_law/model.H`` for an example
using ``admath::log``.

Include ``free_energy_autodiff.H`` and call
``free_energy::evaluate(model, rho, T)`` to obtain the value, gradient
and Hessian in one pass. A model with specialized derivatives can
instead return a ``free_energy_t`` for two ``amrex::Real`` inputs.
Derivatives are with respect to density and temperature at fixed
composition, even if the model uses logarithmic coordinates internally.

Use ``free_energy::thermodynamics(a, rho, T, state)`` to evaluate the
thermal fields from the resulting potential. After selecting the physical
branch, call ``free_energy::finalize(state)`` with the same density and
temperature in the state. This computes the sound speed without dividing
by the isothermal stiffness, which vanishes on a coexistence tie line.
Composition derivatives and inversion remain separate.

Tabulating a model
------------------

For a fixed composition, include ``free_energy_autodiff.H`` and supply
the inclusive bounds and node counts in density and temperature.

.. code:: c++

   const free_energy::grid bounds{1.e2, 1.e6, 1.e5, 1.e9, 129, 257};
   const auto tab = free_energy::make_table(bounds, model);
   free_energy::sample result{};
   if (!tab.view().lookup(rho, T, result)) {
       result.energy = free_energy::evaluate(model, rho, T);
   }
   free_energy::thermodynamics(result.energy, rho, T, state);

Build once on the host and retain the table while using its view.
The view points to host memory. Use a separate table whenever the
composition or model parameters change. The standard gamma-law EOS
continues to evaluate the potential directly.

The grid is uniform in log density and log temperature with at least
five nodes per axis. A tensor product of quintic Hermite polynomials
matches the value, gradient and Hessian at nodes. Five-point differences
of the Hessian supply the three higher mixed derivatives. Interpolated
cells share derivatives through second order. Transitions to direct
evaluation can have small interpolation mismatches.

For models with phase information, the ``free_energy::table`` constructor
accepts a function of temperature returning a callable that maps density
to a ``free_energy::sample``. Set its integer phase and mark tie lines
with ``flat = true``. Lookup declines stencils with mixed phase labels,
flat states, nonpositive heat capacity or nonpositive isothermal stiffness.
It also checks stability at the requested point and declines extrapolation.

At construction, four interior points per candidate cell are checked
against the model. The optional third argument (default :math:`10^{-4}`)
controls the scaled error threshold on the potential and derivatives.
This sampling cannot guarantee a uniform error bound or detect every
unresolved phase boundary. Check the resolution against independent
states before using a table in an application.
