**************************
Dealing with Burn Failures
**************************

Sometimes the ODE integration of a reaction network will fail.  Here
we summarize some wisdom on how to avoid integrator failures.

Error codes
===========

The error code that is output when the integrator fails can be
interpreted from the ``enum`` in :cpp-source:`integrator_data.H <integration/integrator_data.H>`.  See
:ref:`sec:error_codes` for a list of the possible codes.

The most common errors are ``-2`` (timestep underflow) and ``-4`` (too
many steps required).  A timestep underflow usually means that
something has gone really wrong in the integration and the integrator
keeps trying to cut the timestep to be able to advance.  Too many
steps means that the integrator hit the cap imposed by
``integrator.ode_max_steps``.  This should never be made too
large---usually if you need more than a few 1000 steps, then some
of the solutions discussed below can help.

``Rosenbrock`` diagnostics
--------------------------

For ``Rosenbrock``, set ``integrator.detailed_failure_report = 1`` to see
which check rejected the last step.  See :ref:`sec:rosenbrock_diagnostics`
for the field definitions.

For example, a simplified-SDC burn with the ``ase`` network produced
the following fields from a single failure report::

    fastest_depletion   = N13
    reason              = species lower bound
    stage               = 2
    component           = He4
    current X           = -9.9999999964756036e-09
    trial X             = -1.0000000000584972e-08
    limit               = -1e-08
    last accepted error = 5.855535e-24

Here ``N13`` has the most negative Jacobian diagonal entry, but the
solver rejected stage 2 because ``He4`` crossed its lower bound.
The small error belongs to the previous accepted step.  For a
simplified-SDC burn like this, check whether the prescribed advective
source continues to remove helium as its abundance approaches zero.
A prescribed source independent of the integration variables contributes
to the RHS but has zero derivative in the Jacobian.

Why does the integrator struggle?
=================================

There are a few common reasons why the integrator might encounter trouble:

* The integrators don't know that the mass fractions should stay in
  $[0, 1]$.  This is a place where adjusting ``integrator.atol_spec`` can help.

  .. note::

     The integrators should ensure that the mass fractions sum to 1 as long as
     $\sum_k \dot{\omega}_k = 0$ in the right-hand side function.


* The state wants to enter nuclear statistical equilibrium.  As we
  approach equilibrium, the integrator will see large, oppositely
  signed flows from one step to the next, which should cancel, but
  numerically, the cancellation is not perfect.

  For some networks, the solution here is to use the NSE solver.

* The Jacobian is not good enough to allow the nonlinear solver to
  converge.

  The Jacobians used in our networks are approximate (even the
  analytic ones).  For example, the analytic Jacobian neglects the
  composition dependence in the screening functions.


Making the integration robust
=============================

.. index:: integrator.atol_spec, integrator.species_failure_tolerance, integrator.use_jacobian_caching, integrator.do_corrector_validation, integrator.use_burn_retry, integrator.X_reject_buffer, integrator.reject_scale

Some tips for helping the integrator:

* Use a tight absolute tolerance for the species
  (``integrator.atol_spec``).  This ensures that even small species
  are tracked well, and helps prevent generating negative mass
  fractions.

  In general, ``atol_spec`` should be picked to be the magnitude of
  the smallest mass fraction you care about.  You should never set
  it to be larger than ``rtol_spec``.  See :ref:`sec:tolerances`
  for some discussion.

* Adjust the step-rejection logic in the integrator.  This is a
  check on the state after the step that rejects the advance
  if we find unphysical species.  Not every integrator supports
  all of these options.

  * Reduce ``integrator.species_failure_tolerance``.  This is used to
    determine whether a step should be rejected.  If any of the mass
    fractions are more than ``integrator.species_failure_tolerance``
    outside of $[0, 1]$, then the integrator will reject the step and
    try again (this is implemented in ``VODE`` and ``BackwardEuler``).

    If the value is too large (like ``0.01``), then this could allow the
    mass fractions to grow too much outside of $[0, 1]$, and then a
    single step rejection is not enough to recover.  Setting this value to
    be close to the typical scale of a mass fraction that we care about
    (closer to ``integrator.atol_spec``) can help.

  * Increase ``integrator.X_reject_buffer``.  This is used in the
    check on how much the species changed from one step to the next
    (inside of the integrator).  We limit the change to a factor of 4
    per step.  We only check the species that are larger than
    ``X_reject_buffer * atol_spec``, so if trace species are causing
    problems, ``X_reject_buffer`` can be used to ignore them.

  * Increase ``integrator.reject_scale``.  This is used inside of the
    integration step rejection logic to determine how negative of a mass
    fraction triggers a retry.  In particular, if:

    :math:`X_k < - \mathrm{atol\_spec} \cdot \mathrm{reject\_scale}`

    then we reject a step, and the integrator will try again with a smaller
    timestep.  If you have a tight absolute tolerance, this may
    reject too many steps due to very small, but negative mass fractions.
    Trying ``integrator.reject_scale = 100.0`` might help.

* Try the numerical Jacobian (``integrator.jacobian=2``).  The
  analytic Jacobian is faster to evaluate, but it approximates some
  terms.  The numerical Jacobian sometimes works better.

* Use the burn retry logic.  By setting
  ``integrator.use_burn_retry=1``, the burn will immediately be
  retried if it fails, with a slightly different configuration.

  By default the type of Jacobian is swapped (if we were analytic,
  then do numerical, and vice versa).  This is controlled by
  ``integrator.retry_swap_jacobian``.  The tolerances can also be
  changed on retry.

  See :ref:`sec:retry` for the full list of options.

* Use the right integrator.  While VODE is the default, the Rosenbrock
  integrator can work really well for a lot of problems and may be faster.
  If the network is only mildly stiff, then RKC can work well
  (typically, it works when the temperatures are below $10^9~\mathrm{K}$).

* If you are near NSE, then use the NSE solver.  This is described
  in :ref:`self_consistent_nse`.

  .. note::

     Not every network is compatible with the self-consistent NSE solver.

* Use Jacobian caching.  If you build on GPUs, this is disabled by
  default.  You can re-enable it by building with
  ``USE_JACOBIAN_CACHING=TRUE``.  Also make sure that
  ``integrator.use_jacobian_caching=1`` (this is the default).

  By reducing the number of times the Jacobian is evaluated, we also
  reduce the possibility of trying to evaluate it with a bad state.

* Use the corrector validation (``integrator.do_corrector_validation``).

  This checks to make sure the state is valid inside of the corrector
  loop, and if not, it bails out of the corrector, forcing the
  integrator to retry the entire step.

  This can sometimes make the integration harder, especially if used with
  ``integrator.species_failure_tolerance``.

* Adjust ``integrator.SMALL_X_SAFE`` and/or ``network.small_x``.

  The physical values for mass fractions of certain nuclear species may
  be well below the chosen (or default) values for
  ``integrator.SMALL_X_SAFE`` and/or ``network.small_x``. This might
  cause the integrator to have to abruptly burn from
  ``integrator.SMALL_X_SAFE`` or ``network.small_x`` to much smaller
  values leading to an underflow in computing the timestep.

  In such cases, reducing ``integrator.SMALL_X_SAFE`` and/or
  ``network.small_x`` can help. To avoid errors at start up, the initial
  model should be prepared with the same small x as ``network.small_x``.

Things we no longer recommend:

.. index:: integrator.do_species_clip, integrator.renormalize_abundances

* Clipping the species (``integrator.do_species_clip``) can lead to
  instabilities.  This changes the integration state directly in the
  right-hand side function, outside of the control of the integrator.
  While it sometimes may work, it often leads to problems.  A better
  way to deal with keeping the species in $[0, 1]$ is through the
  absolute tolerance.

  The `SUNDIALS CVODE documentation <https://sundials.readthedocs.io/en/latest/cvode/Usage/index.html#advice-on-controlling-unphysical-negative-values>`_ has
  a good discussion on this numerical instability.

* Renormalizing the species during the integration / right-hand side call
  (``integrator.renormalize_abundances``).  Like clipping, this can
  cause numerical instabilities.

Debugging a burn failure
========================

When a burn fails, the entire :cpp-source:`burn_t` state will be output to
stdout (CPU runs only).  This state can then be used with
``burn_cell_sdc`` to reproduce the burn failure outside of a
simulation.  For SDC, see the discussion at :ref:`sec:redo_burn_fail`.

.. index:: USE_GPU_PRINTF

For GPU runs, the failed burn states can be printed to the output using ``USE_GPU_PRINTF=TRUE``.
