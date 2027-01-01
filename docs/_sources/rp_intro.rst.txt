******************
Runtime Parameters
******************

Defining a Parameter
====================

The behavior of the network and EOS are controlled by many runtime
parameters. These parameters are defined in plain-text files
``_parameters`` located in the different directories that hold the
microphysics code. At compile time, a script in the AMReX build
system, ``findparams.py``, locates all of the ``_parameters`` files
that are needed for the given choice of network, integrator, and EOS,
and other modules, and assembles all of the runtime parameters into a
set of header files (using the ``write_probin.py`` script).

A ``_parameter`` file starts with a namespace declaration like:

.. code::

   @namespace: integrator

Followed by a list of parameters.  Each parameter defined after the namespace
declaration would be prefixed by the namespace in an inputs file or commandline,
like ``integrator.parameter``.

The individual parameter definitions take the form::

    # comment describing the parameter
    name              data-type       default-value      priority

where "data-type" can be: ``real``, ``bool``, ``int``, ``string``.

The "priority" is simply an integer that is used to determine
what happens when two different ``_parameter`` files define the same
parameter but with different defaults.  In this case, the version of
the parameter with the highest priority takes precedence. This allows
specific implementations to override the general parameter defaults.

.. index:: CUSTOM_PARAMETERS

.. note::

   You can set ``CUSTOM_PARAMETERS`` to the a filename with additional
   parameters.  This is used for standalone builds (when
   ``NETWORK_CUSTOM_PATH`` is set).  This parameter file will be
   added to the ones found via ``findparams.py``.

.. _parameter-access:

Reading and changing parameters
===============================

Include ``extern_parameters.H`` and call ``init_extern_parameters()`` after
AMReX initialization. The returned ``extern_t`` is a snapshot of the input
values. Use the generated functions for the current values. Input keys such
as ``network.small_x`` are unchanged.

.. code-block:: c++

   const auto floor = network_rp::small_x();
   network_rp::set_small_x(floor * 2);

Numeric getters work on the host and in GPU kernels. Strings are host-only.
Call setters on the host control thread between launches. A numeric change
publishes the updated group to the GPU before the setter returns. Keep
setters outside parallel loops. When a routine takes a writable reference,
pass a local copy and use the setter to publish the result.

Numeric getters return values. Even a local reference such as
``const auto& floor = network_rp::small_x();`` keeps the value from that
call. Call the getter again after a setter to read the new value.
Store the result of ``std::min`` or ``std::max`` by value, for example
``auto floor = std::max(EOSData::mindens(), rho);``. A reference to
the result can dangle when it refers to a temporary getter value.

Read EOS limits with functions such as ``EOSData::mintemp()`` and change them
with ``EOSData::set_mintemp(value)``. For tables, initialization routines
populate host storage and publish the finished table once. Accessors such
as ``nse_table::get()`` return a const reference. Compile-time network arrays
retain the indexing syntax ``aion[n]`` and are read-only.

Always include parentheses when calling a getter or setter. Runtime
parameters and EOS limits have deleted overloads so the compiler rejects
accidental function pointer conversions, including ``if (use_tables)``
after ``using network_rp::use_tables;``.

The make target ``check_microphysics_access`` runs before compilation.
It diagnoses qualified parameter names missing parentheses, including
conditions where C++ could silently convert a function pointer to true.
Use fully qualified calls even inside a namespace.

Known Parameters
================

The documentation below is automatically generated, using the comments
in the ``_parameters`` files.  The parameters are grouped by the
namespace under which they live, and parameters that only apply to
specific build configurations or have their defaults overridden are
noted in separate tables.


.. toctree::

   runtime_parameters
