Analytic continuation
=====================

The analytic continuation is a method to obtain the real-frequency Green's function from the imaginary-frequency Green's function.
The program ``dcore_anacont`` performs the analytic continuation with the Pade approximation and the sparse-modeling method.

.. toctree::
   :maxdepth: 1

   analytic_continuation/pade
   analytic_continuation/spm

Some impurity solvers can compute the self-energy directly on the real-frequency axis. In this case, no analytic continuation is necessary.

.. toctree::
   :maxdepth: 1

   analytic_continuation/impurity_solver


Users can also use external codes for the analytic continuation.

.. toctree::
   :maxdepth: 1

   analytic_continuation/external_code
