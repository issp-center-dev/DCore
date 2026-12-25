Real-frequency self-energy from the impurity solver
===================================================

The exact-diagonalization solver :doc:`scipy/sparse </impuritysolvers/scipy/scipy>` can compute the self-energy on the real-frequency axis, :math:`\Sigma(\omega+i\eta)`, without analytic continuation.
After the DMFT calculation with ``dcore`` has converged, ``dcore_anacont`` solves the impurity problem once more and saves the self-energy in the same format as the other methods, so that ``dcore_spectrum`` can be executed subsequently.

The method is chosen by ``solver`` in the ``[post.anacont]`` block:

.. code-block::

   [post.anacont]
   solver = impurity_solver
   omega_min = -6.0
   omega_max = 6.0
   Nomega = 101

   [post.anacont.impurity_solver]
   eta = 0.01

See :doc:`pade` for the common parameters in ``[post.anacont]``.
``eta`` is the imaginary part of the frequency, which must be positive.

The impurity solver and its parameters are read from the ``[impurity_solver]`` block. ``dcore_anacont`` stops with an error message if the solver does not support real frequencies.
The number of MPI processes can be specified by the ``--np`` option of ``dcore_anacont``.

Remarks
-------

- The bath is discrete in the exact-diagonalization method. Hence, the self-energy consists of delta functions broadened by ``eta``. The spectrum should be interpreted after checking its dependence on ``eta`` and on the number of bath sites.

- The self-energy obtained in this way can be used for testing the analytic continuation: apply the other methods to the Matsubara self-energy of the same calculation, and compare the results. Use the same ``eta`` for the Pade approximation.
