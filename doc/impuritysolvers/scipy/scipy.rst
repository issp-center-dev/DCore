Exact diagonalization solver: ``scipy/sparse``
==============================================

``scipy/sparse`` computes the Green's function by the exact diagonalization (ED) method. Small matrices are diagonalized by full diagonalization method implemented in ``scipy.linalg``, while large mtrices are treated by sparse solvers implemented in ``scipy.sparse.linalg``.

Features
--------

- Arbitrary temperature

- All interactions available in ``DCore`` are supported.

- Support thread parallelization by OpenMP (via NumPy and SciPy).

- Optional GPU acceleration of the full diagonalization by CuPy.

- Two-particle Green's function :math:`X_\mathrm{loc}` and local susceptibility :math:`\chi_\mathrm{loc}` in the particle-hole channel for ``dcore_bse`` / ChiQ (see :ref:`scipy_two_particle`).

- Self-energy on the real-frequency axis without analytic continuation (see :ref:`scipy_real_frequency`).

Install
-------

The following Python library needs to be installed:

- SciPy

To use the GPU (``gpu{bool} = True``), CuPy matching the installed CUDA version is additionally required, e.g., ``pip install cupy-cuda12x``. See the `CuPy installation guide <https://docs.cupy.dev/en/stable/install.html>`_ for details. CuPy loads the CUDA libraries (cuSOLVER and cuBLAS) at run time, so they must be found by the dynamic linker (for example, by loading the CUDA module on a cluster).

Input parameters
----------------

Parameters for this solver are as follows:

::

    [impurity_solver]
    name = scipy/sparse
    n_bath{int} = 0
    # fit_gtol{float} = 1e-5
    # n_fit{int} = 5
    # fit_seed{int} = 0
    # dim_full_diag{int} = 10000
    # particle_numbers{str} = [1,2,3]
    # weight_threshold{float} = 1e-6
    # n_eigen{int} = 100
    # eigen_solver{str} = eigsh
    # gf_solver{str} = bicgstab
    # check_n_eigen{bool} = False
    # check_orthonormality{bool} = False
    # gpu{bool} = False
    # omp_num_threads{int} = 4
    # ncv_omega{int} = 500
    # chiloc_method{str} = auto
    # chiloc_rtol{float} = 1e-10
    # chiloc_weight_threshold{float} = 1e-6

The first two parameters are mandatory. The remaining parameters, which are commented out, are optional.

The table below shows the detailed description of the parameters.

.. csv-table::
    :header: "Name", "Type", "Default", "Description"

    "n_bath", "int", "0", "Number of bath sites. See :doc:`Pomerol solver<../pomerol/pomerol>` for details."
    "fit_gtol", "float", "1e-5", "Tolerance for the fitting of the hybridization function. See :doc:`Pomerol solver<../pomerol/pomerol>` for details."
    "n_fit", "int", "5", "Number of random initial values for the fitting of the hybridization function. The best result is taken."
    "fit_seed", "int", "0", "Seed of the random numbers for the initial values of the fitting. If the self-energy changes with ``fit_seed``, increase ``n_fit``."
    "dim_full_diag", "int", "10000", "Maximum dimension of the matrix to be diagonalized by full diagonalization method. If the matrix is larger than this value, it will be treated by sparse solver."
    "particle_numbers", "str", "auto", "Particle numbers to be considered. Allowed inputs are 'auto', 'all', or '[1,2,3]' etc. By default ('auto'), a minimal set of particle numbers is evaluated by prescreening calculations. If the set is known in advance, one can specify it in a list format, e.g., [1,2,3]. All particle numbers are considered if 'all' is chosen. Note that all states necessary to the Green's function calculation, namely, thermally occupied N-particle states and N±1 states, should be included."
    "weight_threshold", "float", "1e-6", "Threshold for the Boltzmann factor. States with Boltzmann factor smaller than this value are ignored in the Green's function calculation."
    "n_eigen", "int", "100", "Number of eigenvalues to be computed in each :math:`N`-particle subspace by the sparse solver."
    "eigen_solver", "str", "eigsh", "Name of the eigenvalue solver to be used. Available option is `'eigsh' <https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.eigsh.html#scipy.sparse.linalg.eigsh>`_ only."
    "gf_solver", "str", "bicgstab", "Name of the linear equation solver to be used for Green's function calculation. Available options are 'spsolve', 'bicg', 'bicgstab', 'cg', 'cgs', 'gmres', 'lgmres', 'minres', 'qmr', 'gcrotmk', 'tfqmr' ('tfqmr' requires SciPy >= 1.8). See `SciPy official document <https://docs.scipy.org/doc/scipy/reference/sparse.linalg.html#solving-linear-problems>`_ for details."
    "check_n_eigen", "bool", "True", "If True (default), calculation stops if ``n_eigen`` is not sufficient. Note that, even if this check is passed, ``n_eigen`` may be insufficient. One should check the convergence of the Green's function by increasing ``n_eigen``."
    "check_orthonormality", "bool", "True", "If True (default), orthonormality of the eigenvectors is checked. If the check fails, calculation stops."
    "gpu", "bool", "False", "If True, the full diagonalization (blocks of dimension up to ``dim_full_diag``) and the Green's function evaluation from their eigenstates run on a CUDA GPU via CuPy. Blocks treated by the sparse solvers stay on the CPU. If CuPy or a usable GPU is not available, a warning is issued and the calculation continues on the CPU. Results agree with the CPU calculation within numerical precision."
    "omp_num_threads", "int", "None", "Number of threads of BLAS/LAPACK (``OMP_NUM_THREADS``) in the solver. If not given, ``OMP_NUM_THREADS`` in the environment is used, or min(number of available cores, 4) if it is not set. A multithreaded BLAS using all cores can be very slow on a node shared with other jobs."
    "g2_weight_threshold", "float", "1e-10", "Only for two-particle quantities. Threshold for the Boltzmann weight. Pairs of eigenstates whose Boltzmann weights are both smaller than this value are skipped. Particle-number sectors without states above this value are regarded as thermally empty. If ``weight_threshold`` is not given explicitly, the same value is also used for the single-particle Green's function computed in the same run."
    "g2_max_block_dim", "int", "5000", "Only for two-particle quantities. Maximum dimension of a particle-number sector that is fully diagonalized. The calculation stops if a required sector is larger (except for :math:`\chi^\mathrm{loc}` only with the Krylov method, see ``chiloc_method``)."
    "chiloc_method", "str", "auto", "Only for :math:`\chi^\mathrm{loc}` without :math:`X^\mathrm{loc}` (``calc_only_chiloc = True``). ``lehmann``: Lehmann representation with full diagonalization. ``krylov``: the computed eigenstates (``n_eigen``) and linear equations, without full diagonalization (see :ref:`scipy_two_particle`). ``auto``: ``krylov`` if a thermal sector is larger than ``g2_max_block_dim``, otherwise ``lehmann``."
    "chiloc_rtol", "float", "1e-10", "Only for ``chiloc_method = krylov``. Relative tolerance of the iterative solvers."
    "chiloc_weight_threshold", "float", "1e-6", "Only for ``chiloc_method = krylov``. In a sector that is not computed completely, the computed states with a smaller Boltzmann weight are treated as thermally empty, like the states not computed. The calculation stops if the highest computed state of such a sector has a larger weight; increase ``n_eigen`` in that case."
    "ncv_omega", "int", "500", "Only for the :ref:`real-frequency self-energy <scipy_real_frequency>`. Number of Lanczos steps."

.. _scipy_two_particle:

Two-particle Green's function
-----------------------------

The solver computes the local two-particle Green's function in the particle-hole channel and the local susceptibility, which are used by ``dcore_bse`` and the ChiQ package (``calc_Xloc_ph`` and ``calc_Xloc_ph_sparse``):

.. math::

    X^\mathrm{loc}_{pqrs}(i\nu, i\nu', i\Omega) = \langle c^\dagger_p ; c_q ; c^\dagger_s ; c_r \rangle, \qquad
    \chi^\mathrm{loc}_{pqrs}(i\Omega) = \langle c^\dagger_p c_q ; c^\dagger_s c_r \rangle .

The definitions follow ``note/bse.tex`` and are the same as those of the :doc:`pomerol solver<../pomerol/pomerol>`. :math:`X^\mathrm{loc}` includes the disconnected part, and :math:`\chi^\mathrm{loc}` is the connected part.

The quantities are evaluated from the Lehmann representation using all eigenstates in the particle-number sectors :math:`N_\mathrm{th}-2, \ldots, N_\mathrm{th}+2`, where :math:`N_\mathrm{th}` are the sectors containing thermally occupied states. These sectors are fully diagonalized (see ``g2_max_block_dim``). Terms with vanishing energy denominators (degenerate eigenstates at a vanishing bosonic frequency) are included exactly. No additional input parameter is necessary; the number of frequencies is given in the ``[bse]`` block.

Computational cost grows quickly with the number of bath sites. As a guide, one orbital with three bath sites (256 states) and ``num_wf = 20``, ``num_wb = 5`` takes about half a minute for all spin components on a single node.

Before the full diagonalization, the solver prints a rough estimate of the memory of this step (eigenvectors, operators in the eigenbasis, :math:`X^\mathrm{loc}`, temporary arrays, and the memory already in use) and warns if it exceeds 80% of the available memory. During the calculation of :math:`X^\mathrm{loc}` (and of :math:`\chi^\mathrm{loc}` with ``chiloc_method = krylov``), the progress and the estimated remaining time are printed about every 10% of the components of :math:`X^\mathrm{loc}` (of the initial states for the Krylov method). The messages are in the output of the solver (``stdout.log`` in the working directory of the impurity problem).

If only :math:`\chi^\mathrm{loc}` is computed (``calc_only_chiloc = True``), the full diagonalization can be avoided (``chiloc_method = krylov``, or ``auto`` for sectors larger than ``g2_max_block_dim``). The lowest ``n_eigen`` eigenstates of each thermal sector :math:`C` (computed for the Green's function anyway) are used; the other states are regarded as thermally empty. With the projector :math:`Q` onto the complement of :math:`C`,

.. math::

    \chi^\mathrm{loc} = \chi^\mathrm{loc}_{CC} + \sum_{n \in C} w_n \left[ \langle n | B Q (H - E_n + i\Omega)^{-1} Q A | n \rangle + \langle n | A Q (H - E_n - i\Omega)^{-1} Q B | n \rangle \right],

where :math:`A = c^\dagger_p c_q`, :math:`B = c^\dagger_s c_r`, and :math:`\chi^\mathrm{loc}_{CC}` is the Lehmann sum over the pairs of computed states. The linear equations are solved iteratively (``chiloc_rtol``). Since the states outside :math:`C` lie above the highest computed energy, :math:`\Omega = 0` is regular. In a sector that is not computed completely, the computed states with a Boltzmann weight below ``chiloc_weight_threshold`` are also treated as empty (the states near the cut, whose equations can be ill-conditioned by nearly degenerate states not computed), and the calculation stops if the highest computed state has a larger weight (increase ``n_eigen``).

.. _scipy_real_frequency:

Real-frequency self-energy
--------------------------

The self-energy :math:`\Sigma(\omega+i\eta)` can be computed directly by setting ``solver = impurity_solver`` in the ``[post.anacont]`` block and running ``dcore_anacont``. See :doc:`/analytic_continuation/impurity_solver` for details.

If the dimension of the :math:`N \pm 1`-particle states does not exceed ``dim_full_diag``, the Lehmann representation is used. Otherwise, the Lanczos method (continued fraction) is used irrespective of ``gf_solver``. The number of steps is given by ``ncv_omega``. More steps are necessary for smaller ``eta`` and for more bath sites. The relative error of the Green's function is estimated from the residual of the last step and printed. If it exceeds 1e-2, a warning is printed as well. Increase ``ncv_omega`` in this case. If the warning remains, increase ``eta``.

Standard output
----------------

The standard output of the solver is saved in a file `stdout.log` in directory `work/imp_shell0_ite1`, where `shell0` and `ite1` stand for the `0`-th shell and the `1`-st iteration, respectively.

Some relevant output are explained below.

.. code-block:: text

    Particle-number conservation:
      N dim[N]
      0 1
      1 10
      2 45
      3 120
      4 210
      5 252
      6 210
      7 120
      8 45
      9 10
     10 1

This shows the dimension of the Hamiltonian matrix for each particle number.

When ``particle_numbers='auto'`` (default), a prescreening calculation is done to find a minimal set of particle numbers.

.. code-block:: text

    Prescreening -- Solving the eigenvalue problem...

    N = 0  (dim = 1)
     Time: 0m0.000s

    N = 1  (dim = 10)
     Time: 0m0.001s

    ...

    Finish the eigenvalue problem
    Time: 0m0.006s

    Summary of lowest energy state in each N block:
      N       dim    E_min     weight_rel
     ------------------------------------
      0         1    0.00e+00  1.4e-87
      1        10   -4.00e+00  3.3e-70
      2        45   -8.00e+00  7.7e-53
      3       120   -1.20e+01  1.8e-35
      4       210   -1.60e+01  4.2e-18
      5       252   -2.00e+01  1.0e+00
      6       210   -1.60e+01  4.2e-18
      7       120   -1.20e+01  1.8e-35
      8        45   -8.00e+00  7.7e-53
      9        10   -4.00e+00  3.3e-70
     10         1    1.82e-09  1.4e-87

    Particle numbers of thermally occupied states:
     [5]

    Particle numbers to be considered:
     [4 5 6]

The result of the prescreening is shown above. In this example, only N=5 includes thermally occupied states. For Green's function calculation, particle numbers N plus/minus 1 should be included as shown in the final line.

Next, the eigenvalue problems are solved for the specific particle numbers.

.. code-block:: text

    Solving the eigenvalue problem...

    N = 4  (dim = 210)
     full diagonalization
     Time: 0m0.009s

    N = 5  (dim = 252)
     full diagonalization
     Time: 0m0.010s

    N = 6  (dim = 210)
     full diagonalization
     Time: 0m0.006s

    Finish the eigenvalue problem
    Time: 0m0.216s

The time taken for solving the eigenvalue problem is shown for each particle number. The solver uses full diagonalization method for matrices smaller than ``dim_full_diag``, while it switches to sparse solver specified by ``eigen_solver`` for larger matrices. In this example, only full diagonalization is used.

.. code-block:: text

    Total eigenvalues computed:  672

    Save eigenvalues and eigenvectors in
     'eigenvalues.dat'
     'eigenvectors.dat'

    Number of initial states: 32
      N=4: 0 / 210
      N=5: 32 / 252
      N=6: 0 / 210

The first line shows the total number of eigenvalues computed. The last block shows the number of initial states that have the Boltzmann weight larger than `weight_threshold`. As expected from the prescreening, only N=5 contains initial states.

Then proceed to the calculation of the impurity Green's function.

.. code-block:: text

    Calculating impurity Green's function...

    Initial state 1/32  (N = 5)

     particle excitation: N + 1 = 6
      Use the Lehmann representation

     hole excitation: N - 1 = 4
      Use the Lehmann representation

    Initial state 2/32  (N = 5)

     particle excitation: N + 1 = 6
      Use the Lehmann representation

     hole excitation: N - 1 = 4
      Use the Lehmann representation

Lehmann representation is used when the dimension of :math:`N \pm 1`-particle states is smaller than ``dim_full_diag``. Otherwise, linear equations are solved by the sparse solver specified by ``gf_solver``. The output in this case is as follows:

.. code-block:: text

    Calculating impurity Green's function...

    Initial state 1/32  (N = 5)

     particle excitation: N + 1 = 6
      Solve linear equations
      Time: 0m3.816s

     hole excitation: N - 1 = 4
      Solve linear equations
      Time: 0m3.774s

    Initial state 2/32  (N = 5)

     particle excitation: N + 1 = 6
      Solve linear equations
      Time: 0m3.794s

     hole excitation: N - 1 = 4
      Solve linear equations
      Time: 0m3.782s

Output file
-----------

- **eigenvalues.dat**

  .. code-block:: text

    # dim = 1024
    # n_eigen = 100 (for each n)
    # N  E_i  Boltzmann_weight
    5  -2.00000000e+01  3.12500e-02
    5  -2.00000000e+01  3.12500e-02
    5  -2.00000000e+01  3.12500e-02
    5  -2.00000000e+01  3.12500e-02
    5  -2.00000000e+01  3.12500e-02
    5  -2.00000000e+01  3.12500e-02
    5  -2.00000000e+01  3.12500e-02
    ...

  This file contains the eigenvalues computed and the corresponding Boltzmann weights in ascending order. The numbers from left to right show the particle number, the eigen-energy, and the Boltzmann weight.

- **eigenvectors.dat**

  .. code-block:: text

    # The i-th digit from the left of the 10-dimensional Fock state
    # indicates whether the i-th single-particle state (i = 0, 1, ...) is occupied (1) or empty (0).
    # The order is the same as in H0: impurity orbitals (w) first, then bath sites (b).
    # Without spin-orbit coupling, it reads
    #
    #   w1+ w2+ ... w1- w2- ... b1+ b2+ ... b1- b2- ...
    #
    # E=-2.00000000e+01, N=5
     |0000011111> 1.00000000e+00
    # E=-2.00000000e+01, N=5
     |0000111110> 1.00000000e+00
    # E=-2.00000000e+01, N=5
     |0001011101> 1.00000000e+00
    # E=-2.00000000e+01, N=5
     |0001111100> 1.00000000e+00
    # E=-2.00000000e+01, N=5
     |0110010011> 1.00000000e+00
    # E=-2.00000000e+01, N=5
     |0110110010> 1.00000000e+00
    ...

  This file contains the eigenvectors. The non-zero coefficients and the corresponding Fock states are shown for each eigenvector.


Benchmark
---------

to be updated.
