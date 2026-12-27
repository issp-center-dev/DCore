Analytic continuation with the sparse-modeling method
========================================================

The sparse-modeling (SpM) method is a method for the analytic continuation of the self-energy by solving the integral equation

.. math::

  \Sigma(\tau) = \int_{-\infty}^{\infty} d\omega \frac{e^{-\tau \omega}}{1+e^{-\beta\omega}} \rho(\omega)
  
where :math:`\Sigma(\tau)` is the self-energy in imaginary time and :math:`\rho(\omega) = -\mathrm{Im}\Sigma(\omega)/\pi` is the spectral function in real frequency.
For the off-diagonal elements, see `Off-diagonal elements`_.
The real part of the self-energy is obtained by the Kramers-Kronig transformation from the imaginary part.

In `the SpM method <https://journals.aps.org/pre/abstract/10.1103/PhysRevE.95.061302>`_, the kernel matrix of the integral equation, :math:`e^{-\tau\omega}/(1+e^{-\beta\omega})` is decomposed by the singular value decomposition (SVD),
and the self-energies :math:`\Sigma(\tau)` and :math:`\Sigma(\omega)` are transformed by the left and right singular vectors, respectively.

The SpM method is implemented in the ``dcore_anacont`` program.
While the SpM method in the original paper uses the ADMM for optimization, the SpM method in the ``dcore_anacont`` program can use more solvers via `the CVXPY package <https://www.cvxpy.org/index.html>`_.

The common parameters of ``dcore_anacont`` is described in :doc:`the section of the Pade approximation <pade>`.
The SpM method is specified by ``solver = spm`` in the ``[post.anacont]`` block.
The parameters for the SpM method are specified in the ``[post.anacont.spm]`` block as follows:

.. code-block::

   [post.anacont.spm]
   solver = CLARABEL
   n_matsubara = 1000
   n_tau = 101
   n_tail = 5
   n_sv = 30
   lambda = 1e-5

``n_matsubara`` is the number of Matsubara frequencies used. When it is larger than the number of the data obtained by the DMFT calculation, the number of the data is used.
``n_tau`` is the number of imaginary time points. If negative or omitted, it will be determined from the size of :math:`\Sigma(i\omega_n)` .
``n_tail`` is the number of the last Matsubara frequencies used for the tail fitting, :math:`\Sigma(i\omega_n) \sim c_0 + c_1/i\omega_n`.
``tail_order`` is the highest order :math:`k` of :math:`c_k/(i\omega_n)^k` in the tail fitting (1, 2, or 3; the default is 1).
A higher order reduces the error of :math:`\Sigma(\tau)` near :math:`\tau=0` and :math:`\beta`, but amplifies the noise of the data.
Use it with a large ``n_tail`` (a few hundred) unless the data are free of noise.
``n_sv`` is the number of singular values used after truncation.
``lambda`` is the coefficient of the L1 regularization term in the optimization.
``positivity`` specifies where the non-negativity of the spectral function is imposed.
With ``basis`` (default), it is imposed on the expansion in the ``n_sv`` singular vectors, which gives smooth spectra but cannot represent sharp peaks.
With ``grid``, it is imposed at each energy, which can represent isolated levels such as those in the self-energy of a Mott insulator, but may split a broad spectrum into spurious peaks.
``grid`` needs a smaller ``lambda`` than ``basis``. Start from about ``1e-7`` and check how the result depends on it: a larger value shifts the peaks, and a much smaller one makes the result unstable against noise.
With ``grid``, ``n_sv`` is not a parameter to be tuned. Choose it so that the smallest singular value retained is about ``1e-10`` of the largest one, and check that the result does not change with it.
``solver`` specifies the solver for the optimization. If omitted, it is chosen by CVXPY for ``basis``, and CLARABEL is used for ``grid`` if it is installed.

The parameter of the solver can be specified in the ``[post.anacont.spm.solver]`` block.
In this block, the format of ``name{type} = value`` should be used, for example, ``max_iters{int} = 100``.
Available types are ``int``, ``float``, and ``str``.
Available parameters depend on the solver used.
For details of solvers, see `the CVXPY documentation <https://www.cvxpy.org/tutorial/solvers/index.html>`_.

Off-diagonal elements
---------------------

For multi-orbital systems, the spectral function is the matrix :math:`\rho(\omega) = \mathrm{i}[\Sigma(\omega)-\Sigma^{\dagger}(\omega)]/(2\pi)`.
Its diagonal elements are non-negative in any basis, while the off-diagonal elements :math:`\rho_{ab}(\omega)` can have either sign or be complex.
The off-diagonal elements are therefore obtained from the difference between the diagonal elements in the bases :math:`(|a\rangle \pm |b\rangle)/\sqrt{2}` and between those in :math:`(|a\rangle \pm \mathrm{i}|b\rangle)/\sqrt{2}`, each of which is continued separately with the non-negativity.

- Each pair of orbitals needs two continuations for the symmetric part :math:`(\Sigma_{ab}+\Sigma_{ba})/2` and two for the antisymmetric part :math:`(\Sigma_{ab}-\Sigma_{ba})/2`. A part is skipped only if it is exactly zero. Elements that vanish by symmetry but contain statistical noise are not skipped. Use ``symmetry_generators`` in the ``[control]`` block of ``dcore`` to remove them.

- The matrix :math:`\rho(\omega)` is not guaranteed to be positive semidefinite at each energy. With ``positivity = grid`` in particular, the positions of the same peak in the separate continuations can differ by one energy point. The weight of a peak in :math:`\rho_{ab}(\omega)` is then obtained only after integration over the width of the peak. If this causes spurious structures in the results of ``dcore_spectrum``, try ``broadening`` in the ``[post.spectrum]`` block or ``positivity = basis``.

Example
--------

The following input file is used to perform a DMFT calculation of a Hubbard model on a square lattice with the Pomerol solver and an analytic continuation of the self-energy with the SpM method:

:download:`spm.ini <spm.ini>`

.. literalinclude:: spm.ini
   :language: ini

The figure below shows the self-energy in real frequency obtained by analytic continuation (``work/post/sigma_w_0_0_0.png``).

.. image:: spm.png
   :width: 700
   :align: center
