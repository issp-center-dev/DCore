chi(q) from chi_loc only in the square-lattice Hubbard model
-------------------------------------------------------------

The local susceptibility chi_loc(i Omega) is much cheaper than the two-particle Green's function
X_loc(i nu, i nu'; i Omega), which the Bethe-Salpeter equation (BSE) needs. This example computes
chi_loc only (``calc_only_chiloc = True`` in the ``[bse]`` block) with the ``scipy/sparse`` solver
including two bath sites, and obtains the momentum-dependent susceptibility chi(q) in two
approximations that use chi_loc instead of X_loc:

- RRPA (``type = ["chi0", "rrpa"]`` of ``chiq_main.py``),
- the strong-coupling formula (SCL, ``calc_Iq_scl.py``), which also gives the effective
  intersite interaction I(q).

The model (half filling, U = 8, T = 0.5) is the same as in ChiQ's example ``square_scl``, which
uses the ``pomerol`` solver without bath sites. Both chi(q) and I(q) are largest at
M = (pi, pi) (antiferromagnetic fluctuations).

For the SCL formula, see
J. Otsuki, K. Yoshimi, H. Shinaoka, Y. Nomura.
"Strong-coupling formula for momentum-dependent susceptibilities in dynamical mean-field theory",
[Phys. Rev. B, 99, 165134(2019).](https://doi.org/10.1103/PhysRevB.99.165134)

## Requirement

- Commands

    - ``dcore`` and others

    - ``dcore_bse``

    - ChiQ: ``chiq_main.py``, ``chiq_post.py``, ``calc_Iq_scl.py``, ``gen_qpath.py``,
      ``plot_chiq_path.py`` (https://github.com/issp-center-dev/ChiQ)

- Environment variables

    - [optional] $NUM_PROC

## Files

- ``dmft_square.in``: DCore input (DMFT and ``[bse]``)
- ``qpath.in``: q path for ``gen_qpath.py``
- ``chiq.in``: ``chiq_main.py`` and ``chiq_post.py`` for chi0(q) and RRPA
- ``scl.in``: ``calc_Iq_scl.py`` (excitation energies E_plus = E_minus = U/2 of the two-pole
  approximation)
- ``post_scl.in``: ``chiq_post.py`` for the SCL results

The results are in ``results/bse``: ``chi0_q_eigen.dat``, ``chi_q_rrpa_eigen.dat``,
``chi_q_scl_eigen.dat``, ``I_q_scl_eigen.dat`` and the plots along the q path.
