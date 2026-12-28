How to use an external AC code
===============================

You can use an external code to perform AC of the self-energy from the Matsubara frequency to the real frequency.
The only thing the code needs to do is to write the self-energy in the real frequency as a NumPy binary file, ``post/sigma_w.npz``
from the Matsubara frequency self-energy stored in ``seedname_sigma_iw.npz``.

Input file: ``seedname_sigma_iw.npz``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``seedname_sigma_iw.npz`` is a NumPy binary file, so you can load it with ``numpy.load`` function.

.. code-block:: python3

    import numpy as np
    npz = np.load("./seedname_sigma_iw.npz")

The returned object, ``npz``, is a dictionary. The keys are as follows:

.. csv-table::
    :header: Key, Type, Description
    :widths: 5, 10, 20

    "beta", float, "Inverse temperature"
    "iwn", array of complex, "Matsubara frequency"
    "data#", array of complex, "Self-energy of the #-th block"
    "hartree\_fock#", array of complex, "Hartree-Fock term of the #-th block"

Here, "#" is 0, 1, 2, ... , which counts the spin blocks of all the inequivalent shells.
The spin blocks of the 0-th inequivalent shell come first, followed by those of the 1st inequivalent shell, and so on.
Without the spin-orbit interaction, each shell has two blocks, up and down: "data0" and "data1" are the up and down spins of the 0-th shell, and "data2" and "data3" are those of the 1st shell.
With the spin-orbit interaction (``spin_orbit = True``), each shell has one block, which includes both spins: "data0" is the 0-th shell, and "data1" is the 1st shell.

"data#" is a :math:`N_{i\omega} \times N_\text{orb} \times N_\text{orb}` array, where :math:`N_{i\omega}` is the number of Matsubara frequencies, and :math:`N_\text{orb}` is the number of orbitals (including the spin with the spin-orbit interaction).

"hartree\_fock#" is a Hartree-Fock term of the "#"-th block, :math:`H^\text{f}`.

.. math::
  
    H^\text{f}_{ik} = \sum_{jl} \left( U_{ijkl} - U_{ijlk} \right) \left\langle c^\dagger_j c_l \right\rangle 

The data format is a :math:`N_\text{orb} \times N_\text{orb}` array.

Output file: ``post/sigma_w.npz``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The output file, ``post/sigma_w.npz``, is also a NumPy binary file storing one dictionary with the following keys:

.. csv-table::
    :header: Key, Type, Description
    :widths: 5, 10, 20

    "omega", array of real, "frequency"
    "data#", array of complex, "Self-energy of the #-th block"

Here, "#" is 0, 1, 2, ... in the same order as in ``seedname_sigma_iw.npz``.

"data#" is a :math:`N_{\omega} \times N_\text{orb} \times N_\text{orb}` array, where :math:`N_{\omega}` is the number of frequencies, and :math:`N_\text{orb}` is the number of orbitals (including the spin with the spin-orbit interaction).