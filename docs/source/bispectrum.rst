Bispectrum
==================================

This module calculates reduced bispectra from CMB lensing and primordial non-Gaussianity, and Fisher matrices for
their amplitudes. It is not imported by default with ``import camb``, so import it explicitly when needed::

   import camb
   from camb import bispectrum

   pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, tau=0.06, lmax=2000)
   bpars = bispectrum.BispectrumParams(
       do_lensing_bispectrum=True,
       do_primordial_bispectrum=True,
       Slice_Base_L=10,
       deltas=[0, 2],
       DoFisher=True,
   )
   result = bispectrum.get_bispectrum(pars, bpars, output_root=None)

   b_TTT = result.slices["lensing"][0, :, 0, 0, 0]  # b_{10 L L}, in muK^3
   b_TEE = result.slices["fnl"][1, :, 0, 1, 1]  # b_{10 L L+2}, for f_NL = 1
   sigma_fnl = result.optimal_sigma[0]  # in the order of result.names

The default :class:`~camb.bispectrum.BispectrumParams` calculates the CMB lensing bispectrum, so the CAMB parameters
must have lensing enabled. Primordial bispectra are for ``f_NL=1``, neglect lensing, and are only available for flat models.
With :math:`P(k)` the power spectrum of the curvature perturbation, the primordial bispectra are

.. math::

   B(k_1,k_2,k_3) = \frac{6}{5} f_{\rm NL} \left[ a (P_1 P_2 + 2\,{\rm perms}) + b (P_1 P_2^{1/3} P_3^{2/3} + 5\,{\rm perms})
   + c (P_1 P_2 P_3)^{2/3} \right],

where :math:`(a,b,c)` is

* (1, 0, 0) for the local shape, ``do_primordial_bispectrum`` ("fnl" in the results)
* (-3, 3, -6) for the equilateral shape, ``do_equilateral_bispectrum`` ("fnl_equil")
* (-9, 9, -24) for the orthogonal shape, ``do_orthogonal_bispectrum`` ("fnl_ortho"). This is the simple template of
  `arXiv:0905.3746 <https://arxiv.org/abs/0905.3746>`_ used for WMAP and Planck results, which is not accurate in the
  squeezed limit

These are the same for :math:`k_1=k_2=k_3`. Other combinations follow from these, for example the folded (or enfolded) template
:math:`(3,-3,9)` is half of the equilateral minus the orthogonal bispectrum. Its Fisher matrix element is then
:math:`(F_{\rm ee} + F_{\rm oo} - 2F_{\rm eo})/4`.

The shapes are correlated, so with several of them ``result.optimal_sigma_marginalized`` (marginalized over the other
amplitudes) can be significantly larger than ``result.optimal_sigma`` (with the other amplitudes fixed). See
``result.optimal_correlation`` for how similar they are.

With an ``output_root`` string (which can be empty) the slices are also written to files, with names given by
:meth:`~camb.bispectrum.BispectrumParams.expected_output_files`. Use ``full_output_file`` to write the full bispectra.

Lensing bispectra use the lensed CMB power spectra, rather than the more accurate lensed gradient spectra, and only the
linear-theory correlation of the CMB with the lensing potential. For squeezed triangles of the temperature the lensed spectra
are accurate to about 1% for multipoles up to 1500, but up to 2% too large at 2000 and 9% at 3000. See
`arXiv:1101.2234 <https://arxiv.org/abs/1101.2234>`_, which also describes the Fisher matrices, and the
`CMB lensing notebook <https://camb.readthedocs.io/en/latest/CMBlensing.html>`_ for examples.

.. automodule:: camb.bispectrum
   :members:
