Bispectrum
==================================

This module calculates reduced bispectra from CMB lensing and local primordial non-Gaussianity, and Fisher matrices for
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
   sigma_fnl = result.optimal_sigma[0]

The default :class:`~camb.bispectrum.BispectrumParams` calculates the CMB lensing bispectrum, so the CAMB parameters
must have lensing enabled. The primordial bispectrum is for local non-Gaussianity with ``f_NL=1``, neglects lensing, and
is only available for flat models.

With an ``output_root`` string (which can be empty) the slices are also written to files, with names given by
:meth:`~camb.bispectrum.BispectrumParams.expected_output_files`. Use ``full_output_file`` to write the full bispectra.

Lensing bispectra use the lensed CMB power spectra, which is accurate to about 1%, and only the linear-theory
correlation of the CMB with the lensing potential. See `arXiv:1101.2234 <https://arxiv.org/abs/1101.2234>`_, which also
describes the Fisher matrices.

.. automodule:: camb.bispectrum
   :members:
