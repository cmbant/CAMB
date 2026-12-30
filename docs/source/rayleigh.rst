.. _rayleigh:

Rayleigh scattering
===================

Neutral hydrogen and helium Rayleigh scatter the CMB at and after recombination, with a cross-section that rises as
:math:`\nu^4` (plus higher powers) with frequency. The CMB anisotropies and polarization are therefore slightly
different at different observed frequencies, following `arXiv:1307.8148 <https://arxiv.org/abs/1307.8148>`_.
CAMB calculates this for flat models if it is turned on using :meth:`~camb.model.CAMBparams.set_rayleigh`
(in ``.ini`` files, ``rayleigh_num_nodes = 3``).

The change :math:`\Delta X(\nu) = X(\nu) - X(0)` of the anisotropies at observed frequency :math:`\nu` from their
low-frequency limit is calculated exactly at a few node frequencies :math:`\nu_i` (by default 300, 650 and 800 GHz), by
evolving the photon perturbations with the opacity at each. As it is a smooth function of frequency, the change at any
other frequency is then interpolated,

.. math::

   \Delta X(\nu) = \sum_i w_i(\nu) \Delta X(\nu_i), \qquad
   w_i(\nu) = \frac{\sigma(\nu)}{\sigma(\nu_i)} \prod_{j\ne i} \frac{\nu^2 - \nu_j^2}{\nu_i^2 - \nu_j^2},

where :math:`\sigma(\nu)` is the cross-section at redshift 1090 for photons observed at :math:`\nu`. The auto and cross
power spectra of the nodes are calculated once, so spectra for any set of frequencies or bandpasses can then be
obtained quickly from the results:

* :meth:`~camb.results.CAMBdata.get_rayleigh_cls` for the scalar TT, EE, BB and TE spectra, lensed by default,
  between all pairs of a list of frequencies
* :meth:`~camb.results.CAMBdata.get_rayleigh_tensor_cls` for the tensor spectra (with ``WantTensors``)

For example::

   import numpy as np
   import camb

   pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, tau=0.055, As=2.1e-9, ns=0.965, lmax=3000)
   pars.set_rayleigh()
   results = camb.get_results(pars)

   # lensed spectra [i, j, l, TT/EE/BB/TE] for frequency i with frequency j (GHz, 0 the low-frequency limit)
   cls = results.get_rayleigh_cls([0, 217, 353], CMB_unit="muK")

   # a bandpass, with weights for thermodynamic temperature; only the Rayleigh part of the signal
   nu = np.linspace(300, 400, 101)
   bandpass = (nu, np.exp(-(((nu - 353) / 30) ** 2)))
   signal = results.get_rayleigh_cls([bandpass], CMB_unit="muK", difference=True)

Conventions
-----------

* Frequencies are those observed today, and all anisotropies are in thermodynamic temperature units.
* Frequency 0 (the primary) is the low-frequency limit, where only Thomson scattering matters. With
  ``baryon_coupling`` (the default) the baryons and metric also feel the Rayleigh scattering of the photons,
  averaged over their spectrum (also using interpolation between the nodes), so the primary and all the usual outputs
  (including matter transfer functions) differ slightly from a run without Rayleigh scattering (a few times
  :math:`10^{-4}` in the small-scale CMB spectra).
* The drag epoch :math:`z_{\rm drag}` and sound horizon :math:`r_{\rm drag}` include Rayleigh scattering if
  ``baryon_coupling`` is set. The last-scattering quantities (:math:`z_*`, :math:`r_*`, :math:`\theta_*`) are
  defined with Thomson scattering only, so they are the
  low-frequency limit.
* Rayleigh scattering after reionization starts is neglected (the neutral fraction is then small).
* Lensed spectra are calculated using the full curved-sky method whatever the ``lensing_method``. The lensing potential is the usual one.

Accuracy and limitations
------------------------

Interpolation in frequency with the default ``num_nodes=3`` gives errors of at most about :math:`4\times 10^{-4}`
(rms) of the Rayleigh signal up to 800 GHz, increasing to :math:`2\times 10^{-3}` at 900 GHz. ``num_nodes=4`` can be
used up to 1000 GHz, and ``num_nodes=2`` is faster, with errors up to 2% of the signal to 800 GHz. A warning is logged
for higher frequencies than are accurate, and frequencies above 1200 GHz are not allowed.

At default accuracy the total error is larger, mostly from interpolation in :math:`\ell`: about 1% (rms) of the EE
Rayleigh signal at :math:`30 < \ell < 1000`, largest near the minimum of the primary EE at :math:`\ell\approx 220`, and
less than 0.3% for TT and TE. It is reduced by increasing ``lSampleBoost``.

A bandpass is usually well approximated by a single effective frequency :math:`\langle\nu^4\rangle^{1/4}`, but not by
its central frequency.

For lensed BB, set ``lmax`` well above the multipoles needed: lensing uses the spectra above the maximum multipole,
where the Rayleigh signal is taken as a constant fraction of the primary. The error in the Rayleigh BB signal is about
6% (rms) for ``lmax=1200``, 1.5% for 2000 and 0.3% for 3000, and BB is not useful for ``lmax`` below about 1000. The
effect on lensed TT, EE and TE is small.

The calculation is a few times slower than without Rayleigh scattering.

Not supported: non-flat models (but see below), vector modes, 21cm ``line_reionization``, correlations of the
frequency-dependent CMB with the lensing potential, source windows or custom sources, and output of the
frequency-dependent spectra from the command line program.

Non-flat models
---------------

Rayleigh scattering is only calculated in flat models, but the fractional change in the spectra is nearly the same
in a flat model with the same :math:`\theta_*` and physical densities. For small curvature it can be
applied to the spectra of the non-flat model calculated without Rayleigh scattering::

   import numpy as np
   import camb

   common = dict(ombh2=0.0224, omch2=0.12, mnu=0.06, tau=0.055, As=2.1e-9, ns=0.965, lmax=2500)
   curved = camb.get_results(camb.set_params(H0=67.4, omk=0.005, **common))
   primary = curved.get_lensed_scalar_cls(CMB_unit="muK")

   # flat model with the same thetastar, with and without Rayleigh scattering
   pars = camb.set_params(thetastar=curved.get_derived_params()["thetastar"] / 100, **common)
   flat = camb.get_results(pars).get_lensed_scalar_cls(CMB_unit="muK")
   pars.set_rayleigh()
   flat_rayleigh = camb.get_results(pars).get_rayleigh_cls([353], CMB_unit="muK")[0, 0]

   def norm(cls):
       # TT, EE, BB, and sqrt(TT*EE) for TE (which crosses zero)
       return np.column_stack([cls[:, :3], np.sqrt(cls[:, 0] * cls[:, 1])])[2:]

   cls = primary.copy()
   cls[2:] += (flat_rayleigh - flat)[2:] * norm(primary) / norm(flat)

It is important to match ``thetastar`` rather than ``H0``. For :math:`|\Omega_K| \le 0.005` the lensed scalar Rayleigh
signal is then accurate to about 0.5% or better (rms at :math:`30 \le \ell \le 2300`), and for :math:`|\Omega_K| = 0.02`
to about 1% for TT, EE and BB and 2% for TE. Most of the error is from the difference in the lensing potential, so
unlensed spectra are more accurate.
