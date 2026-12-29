.. _rayleigh:

Rayleigh scattering
===================

Neutral hydrogen and helium Rayleigh scatter the CMB at and after recombination, with a cross-section that rises as
:math:`\nu^4` (plus higher powers) with frequency. The CMB anisotropies and polarization are therefore slightly
different at different observed frequencies, following `arXiv:1307.8148 <https://arxiv.org/abs/1307.8148>`_.
CAMB calculates this for flat models if it is turned on using :meth:`~camb.model.CAMBparams.set_rayleigh`
(in ``.ini`` files, ``rayleigh_max_power``).

The anisotropies at observed frequency :math:`\nu` are expanded as

.. math::

   X_\nu = \sum_p (\nu/545\,{\rm GHz})^{n_p} X_p, \qquad n_p = 0, 4, 6, 8, \ldots, \text{max\_power},

where :math:`X_0` is the primary and the other :math:`X_p` are Rayleigh "templates". The auto and cross power spectra
of all the templates are calculated once, so spectra for any set of frequencies or bandpasses can then be obtained
quickly from the results:

* :meth:`~camb.results.CAMBdata.get_rayleigh_cls` for the scalar TT, EE, BB and TE spectra, lensed by default,
  between all pairs of a list of frequencies
* :meth:`~camb.results.CAMBdata.get_rayleigh_tensor_cls` for the tensor spectra (with ``WantTensors``)
* :meth:`~camb.results.CAMBdata.get_rayleigh_template_cls` for the spectra of the templates themselves

For example::

   import numpy as np
   import camb

   pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, tau=0.055, As=2.1e-9, ns=0.965, lmax=3000)
   pars.set_rayleigh(max_power=8)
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
  averaged over their spectrum, so the primary and all the usual outputs (including matter transfer functions)
  differ slightly from a run without Rayleigh scattering (a few times :math:`10^{-4}` in the small-scale CMB spectra).
* The drag epoch :math:`z_{\rm drag}` and sound horizon :math:`r_{\rm drag}` include Rayleigh scattering if
  ``baryon_coupling`` is set. The last-scattering quantities (:math:`z_*`, :math:`r_*`, :math:`\theta_*`) are
  defined with Thomson scattering only.
* Rayleigh scattering after reionization starts is neglected (the neutral fraction is then small).
* Lensed spectra are calculated on the first request, using the full curved-sky method whatever the
  ``lensing_method``. The lensing potential is the usual one.
* The back-reaction of the Rayleigh templates on the tensor metric perturbations is neglected (it changes the tensor
  spectra by a few parts in :math:`10^5`).

Accuracy and limitations
------------------------

The expansion of the cross-section in frequency only converges well below the Lyman-:math:`\alpha` frequency at
recombination. ``max_power=8`` (the default) is accurate to about 700 GHz and 10 to about 900 GHz; a warning is
logged for higher frequencies than are accurate, and frequencies above 1600 GHz are not allowed.
For lensed BB, set ``lmax`` to 2000 or more: the lensing calculation needs the template spectra above the maximum
multipole, and these are extrapolated less accurately than the primary (errors of a few percent of the Rayleigh BB
signal for ``lmax=1200``).
The calculation is a few times slower than without Rayleigh scattering.

Not supported: non-flat models, vector modes, 21cm ``line_reionization``, correlations of the frequency-dependent
CMB with the lensing potential, source windows or custom sources, and output of the frequency-dependent spectra
from the command line program.
