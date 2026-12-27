Parameter derivatives
==================================

:func:`~camb.derivatives.get_derivatives` calculates the results for a model together with derivatives of the CMB
power spectra, matter power spectra, derived parameters, or any other function of the results, with respect to
input parameters::

   import camb

   derivs = camb.get_derivatives(
       ["ombh2", "omch2", "tau", "As", "ns", "mnu"],
       thetastar=0.01041,
       ombh2=0.022,
       omch2=0.12,
       mnu=0.06,
       tau=0.055,
       As=2.1e-9,
       ns=0.965,
       lmax=2500,
   )
   cls = derivs.results.get_cmb_power_spectra(CMB_unit="muK")["total"]  # base model
   dcls = derivs.get_cmb_power_spectra(CMB_unit="muK")["ombh2"]["total"]  # d C_l / d ombh2
   drdrag = derivs.get_derived_params()["ombh2"]["rdrag"]  # derived parameters
   dH0 = derivs.diff(lambda results: results.Params.H0)["mnu"]  # any other function of a CAMBdata object

The model is specified by the arguments of :func:`~.camb.set_params`, and derivatives are with respect to the values
of those arguments, not their logarithms (e.g. :math:`A_s \partial C_\ell/\partial A_s` is the derivative with respect
to :math:`\log A_s`). Other arguments are held fixed. In particular, if ``thetastar`` or ``cosmomc_theta`` is given
then theta is held fixed when varying other parameters, with :math:`H_0` solved for each neighbouring model (to much
higher precision than :func:`~.camb.set_params` uses, which is also done for the base model).

Matter power spectra
--------------------

:meth:`~.derivatives.DerivativeResults.get_matter_power_spectrum` gives derivatives at fixed :math:`k/h` of the power
spectrum in :math:`({\rm Mpc}/h)^3`, so if a parameter changes :math:`H_0` the result includes the change of units.
For derivatives at fixed :math:`k` in :math:`{\rm Mpc}^{-1}` of the power in :math:`{\rm Mpc}^3` use::

   dpk = derivs.get_matter_power(z, k, hubble_units=False, k_hunit=False)

The matter power spectrum must have been requested in the model parameters (e.g. ``WantTransfer=True`` and ``kmax``).

Method and accuracy
-------------------

Derivatives are central finite differences, or one-sided second-order differences within one step of the boundaries
of non-negative parameters
such as ``mnu``, ``r``, ``tau`` and ``Alens``. There is a default step for each of the common parameters, which
can be changed using the ``steps`` argument, and must be given for other parameters.

With default accuracy settings and steps, errors in :math:`\partial \ln C_\ell/\partial p` for lensed TT, EE and
the lensing potential at :math:`30\le\ell\le 2000` are usually a few :math:`10^{-3}` or less of the rms derivative.
They are larger where the derivative is very small (e.g. the dependence of the lensing potential on ``tau`` or
``YHe``). At ``mnu=0`` (similarly ``meffsterile=0``) the true derivative tends to zero, since very light neutrinos are
still relativistic when their effects arise, so the result is the average slope over the step and depends strongly on
it; at fixed theta the derivative with respect to ``mnu`` is also small, and only accurate to a few percent with
default accuracy.

The calculation takes about two runs for each parameter. Parameters that only change the initial power spectrum or
the non-linear model re-use the transfer functions, so are much cheaper (and free without non-linear lensing).

With ``method="exact"`` the derivatives of the perturbations are calculated by evolving the base model together with
slightly displaced models, and the derivatives of the CMB transfer functions from those of the line of sight sources;
only the backgrounds of the neighbouring models are calculated, and their results are the base transfer functions plus
or minus the step times the derivatives. Each neighbouring model is sampled at fixed angle, that is at wavenumbers
scaled inversely with its distance to last scattering, so that the acoustic peaks do not move relative to the sampling.
This needs flat models with scalar modes and the CMB power spectra (and, for dark energy parameters, the fluid or PPF
equations); ``method="auto"`` uses finite differences where it is not supported, and the method used for each
parameter is given by ``derivs.methods``. The default steps should be used, as errors increase for large steps.

.. automodule:: camb.derivatives
   :members:
