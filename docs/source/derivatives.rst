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

A :class:`~.model.CAMBparams` can be given as the ``params`` argument to start from, but note that
:func:`~.camb.set_params` uses default values for the other arguments of any method that it calls: for example giving
``H0`` calls :meth:`~.model.CAMBparams.set_cosmology`, so ``ombh2``, ``omch2``, ``mnu`` etc. are needed too. It is an
error if values set in ``params`` would be replaced in this way.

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
of non-negative parameters such as ``mnu``, ``r``, ``tau`` and ``Alens``. In the ``normal`` and ``inverted`` neutrino
hierarchies, where the number of eigenstates used changes with ``mnu``, they are one-sided if needed to keep it
fixed. There is a default step for each of the
common parameters, which can be changed using the ``steps`` argument, and must be given for other parameters.
The default for ``mnu`` is 0.02 eV, or a third of the mass if that is smaller.

With default accuracy settings and steps, errors in :math:`\partial \ln C_\ell/\partial p` for lensed TT, EE and
the lensing potential at :math:`30\le\ell\le 2000` are usually a few :math:`10^{-3}` or less of the rms derivative.
They are larger where the derivative is very small (e.g. the dependence of the lensing potential on ``tau`` or
``YHe``). At ``mnu=0`` (similarly ``meffsterile=0``) the true derivative tends to zero, since very light neutrinos are
still relativistic when their effects arise, so the result is the average slope over the step and depends strongly on
it; at fixed theta the derivative with respect to ``mnu`` is also small, and only accurate to a few percent with
default accuracy. At :math:`\ell<30`, the TT derivative with respect to ``omch2`` is only accurate to about one
percent, and that with respect to ``mnu`` to about ten percent.

In the ``normal`` and ``inverted`` neutrino hierarchies CAMB uses two mass eigenstates, but only one at about the
minimum mass or below (:math:`\sum m_\nu\lesssim 0.06` and 0.1 eV). The differences never mix the two: the step for ``mnu``
is reduced if needed or, if ``mnu`` is too close to the change, the difference is one-sided, using only larger masses
with two eigenstates (with one extra run if ``mnu`` is at the minimum, as the base model is then not used). Very close to
the minimum the derivative changes quickly with mass, since the lightest neutrinos are still relativistic, so as at
``mnu=0`` the result depends on the step and is effectively an average over larger masses.

The number of neutrino momenta also depends on the largest mass (e.g. changing at about 0.72 eV), so models that are
differenced use the larger of their numbers (with one extra run if the base model is one of them and needs more).

The calculation takes about two runs for each parameter. Parameters that only change the initial power spectrum or
the non-linear model re-use the transfer functions, so are much cheaper (and free without non-linear lensing).

Correlated parameters
---------------------

Along a direction in which several parameters are nearly degenerate, the separate derivatives almost cancel, so small
errors in each of them can become large errors in what remains, and hence in Fisher matrix constraints.

With ``H0`` as a parameter the worst degeneracies, such as that with ``w``, are dealt with automatically. When
``H0`` is varied together with other parameters, their differences are taken at fixed theta, and converted using

.. math::

   \left.\frac{\partial f}{\partial p}\right|_{H_0} = \left.\frac{\partial f}{\partial p}\right|_\theta
   - \left.\frac{\partial H_0}{\partial p}\right|_\theta \left.\frac{\partial f}{\partial H_0}\right|_p

which needs no more calculations. The results are still derivatives at fixed ``H0``. This is not done if a
``covariance`` is given. For example, in a forecast from TT, TE, EE and lensing to :math:`\ell=2500` with
``H0``, ``ombh2``, ``omch2``, ``tau``, ``As``, ``ns`` and ``w``, the largest error in a parameter's error bar was 0.2%
(5% with all differences at fixed ``H0``). With ``mnu``, ``omk``, or ``nnu`` and ``YHe`` in place of ``w`` it was 0.6%,
0.2% and 0.2%. With no noise to :math:`\ell=4000`, which is more demanding, the error with ``w`` was 1% (33% with all
differences at fixed ``H0``).

For other strong degeneracies, calculate a first Fisher matrix, and use its inverse as the ``covariance`` argument to
repeat the calculation with the parameters varied along uncorrelated directions::

   import numpy as np

   names = ["thetastar", "ombh2", "omch2", "tau", "As", "ns", "nnu", "YHe"]
   model = dict(thetastar=0.01041, ombh2=0.0224, omch2=0.12, tau=0.055, As=2.1e-9, ns=0.965, nnu=3.044, YHe=0.245,
                mnu=0.06, lmax=2500)

   def data_vector(results):
       return results.get_cmb_power_spectra(lmax=2500, spectra=["total"], CMB_unit="muK")["total"][30:, 0]

   def get_covariance(derivs):
       cl, ls = data_vector(derivs.results), np.arange(30, 2501)
       jacobian = np.array(list(derivs.diff(data_vector).values())) / cl * np.sqrt((2 * ls + 1) / 2)
       fisher = jacobian @ jacobian.T
       tau_index = names.index("tau")
       fisher[tau_index, tau_index] += 1 / 0.007**2  # prior on tau
       return np.linalg.inv(fisher)

   covariance = get_covariance(camb.get_derivatives(names, **model))
   derivs = camb.get_derivatives(names, covariance=covariance, **model)

The covariance only has to be approximate. The change along each direction is one standard deviation, or less if needed
for no parameter to change by more than its step (as set by ``steps``), since the dependence on weakly constrained
combinations can be very non-linear. It does not help if the separate derivatives are already accurate enough, and the
constraints can still depend on the steps, so check the effect of changing them. The calculation takes two runs for
each parameter, since the combinations generally all change the transfer functions.

JAX interface
-------------

:func:`~camb.jax_interface.get_jax_function` wraps CAMB as a `JAX <https://docs.jax.dev>`_ function of some of the
parameters (JAX has to be installed separately), so that gradients of likelihoods can be obtained with
``jax.grad``. For example, for a Gaussian likelihood for the TT power spectrum with a diagonal covariance::

   import jax
   import jax.numpy as jnp
   from camb.jax_interface import get_jax_function

   jax.config.update("jax_enable_x64", True)
   names = ["thetastar", "ombh2", "omch2", "As", "ns"]
   fiducial = dict(thetastar=0.01041, ombh2=0.022, omch2=0.12, As=2.1e-9, ns=0.965)
   theory = get_jax_function(names, tau=0.055, mnu=0.06, lmax=2500, **fiducial)

   x = jnp.array([fiducial[name] for name in names])
   data = theory(x)[2:, 0]  # simulated data
   variance = 2 * data**2 / (2 * jnp.arange(2, 2501) + 1)

   def log_likelihood(x):
       return -jnp.sum((theory(x)[2:, 0] - data) ** 2 / variance) / 2

   value, gradient = jax.jit(jax.value_and_grad(log_likelihood))(x * 1.001)

Each gradient evaluation is a single :func:`~camb.derivatives.get_derivatives` call. Second derivatives are not
supported. If CAMB fails (e.g. for unphysical parameter values), JAX raises a runtime error that includes the CAMB
error message and the parameter values.

Gradients from the transposed calculation
-----------------------------------------

:func:`~camb.gradient.get_gradient` gives the gradient of one function of the CMB power spectra, such as a log
likelihood, by applying the transposes (adjoints) of the calculation to the derivative of the function with respect to
the spectra. Unlike :func:`~camb.derivatives.get_derivatives`, its cost hardly depends on the number of parameters::

   result = camb.get_gradient(["H0", "ombh2", "omch2", "tau", "As", "ns"], {"total": dlike_dcl}, CMB_unit="muK",
                              H0=67.5, ombh2=0.022, omch2=0.12, tau=0.055, As=2e-9, ns=0.965, lmax=2500)
   result.gradient["omch2"]

Supported parameters are those of the primordial power spectrum, ``H0`` (or ``thetastar`` / ``cosmomc_theta``),
``ombh2``, ``omch2``, ``mnu``, ``tau``, ``zrei``, ``YHe`` and ``nnu``. The model must be flat (also for ``As``, ``ns``
and the other primordial parameters). Parameters other than the primordial ones need non-interacting cosmological
constant dark energy, and ``mnu`` needs massive neutrinos in the base model. Tensor spectra, source windows and custom
sources are not supported, nor background parameters with ``AccurateReionization`` and ``AccuratePolarization`` both
off, or with reionization much sharper than the default (``delta_redshift`` below about 0.05). Anything not supported
raises an error. The calculation uses CAMB's global state, so do not run other CAMB calculations from other threads at
the same time.

With a neutrino mass just above the minimum of the chosen hierarchy the derivative with respect to ``mnu`` changes
quickly with the mass, so finite steps and gradient-based samplers may not describe it well. With non-linear lensing,
for ``omch2`` below about 0.003 numerical noise makes derivatives of the lensing potential spectrum unreliable
(as are finite differences of ordinary runs).

Gradients agree with finite differences to the accuracy of the calculation, typically about a percent. With non-linear
lensing (the default) this includes the dependence of the non-linear correction on the parameters, which takes about
0.3 of the time of an ordinary calculation for each parameter other than those of the primordial power spectrum,
``tau``, ``zrei`` and ``YHe``. A sampler with an exact accept step only needs an approximate gradient, and can use
``nonlinear_ratio_derivatives=False`` to neglect it for those parameters. This changes derivatives of the lensing
potential spectrum by up to about 10%, and those of the lensed CMB spectra much less. In a forecast with lensing, ``H0``
and ``mnu``, errors in the gradient were then up to 0.6 in units of the posterior width.

:func:`~camb.gradient.get_gradient` does not take a ``covariance``: it calculates the derivatives at fixed angle, so
their errors largely cancel along degeneracies. In a forecast with ``H0`` and ``mnu`` (correlation -0.99), the errors
in the gradient were 0.001 to 0.02 in units of the posterior width.

With ``lmax=2500`` at default accuracy, a gradient with respect to six parameters including ``H0``, ``ombh2`` and
``omch2`` took about the time of 4 to 5.5 ordinary calculations, of which the dependence of the non-linear correction
is about one (not needed with ``nonlinear_ratio_derivatives=False``), and with only ``As`` and ``ns`` about two. For
the same six parameters :func:`~camb.derivatives.get_derivatives` took 9 to 12. The largest part of the time is in the
backward evolution of the perturbations, for which a record of the evolution is kept (some tens of megabytes).

Reverse mode in JAX
^^^^^^^^^^^^^^^^^^^

:func:`~camb.jax_interface.get_jax_function` with ``mode="reverse"`` uses :func:`~camb.gradient.get_gradient` for
``jax.grad`` and ``jax.value_and_grad``, so that a likelihood written in JAX has a gradient at a cost that hardly
depends on the number of parameters. The function returns CMB power spectra (:math:`D_\ell` in
:math:`\mu{\rm K}^2`); use ``spectra`` to choose them, giving a list of names to get a dictionary::

   theory = get_jax_function(names, mode="reverse", spectra=["total", "lens_potential"], tau=0.055, mnu=0.06,
                             lmax=2500, **fiducial)

   def log_likelihood(x):
       cls = theory(x)
       return tt_te_ee_like(cls["total"]) + lensing_like(cls["lens_potential"])

   value, gradient = jax.jit(jax.value_and_grad(log_likelihood))(x)

The supported parameters, models and approximation are those of :func:`~camb.gradient.get_gradient`; anything else
raises an error when the function is made. ``nonlinear_ratio_derivatives=False`` costs about one run less per
gradient and is enough for samplers with an exact accept step. Only reverse-mode derivatives of this function exist:
use it for gradients of scalars, and the default ``mode="forward"`` for Jacobians (``jax.jacfwd`` fails, and
``jax.jacrev`` would calculate one gradient for every element of the output). ``jax.vmap`` works, one point at a time.

The value and gradient are calculated separately: an ordinary run for the value, then one
:func:`~camb.gradient.get_gradient` call, which repeats the run while recording the evolution. So nothing is kept
between the two, and ``value_and_grad`` costs about one ordinary run more than :func:`~camb.gradient.get_gradient`
(about 6 ordinary runs in total for six parameters at ``lmax=2500``). CAMB calculations made
through JAX functions are run one at a time; do not run other CAMB calculations from other threads at the same time.

.. automodule:: camb.derivatives
   :members:

.. automodule:: camb.gradient
   :members:

.. automodule:: camb.jax_interface
   :members:
