"""
Optional JAX interface to CAMB, for gradients of likelihoods with respect to cosmological parameters.
JAX is not a dependency of CAMB: it is only imported when :func:`get_jax_function` is called.
"""

import threading
from collections.abc import Callable, Sequence

from .baseconfig import CAMBError, CAMBValueError, np
from .camb import get_results, set_params
from .derivatives import _solve_H0, _theta_names, get_derivatives
from .gradient import get_gradient
from .model import CAMBparams
from .results import CAMBdata

# CAMB calculations share module state in the Fortran (including the record of the evolution used for gradients),
# and JAX may call back from several threads
_lock = threading.RLock()


def get_jax_function(
    names: Sequence[str],
    func: Callable[[CAMBdata], np.ndarray] | None = None,
    params: CAMBparams | None = None,
    steps: dict[str, float] | None = None,
    covariance: np.ndarray | None = None,
    *,
    mode: str = "forward",
    spectra: str | Sequence[str] | None = None,
    nonlinear_ratio_derivatives: bool = True,
    fast: bool = False,
    **set_params_args,
) -> Callable:
    r"""
    Get a JAX function of the values of some parameters, that returns CAMB results at those values. It can be used
    with jax.jit, jax.grad and jax.value_and_grad, but not for second derivatives. Requires JAX with double precision
    enabled: ``jax.config.update("jax_enable_x64", True)``.

    With mode="forward" (the default) derivatives are calculated by :func:`~.derivatives.get_derivatives`, at a cost
    that grows with the number of parameters; jax.jacfwd and jax.jacrev can also be used, and func can be any function
    of the results. Evaluating the function without derivatives is an ordinary CAMB run; with derivatives there is one
    call to get_derivatives, which also gives the value.

    With mode="reverse" gradients are calculated by :func:`~.gradient.get_gradient` (see there for the parameters and
    models that are supported), at a cost that hardly depends on the number of parameters. This is for gradients of
    a scalar such as a log likelihood: jax.jacfwd cannot be used, and jax.jacrev would take one gradient calculation for
    every element of the output. The function returns CMB power spectra (func cannot be given). A gradient is one
    ordinary CAMB run for the value and then one get_gradient call, which repeats the run keeping a record of the
    evolution and sweeps backwards. There is one get_gradient call here, to check that the model and parameters are
    supported.

    :param names: names of arguments of :func:`~.camb.set_params`, whose values are the input of the returned function
    :param func: for forward mode, a function of a :class:`~.results.CAMBdata` returning a float or array (or
        dictionary of arrays), with a shape that does not depend on the parameter values. By default the spectra given
        by the spectra argument.
    :param params: as for :func:`~.derivatives.get_derivatives`
    :param steps: as for :func:`~.derivatives.get_derivatives`
    :param covariance: as for :func:`~.derivatives.get_derivatives`, for forward mode (get_gradient calculates the
        derivatives at fixed angle, and does not take combinations of parameters)
    :param mode: "forward" or "reverse"
    :param spectra: name of a spectrum, or list of names, as for :meth:`~.results.CAMBdata.get_cmb_power_spectra`,
        to return :math:`D_\ell` in :math:`\mu{\rm K}^2` units (with the other conventions of that function), as an
        array for one name and a dictionary of arrays for a list. By default the array of "total" (lensed) TT, EE, BB
        and TE, [0:lmax+1, 0:4]. For reverse mode the names must be from "total", "unlensed_scalar",
        "unlensed_total", "lensed_scalar" and "lens_potential".
    :param nonlinear_ratio_derivatives: for reverse mode, as for :func:`~.gradient.get_gradient`; False costs about 1.3
        ordinary runs less per gradient, and is enough for samplers with an exact accept step
    :param fast: for forward mode, as for :func:`~.derivatives.get_derivatives` (the value is not affected)
    :param set_params_args: arguments for :func:`~.camb.set_params`, including fiducial values of all of names (there
        is one CAMB run at these values here, to get the shape of the output)
    :return: function of a one-dimensional array of the values of names, in the same order
    """
    import jax
    import jax.numpy as jnp

    names = [names] if isinstance(names, str) else list(names)

    def check_precision():
        if not jax.config.jax_enable_x64:
            raise CAMBValueError('CAMB needs double precision: use jax.config.update("jax_enable_x64", True)')

    check_precision()
    if missing := [name for name in names if name not in set_params_args]:
        raise CAMBValueError(f"Give fiducial values of {missing} as keyword arguments")
    if mode not in ("forward", "reverse"):
        raise CAMBValueError('mode must be "forward" or "reverse"')
    reverse = mode == "reverse"
    if reverse and fast:
        raise CAMBValueError("fast is only for forward mode")
    if reverse and covariance is not None:
        raise CAMBValueError("covariance is only used with mode='forward'")
    if not reverse and not nonlinear_ratio_derivatives:
        raise CAMBValueError("nonlinear_ratio_derivatives is only used with mode='reverse'")
    if func is not None and (reverse or spectra is not None):
        raise CAMBValueError("func cannot be used with mode='reverse' or with spectra: it defines the output itself")
    # a single array if spectra is None or a name, otherwise a dictionary
    single = spectra is None or isinstance(spectra, str)
    keys = ["total"] if spectra is None else [spectra] if single else list(spectra)
    lmax = set_params_args.get("lmax")

    def select(cls: dict):
        if unknown := [key for key in keys if key not in cls]:
            raise CAMBValueError(f"Spectra {unknown} are not available for this model")
        return cls[keys[0]] if single else {key: cls[key] for key in keys}

    if func is None:

        def func(results):
            return select(results.get_cmb_power_spectra(lmax=lmax, spectra=keys, CMB_unit="muK"))

    def arguments(values) -> dict:
        return set_params_args | {name: float(value) for name, value in zip(names, values, strict=True)}

    def as_arrays(value):
        return jax.tree_util.tree_map(lambda x: np.asarray(x, dtype=np.float64), value)

    def run(values):
        args = arguments(values)
        pars = set_params(params.copy() if params is not None else None, **args)
        # solve for H0 as accurately as get_derivatives does, so that the values agree
        for theta_name in _theta_names:
            if args.get(theta_name) is not None:
                _solve_H0(pars, theta_name, args[theta_name], args.get("setter_H0"))
                break
        return as_arrays(func(get_results(pars)))

    def run_derivatives(values):
        derivs = get_derivatives(names, params, steps, covariance, fast=fast, **arguments(values))
        value = as_arrays(func(derivs.results))
        derivatives = derivs.diff(func)
        jacobian = [as_arrays(derivatives[name]) for name in names]
        return value, jax.tree_util.tree_map(lambda *columns: np.stack(columns, axis=-1), *jacobian)

    def run_gradient(values, cotangents):
        # cotangents is a function of the spectra, or the cotangent of the output
        if not callable(cotangents):
            cotangents = {keys[0]: cotangents} if single else cotangents
            cotangents = as_arrays(cotangents)
        return get_gradient(
            names,
            cotangents,
            params,
            steps,
            CMB_unit="muK",
            nonlinear_ratio_derivatives=nonlinear_ratio_derivatives,
            **arguments(values),
        )

    def run_vjp(values, cotangent):
        gradient = run_gradient(values, cotangent).gradient
        return np.array([gradient[name] for name in names], dtype=np.float64)

    def callback(function):
        def wrapped(values, *args):
            values = np.asarray(values)
            try:
                if not np.isfinite(values).all():
                    raise CAMBValueError("parameters must be finite")
                with _lock:
                    return function(values, *args)
            except (CAMBError, ValueError) as e:
                # JAX reports this as a runtime error including the message
                raise CAMBError(f"CAMB failed for {dict(zip(names, values.tolist()))}: {e}") from e

        return wrapped

    fiducial_values = [set_params_args[name] for name in names]
    with _lock:
        if reverse:
            # a gradient of zero, so that anything that is not supported is reported here
            def zero(cls):
                value = select(cls)
                return value, {key: np.zeros_like(cls[key]) for key in keys}

            example = as_arrays(run_gradient(fiducial_values, zero).value)
        else:
            example = run(fiducial_values)

    def shape_of(x):
        return jax.ShapeDtypeStruct(x.shape, jnp.float64)

    value_shape = jax.tree_util.tree_map(shape_of, example)

    def evaluate(values):
        return jax.pure_callback(callback(run), value_shape, values, vmap_method="sequential")

    if reverse:
        camb_function = jax.custom_vjp(evaluate)
        gradient_shape = jax.ShapeDtypeStruct((len(names),), jnp.float64)

        def forward(values):
            return camb_function(values), values

        def backward(values, cotangent):
            gradient = jax.pure_callback(callback(run_vjp), gradient_shape, values, cotangent, vmap_method="sequential")
            return (gradient,)

        camb_function.defvjp(forward, backward)
    else:
        jacobian_shape = jax.tree_util.tree_map(
            lambda x: jax.ShapeDtypeStruct(x.shape + (len(names),), jnp.float64), example
        )
        camb_function = jax.custom_jvp(evaluate)

        @camb_function.defjvp
        def camb_jvp(primals, tangents):
            value, jacobian = jax.pure_callback(
                callback(run_derivatives), (value_shape, jacobian_shape), primals[0], vmap_method="sequential"
            )
            # linear in the tangents, so that JAX can also use it for reverse mode
            return value, jax.tree_util.tree_map(lambda J: jnp.tensordot(J, tangents[0], axes=1), jacobian)

    def jax_function(values):
        check_precision()
        values = jnp.asarray(values, dtype=jnp.float64)
        if values.shape != (len(names),):
            raise CAMBValueError(f"Expected an array of the values of {names}")
        return camb_function(values)

    return jax_function
