"""
Optional JAX interface to CAMB, for gradients of likelihoods with respect to cosmological parameters.
JAX is not a dependency of CAMB: it is only imported when :func:`get_jax_function` is called.
"""

import threading
from collections.abc import Callable, Sequence

from .baseconfig import CAMBError, CAMBValueError, np
from .camb import get_results, set_params
from .derivatives import _solve_H0, _theta_names, get_derivatives
from .model import CAMBparams
from .results import CAMBdata

# CAMB calculations share module state in the Fortran, and JAX may call back from several threads
_lock = threading.RLock()


def get_jax_function(
    names: Sequence[str],
    func: Callable[[CAMBdata], np.ndarray] | None = None,
    params: CAMBparams | None = None,
    steps: dict[str, float] | None = None,
    covariance: np.ndarray | None = None,
    *,
    spectra: str | Sequence[str] | None = None,
    fast: bool = False,
    **set_params_args,
) -> Callable:
    r"""
    Get a JAX function of the values of some parameters, that returns CAMB results at those values. It can be used
    with jax.jit, jax.grad and jax.value_and_grad, but not for second derivatives. Requires JAX with double precision
    enabled: ``jax.config.update("jax_enable_x64", True)``.

    Derivatives are calculated by :func:`~.derivatives.get_derivatives`, at a cost that grows with the number of
    parameters. jax.jacfwd and jax.jacrev can also be used, and func can be any function of the results. Evaluating
    the function without derivatives is an ordinary CAMB run; with derivatives there is one call to get_derivatives,
    which also gives the value.

    :param names: names of arguments of :func:`~.camb.set_params`, whose values are the input of the returned function
    :param func: a function of a :class:`~.results.CAMBdata` returning a float or array (or
        dictionary of arrays), with a shape that does not depend on the parameter values. By default the spectra given
        by the spectra argument.
    :param params: as for :func:`~.derivatives.get_derivatives`
    :param steps: as for :func:`~.derivatives.get_derivatives`
    :param covariance: as for :func:`~.derivatives.get_derivatives`
    :param spectra: name of a spectrum, or list of names, as for :meth:`~.results.CAMBdata.get_cmb_power_spectra`,
        to return :math:`D_\ell` in :math:`\mu{\rm K}^2` units (with the other conventions of that function), as an
        array for one name and a dictionary of arrays for a list. By default the array of "total" (lensed) TT, EE, BB
        and TE, [0:lmax+1, 0:4].
    :param fast: as for :func:`~.derivatives.get_derivatives` (the value is not affected)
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
    if func is not None and spectra is not None:
        raise CAMBValueError("func cannot be used with spectra: it defines the output itself")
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

    def callback(function):
        def wrapped(values):
            values = np.asarray(values)
            try:
                if not np.isfinite(values).all():
                    raise CAMBValueError("parameters must be finite")
                with _lock:
                    return function(values)
            except (CAMBError, ValueError) as e:
                # JAX reports this as a runtime error including the message
                raise CAMBError(f"CAMB failed for {dict(zip(names, values.tolist()))}: {e}") from e

        return wrapped

    fiducial_values = [set_params_args[name] for name in names]
    with _lock:
        example = run(fiducial_values)

    def shape_of(x):
        return jax.ShapeDtypeStruct(x.shape, jnp.float64)

    value_shape = jax.tree_util.tree_map(shape_of, example)

    def evaluate(values):
        return jax.pure_callback(callback(run), value_shape, values, vmap_method="sequential")

    jacobian_shape = jax.tree_util.tree_map(
        lambda x: jax.ShapeDtypeStruct(x.shape + (len(names),), jnp.float64), example
    )
    camb_function = jax.custom_jvp(evaluate)

    @camb_function.defjvp
    def camb_jvp(primals, tangents):
        value, jacobian = jax.pure_callback(
            callback(run_derivatives), (value_shape, jacobian_shape), primals[0], vmap_method="sequential"
        )
        # linear in the tangents, so that jax.grad and jax.jacrev work too
        return value, jax.tree_util.tree_map(lambda J: jnp.tensordot(J, tangents[0], axes=1), jacobian)

    def jax_function(values):
        check_precision()
        values = jnp.asarray(values, dtype=jnp.float64)
        if values.shape != (len(names),):
            raise CAMBValueError(f"Expected an array of the values of {names}")
        return camb_function(values)

    return jax_function
