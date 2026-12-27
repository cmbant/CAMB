"""
Optional JAX interface to CAMB, for gradients of likelihoods with respect to cosmological parameters.
JAX is not a dependency of CAMB: it is only imported when :func:`get_jax_function` is called.
"""

from collections.abc import Callable, Sequence

from .baseconfig import CAMBError, CAMBValueError, np
from .camb import get_results, set_params
from .derivatives import _solve_H0, _theta_names, get_derivatives
from .model import CAMBparams
from .results import CAMBdata


def get_jax_function(
    names: Sequence[str],
    func: Callable[[CAMBdata], np.ndarray] | None = None,
    params: CAMBparams | None = None,
    steps: dict[str, float] | None = None,
    covariance: np.ndarray | None = None,
    **set_params_args,
) -> Callable:
    r"""
    Get a JAX function of the values of some parameters, that returns func(results) for the CAMB results at those
    values. It can be used with jax.jit, jax.grad, jax.jacfwd and jax.jacrev (but not for second derivatives), with
    derivatives calculated by :func:`~.derivatives.get_derivatives`. Evaluating the function without derivatives is
    an ordinary CAMB run; with derivatives there is one call to get_derivatives, which also gives the value.
    Requires JAX with double precision enabled: ``jax.config.update("jax_enable_x64", True)``.

    :param names: names of arguments of :func:`~.camb.set_params`, whose values are the input of the returned function
    :param func: function of a :class:`~.results.CAMBdata` returning a float or array, with a shape that does not
        depend on the parameter values. By default the total (lensed) :math:`D_\ell` of TT, EE, BB and TE in
        :math:`\mu{\rm K}^2`, as an array [0:lmax+1, 0:4].
    :param params: as for :func:`~.derivatives.get_derivatives`
    :param steps: as for :func:`~.derivatives.get_derivatives`
    :param covariance: as for :func:`~.derivatives.get_derivatives`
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
    if func is None:

        def func(results):
            lmax = set_params_args.get("lmax")
            return results.get_cmb_power_spectra(lmax=lmax, spectra=["total"], CMB_unit="muK")["total"]

    def arguments(values) -> dict:
        return set_params_args | {name: float(value) for name, value in zip(names, values, strict=True)}

    def run(values):
        args = arguments(values)
        pars = set_params(params.copy() if params is not None else None, **args)
        # solve for H0 as accurately as get_derivatives does, so that the values agree
        for theta_name in _theta_names:
            if args.get(theta_name) is not None:
                _solve_H0(pars, theta_name, args[theta_name], args.get("setter_H0"))
                break
        return np.asarray(func(get_results(pars)), dtype=np.float64)

    def run_derivatives(values):
        derivs = get_derivatives(names, params, steps, covariance, **arguments(values))
        value = np.asarray(func(derivs.results), dtype=np.float64)
        jacobian = derivs.diff(func)
        return value, np.stack([np.asarray(jacobian[name], dtype=np.float64) for name in names], axis=-1)

    def callback(function):
        def wrapped(values):
            values = np.asarray(values)
            try:
                if not np.isfinite(values).all():
                    raise CAMBValueError("parameters must be finite")
                return function(values)
            except (CAMBError, ValueError) as e:
                # JAX reports this as a runtime error including the message
                raise CAMBError(f"CAMB failed for {dict(zip(names, values.tolist()))}: {e}") from e

        return wrapped

    shape = run([set_params_args[name] for name in names]).shape
    value_shape = jax.ShapeDtypeStruct(shape, jnp.float64)
    jacobian_shape = jax.ShapeDtypeStruct(shape + (len(names),), jnp.float64)

    @jax.custom_jvp
    def camb_function(values):
        return jax.pure_callback(callback(run), value_shape, values, vmap_method="sequential")

    @camb_function.defjvp
    def camb_jvp(primals, tangents):
        value, jacobian = jax.pure_callback(
            callback(run_derivatives), (value_shape, jacobian_shape), primals[0], vmap_method="sequential"
        )
        # linear in the tangents, so that JAX can also use it for reverse mode
        return value, jnp.tensordot(jacobian, tangents[0], axes=1)

    def jax_function(values):
        check_precision()
        values = jnp.asarray(values, dtype=jnp.float64)
        if values.shape != (len(names),):
            raise CAMBValueError(f"Expected an array of the values of {names}")
        return camb_function(values)

    return jax_function
