r"""
Derivatives of CAMB results with respect to input parameters, see :func:`get_derivatives`.

Each derivative is a weighted sum of a function evaluated on neighbouring :class:`~.results.CAMBdata` objects,
in general central differences :math:`[f(p+h)-f(p-h)]/2h`.
"""

import numbers
from collections.abc import Callable, Sequence
from inspect import Parameter
from typing import Any

from .baseconfig import CAMBParamRangeError, CAMBValueError, np
from .camb import _get_setter_spec, get_results, get_transfer_functions, set_params
from .model import CAMBparams, NonLinear_both, NonLinear_lens
from .results import CAMBdata


def _mnu_step(mnu: float) -> float:
    """Default step for mnu: a fixed step, but only a fraction of a small mass"""
    return min(0.02, mnu / 3) if mnu > 0 else 0.02


# Default finite difference steps, as (step, is_relative) or a function of the value, chosen for default accuracy settings
_default_steps: dict[str, tuple[float, bool] | Callable[[float], float]] = {
    "H0": (0.005, True),
    "ombh2": (0.01, True),
    "omch2": (0.01, True),
    "thetastar": (0.001, True),
    "cosmomc_theta": (0.001, True),
    "tau": (0.005, False),
    "zrei": (0.5, False),
    "As": (0.01, True),
    "ns": (0.005, False),
    "nrun": (0.005, False),
    "nrunrun": (0.005, False),
    "r": (0.01, False),
    "mnu": _mnu_step,
    "omnuh2_active": (0.0002, False),
    "meffsterile": (0.02, False),
    "omwdmh2": (0.001, False),
    "nnu": (0.05, False),
    "YHe": (0.01, False),
    "omk": (0.002, False),
    "w": (0.02, False),
    "wa": (0.05, False),
    "Alens": (0.02, False),
    "HMCode_A_baryon": (0.1, False),
    "HMCode_eta_baryon": (0.02, False),
    "HMCode_logT_AGN": (0.03, False),
}

# Parameters that cannot be below these values: derivatives closer to the boundary than the step are one-sided
_lower_bounds = dict.fromkeys(
    ("mnu", "omnuh2_active", "meffsterile", "omwdmh2", "omch2", "r", "tau", "zrei", "Alens"), 0.0
)

_theta_names = ("thetastar", "cosmomc_theta")

_class_names = (
    "dark_energy_model",
    "initial_power_model",
    "non_linear_model",
    "recombination_model",
    "reionization_model",
)


def _setter_info(template: CAMBparams | None, args: dict) -> list[tuple[str, dict[str, Parameter]]]:
    # The arguments accepted by set_params, in the order in which it uses them
    pars = template.copy() if template is not None else CAMBparams()
    pars.set_classes(**{name: args[name] for name in _class_names if name in args})
    setters = [
        ("other", pars.set_accuracy),
        ("other", pars.set_classes),
        ("other", pars.Recomb.set_params),
        ("other", pars.DarkEnergy.set_params),
        ("other", pars.Reion.set_extra_params),
        ("other", pars.set_cosmology),
        ("other", pars.set_matter_power),
        ("other", pars.set_for_lmax),
        ("power", pars.InitPower.set_params),
        ("nonlinear", pars.NonLinearModel.set_params),
    ]
    return [(kind, _get_setter_spec(setter)) for kind, setter in setters]


def _solve_H0(pars: CAMBparams, theta_name: str, target: float, setter_H0: Callable | None) -> None:
    # Set H0 to give the target theta, to much higher accuracy than set_params, so that the noise is negligible
    # compared to the changes between neighbouring models. Starts from the value of H0 already in pars.
    data = CAMBdata()

    def theta_error(H0):
        if setter_H0:
            setter_H0(pars, H0)
        else:
            pars.H0 = H0
        data.calc_background_no_thermo(pars)
        if theta_name == "cosmomc_theta":
            return data.cosmomc_theta() - target
        zstar = data.f_get_zstar()
        return data.sound_horizon(zstar) / (data.angular_diameter_distance(zstar) * (1 + zstar)) - target

    H0 = pars.H0
    error = theta_error(H0)
    next_H0 = H0 * (1 + 1e-4)
    for _ in range(30):
        next_error = theta_error(next_H0)
        if next_error == 0 or abs(next_H0 - H0) < 1e-10 * H0:
            return
        if next_error == error:
            break
        H0, next_H0, error = next_H0, next_H0 - next_error * (next_H0 - H0) / (next_error - error), next_error
    raise CAMBParamRangeError(f"Could not solve for the H0 giving {theta_name}={target}")


def _combine(values: list, weights: list[float]) -> Any:
    if isinstance(values[0], dict):
        return {key: _combine([value[key] for value in values], weights) for key in values[0]}
    result = sum(weight * np.asarray(value) for weight, value in zip(weights, values))
    return result.item() if result.ndim == 0 else result


class DerivativeResults:
    """
    Results of :func:`get_derivatives`: the results for the base model, and derivatives of functions of the results
    with respect to the input parameters.

    :ivar results: :class:`~.results.CAMBdata` for the base model
    :ivar names: list of the names of the parameters
    :ivar values: dictionary of the base values of the parameters
    :ivar steps: dictionary of the finite difference steps
    """

    def __init__(
        self,
        results: CAMBdata,
        values: dict[str, float],
        steps: dict[str, float],
        neighbours: dict[str, list[tuple[float, CAMBdata]]],
    ):
        self.results = results
        self.names = list(values)
        self.values = values
        self.steps = steps
        # for each parameter, the results and weights that give the derivative as a weighted sum
        self._neighbours = neighbours

    def diff(self, func: Callable[[CAMBdata], Any], name: str | None = None) -> Any:
        """
        Derivative of any function of the results

        :param func: function of a :class:`~.results.CAMBdata` returning a float, numpy array, or (nested) dictionary
            of these. The returned shapes must not depend on the parameter values, and the function must not change
            the object it is given.
        :param name: name of the parameter; if None, return a dictionary of derivatives for all parameters
        :return: derivative of func with respect to the parameter, or dictionary of them indexed by parameter name
        """
        if name is None:
            return {name: self.diff(func, name) for name in self.names}
        if name not in self._neighbours:
            raise CAMBValueError(f"Derivative with respect to {name} was not calculated")
        weights, results = zip(*self._neighbours[name])
        return _combine([func(data) for data in results], list(weights))

    def get_cmb_power_spectra(
        self,
        lmax: int | None = None,
        spectra: Sequence[str] = (
            "total",
            "unlensed_scalar",
            "unlensed_total",
            "lensed_scalar",
            "tensor",
            "lens_potential",
        ),
        CMB_unit=None,
        raw_cl: bool = False,
    ) -> dict[str, dict[str, np.ndarray]]:
        """
        Derivatives of the CMB power spectra. The arguments and array layouts are the same as for
        :meth:`~.results.CAMBdata.get_cmb_power_spectra`.

        :return: dictionary indexed by parameter name, of dictionaries of derivative arrays indexed by spectrum name
        """
        lmax = self.results._lmax_setting(lmax)
        return self.diff(
            lambda data: data.get_cmb_power_spectra(lmax=lmax, spectra=spectra, CMB_unit=CMB_unit, raw_cl=raw_cl)
        )

    def get_matter_power_spectrum(
        self, minkh: float = 1e-4, maxkh: float = 1.0, npoints: int = 100, var1=None, var2=None
    ) -> tuple[np.ndarray, list[float], dict[str, np.ndarray]]:
        r"""
        Derivatives of the matter power spectrum on a log-spaced grid, as
        :meth:`~.results.CAMBdata.get_matter_power_spectrum` (so non-linear if params.NonLinear includes the matter
        power). These are derivatives at fixed :math:`k/h` of the power spectrum in :math:`({\rm Mpc}/h)^3`, so for
        parameters that change :math:`H_0` (including through theta) they include the change of units.
        Use :meth:`get_matter_power` for derivatives at fixed :math:`k` in :math:`{\rm Mpc}^{-1}`.

        :return: kh, z, and a dictionary indexed by parameter name of arrays dPK[i,j] at z[i], kh[j]
        """
        kh, z, _ = self.results.get_matter_power_spectrum(minkh, maxkh, npoints, var1, var2, have_power_spectra=True)

        def get_pk(data):
            return data.get_matter_power_spectrum(minkh, maxkh, npoints, var1, var2, have_power_spectra=True)[2]

        return kh, z, self.diff(get_pk)

    def get_matter_power(
        self, z, k, nonlinear: bool = True, var1=None, var2=None, hubble_units: bool = True, k_hunit: bool = True
    ) -> dict[str, np.ndarray]:
        r"""
        Derivatives of the matter power spectrum at fixed redshifts and wavenumbers, using
        :meth:`~.results.CAMBdata.get_matter_power_interpolator`.

        :param z: redshift or array of redshifts, within the range of the computed redshifts
        :param k: wavenumber or array of wavenumbers, :math:`k/h` if k_hunit is True, otherwise :math:`k` (both in
            :math:`{\rm Mpc}^{-1}` units). The derivative is taken with this fixed.
        :param nonlinear: include the non-linear correction
        :param var1: variable i (index, or name of variable; default delta_tot)
        :param var2: variable j (index, or name of variable; default delta_tot)
        :param hubble_units: if True, power spectrum in :math:`({\rm Mpc}/h)^3` units, otherwise :math:`{\rm Mpc}^3`
        :param k_hunit: if True, k is :math:`k/h`, otherwise :math:`k`
        :return: dictionary indexed by parameter name of dP/dp; 2D [z, k] if z and k are both arrays
        """

        def get_pk(data):
            interpolator = data.get_matter_power_interpolator(
                nonlinear=nonlinear, var1=var1, var2=var2, hubble_units=hubble_units, k_hunit=k_hunit
            )
            if np.min(k) < interpolator.kmin or np.max(k) > interpolator.kmax:
                raise CAMBValueError(f"k must be between {interpolator.kmin:.3g} and {interpolator.kmax:.3g}")
            return interpolator.P(z, k)

        return self.diff(get_pk)

    def get_derived_params(self) -> dict[str, dict[str, float]]:
        """
        Derivatives of the derived parameters, see :meth:`~.results.CAMBdata.get_derived_params`

        :return: dictionary indexed by parameter name, of dictionaries indexed by derived parameter name
        """
        return self.diff(lambda data: data.get_derived_params())


class _NeighbourModels:
    """
    The base model and the neighbouring models used for derivatives with respect to the named arguments of set_params.
    The arguments are those of :func:`get_derivatives`.

    :ivar names: list of the parameter names
    :ivar values: dictionary of the base values
    :ivar step_sizes: dictionary of the finite difference steps
    :ivar kinds: dictionary of which part of the calculation each parameter affects: "power" (primordial power only),
        "nonlinear" (non-linear model only) or "other"
    :ivar base_params: CAMBparams of the base model
    :ivar stencils: dictionary of lists of (weight, parameter value) for each derivative; None is the base model
    :ivar params: dictionary of the lists of CAMBparams of the neighbouring models in stencils (None for the base)
    """

    def __init__(
        self,
        names: str | Sequence[str],
        params: CAMBparams | None,
        steps: dict[str, float] | None,
        set_params_args: dict,
        default_steps: dict | None = None,
    ):
        if isinstance(names, str):
            names = [names]
        if len(set(names)) != len(names) or not names:
            raise CAMBValueError("names must be a non-empty list of different parameter names")
        if "cp" in set_params_args:
            raise CAMBValueError("Use params rather than cp to give the CAMBparams to start from")
        if unused := set(steps or {}) - set(names):
            raise CAMBValueError(f"steps given for parameters that are not in names: {sorted(unused)}")

        theta_names = [name for name in _theta_names if set_params_args.get(name) is not None]
        theta_name = theta_names[0] if theta_names else None
        setters = _setter_info(params, set_params_args)
        values: dict[str, float] = {}
        kinds: dict[str, str] = {}
        step_sizes: dict[str, float] = {}
        defaults = _default_steps | (default_steps or {})
        for name in names:
            matches = [(kind, spec[name]) for kind, spec in setters if name in spec]
            kinds[name] = matches[0][0] if matches else "other"
            value = set_params_args.get(name)
            if value is None and name not in set_params_args and params is None and matches:
                default = matches[0][1].default
                value = None if default is Parameter.empty else default
            if not isinstance(value, numbers.Real) or isinstance(value, bool):
                raise CAMBValueError(f"No numerical value of {name}: give its value as a keyword argument")
            values[name] = float(value)
            if steps and name in steps:
                step = steps[name]
            elif name in defaults:
                if callable(default_step := defaults[name]):
                    step = default_step(value)
                else:
                    step, relative = default_step
                    if relative:
                        step *= abs(value)
            else:
                raise CAMBValueError(f"No default step for {name}: give one using steps={{'{name}': ...}}")
            if not step > 0:
                raise CAMBValueError(f"The step for {name} must be positive")
            step_sizes[name] = step

        setter_H0 = set_params_args.get("setter_H0")

        def make_params(args: dict) -> CAMBparams:
            return set_params(params.copy() if params is not None else None, **args)

        # base values are passed explicitly, so that base and neighbouring models are set up in the same way
        base_args = set_params_args | values
        base_params = make_params(base_args)
        if theta_name:
            _solve_H0(base_params, theta_name, base_args[theta_name], setter_H0)
            fixed_H0_args = {key: value for key, value in base_args.items() if key not in _theta_names}
            fixed_H0_args["H0"] = base_params.H0

        # messages from set_params were already shown for the base model
        quiet_args = {"verbose": False}
        if base_args.keys() & _get_setter_spec(CAMBparams.set_matter_power).keys():
            quiet_args["silent"] = True

        def neighbour_params(name: str, value: float) -> CAMBparams:
            args = base_args | {name: value} | quiet_args
            if not theta_name:
                return make_params(args)
            pars = make_params(fixed_H0_args | quiet_args | ({} if name == theta_name else {name: value}))
            if kinds[name] == "other":
                _solve_H0(pars, theta_name, args[theta_name], setter_H0)
            return pars

        # for each parameter, the (weight, parameter value) of the neighbouring models; None for the base model
        stencils: dict[str, list[tuple[float, float | None]]] = {}
        for name in names:
            value, step = values[name], step_sizes[name]
            if value - step < _lower_bounds.get(name, -np.inf):
                stencils[name] = [(-1.5 / step, None), (2 / step, value + step), (-0.5 / step, value + 2 * step)]
            else:
                stencils[name] = [(0.5 / step, value + step), (-0.5 / step, value - step)]
        neighbour_pars = {
            name: [None if value is None else neighbour_params(name, value) for _, value in stencil]
            for name, stencil in stencils.items()
        }

        # if any neighbour has tensors (e.g. varying r from zero), all need to calculate them
        if any(pars.WantTensors for pars_list in neighbour_pars.values() for pars in pars_list if pars is not None):
            base_params.WantTensors = True
        self.names = list(names)
        self.values = values
        self.step_sizes = step_sizes
        self.kinds = kinds
        self.base_params = base_params
        self.stencils = stencils
        self.params = neighbour_pars


def get_derivatives(
    names: str | Sequence[str],
    params: CAMBparams | None = None,
    steps: dict[str, float] | None = None,
    **set_params_args,
) -> DerivativeResults:
    r"""
    Calculate results for a model, and derivatives with respect to some of its parameters. E.g.::

      derivs = camb.get_derivatives(["ombh2", "As"], H0=67.5, ombh2=0.022, omch2=0.12, As=2e-9, ns=0.965, lmax=2500)
      dcl = derivs.get_cmb_power_spectra(CMB_unit="muK")["ombh2"]["total"]

    The model is defined by the keyword arguments of :func:`~.camb.set_params`, and derivatives are with respect to
    the values of those arguments (not their logarithms), holding the others fixed. So if thetastar or
    cosmomc_theta is one of the arguments, it is held fixed when other parameters are varied (with H0 solved for
    each neighbouring model).

    Derivatives are calculated by central finite differences (one-sided near the physical boundaries of
    non-negative parameters such as mnu, r, tau and Alens). Parameters of the primordial power spectrum and
    non-linear model re-use the transfer functions. The default steps are intended for default accuracy settings;
    for other choices check the convergence.

    :param names: list of names of arguments of :func:`~.camb.set_params` to take derivatives with respect to
    :param params: optional :class:`~.model.CAMBparams` to use as the starting point for set_params (not modified).
        In this case the values of the named parameters must be in set_params_args.
    :param steps: optional dictionary of finite difference steps (absolute values), for some or all parameters
    :param set_params_args: arguments for :func:`~.camb.set_params` defining the model
    :return: :class:`DerivativeResults` instance
    """
    models = _NeighbourModels(names, params, steps, set_params_args)
    names, kinds, base_params = models.names, models.kinds, models.base_params
    stencils, neighbour_pars = models.stencils, models.params
    reuse = [name for name in names if kinds[name] != "other"]
    # non-linear lensing depends on the primordial spectrum and non-linear model, so then keep the time sources
    time_sources = bool(
        reuse
        and base_params.WantCls
        and base_params.WantScalars
        and base_params.NonLinear in (NonLinear_lens, NonLinear_both)
    )
    if time_sources:
        transfers = get_transfer_functions(base_params, only_time_sources=True)
    else:
        transfers = base = get_results(base_params)

    def from_transfers(pars: CAMBparams | None = None, kind: str = "other") -> CAMBdata:
        data = transfers.copy()
        if kind == "nonlinear":
            data.Params.NonLinearModel = pars.NonLinearModel
        data.power_spectra_from_transfer(pars.InitPower if kind == "power" else None, silent=True)
        data.OnlyTransfers = False  # power spectra are now calculated
        return data

    if time_sources:
        base = from_transfers()

    neighbours = {}
    for name, stencil in stencils.items():
        neighbours[name] = []
        for (weight, _), pars in zip(stencil, neighbour_pars[name]):
            if pars is None:
                data = base
            elif kinds[name] == "other":
                pars.WantTensors = base_params.WantTensors
                data = get_results(pars)
            else:
                data = from_transfers(pars, kinds[name])
            neighbours[name].append((weight, data))
    return DerivativeResults(base, models.values, models.step_sizes, neighbours)
