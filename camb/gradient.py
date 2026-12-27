r"""
Gradients of functions of the CMB power spectra, such as log likelihoods, with respect to input parameters, using
the transposes (adjoints) of the calculation, see :func:`get_gradient`.

The cost of a gradient does not depend much on the number of parameters. Parameters of the primordial power spectrum
use the transposes of the power spectrum, lensing and line of sight calculations; background and reionization
parameters also the adjoint of the perturbation evolution (fortran/evolution_adjoint.f90), with the derivatives of the
background and thermal history from neighbouring models.
"""

import ctypes
from collections.abc import Callable, Sequence

from ._config import config
from .baseconfig import CAMBError, CAMBValueError, camblib, lib_import, np
from .camb import get_background, get_transfer_functions
from .derivatives import _NeighbourModels, _same_neutrino_content
from .model import CAMBparams, NonLinear_both, NonLinear_lens
from .results import CAMBdata

_unlensed_keys = ("unlensed_scalar", "unlensed_total")
_spectra = ("total", *_unlensed_keys, "lensed_scalar", "lens_potential")
# Parameters changing the background or thermal history that are supported (in flat models)
_evolution_names = ("H0", "thetastar", "cosmomc_theta", "ombh2", "omch2", "mnu", "tau", "zrei", "YHe", "nnu", "w", "wa")
# Default steps of the neighbouring models where they differ from those of get_derivatives: only backgrounds and thermal
# histories are differenced, which have no numerical noise at these sizes but visible curvature at larger ones
_gradient_steps = {
    "omch2": (0.0025, True),
    "nnu": (0.0125, False),
    "w": (0.005, False),
    "wa": (0.02, False),
    "mnu": lambda mnu: min(0.01, mnu / 12) if mnu > 0 else 0.01,
}
# Smallest mnu step (eV) of the neighbouring model for the non-linear ratio term: numerical noise in the ratio
# dominates differences over smaller steps
_min_ratio_mnu_step = 0.0015
# Largest slope |dx_e/dz| of the ionization history for which the default steps of tau and zrei are used (the default
# reionization has about 1.1): for sharper transitions they are reduced, so that the transition of the neighbouring
# models moves by a small fraction of its width. Above the second value derivatives are not accurate, and refused
_step_ionization_slope = 1.2
_max_ionization_slope = 12
# Parameters whose effect on the non-linear lensing ratio at a given wavenumber and redshift is negligible
_no_ratio_names = ("tau", "zrei", "YHe")
# Smallest |1 + w| of the base model for derivatives with respect to w and wa: smaller is moved to this value, which
# changes the results by about this fraction of their derivative with respect to w
_min_w_offset = 1e-5
# Number of points of the grid in log(tau) used for the derivatives of the background quantities
_background_grid = 4000


def _int(value):
    return ctypes.byref(ctypes.c_int(int(value)))


def _zeros(*shape) -> np.ndarray:
    return np.zeros(shape, order="F")


def _call(module: str, name: str, *args) -> None:
    """Call a Fortran module subroutine, passing numpy arrays by reference"""
    args = [a.ctypes.data_as(ctypes.c_void_p) if isinstance(a, np.ndarray) else a for a in args]
    # A separate function object, without the argtypes that other callers may have set for the same routine
    camblib[lib_import(module, "", name).__name__](*args)
    config.check_global_error(name)


class _Adjoint:
    """
    The Fortran transposes (fortran/cmb_adjoint.f90) applied to results that kept their time sources. Arrays are in
    the units and layout of the Fortran.
    """

    def __init__(self, results: CAMBdata):
        self.results = results
        sizes = np.zeros(9, dtype=np.int32)
        self._call("cmb_adjoint", "getadjointsizes", sizes)
        self.nk, self.nsrc, self.nt, self.nl, self.nq, self.lmin, self.lmax, self.ncl, self.lmax_lensed = map(
            int, sizes
        )

    def _call(self, module: str, name: str, *args) -> None:
        _call(module, name, ctypes.byref(self.results), *args)

    def source_grids(self) -> tuple[np.ndarray, np.ndarray]:
        """Evolved wavenumbers and times of the time sources"""
        k, tau = np.zeros(self.nk), np.zeros(self.nt)
        self._call("cmb_adjoint", "getscalarsourcegrids", _int(self.nk), _int(self.nt), k, tau)
        return k, tau

    def scalar_cls(self) -> np.ndarray:
        """The internal unlensed C_l[lmin:lmax, TT EE TE PP PT PE]"""
        Cl = _zeros(self.lmax - self.lmin + 1, self.ncl)
        self._call("cmb_adjoint", "getscalarcls", _int(self.lmin), _int(self.lmax), _int(self.ncl), Cl)
        return Cl

    def set_scalar_cls(self, Cl: np.ndarray) -> None:
        Cl = np.asfortranarray(Cl)
        self._call("cmb_adjoint", "setscalarcls", _int(self.lmin), _int(self.lmax), _int(self.ncl), Cl)

    def lensing_adjoint(self, lensed_bar: np.ndarray) -> tuple[np.ndarray, float]:
        """From d/d(lensed C_l[lmin:lmax_lensed, TT EE BB TE]) to d/d(unlensed C_l[lmin:lmax, TT EE TE PP])"""
        lensed_bar = np.asfortranarray(lensed_bar)
        Cl_bar = _zeros(self.lmax - self.lmin + 1, 4)
        scale_bar = ctypes.c_double()
        self._call(
            "lensing",
            "lensclsadjoint",
            _int(self.lmin),
            _int(self.lmax_lensed),
            lensed_bar,
            _int(self.lmax),
            Cl_bar,
            ctypes.byref(scale_bar),
        )
        return Cl_bar, scale_bar.value

    def cl_adjoint(self, Cl_bar: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
        """From d/d(unlensed C_l) to Delta_bar[source, l, q], P_bar[q] and the template shift"""
        Cl_bar = np.asfortranarray(Cl_bar)
        Delta_bar = _zeros(self.nsrc, self.nl, self.nq)
        P_bar = _zeros(self.nq)
        scale_bar = ctypes.c_double()
        self._call(
            "cmb_adjoint",
            "scalarcladjoint",
            _int(self.lmin),
            _int(self.lmax),
            _int(self.ncl),
            Cl_bar,
            _int(self.nsrc),
            _int(self.nl),
            _int(self.nq),
            Delta_bar,
            P_bar,
            ctypes.byref(scale_bar),
        )
        return Delta_bar, P_bar, scale_bar.value

    def source_adjoint(self, Delta_bar: np.ndarray) -> np.ndarray:
        """From Delta_bar to S_bar[evolved k, source, time]"""
        Delta_bar = np.asfortranarray(Delta_bar)
        S_bar = _zeros(self.nk, self.nsrc, self.nt)
        self._call(
            "cmb_adjoint",
            "scalarsourceadjoint",
            _int(self.nsrc),
            _int(self.nl),
            _int(self.nq),
            Delta_bar,
            _int(self.nk),
            _int(self.nt),
            S_bar,
        )
        return S_bar

    def time_sources(self) -> np.ndarray:
        """The saved linear time sources [evolved k, source, time]"""
        S = _zeros(self.nk, self.nsrc, self.nt)
        self._call("cmb_adjoint", "getscalartimesources", S)
        return S

    def nonlinear_sources(self, params: CAMBparams) -> np.ndarray:
        """
        The time sources with the non-linear lensing ratio for the primordial power of params. Call for the parameters
        of the results themselves last, as this leaves the non-linear ratios cached for params.
        """
        S = _zeros(self.nk, self.nsrc, self.nt)
        _call(
            "cmb_adjoint",
            "getnonlineartimesources",
            ctypes.byref(self.results),
            ctypes.byref(params),
            _int(self.nk),
            _int(self.nsrc),
            _int(self.nt),
            S,
        )
        return S

    def matter_transfers(self, params: CAMBparams) -> CAMBdata:
        """The matter transfer functions of the model params, as needed by nonlinear_neighbour_sources"""
        pars = params.copy()
        _call("cmb_adjoint", "setnonlinearneighbourparams", ctypes.byref(self.results), ctypes.byref(pars))
        return get_transfer_functions(pars)

    def nonlinear_neighbour_sources(self, data: CAMBdata) -> np.ndarray:
        """
        The time sources with the non-linear lensing ratio of a neighbouring model, from its matter_transfers, at the
        wavenumbers and redshifts of the times of the results. This needs the same primordial power as the results.
        """
        S = _zeros(self.nk, self.nsrc, self.nt)
        _call(
            "cmb_adjoint",
            "getneighbournonlinearsources",
            ctypes.byref(self.results),
            ctypes.byref(data),
            _int(self.nk),
            _int(self.nsrc),
            _int(self.nt),
            S,
        )
        return S

    def source_angle_contraction(self, S_bar: np.ndarray) -> np.ndarray:
        """Sum of S_bar times the change of the sources at fixed angle, for unit d(tau0) and d(ln D)"""
        S_bar = np.asfortranarray(S_bar)
        X = np.zeros(2)
        self._call("cmb_adjoint", "sourceanglecontraction", _int(self.nk), _int(self.nsrc), _int(self.nt), S_bar, X)
        return X


class _EvolutionAdjoint:
    """
    The adjoint of the perturbation evolution (fortran/evolution_adjoint.f90). The record of the evolution is made by
    calculating the time sources within record(), and is kept until free() is called.
    """

    @staticmethod
    def _call(name: str, *args) -> None:
        _call("scalarevolutionadjoint", name, *args)

    @classmethod
    def record(cls, params: CAMBparams) -> CAMBdata:
        cls._call("setevolutionrecording", _int(1))
        try:
            return get_transfer_functions(params, only_time_sources=True)
        finally:
            cls._call("setevolutionrecording", _int(0))

    @classmethod
    def free(cls) -> None:
        cls._call("freeevolutionrecord")

    def __init__(self, adjoint: _Adjoint):
        self.adjoint = adjoint

    def sizes(self) -> dict[str, int]:
        sizes = np.zeros(4, dtype=np.int32)
        self._call("getevolutionsizes", ctypes.byref(self.adjoint.results), sizes)
        return dict(zip(("background", "batches", "steps", "record_MB"), map(int, sizes)))

    def sweep(
        self,
        S_bar: np.ndarray,
        nbase: int = _background_grid,
        dark_energy: Sequence[tuple[CAMBdata, CAMBdata, bool]] = (),
    ) -> tuple[np.ndarray, np.ndarray]:
        """
        From S_bar = dL/d(time sources) to the cotangents of the background quantities on a time grid, and of the
        evolved wavenumbers, at fixed times and background.

        dark_energy is a list of (model, dark energy model, use background of model) for which the dependence of the
        dark energy perturbation routines is evaluated during the sweep (see fortran/dark_energy_adjoint.f90), giving
        dark_energy_terms
        """
        nb = self.sizes()["background"]
        ngrid = ctypes.c_int()
        self._call("setbackgroundgrid", ctypes.byref(self.adjoint.results), _int(nbase), ctypes.byref(ngrid))
        ngrid = ngrid.value
        self._call("setevolutiondarkenergyresponses")
        for model, dark_energy_model, use_background in dark_energy:
            self._call(
                "addevolutiondarkenergyresponse",
                ctypes.byref(self.adjoint.results),
                ctypes.byref(model),
                ctypes.byref(dark_energy_model),
                _int(use_background),
            )
        S_bar = np.asfortranarray(S_bar)
        B_bar = _zeros(nb, ngrid)
        k_bar = np.zeros(self.adjoint.nk)
        self._call(
            "scalarevolutionsweep",
            ctypes.byref(self.adjoint.results),
            _int(self.adjoint.nk),
            _int(self.adjoint.nsrc),
            _int(self.adjoint.nt),
            S_bar,
            _int(ngrid),
            _int(nb),
            B_bar,
            k_bar,
        )
        self.B_bar = B_bar
        self.dark_energy_terms = np.zeros(len(dark_energy))
        if dark_energy:
            self._call("getevolutiondarkenergyresponses", _int(len(dark_energy)), self.dark_energy_terms)
        # terms of the neighbouring backgrounds, included in their contraction
        self.background_terms = {
            id(model): value
            for (model, _, use_background), value in zip(dark_energy, self.dark_energy_terms)
            if use_background
        }
        return B_bar, k_bar

    def contraction(self, model: CAMBdata) -> float:
        """The terms of the last sweep that depend on the parameters, evaluated for a neighbouring model"""
        nb, ngrid = self.B_bar.shape
        B_bar = np.asfortranarray(self.B_bar)
        value = ctypes.c_double()
        self._call(
            "scalarevolutioncontraction",
            ctypes.byref(self.adjoint.results),
            ctypes.byref(model),
            _int(ngrid),
            _int(nb),
            B_bar,
            ctypes.byref(value),
        )
        return value.value + self.background_terms.get(id(model), 0.0)


def _primordial_power(params: CAMBparams, k: np.ndarray) -> np.ndarray:
    power = np.zeros(len(k))
    _call("cmb_adjoint", "scalarprimordialpower", ctypes.byref(params), _int(len(k)), k, power)
    return power


def _output_factors(adjoint: _Adjoint, lmax: int, CMB_unit, raw_cl: bool) -> tuple[np.ndarray, np.ndarray]:
    # The output spectra are diagonal linear functions of the internal ones: get the factors by converting unit values
    results = adjoint.results
    Cl = adjoint.scalar_cls()
    adjoint.set_scalar_cls(np.ones_like(Cl))
    try:
        cmb = results.get_unlensed_scalar_cls(lmax, CMB_unit=CMB_unit, raw_cl=raw_cl)
        potential = None
        if results.Params.DoLensing:
            potential = results.get_lens_potential_cls(lmax, CMB_unit=CMB_unit, raw_cl=raw_cl)
    finally:
        adjoint.set_scalar_cls(Cl)
    return cmb, potential


def _spectrum_cotangents(
    adjoint: _Adjoint, cotangents: dict[str, np.ndarray], CMB_unit, raw_cl: bool
) -> tuple[np.ndarray, np.ndarray | None]:
    """
    Convert the cotangents of output spectra to those of the internal unlensed C_l[lmin:lmax, ncl] and lensed
    C_l[lmin:lmax_lensed, 4] (None if no lensed spectra are used)
    """
    results = adjoint.results
    lensing = results.Params.DoLensing
    if unknown := set(cotangents) - set(_spectra):
        raise CAMBValueError(f"Gradients of {sorted(unknown)} are not supported: use {', '.join(_spectra)}")
    lmin, lmax = adjoint.lmin, adjoint.lmax
    cmb_factor, potential_factor = _output_factors(adjoint, lmax, CMB_unit, raw_cl)
    lensed_factor = results._scale_cls(np.ones((lmax + 1, 4)), CMB_unit, raw_cl)
    unlensed_bar = _zeros(lmax - lmin + 1, adjoint.ncl)
    lensed_bar = None
    for key, cotangent in cotangents.items():
        cotangent = np.asarray(cotangent, dtype=np.float64)
        ncol = 3 if key == "lens_potential" else 4
        if cotangent.ndim != 2 or cotangent.shape[1] != ncol:
            raise CAMBValueError(f"The cotangent of {key} must have shape (lmax+1, {ncol})")
        if not np.isfinite(cotangent).all():
            raise CAMBValueError(f"The cotangent of {key} must be finite")
        if key in ("lensed_scalar", "lens_potential") and not lensing:
            raise CAMBValueError(f"{key} needs a model with lensing")
        lensed = key == "lensed_scalar" or (key == "total" and lensing)
        # spectra above the computed l are returned as zero, so do not depend on the parameters
        n = min(len(cotangent), (adjoint.lmax_lensed if lensed else lmax) + 1) - lmin
        if n <= 0:
            continue
        cotangent = cotangent[lmin : lmin + n]
        if lensed:
            if lensed_bar is None:
                lensed_bar = _zeros(adjoint.lmax_lensed - lmin + 1, 4)
            lensed_bar[:n] += cotangent * lensed_factor[lmin : lmin + n]
        elif key == "lens_potential":
            # PP, PT, PE are internal columns 3 to 5
            unlensed_bar[:n, 3:6] += cotangent * potential_factor[lmin : lmin + n]
        else:
            # TT, EE, TE (BB is zero) are internal columns 0 to 2
            columns = [0, 1, 3]
            unlensed_bar[:n, :3] += cotangent[:, columns] * cmb_factor[lmin : lmin + n][:, columns]
    return unlensed_bar, lensed_bar


def _nonlinear_ratio_terms(
    adjoint: _Adjoint,
    S_bar: np.ndarray,
    base_params: CAMBparams,
    stencils: dict[str, list[tuple[float, CAMBparams, CAMBdata | None]]],
) -> dict[str, float]:
    """
    The part of dL/dp from the dependence of the non-linear lensing ratio on the primordial power parameters.
    S_bar is dL/dS for the linear sources at fixed ratio.
    """
    scaled = {}
    for stencil in stencils.values():
        for _, params, _ in stencil:
            if params is not base_params and id(params) not in scaled:
                scaled[id(params)] = adjoint.nonlinear_sources(params)
    base = adjoint.nonlinear_sources(base_params)
    # dL/d(scaled source): the scaled sources are ratio*(linear sources)
    bar = np.divide(S_bar * adjoint.time_sources(), base, out=np.zeros_like(base), where=base != 0)
    return {
        name: float(sum(weight * np.sum(bar * scaled.get(id(params), base)) for weight, params, _ in stencil))
        for name, stencil in stencils.items()
    }


def _mnu_ratio_neighbour(
    models: _NeighbourModels, params: CAMBparams | None, set_params_args: dict
) -> tuple[float, CAMBparams] | None:
    """
    For a small mnu step, the (change of mnu, params) of a model for the non-linear ratio term with a larger mnu and the
    same neutrino eigenstates, or None to use the usual neighbouring model.
    """
    if "mnu" not in models.names or models.step_sizes["mnu"] >= _min_ratio_mnu_step:
        return None
    wider = _NeighbourModels(["mnu"], params, {"mnu": _min_ratio_mnu_step}, set_params_args, _gradient_steps)
    for values, pars in zip(wider.model_values[1:], wider.model_params[1:]):
        delta = values["mnu"] - wider.values["mnu"]
        if delta > 0 and _same_neutrino_content(wider.base_params, pars):
            return delta, pars
    return None


def _nonlinear_evolution_terms(
    adjoint: _Adjoint,
    S_bar: np.ndarray,
    models: _NeighbourModels,
    stencils: dict[str, list[tuple[float, CAMBparams, CAMBdata]]],
    names: list[str],
    mnu_neighbour: tuple[float, CAMBparams] | None = None,
) -> dict[str, float]:
    r"""
    The part of dL/dp from the dependence of the non-linear lensing ratio R on the parameters that change the linear
    matter power or background. S_bar is dL/dS for the linear sources at fixed ratio.

    The assembly of the other terms is at fixed angle: wavenumbers k = k'/lambda and distances chi = tau0 - tau =
    lambda chi', with lambda = D(p)/D(base) and D = tau0 - tau_maxvis. So what is needed is the change of
    R(k'/lambda, tau0 - lambda chi'; p). The neighbouring model gives its ratio R1 at the same k and redshift, so
    that, with f(z) = chi(z; p)/chi(z; base),

    dR = (R1 - R) - ln(lambda) dR/dln(k) - chi (lambda/f - 1) dR/dtau.

    R1 - R is taken to one neighbouring model for each parameter (that of mnu_neighbour for mnu, if given).
    """
    base = adjoint.results
    S = adjoint.time_sources()[:, 2, :]
    scaled = adjoint.nonlinear_sources(base.Params)[:, 2, :]
    # only the lensing source is scaled by the ratio
    R = np.divide(scaled, S, out=np.ones_like(S), where=S != 0)
    bar = np.divide(S_bar[:, 2, :] * S, R, out=np.zeros_like(S), where=R != 0)

    k, tau = adjoint.source_grids()
    first = np.searchsorted(tau, base.tau_maxvis, side="right")
    z = base.redshift_at_conformal_time(tau[first:])
    chi = base.tau0 - tau[first:]
    D = base.tau0 - base.tau_maxvis
    dlnk = np.sum(bar[:, first:] * np.gradient(R, np.log(k), axis=0)[:, first:])
    bar_dtau = np.sum(bar[:, first:] * np.gradient(R, tau, axis=1)[:, first:], axis=0)

    terms = {}
    for name in names:
        dln_lambda = 0.0
        dchi = np.zeros_like(chi)
        for weight, _, data in stencils[name]:
            if data is base:
                continue
            ratio = (data.tau0 - data.tau_maxvis) / D
            neighbour_chi = data.tau0 - data.conformal_time(z)
            # chi (lambda/f - 1), which vanishes as chi does
            move = np.where((chi > 1) & (neighbour_chi > 0), ratio * chi**2 / np.maximum(neighbour_chi, 1) - chi, 0)
            dln_lambda += weight * np.log(ratio)
            dchi += weight * move
        terms[name] = float(-dln_lambda * dlnk - np.sum(dchi * bar_dtau))

    changed = {}
    for name in names:
        if name in _no_ratio_names:
            continue
        index, params = next(
            (index, params) for (_, index), params in zip(models.stencils[name], models.params[name]) if index
        )
        delta = models.model_values[index][name] - models.values[name]
        if name == "mnu" and mnu_neighbour:
            delta, params = mnu_neighbour
        changed[name] = delta, adjoint.matter_transfers(params)
    for name, (delta, data) in changed.items():
        neighbour = adjoint.nonlinear_neighbour_sources(data)[:, 2, :]
        ratio_change = np.divide(neighbour - scaled, S, out=np.zeros_like(S), where=S != 0)
        terms[name] += float(np.sum(bar * ratio_change) / delta)
    return terms


def _assemble_gradient(
    adjoint: _Adjoint,
    stencils: dict[str, list[tuple[float, CAMBparams, CAMBdata | None]]],
    P_bar: np.ndarray,
    scale_bar: float,
    q: np.ndarray,
    evolution: tuple[np.ndarray, np.ndarray, Callable[[CAMBdata], float]] | None = None,
) -> dict[str, float]:
    r"""
    Assemble dL/dp from the cotangents of the base model and the neighbouring models.

    :param adjoint: transposes of the base model
    :param stencils: for each parameter, a list of (weight, CAMBparams, CAMBdata) of neighbouring models, so that
        d(x)/dp is the weighted sum of x over them. CAMBdata (background and thermal history) is only needed for
        parameters that change the background or evolution, and is None for the others (and may be None for the base
        model).
    :param P_bar: dL/d(primordial power) at the integration wavenumbers q
    :param scale_bar: dL/d(l shift of the C_l template)
    :param evolution: for parameters that change the background: (S_bar, k_bar, contraction), where S_bar is dL/dS
        for the time sources, k_bar is dL/dk for each evolved wavenumber at fixed times and background, and
        contraction(data) is the sum of (cotangent)*(quantity) over the quantities that the evolution takes from the
        model data at fixed times (background, thermal history, initial conditions), so that its derivative is the
        contribution of these to dL/dp.

    The calculation is at fixed angle (see SourceAngleContraction in fortran/cmb_adjoint.f90).
    """
    base = adjoint.results
    if evolution:
        S_bar, k_bar, contraction = evolution
        contractions: dict[int, float] = {}
        k = adjoint.source_grids()[0]
        X = adjoint.source_angle_contraction(S_bar)
        Z = np.sum(k_bar * k)
        D0 = base.tau0 - base.tau_maxvis
    gradient = {}
    for name, stencil in stencils.items():
        dP = np.zeros_like(P_bar)
        dtau0 = dln_D = dscale = dterms = 0.0
        changes_background = evolution is not None and any(data is not None for _, _, data in stencil)
        for weight, params, data in stencil:
            ratio = 1.0
            if changes_background:
                data = base if data is None else data
                D = data.tau0 - data.tau_maxvis
                ratio = D / D0
                dtau0 += weight * data.tau0
                dln_D += weight * ratio
                dscale += weight * data.lensing_template_l_scale()
                if id(data) not in contractions:
                    contractions[id(data)] = contraction(data)
                dterms += weight * contractions[id(data)]
            dP += weight * _primordial_power(params, q / ratio)
        result = np.sum(P_bar * dP)
        if changes_background:
            result += scale_bar * dscale + dtau0 * X[0] + dln_D * (X[1] - Z) + dterms
        gradient[name] = float(result)
    return gradient


class GradientResults:
    """
    Results of :func:`get_gradient`.

    :ivar gradient: dictionary of dL/dp, indexed by parameter name
    :ivar value: the value of L, if a function was given, otherwise None
    :ivar results: :class:`~.results.CAMBdata` for the base model
    """

    def __init__(self, gradient: dict[str, float], value, results: CAMBdata):
        self.gradient = gradient
        self.value = value
        self.results = results


def get_gradient(
    names: str | Sequence[str],
    cotangents: dict[str, np.ndarray] | Callable,
    params: CAMBparams | None = None,
    steps: dict[str, float] | None = None,
    CMB_unit=None,
    raw_cl: bool = False,
    nonlinear_ratio_derivatives: bool = True,
    **set_params_args,
) -> GradientResults:
    r"""
    Gradient of a scalar function L of the CMB power spectra with respect to input parameters: the vector-Jacobian
    product of the derivatives of the spectra with dL/d(spectra). E.g.::

      def log_like(cls):
          delta = cls["total"][2 : lmax + 1, 0] - data
          value = -0.5 * np.sum(delta**2 / variance)
          dcl = np.zeros_like(cls["total"])
          dcl[2 : lmax + 1, 0] = -delta / variance
          return value, {"total": dcl}


      result = camb.get_gradient(
          ["As", "ns"], log_like, CMB_unit="muK", H0=67.5, ombh2=0.022, omch2=0.12, As=2e-9, ns=0.965, lmax=2500
      )
      result.value, result.gradient["ns"]

    The model and parameters are handled as in :func:`~.derivatives.get_derivatives`. Supported parameters are those
    of the primordial power spectrum (any of the arguments of the set_params method of the InitialPower class), and in
    flat models with fluid or PPF dark energy also H0 (or thetastar or cosmomc_theta), ombh2, omch2, mnu (with massive
    neutrinos in the base model), tau, zrei, YHe, nnu, w and wa. Tensor spectra, source windows and custom sources are
    not supported; anything not supported raises an error. For w or wa with w = -1 and wa = 0, the model is calculated
    with w = -0.99999, so that it has dark energy perturbations.

    With non-linear lensing, about a sixth of the time for six parameters is for the dependence of the non-linear
    correction on the parameters other than the primordial ones. For samplers that only need an approximate gradient, it
    can be neglected with nonlinear_ratio_derivatives=False; see the documentation.

    :param names: list of names of arguments of :func:`~.camb.set_params` to take derivatives with respect to
    :param cotangents: dictionary of dL/d(spectrum), with keys from "total", "unlensed_scalar", "unlensed_total",
        "lensed_scalar", "lens_potential" and arrays with the layout of
        :meth:`~.results.CAMBdata.get_cmb_power_spectra` (first index l from zero; it may be shorter than the computed
        range). Or a function of such a dictionary of spectra that returns (L, dictionary of dL/d(spectrum)).
    :param params: as for :func:`~.derivatives.get_derivatives`
    :param steps: as for :func:`~.derivatives.get_derivatives`, with smaller default values for omch2, nnu and mnu
    :param CMB_unit: units of the spectra, as for :meth:`~.results.CAMBdata.get_cmb_power_spectra`
    :param raw_cl: as for :meth:`~.results.CAMBdata.get_cmb_power_spectra`
    :param nonlinear_ratio_derivatives: with non-linear lensing, include the dependence of the non-linear correction
        on the parameters other than the primordial ones. This calculates the matter transfer functions of one
        neighbouring model for each parameter except tau, zrei and YHe (about half the time of an ordinary
        calculation each). Neglecting it mostly affects derivatives of the lensing potential spectrum, by up to about
        10%.
    :param set_params_args: arguments for :func:`~.camb.set_params` defining the model
    :return: :class:`GradientResults`
    """
    names = [names] if isinstance(names, str) else list(names)
    # a cosmological constant has no dark energy perturbation variables, so use a slightly different w
    if (
        {"w", "wa"} & set(names)
        and (params is None or "w" in set_params_args)
        and abs(1 + set_params_args.get("w", -1)) < _min_w_offset
        and not set_params_args.get("wa", 0)
    ):
        set_params_args = set_params_args | {"w": -1 + _min_w_offset}
    models = _NeighbourModels(names, params, steps, set_params_args, _gradient_steps)
    base_params = models.base_params
    evolution_names = [name for name in models.names if models.kinds[name] != "power"]
    if unsupported := [name for name in evolution_names if name not in _evolution_names]:
        raise CAMBError(
            f"get_gradient does not yet support {', '.join(unsupported)}: only primordial power spectrum parameters "
            f"and {', '.join(_evolution_names)}. Use get_derivatives."
        )
    if base_params.WantTensors or base_params.WantVectors:
        raise CAMBError("get_gradient does not yet support tensor or vector spectra")
    if not (base_params.WantCls and base_params.WantScalars):
        raise CAMBError("get_gradient needs scalar C_l")
    if evolution_names:
        if base_params.omk != 0:
            raise CAMBError("get_gradient only supports flat models for background parameters")
        if not (base_params.Accuracy.AccurateReionization or base_params.Accuracy.AccuratePolarization):
            # the sparse wavenumber sampling then makes the spectra vary with the parameters on scales smaller than
            # the steps of an inference, so their exact derivative is not useful
            raise CAMBError("get_gradient needs AccurateReionization or AccuratePolarization for background parameters")
        for name in evolution_names:
            for pars in models.params[name]:
                if pars is not None and not _same_neutrino_content(base_params, pars):
                    raise CAMBError(
                        f"get_gradient: changing {name} by its step changes the number of massive neutrino species or "
                        "eigenstates on both sides of the base model (mnu derivatives need massive neutrinos, and in "
                        "the normal and inverted hierarchies a mass away from the changes of the approximation): give a "
                        "smaller step with steps, or use get_derivatives."
                    )

    mnu_neighbour = None
    if (
        nonlinear_ratio_derivatives
        and base_params.DoLensing
        and base_params.NonLinear in (NonLinear_lens, NonLinear_both)
    ):
        mnu_neighbour = _mnu_ratio_neighbour(models, params, set_params_args)

    try:
        if evolution_names:
            results = _EvolutionAdjoint.record(base_params)
        else:
            results = get_transfer_functions(base_params, only_time_sources=True)
        if evolution_names:
            slope = _ionization_slope(results)
            if slope > _max_ionization_slope:
                raise CAMBError(
                    f"get_gradient: the ionization history changes too sharply for accurate derivatives (|dx_e/dz| = "
                    f"{slope:.3g}, e.g. reionization delta_redshift below about 0.05). Only primordial power spectrum "
                    "parameters are supported."
                )
            scaled = {
                name: models.step_sizes[name] * _step_ionization_slope / slope
                for name in ("tau", "zrei")
                if name in evolution_names and name not in (steps or {}) and slope > _step_ionization_slope
            }
            if scaled:
                models = _NeighbourModels(names, params, (steps or {}) | scaled, set_params_args, _gradient_steps)
        return _gradient(
            models,
            results,
            evolution_names,
            cotangents,
            CMB_unit,
            raw_cl,
            set_params_args.get("lmax"),
            nonlinear_ratio_derivatives,
            mnu_neighbour,
        )
    finally:
        if evolution_names:
            _EvolutionAdjoint.free()


def _ionization_slope(results: CAMBdata) -> float:
    """The largest slope |dx_e/dz| of the ionization history at z < 100"""
    z = np.linspace(0, 100, 20001)
    x_e = results.get_background_redshift_evolution(z, ["x_e"], format="array")[:, 0]
    return float(np.max(np.abs(np.diff(x_e))) / (z[1] - z[0]))


def _gradient(
    models: _NeighbourModels,
    results: CAMBdata,
    evolution_names: list[str],
    cotangents: dict[str, np.ndarray] | Callable,
    CMB_unit,
    raw_cl: bool,
    lmax: int | None,
    nonlinear_ratio_derivatives: bool,
    mnu_neighbour: tuple[float, CAMBparams] | None,
) -> GradientResults:
    """get_gradient for the transfer functions results of the base model"""
    base_params = models.base_params
    results.power_spectra_from_transfer(silent=True)
    results.OnlyTransfers = False
    adjoint = _Adjoint(results)

    value = None
    if callable(cotangents):
        available = _spectra if results.Params.DoLensing else ("total", *_unlensed_keys)
        value, cotangents = cotangents(
            results.get_cmb_power_spectra(lmax=lmax, spectra=available, CMB_unit=CMB_unit, raw_cl=raw_cl)
        )

    unlensed_bar, lensed_bar = _spectrum_cotangents(adjoint, cotangents, CMB_unit, raw_cl)
    scale_bar = 0.0
    if lensed_bar is not None:
        Cl_bar, scale_bar = adjoint.lensing_adjoint(lensed_bar)
        unlensed_bar[:, :4] += Cl_bar
    Delta_bar, P_bar, cl_scale_bar = adjoint.cl_adjoint(unlensed_bar)
    result_params = results.Params
    stencils = {
        name: [
            (weight, result_params if pars is None else pars, None)
            for (weight, _), pars in zip(models.stencils[name], models.params[name])
        ]
        for name in models.names
    }
    q = np.ascontiguousarray(results.get_cmb_transfer_data().q)
    nonlinear = base_params.DoLensing and base_params.NonLinear in (NonLinear_lens, NonLinear_both)
    S_bar = adjoint.source_adjoint(Delta_bar) if evolution_names or nonlinear else None
    ratio_terms = {}
    if nonlinear:
        power_stencils = {name: stencils[name] for name in models.names if name not in evolution_names}
        if power_stencils:
            ratio_terms = _nonlinear_ratio_terms(adjoint, S_bar, result_params, power_stencils)

    evolution = None
    if evolution_names:
        # (only after the above, as background calculations change the module state of the Fortran)
        for name in evolution_names:
            stencils[name] = [
                (weight, results.Params if pars is None else pars, results if pars is None else get_background(pars))
                for (weight, _), pars in zip(models.stencils[name], models.params[name])
            ]
        evolution_adjoint = _EvolutionAdjoint(adjoint)
        neighbours = {
            id(data): data for name in evolution_names for _, _, data in stencils[name] if data is not results
        }
        dark_energy = [(data, results, True) for data in neighbours.values()]
        # the explicit dependence of the dark energy routines on w and wa, at the base background
        explicit = [name for name in evolution_names if name in ("w", "wa")]
        base_w = results.Params.DarkEnergy.w if explicit else 0
        step = 1e-3 * min(max(abs(1 + base_w), 1e-5), 1e-3)
        for name in explicit:
            for sign in (1, -1):
                pars = results.Params.copy()
                setattr(pars.DarkEnergy, name, getattr(pars.DarkEnergy, name) + sign * step)
                dark_energy.append((results, get_background(pars), False))
        k_bar = evolution_adjoint.sweep(S_bar, dark_energy=dark_energy)[1]
        evolution = S_bar, k_bar, evolution_adjoint.contraction

    gradient = _assemble_gradient(adjoint, stencils, P_bar, scale_bar + cl_scale_bar, q, evolution)
    if evolution_names:
        for i, name in enumerate(explicit):
            plus, minus = evolution_adjoint.dark_energy_terms[len(neighbours) + 2 * i :][:2]
            gradient[name] += float(plus - minus) / (2 * step)
    if nonlinear and evolution_names and nonlinear_ratio_derivatives:
        # (at the end, as these calculations change the module state of the Fortran)
        ratio_terms |= _nonlinear_evolution_terms(adjoint, S_bar, models, stencils, evolution_names, mnu_neighbour)
    for name, term in ratio_terms.items():
        gradient[name] += term
    return GradientResults(gradient, value, results)
