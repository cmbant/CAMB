import ctypes
import logging
import numbers
import os
from ctypes import POINTER, byref, c_bool, c_double
from inspect import Parameter, signature

from . import constants, model, recombination
from ._config import config
from .baseconfig import CAMBError as CAMBError
from .baseconfig import CAMBUnknownArgumentError, CAMBValueError, camblib, filepath_to_fortran, np
from .initialpower import InitialPowerLaw
from .model import CAMBparams
from .results import CAMBdata
from .results import ClTransferData as ClTransferData
from .results import MatterTransferData as MatterTransferData

logger = logging.getLogger(__name__)

_debug_params = False
_setter_spec_cache: dict[object, dict[str, Parameter]] = {}


def _get_setter_spec(setter) -> dict[str, Parameter]:
    func = getattr(setter, "__func__", setter)
    try:
        return _setter_spec_cache[func]
    except KeyError:
        spec = {
            name: parameter
            for name, parameter in signature(func).parameters.items()
            if parameter.kind in (Parameter.POSITIONAL_OR_KEYWORD, Parameter.KEYWORD_ONLY)
            and name not in {"self", "cls"}
        }
        _setter_spec_cache[func] = spec
        return spec


def set_feedback_level(level=1):
    """
    Set the feedback level for internal CAMB calls

    :param level:  zero for nothing, >1 for more
    """
    config.FeedbackLevel = level


def get_results(params):
    """
    Calculate results for specified parameters and return :class:`~.results.CAMBdata` instance for getting results.

    :param params: :class:`.model.CAMBparams` instance
    :return: :class:`~.results.CAMBdata` instance
    """
    if isinstance(params, dict):
        params = set_params(**params)
    res = CAMBdata()
    if _debug_params:
        print(params)
    res.calc_power_spectra(params)
    return res


def get_bispectrum(params, bispectrum_params=None, output_root=""):
    """
    Calculate primordial and/or CMB lensing bispectrum outputs, see :func:`.bispectrum.get_bispectrum`.

    :param params: :class:`.model.CAMBparams` instance
    :param bispectrum_params: optional :class:`.bispectrum.BispectrumParams` instance or dict
    :param output_root: filename prefix for file outputs, or None to only return slices
    :return: :class:`.bispectrum.BispectrumResult`
    """
    if isinstance(params, dict):
        params = set_params(**params)
    from .bispectrum import get_bispectrum as _get_bispectrum

    return _get_bispectrum(params, bispectrum_params, output_root=output_root, _debug_params=_debug_params)


def get_transfer_functions(params, only_time_sources=False):
    """
    Calculate transfer functions for specified parameters and return :class:`~.results.CAMBdata` instance for
    getting results and subsequently calculating power spectra.

    :param params: :class:`.model.CAMBparams` instance
    :param only_time_sources: does not calculate the CMB l,k transfer functions and does not apply any non-linear
                              correction scaling. Results with only_time_sources=True can therefore be used with
                              different initial power spectra to get consistent non-linear lensed spectra.
    :return: :class:`~.results.CAMBdata` instance
    """

    res = CAMBdata()
    res.calc_transfers(params, only_transfers=True, only_time_sources=only_time_sources)
    return res


def get_background(params, no_thermo=False):
    """
    Calculate background cosmology for specified parameters and return :class:`~.results.CAMBdata`, ready to get derived
    parameters and use background functions like :func:`~results.CAMBdata.angular_diameter_distance`.

    :param params: :class:`.model.CAMBparams` instance
    :param no_thermo: set True if thermal and ionization history not required.
    :return: :class:`~.results.CAMBdata` instance
    """

    res = CAMBdata()
    if no_thermo:
        res.calc_background_no_thermo(params)
    else:
        res.calc_background(params)
    return res


def get_age(params):
    """
    Get age of universe for given set of parameters

    :param params:  :class:`.model.CAMBparams` instance
    :return: age of universe in Julian gigayears
    """
    return CAMB_GetAge(byref(params))


def get_zre_from_tau(params, tau):
    """
    Get reionization redshift given optical depth tau

    :param params: :class:`.model.CAMBparams` instance
    :param tau: optical depth
    :return: reionization redshift (or negative number if error)
    """
    return params.Reion.get_zre(params, tau)


def set_params(cp=None, verbose=False, **params):
    """

    Set all CAMB parameters at once, including parameters which are part of the
    CAMBparams structure, as well as global parameters.

    E.g.::

      cp = camb.set_params(
          ns=1,
          H0=67,
          ombh2=0.022,
          omch2=0.1,
          w=-0.95,
          Alens=1.2,
          lmax=2000,
          WantTransfer=True,
          dark_energy_model="DarkEnergyPPF",
      )

    This is equivalent to::

      cp = model.CAMBparams()
      cp.DarkEnergy = DarkEnergyPPF()
      cp.DarkEnergy.set_params(w=-0.95)
      cp.set_cosmology(H0=67, omch2=0.1, ombh2=0.022, Alens=1.2)
      cp.set_for_lmax(lmax=2000)
      cp.InitPower.set_params(ns=1)
      cp.WantTransfer = True

    The wrapped functions are (in this order):

    * :meth:`.model.CAMBparams.set_accuracy`
    * :meth:`.model.CAMBparams.set_classes`
    * :meth:`.recombination.Recfast.set_params` (or equivalent if a different recombination class used)
    * :meth:`.dark_energy.DarkEnergyEqnOfState.set_params` (or equivalent if a different dark energy model class used)
    * :meth:`.reionization.TanhReionization.set_extra_params` (or equivalent if a different reionization class used)
    * :meth:`.model.CAMBparams.set_cosmology`
    * :meth:`.model.CAMBparams.set_matter_power`
    * :meth:`.model.CAMBparams.set_for_lmax`
    * :meth:`.initialpower.InitialPowerLaw.set_params`  (or equivalent if a different initial power model class used)
    * :meth:`.nonlinear.Halofit.set_params` (or equivalent if a different non-linear model class used)

    Give ``lmax`` if you want accurate CMB or lensing power spectra: :meth:`.model.CAMBparams.set_for_lmax` is only
    called if it is set. Otherwise the :math:`\\ell` and :math:`k` ranges are left as they were in ``cp``, or for a new
    CAMBparams at low-accuracy defaults. Setting ``max_l`` directly does not change the :math:`k` range (``max_eta_k``).

    :param params: the values of the parameters
    :param cp: use this CAMBparams instead of creating a new one
    :param verbose: print out the equivalent set of commands
    :return: :class:`.model.CAMBparams` instance

    """

    if "ALens" in params:
        raise ValueError("Use Alens not ALens")

    if cp is None:
        cp = model.CAMBparams()
    else:
        assert isinstance(cp, model.CAMBparams), "cp should be an instance of CAMBparams"

    used_params = set()

    def do_set(setter):
        kwargs = {kk: params[kk] for kk in _get_setter_spec(setter) if kk in params}
        used_params.update(kwargs)
        if kwargs:
            if verbose:
                logger.warning(f"Calling {setter.__name__}(**{kwargs})")
            setter(**kwargs)

    # Note order is important: must call DarkEnergy.set_params before set_cosmology if setting theta rather than H0
    # set_classes allows redefinition of the classes used, so must be called before setting class parameters
    do_set(cp.set_accuracy)
    do_set(cp.set_classes)
    do_set(cp.Recomb.set_params)
    do_set(cp.DarkEnergy.set_params)
    do_set(cp.Reion.set_extra_params)
    do_set(cp.set_cosmology)
    do_set(cp.set_matter_power)
    if "DoLensing" in params:
        # set_for_lmax depends on whether lensing is wanted
        cp.DoLensing = params["DoLensing"]
        used_params.add("DoLensing")
    if "lmax" in params:
        do_set(cp.set_for_lmax)
    # (nonlinear is also an argument of set_matter_power, so can be used without lmax)
    elif needs_lmax := params.keys() & _get_setter_spec(cp.set_for_lmax).keys() - {"nonlinear"}:
        raise CAMBValueError(f"lmax must also be set when using {', '.join(sorted(needs_lmax))}")
    do_set(cp.InitPower.set_params)
    do_set(cp.NonLinearModel.set_params)

    if unused_params := set(params) - used_params:
        if "share_delta_neff" in unused_params:
            logger.warning(
                "share_delta_neff is deprecated in python interface, "
                "use delta_neff is only for backward compatibility with .ini files"
            )

        for k in unused_params:
            obj = cp
            if "." in k:
                parts = k.split(".")
                for p in parts[:-1]:
                    if not hasattr(obj, p):
                        raise CAMBUnknownArgumentError(f"Unrecognized parameter: {k}")
                    obj = getattr(obj, p)
                par = parts[-1]
            else:
                par = k
            if hasattr(obj, par):
                setattr(obj, par, params[k])
            else:
                raise CAMBUnknownArgumentError(f"Unrecognized parameter: {k}")

    if "WantTensors" not in params and cp.InitPower.has_tensors():
        cp.WantTensors = True
    return cp


def get_valid_numerical_params(transfer_only=False, **class_names):
    """
    Get numerical parameter names that are valid input to :func:`set_params`

    :param transfer_only: if True, exclude parameters that affect only initial power spectrum or non-linear model
    :param class_names: class name parameters that will be used by :meth:`.model.CAMBparams.set_classes`
    :return: set of valid input parameter names for :func:`set_params`
    """
    cp = CAMBparams()
    cp.set_classes(**class_names)
    params = set()

    def extract_params(set_func):
        pars = _get_setter_spec(set_func)
        for arg, parameter in pars.items():
            v = parameter.default
            if (
                v is Parameter.empty or isinstance(v, numbers.Number) and not isinstance(v, bool) or v is None
            ) and "version" not in arg:
                params.add(arg)

    extract_params(cp.DarkEnergy.set_params)
    extract_params(cp.Reion.set_extra_params)
    extract_params(cp.set_cosmology)
    if not transfer_only:
        extract_params(cp.InitPower.set_params)
        extract_params(cp.NonLinearModel.set_params)
    # noinspection PyProtectedMember
    for f, tp, *_ in cp._fields_:
        if not f.startswith("_") and tp == ctypes.c_double:
            params.add(f)
    return params - {
        "max_eta_k_tensor",
        "max_eta_k",
        "neutrino_hierarchy",
        "standard_neutrino_neff",
        "setter_H0",
        "pivot_scalar",
        "pivot_tensor",
        "num_massive_neutrinos",
        "num_nu_massless",
        "bbn_predictor",
    }


def set_params_cosmomc(
    p,
    num_massive_neutrinos=1,
    neutrino_hierarchy="degenerate",
    halofit_version="mead",
    dark_energy_model="ppf",
    lmax=2500,
    lens_potential_accuracy=1,
    inpars=None,
):
    """
    Get CAMBparams for a dictionary of CosmoMC-named parameters, assuming Planck 2018 defaults.

    :param p: dictionary of cosmomc parameters (e.g. from getdist.types.BestFit's getParamDict() function)
    :param num_massive_neutrinos: usually 1 if fixed mnu=0.06 eV, three if mnu varying
    :param neutrino_hierarchy: hierarchy
    :param halofit_version: name of the specific Halofit model to use for non-linear modelling
    :param dark_energy_model: ppf or fluid dark energy model
    :param lmax: lmax for accuracy settings
    :param lens_potential_accuracy: lensing accuracy parameter; defaults to the historical CosmoMC value of 1.
                                    Set to None for the automatic high-accuracy default from
                                    :meth:`.model.CAMBparams.set_for_lmax`
    :param inpars: optional input CAMBParams to set
    :return:
    """
    pars = inpars or model.CAMBparams()
    if p.get("alpha1", 0) or p.get("Aphiphi", 1) != 1:
        raise ValueError("Parameter not currently supported by set_params_cosmomc")

    pars.Recomb.set_params(recfast_approx_model=recombination.recfast_planck)
    pars.set_dark_energy(w=p.get("w", -1), wa=p.get("wa", 0), dark_energy_model=dark_energy_model)
    pars.Reion.set_extra_params(deltazrei=p.get("deltazrei", None))
    pars.set_cosmology(
        H0=p["H0"],
        ombh2=p["omegabh2"],
        omch2=p["omegach2"],
        mnu=p.get("mnu", 0.06),
        omk=p.get("omegak", 0),
        tau=p["tau"],
        nnu=p.get("nnu", constants.default_nnu),
        Alens=p.get("Alens", 1.0),
        YHe=p.get("yheused", None),
        meffsterile=p.get("meffsterile", 0),
        num_massive_neutrinos=num_massive_neutrinos,
        neutrino_hierarchy=neutrino_hierarchy,
    )
    pars.InitPower.set_params(
        ns=p["ns"], r=p.get("r", 0), As=p["A"] * 1e-9, nrun=p.get("nrun", 0), nrunrun=p.get("nrunrun", 0)
    )
    pars.set_for_lmax(lmax, lens_potential_accuracy=lens_potential_accuracy)
    pars.NonLinearModel.set_params(halofit_version=halofit_version)
    pars.WantTensors = pars.InitPower.has_tensors()
    return pars


def validate_ini_file(filename):
    # Check if fortran .ini file parameters are valid; catch error stop in separate process
    import subprocess
    import sys

    try:
        err = ""
        command = [
            sys.executable,
            os.path.join(os.path.dirname(__file__), "_command_line.py"),
            filename,
            "--validate",
        ]
        subprocess.run(command, capture_output=True, text=True, check=True)
    except subprocess.CalledProcessError as error:
        err = "\n".join(filter(None, [error.stdout, error.stderr])).replace("ERROR STOP", "").strip()
        # there may be no output, e.g. from a segmentation fault (negative return code)
        err = err or f"Reading .ini file failed with return code {error.returncode}"
    if err:
        raise CAMBValueError(err + f" ({filename})")
    return True


def write_ini(params: CAMBparams, ini_filename, validate=True):
    return params.write_ini(ini_filename, validate=validate)


def run_ini(ini_filename, no_validate=False):
    """
    Run the command line camb from a .ini file (producing text files as with the command line program).
    This does the same as the command line program, except global config parameters are not read and set (which does not
    change results in almost all cases).

    :param ini_filename: .ini file to use
    :param no_validate: do not pre-validate the ini file (faster, but may crash kernel if error)
    """
    if not os.path.exists(ini_filename):
        raise CAMBValueError(f"File not found: {ini_filename}")
    if not no_validate:
        validate_ini_file(ini_filename)
    run_inifile = camblib.__camb_MOD_camb_runinifile
    run_inifile.argtypes = [ctypes.c_char_p, POINTER(ctypes.c_long)]
    run_inifile.restype = c_bool
    s, path_len = filepath_to_fortran(ini_filename)
    if not run_inifile(s, path_len):
        config.check_global_error("run_ini")


def read_ini(ini_filename, no_validate=False):
    """
    Get a :class:`.model.CAMBparams` instance using parameter specified in a .ini parameter file.

    This also sets global settings used by later calculations, for example ``camb.config.lensing_method`` (to the default
    if it is not in the file).

    :param ini_filename: path of the .ini file to read, or a full URL to download from
    :param no_validate: do not pre-validate the ini file (faster, but may crash kernel if error)
    :return: :class:`.model.CAMBparams` instance
    """
    if ini_filename.startswith("http"):
        import tempfile

        try:
            import requests
        except ImportError:
            raise ImportError("install 'requests' package, required for reading ini files from URLs")

        data = requests.get(ini_filename, timeout=60)
        data.raise_for_status()
        with tempfile.NamedTemporaryFile(suffix=".ini", delete=False) as f:
            ini_filename = f.name
        with open(ini_filename, "wb") as file:
            file.write(data.content)
    else:
        data = None
    if not os.path.exists(ini_filename):
        raise CAMBValueError(f"File not found: {ini_filename}")
    try:
        if not no_validate:
            validate_ini_file(ini_filename)
        cp = model.CAMBparams()
        read_inifile = camblib.__camb_MOD_camb_readparamfile
        read_inifile.argtypes = [POINTER(CAMBparams), ctypes.c_char_p, POINTER(ctypes.c_long)]
        read_inifile.restype = ctypes.c_bool
        s, path_len = filepath_to_fortran(ini_filename)
        if not read_inifile(cp, s, path_len):
            config.check_global_error("read_ini")
    finally:
        # note a requests.Response is falsy for error status codes, so test against None
        if data is not None:
            os.unlink(ini_filename)
    return cp


def get_matter_power_interpolator(
    params,
    zmin=0.0,
    zmax=10.0,
    nz_step=100,
    zs=None,
    kmax=10.0,
    nonlinear=True,
    var1=None,
    var2=None,
    hubble_units=True,
    k_hunit=True,
    return_z_k=False,
    k_per_logint=None,
    log_interp=True,
    extrap_kmax=None,
):
    r"""
    Return a 2D spline interpolation object to evaluate matter power spectrum as function of z and k/h, e.g.

    .. code-block:: python

       from camb import get_matter_power_interpolator

       PK = get_matter_power_interpolator(params)
       print("Power spectrum at z=0.5, k/h=0.1/Mpc is %s (Mpc/h)^3 " % (PK.P(0.5, 0.1)))

    For a description of outputs for different var1, var2 see :ref:`transfer-variables`.

    .. note::

       For arbitrary ``var1``/``var2``, the nonlinear option applies the same
       default matter-spectrum correction to the requested linear spectrum;
       it does not provide a separately calibrated nonlinear model for each
       pair of transfer variables.

    This function recalculates results from scratch with the given parameters, calculating only the matter transfer
    functions (not the CMB).
    If you already have a :class:`~.results.CAMBdata` result object, you should instead
    use :meth:`~.results.CAMBdata.get_matter_power_interpolator`
    (call :meth:`.model.CAMBparams.set_matter_power` as needed to set up the required ranges for the matter power
    before calling get_results).

    :param params: :class:`.model.CAMBparams` instance
    :param zmin: minimum z (use 0 or smaller than you want for good interpolation)
    :param zmax: maximum z (use larger than you want for good interpolation)
    :param nz_step: number of log steps to sample in z (default 100; max allowed 256)
    :param zs: instead of zmin, zmax, and nz_step, can specify an explicit array of z values to spline from
    :param kmax: maximum k in :math:`{\rm Mpc}^{-1}` (with ``nonlinear=True`` the power is calculated to at least 1)
    :param nonlinear: include non-linear correction from halo model
    :param var1: variable i (index, or name of variable; default delta_tot)
    :param var2: variable j (index, or name of variable; default delta_tot)
    :param hubble_units: if true, output power spectrum in :math:`({\rm Mpc}/h)^{3}` units,
                         otherwise :math:`{\rm Mpc}^{3}`
    :param k_hunit: if true, matter power is a function of k/h, if false, just k (both :math:`{\rm Mpc}^{-1}` units)
    :param return_z_k: if true, return interpolator, z, k where z, k are the grid used
    :param k_per_logint: specific uniform sampling over log k (if not set, uses optimized irregular sampling, or 30 if
                         the initial power spectrum is not a power law, so that primordial features are sampled)
    :param log_interp: if true, interpolate log of power spectrum (unless any values are negative in which case ignored)
    :param extrap_kmax: if set, use power law extrapolation beyond kmax to extrap_kmax (useful for tails of integrals)
    :return: An object PK based on :class:`~scipy:scipy.interpolate.RectBivariateSpline`, that can be called
             with PK.P(z,kh) or PK(z,log(kh)) to get log matter power values.
             If return_z_k=True, instead return interpolator, z, k where z, k are the grid used.
    """

    pars = params.copy()

    if zs is None:
        zs = zmin + np.exp(np.log(zmax - zmin + 1) * np.linspace(0, 1, nz_step)) - 1
    # the non-linear correction needs the power to smaller scales than a small kmax (without a CMB calculation
    # to provide them)
    kmax_calc = max(kmax, 1.0) if nonlinear else kmax
    if k_per_logint is None and not isinstance(pars.InitPower, InitialPowerLaw):
        # the optimized sampling has only a few points per log k on large scales (where transfer functions are smooth)
        k_per_logint = 30
    pars.set_matter_power(
        redshifts=zs,
        kmax=kmax_calc,
        k_per_logint=k_per_logint,
        accurate_massive_neutrino_transfers=pars.Transfer.accurate_massive_neutrinos,
        silent=True,
    )
    pars.NonLinear = model.NonLinear_none
    # only the matter transfer functions are needed: calculating the CMB as well would take most of the time
    pars.WantCls = False
    results = get_results(pars)

    return results.get_matter_power_interpolator(
        nonlinear=nonlinear,
        var1=var1,
        var2=var2,
        hubble_units=hubble_units,
        k_hunit=k_hunit,
        return_z_k=return_z_k,
        log_interp=log_interp,
        extrap_kmax=extrap_kmax,
    )


def free_global_memory():
    """
    Clean up all globally allocated Fortran memory.

    This function calls various Fortran cleanup routines to deallocate
    global allocatable arrays, particularly useful for memory leak testing.
    """
    camblib.__camb_MOD_camb_freeglobalmemory()


CAMB_GetAge = camblib.__camb_MOD_camb_getage
CAMB_GetAge.restype = c_double
CAMB_GetAge.argtypes = [POINTER(model.CAMBparams)]
