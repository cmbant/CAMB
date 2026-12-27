import ctypes
from ctypes import POINTER, byref, c_bool, c_char, c_double, c_int
from pathlib import Path

from ._config import config
from .baseconfig import (
    CAMB_Structure,
    CAMBParamRangeError,
    CAMBValueError,
    camblib,
    filepath_to_fortran,
    np,
    numpy_1d,
)
from .model import CAMBparams
from .results import CAMBdata

ini_max_string_len = 1024
max_bispectrum_deltas = 5
max_bispectra = 4


class BispectrumParams(CAMB_Structure):
    """
    Settings for calculating primordial and CMB lensing bispectra.

    The default settings calculate the CMB lensing bispectrum using temperature and polarization fields. For
    primordial bispectra set ``do_primordial_bispectrum=True`` for the local shape, ``do_equilateral_bispectrum=True``
    or ``do_orthogonal_bispectrum=True`` (with ``do_lensing_bispectrum=False`` if lensing is not wanted). They are
    normalized to ``f_NL=1``, and are the same for three equal wavenumbers. The lensing bispectrum is assumed to be zero
    when the smallest multipole is larger than 300, and the correlation of E with the lensing potential is neglected
    above 40.

    Set :attr:`Slice_Base_L` and :attr:`deltas` to get slices with fixed ``L1=Slice_Base_L`` (the smallest of the three
    multipoles) and given values of ``L3-L2``. Full bispectra can be too large to return to Python, so are only written
    to a file, if :attr:`full_output_file` is set. This has every multipole up to 60, then steps of 5 up to 100 and 10
    above, so that it can be interpolated accurately (with every ``L3`` around the cut in the lensing bispectrum at
    300). Lensing bispectra should be interpolated separately on each side of 40 (with polarization) and 300, where they
    are not continuous. Every ``L2`` is included unless :attr:`SparseFullOutput` is set, which gives much smaller files.

    For large ``lmax`` memory use increases with the number of OpenMP threads, by up to about 90MB per thread for
    each type of bispectrum with ``lmax=4000``.

    Set ``DoFisher=True`` to also calculate Fisher matrices for the amplitudes of the bispectra.
    """

    _fields_ = (
        ("do_lensing_bispectrum", c_bool, "Calculate the CMB lensing bispectrum"),
        ("do_primordial_bispectrum", c_bool, "Calculate the local primordial bispectrum, normalized to f_NL=1"),
        ("do_equilateral_bispectrum", c_bool, "Calculate the equilateral primordial bispectrum, normalized to f_NL=1"),
        ("do_orthogonal_bispectrum", c_bool, "Calculate the orthogonal primordial bispectrum, normalized to f_NL=1"),
        ("nfields", c_int, "1 for T only, 2 for T and E"),
        ("Slice_Base_L", c_int, "Base L for slice output; zero disables slice output"),
        ("ndelta", c_int, "Number of L3-L2 offsets for slice output"),
        (
            "deltas",
            c_int * max_bispectrum_deltas,
            {"size": "ndelta"},
            "L3-L2 offsets for slice output (no more than Slice_Base_L)",
        ),
        ("do_parity_odd", c_bool, "Calculate parity-odd lensing slices"),
        ("DoFisher", c_bool, "Calculate Fisher matrix outputs"),
        ("export_alpha_beta", c_bool, "Export primordial radial functions alpha, beta (and gamma, delta if used)"),
        ("FisherNoise", c_double, "Temperature white noise power in micro-Kelvin^2 steradians"),
        ("FisherNoisePol", c_double, "Polarization white noise power in micro-Kelvin^2 steradians"),
        ("FisherNoiseFwhmArcmin", c_double, "Gaussian beam FWHM in arcmin for Fisher noise"),
        ("_FullOutputFile", c_char * ini_max_string_len, "Base filename for full reduced-bispectrum output"),
        (
            "SparseFullOutput",
            c_bool,
            "Only write full bispectra for sampled L2 (L1, and L3 for L1 > 60, are always sampled)",
        ),
        ("_write_slices", c_bool),
    )

    def __init__(self, **kwargs):
        super().__init__()
        self.do_lensing_bispectrum = True
        self.do_primordial_bispectrum = False
        self.do_equilateral_bispectrum = False
        self.do_orthogonal_bispectrum = False
        self.nfields = 2
        self.Slice_Base_L = 0
        self.deltas = []
        self.do_parity_odd = False
        self.DoFisher = False
        self.export_alpha_beta = False
        self.FisherNoise = 0
        self.FisherNoisePol = 0
        self.FisherNoiseFwhmArcmin = 7
        self.full_output_file = ""
        self.SparseFullOutput = False
        self._write_slices = True
        for name, value in kwargs.items():
            if name in {"full_output_file", "FullOutputFile"}:
                self.full_output_file = value
            elif name == "deltas":
                self.deltas = value
            elif name in self.get_valid_field_names():
                setattr(self, name, value)
            else:
                raise CAMBValueError(f"Unknown BispectrumParams argument: {name}")

    @property
    def full_output_file(self) -> str:
        return bytes(self._FullOutputFile).split(b"\0", 1)[0].decode("utf-8").strip()

    @full_output_file.setter
    def full_output_file(self, value) -> None:
        encoded = str(value or "").encode("utf-8")
        if len(encoded) > ini_max_string_len:
            raise CAMBParamRangeError(f"full_output_file must be at most {ini_max_string_len} bytes")
        self._FullOutputFile = encoded + b" " * (ini_max_string_len - len(encoded))

    FullOutputFile = full_output_file

    def validate(self) -> None:
        if self.nfields not in (1, 2):
            raise CAMBValueError("BispectrumParams.nfields must be 1 for T only or 2 for T and E")
        if not self.bispectrum_names():
            raise CAMBValueError("At least one bispectrum type must be enabled")
        if self.ndelta > max_bispectrum_deltas:
            raise CAMBParamRangeError(f"At most {max_bispectrum_deltas} bispectrum deltas are supported")
        if self.Slice_Base_L < 0 or self.Slice_Base_L == 1:
            raise CAMBValueError("Slice_Base_L must be at least 2, or zero for no slice output")
        if self.Slice_Base_L > 0 and self.ndelta == 0:
            raise CAMBValueError("Slice_Base_L requires at least one delta")
        if any(delta < 0 for delta in self.deltas):
            raise CAMBValueError("BispectrumParams.deltas are L3-L2 for L3 >= L2, so cannot be negative")
        if (
            self.Slice_Base_L > 0
            and not self.do_parity_odd
            and any((self.Slice_Base_L + delta) % 2 for delta in self.deltas)
        ):
            raise CAMBValueError("Even-parity slice output requires Slice_Base_L + delta to be even")
        if self.do_parity_odd and (not self.do_lensing_bispectrum or self.nfields == 1):
            raise CAMBValueError("do_parity_odd requires lensing bispectrum with polarization")
        if not all(0 <= x < np.inf for x in (self.FisherNoise, self.FisherNoisePol, self.FisherNoiseFwhmArcmin)):
            raise CAMBValueError("Fisher noise and beam width must be finite and not negative")

    def bispectrum_names(self) -> list[str]:
        names = []
        if self.do_primordial_bispectrum:
            names.append("fnl")
        if self.do_equilateral_bispectrum:
            names.append("fnl_equil")
        if self.do_orthogonal_bispectrum:
            names.append("fnl_ortho")
        if self.do_lensing_bispectrum:
            names.append("lensing")
        return names

    def expected_output_files(self, output_root="") -> list[Path]:
        """
        Return the normal slice/full-output filenames requested by these settings.

        :param output_root: as for :func:`get_bispectrum`, so if None no slice files are included
        """
        root = str(output_root or "")
        files = []
        if self.Slice_Base_L > 0 and output_root is not None:
            for name in self.bispectrum_names():
                for delta in self.deltas:
                    if name != "lensing" and (self.Slice_Base_L + delta) % 2:
                        continue
                    files.append(Path(f"{root}bispectrum_{name}_base_{self.Slice_Base_L}_delta_{delta}.dat"))
        if self.full_output_file:
            for name in self.bispectrum_names():
                files.append(Path(f"{root}{self.full_output_file}_{name}.dat"))
        return files


class BispectrumResult(CAMB_Structure):
    r"""
    Results returned by :func:`get_bispectrum`.

    :ivar lmax: largest multipole used
    :ivar slices: dictionary of slices requested by :attr:`BispectrumParams.Slice_Base_L`, with a key for each type of
        bispectrum ("fnl", "fnl_equil", "fnl_ortho" or "lensing"). Each is an array of reduced bispectra in
        :math:`\mu{\rm K}^3`, with element ``[i, L2, f1, f2, f3]`` for ``L1=Slice_Base_L`` and ``L3=L2+deltas[i]``,
        where the ``f`` are the fields at each L: 0 for T, 1 for E (and 2 for B if using ``do_parity_odd``). Elements
        that are not calculated are zero. For odd ``L1+L2+L3`` the lensing slices are of the bispectrum, not the
        reduced bispectrum, without a factor of i.

    :ivar names: names of the types of bispectrum calculated, in the order used in the Fisher results

    If the Fisher calculation was requested, there are also Fisher matrices for the amplitudes of the bispectra, and the
    corresponding errors. The "optimal" results include the lensing cosmic variance; the others assume no signal
    variance.
    For lensing, the Fisher matrices only include terms where the smallest multipole is the one correlated with the
    lensing potential, which dominate at high ``lmax``.
    """

    _fields_ = (
        ("nbispectra", c_int),
        ("nfields", c_int),
        ("lmax", c_int),
        ("has_fisher", c_bool),
        ("has_optimal_fisher", c_bool),
        ("has_lensing_variance", c_bool),
        ("Fisher", c_double * (max_bispectra * max_bispectra)),
        ("OptimalFisher", c_double * (max_bispectra * max_bispectra)),
        ("Sigma", c_double * max_bispectra),
        ("OptimalSigma", c_double * max_bispectra),
        ("LensingFisherWithVariance", c_double),
    )

    def __init__(self):
        super().__init__()
        self.names = []
        self.slices = {}

    def __getstate__(self) -> dict:
        return super().__getstate__() | {"names": self.names, "slices": self.slices}

    def __setstate__(self, state):
        for key, value in state.items():
            if isinstance(value, list) and isinstance(getattr(self, key), ctypes.Array):
                value = type(getattr(self, key))(*value)
            setattr(self, key, value)

    def _check_fisher(self) -> None:
        if not self.has_fisher:
            raise CAMBValueError("Fisher results are only calculated if BispectrumParams.DoFisher is True")

    def _matrix(self, values) -> np.ndarray:
        self._check_fisher()
        return (
            np.ctypeslib.as_array(values)
            .reshape((max_bispectra, max_bispectra), order="F")[: self.nbispectra, : self.nbispectra]
            .copy()
        )

    @property
    def fisher(self) -> np.ndarray:
        """Fisher matrix neglecting signal variance"""
        return self._matrix(self.Fisher)

    @property
    def optimal_fisher(self) -> np.ndarray:
        """Fisher matrix including the lensing cosmic variance"""
        return self._matrix(self.OptimalFisher)

    @property
    def sigma(self) -> np.ndarray:
        """Errors from :attr:`fisher`, for each amplitude with the others fixed"""
        self._check_fisher()
        return np.ctypeslib.as_array(self.Sigma)[: self.nbispectra].copy()

    @property
    def optimal_sigma(self) -> np.ndarray:
        """Errors from :attr:`optimal_fisher`, for each amplitude with the others fixed"""
        self._check_fisher()
        return np.ctypeslib.as_array(self.OptimalSigma)[: self.nbispectra].copy()

    @property
    def optimal_sigma_marginalized(self) -> np.ndarray:
        """Errors from :attr:`optimal_fisher`, for each amplitude marginalized over the others"""
        return self.optimal_sigma * np.sqrt(np.diag(np.linalg.inv(self.optimal_correlation)))

    @property
    def optimal_correlation(self) -> np.ndarray:
        """
        Correlation of the bispectra, ``F_ij/sqrt(F_ii F_jj)`` where F is :attr:`optimal_fisher`.
        This is how similar the shapes are, not the correlation of the marginalized amplitudes.
        """
        # (errors are infinite for a bispectrum that is zero, which is then not correlated with the others)
        sigma = np.where(np.isfinite(self.optimal_sigma), self.optimal_sigma, 0)
        correlation = self.optimal_fisher * np.outer(sigma, sigma)
        np.fill_diagonal(correlation, 1)
        return correlation


CAMBdata_getbispectrum = camblib.__handles_MOD_cambdata_getbispectrum
CAMBdata_getbispectrum.argtypes = [
    POINTER(CAMBdata),
    POINTER(CAMBparams),
    POINTER(BispectrumParams),
    POINTER(BispectrumResult),
    ctypes.c_char_p,
    numpy_1d,
    POINTER(c_int),
    POINTER(c_int),
    POINTER(c_int),
    POINTER(c_int),
    ctypes.c_long,
]
CAMBdata_getbispectrum.restype = c_int


def get_bispectrum(params, bispectrum_params=None, output_root="", _debug_params=False) -> BispectrumResult:
    """
    Calculate primordial and/or CMB lensing bispectrum outputs.

    The default :class:`BispectrumParams` calculates the CMB lensing bispectrum, so ``params.DoLensing`` must be true.
    For example::

        from camb import bispectrum

        pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, tau=0.06, lmax=600)
        result = bispectrum.get_bispectrum(pars, {"Slice_Base_L": 10, "deltas": [0, 2]}, output_root=None)
        b_TTT = result.slices["lensing"][0, :, 0, 0, 0]  # for L1=10, L2=L3

    :param params: :class:`.model.CAMBparams` instance, or a dict passed to :func:`camb.set_params`
    :param bispectrum_params: optional :class:`.BispectrumParams` instance or dict
    :param output_root: filename prefix for file outputs. Use None if slices should only be returned, not also written
        to files (any other output requested by ``bispectrum_params`` is still written).
    :return: :class:`.BispectrumResult`
    """
    if isinstance(params, dict):
        from .camb import set_params

        params = set_params(**params)
    if bispectrum_params is None:
        bispectrum_params = BispectrumParams()
    elif isinstance(bispectrum_params, dict):
        bispectrum_params = BispectrumParams(**bispectrum_params)
    elif not isinstance(bispectrum_params, BispectrumParams):
        raise CAMBValueError("bispectrum_params must be a BispectrumParams instance or dict")
    if not isinstance(params, CAMBparams):
        raise CAMBValueError("Must pass a CAMBparams instance")
    if not params.ombh2:
        raise CAMBValueError("Parameter values not set")
    bispectrum_params.validate()
    if not (params.WantCls and params.WantScalars and params.Want_CMB):
        raise CAMBValueError("get_bispectrum requires params.WantCls, params.WantScalars and params.Want_CMB")
    if bispectrum_params.Slice_Base_L > params.max_l:
        raise CAMBValueError("Slice_Base_L is larger than params.max_l")
    if bispectrum_params.do_lensing_bispectrum and not params.DoLensing:
        raise CAMBValueError("do_lensing_bispectrum requires params.DoLensing = True")
    if set(bispectrum_params.bispectrum_names()) != {"lensing"} and abs(params.omk) > 5e-7:
        raise CAMBValueError("Primordial bispectra are only implemented for flat models")
    if _debug_params:
        print(params)
    if params.SourceWindows:
        # Not used here, but the lensing cross-correlations are not calculated at l >= limber_phi_lmin with windows
        params = params.copy()
        params.SourceWindows = []
    res = CAMBdata()
    result = BispectrumResult()
    bispectrum_params._write_slices = output_root is not None
    files = bispectrum_params.expected_output_files(output_root)
    if bispectrum_params.export_alpha_beta:
        files.append(Path(f"{output_root or ''}_alpha.txt"))
    for folder in {file.parent for file in files}:
        if not folder.is_dir():
            raise CAMBValueError(f"Output directory does not exist: {folder}")
    output_root_buffer, output_root_len = filepath_to_fortran(output_root or "")
    names = bispectrum_params.bispectrum_names()
    deltas = bispectrum_params.deltas if bispectrum_params.Slice_Base_L > 0 else []
    slice_fields = 3 if bispectrum_params.do_parity_odd else bispectrum_params.nfields
    slices = np.zeros((len(names), len(deltas), params.max_l + 1) + (slice_fields,) * 3)
    error = CAMBdata_getbispectrum(
        byref(res),
        byref(params),
        byref(bispectrum_params),
        byref(result),
        output_root_buffer,
        slices,
        byref(c_int(slice_fields)),
        byref(c_int(params.max_l)),
        byref(c_int(len(deltas))),
        byref(c_int(len(names))),
        output_root_len,
    )
    if error or config.global_error_flag:
        config.check_global_error("get_bispectrum")
    result.names = names
    if len(deltas):
        result.slices = {name: slices[i, :, : result.lmax + 1] for i, name in enumerate(names)}
    return result


__all__ = ["BispectrumParams", "BispectrumResult", "get_bispectrum", "max_bispectra", "max_bispectrum_deltas"]
