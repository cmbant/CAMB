"""Check numerical stability of CAMB parameters against a higher-accuracy reference run.

The command-line interface compares spectra and derived parameters from an input
``.ini`` file with a reference calculation using boosted accuracy settings.
Options such as ``--accuracy-boost``, ``--l-sample-boost``,
``--l-accuracy-boost``, ``--int-tol-boost``, ``--do-late-rad-truncation``, and
``--strict-reference`` set the boosted reference run; they do not change the
standard run being compared to that reference. The standard run is the input
``.ini`` calculation, except for shared setup overrides such as ``--lmax``,
``--set-for-lmax``, ``--lens-output-margin``, and
``--lens-potential-accuracy`` that are applied to both runs.

The tool can also plot fractional differences, estimate a fiducial CMB delta
chi-squared, search for minimal top-level boosts that pass against the same
high-accuracy reference, and refine which underlying component accuracy settings
are most relevant.

The main options generally probe numerical convergence rather than physical
convergence: the physical ``k_max`` is not normally changed between the input and
reference.  Exceptions include optional lensing parameters that increase the
convolution margin or ``k_max``, and nonlinear lensing runs where
``AccuracyBoost * NonlinSourceBoost`` can increase the nonlinear source
``Transfer.kmax`` through ``P%kmax = max(P%kmax, 5 * NL_Boost)`` in
``results.f90``.  Nonlinear power-spectrum modelling uncertainties may of course
be much larger than either numerical or ``k_max`` effects.

Examples::

    camb check_accuracy inifiles/params.ini
    camb check_accuracy inifiles/params.ini --plot-dir accuracy_plots
    camb check_accuracy inifiles/params.ini --strict-reference --reference-lens-output-margin 1500
    camb check_accuracy inifiles/params.ini --find-minimal-boosts --refine-accuracy-components
"""

from __future__ import annotations

import argparse
import itertools
import math
import time
from collections.abc import Iterable
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

DEFAULT_ACCURACY_SETTINGS = {
    "AccuracyBoost": 2.0,
    "lSampleBoost": 2.0,
    "lAccuracyBoost": 2.0,
    "IntTolBoost": 2.0,
    "DoLateRadTruncation": True,
    # Force linear l-sampling all the way to max_l in the reference; the default min_l_logl_sampling
    # of 5000 leaves a wide gap in the log block right above 5000 that makes the reference itself
    # under-sampled at high l.
    "min_l_logl_sampling": 100000,
}

REFERENCE_MIN_TRANSFER_K_PER_LOGINT = 100

STRICT_REFERENCE_SETTINGS = {
    "AccuracyBoost": 3.0,
    "lSampleBoost": 3.0,
    "lAccuracyBoost": 3.0,
    "min_l_logl_sampling": 100000,
}

DEFAULT_NOISE_CONFIGS = {
    "planck": {
        "noise_muK_arcmin_T": 45.0,
        "noise_muK_arcmin_P": 70.0,
        "fwhm_arcmin": 7.0,
        "fsky": 0.6,
    },
    "so": {  # optimistic extended 2034 numbers
        "noise_muK_arcmin_T": 2.6,
        "noise_muK_arcmin_P": 3.67,
        "fwhm_arcmin": 1.4,
        "fsky": 0.6,
    },
}

TT_EE_TOLERANCES = [(0, 3e-3), (600, 1e-3), (3500, 3e-3), (6000, 2e-2)]
UNLENSED_TT_EE_TOLERANCES = [(0, 3e-3), (600, 1e-3), (3000, 3e-3), (3500, 5e-3), (6000, 5e-2)]
LOW_LMAX_LENSED_EDGE_LMAX = 2500
LOW_LMAX_LENSED_EDGE_TOLERANCE = 1e-2
LOW_LMAX_LENSED_EDGE_MIN_WIDTH = 300
LOW_LMAX_LENSED_EDGE_FRACTION = 0.15
LOW_LMAX_LENSED_EDGE_LABEL = "low-lmax edge"
INACCURATE_BB_TOLERANCES = [(0, 2e-2), (8000, 1e-1)]  # without Accuracy.AccurateBB
BB_TOLERANCES = [(0, 5e-3), (1000, 1e-2), (6000, 2e-2), (8000, 1e-1)]
LENSING_TOLERANCES = [(0, 9e-3), (5, 5e-3), (2500, 1e-2), (4000, 2e-2)]
TENSOR_ONLY_ABSOLUTE_LMIN = 600
# Interpolation in L is less accurate in the last sampled interval before max_l_tensor (steps are small below L=200)
TENSOR_ONLY_BB_EDGE_WIDTH = 50
TENSOR_ONLY_BB_EDGE_TOLERANCE = 5e-2
MPK_TOLERANCE = 1e-3
MPK_TOLERANCE_RANGES = [
    (None, 5e-3, 3e-3),
    (5e-3, 2.0, MPK_TOLERANCE),
    (2.0, None, 3e-3),
]
LOW_PRECISION_MPK_TOLERANCE_RANGES = [
    (None, 1.0, 3e-3),
    (1.0, None, 5e-3),
]
NONLINEAR_MPK_TOLERANCE_RANGES = [
    (None, 1.0, 3e-3),
    (1.0, 10.0, 5e-3),
    (10.0, None, 2e-2),
]
HIGH_PRECISION_NONLINEAR_MPK_TOLERANCE_RANGES = [
    (None, 5e-3, 3e-3),
    (5e-3, 2.0, MPK_TOLERANCE),
    (2.0, 10.0, 3e-3),
    (10.0, None, 1e-2),
]
DERIVED_TOLERANCE = 1e-3

CL_COLUMNS = {"TT": 0, "EE": 1, "BB": 2, "TE": 3}
OMEGA_K_FLAT = 5e-7
BASE_ACCURACY_KEYS = ("AccuracyBoost", "lSampleBoost", "lAccuracyBoost", "IntTolBoost")
GLOBAL_BOOST_COMPONENT_KEYS = (
    "TimeStepBoost",
    "BackgroundTimeStepBoost",
    "TimeSwitchBoost",
    "IntTolBoost",
    "SourcekAccuracyBoost",
    "IntkAccuracyBoost",
    "TransferkBoost",
    "NonFlatIntAccuracyBoost",
    "BessIntBoost",
    "LensingBoost",
    "NonlinSourceBoost",
    "BesselBoost",
    "LimberBoost",
    "SourceLimberBoost",
    "KmaxBoost",
    "neutrino_q_boost",
)
AccuracySettings = dict[str, float | bool]
MatterPowerToleranceSpec = list[tuple[float | None, float | None, float]]


@dataclass(frozen=True)
class RangeTolerance:
    start: int
    stop: int | None
    tolerance: float
    note: str = ""


@dataclass
class RunOutput:
    label: str
    params: object
    results: object = None
    cpu_time: float = 0.0
    wall_time: float = 0.0
    derived: dict[str, float] = field(default_factory=dict)
    lensed_cls: np.ndarray | None = None
    lens_potential_cls: np.ndarray | None = None
    matter_power: MatterPowerData | None = None


@dataclass(frozen=True)
class MatterPowerData:
    k: np.ndarray
    z: np.ndarray
    pk: np.ndarray


@dataclass
class StatRow:
    quantity: str
    range_label: str
    max_abs: float
    rms: float
    tolerance: float
    passed: bool
    location: str = ""


@dataclass
class ComparisonResult:
    derived_rows: list[StatRow]
    cl_rows: list[StatRow]
    lensing_rows: list[StatRow]
    mpk_rows: list[StatRow]

    @property
    def passed(self) -> bool:
        return all(row.passed for row in comparison_rows(self))

    @property
    def worst_failure(self) -> StatRow | None:
        return max((row for row in comparison_rows(self) if not row.passed), key=stat_score, default=None)


def comparison_rows(comparison: ComparisonResult) -> list[StatRow]:
    return comparison.derived_rows + comparison.cl_rows + comparison.lensing_rows + comparison.mpk_rows


def stat_score(row: StatRow) -> float:
    if not math.isfinite(row.max_abs):
        return math.inf
    return row.max_abs / row.tolerance if row.tolerance else math.inf


def comparison_score(comparison: ComparisonResult) -> float:
    return max((stat_score(row) for row in comparison_rows(comparison)), default=0.0)


@dataclass(frozen=True)
class NoiseConfig:
    name: str
    noise_muK_arcmin_T: float
    noise_muK_arcmin_P: float
    fwhm_arcmin: float
    fsky: float
    lmin: int
    lmax: int | None
    fields: tuple[str, ...]


@dataclass(frozen=True)
class ChiSquaredResult:
    delta_chi2: float
    lmin: int
    lmax: int
    fields: tuple[str, ...]
    fsky: float
    noise_muK_arcmin_T: float
    noise_muK_arcmin_P: float
    fwhm_arcmin: float
    worst_ell: int
    worst_delta_chi2: float


@dataclass
class AccuracyCheckResult:
    standard: RunOutput
    reference: RunOutput
    comparison: ComparisonResult
    chi2: ChiSquaredResult | None = None


@dataclass(frozen=True)
class SearchResult:
    settings: AccuracySettings
    comparison: ComparisonResult
    run: RunOutput
    fastest: SearchResult | None = None


def tolerance_ranges(spec: list[tuple[int, float]]) -> list[RangeTolerance]:
    return [
        RangeTolerance(start, spec[index + 1][0] if index + 1 < len(spec) else None, tolerance)
        for index, (start, tolerance) in enumerate(spec)
    ]


def positive_int(value: str) -> int:
    parsed = int(value)
    if parsed < 1:
        raise argparse.ArgumentTypeError("must be at least 1")
    return parsed


def positive_float(value: str) -> float:
    parsed = float(value)
    if not math.isfinite(parsed) or parsed <= 0:
        raise argparse.ArgumentTypeError("must be a finite positive value")
    return parsed


def cmb_fields(value: str) -> tuple[str, ...]:
    fields = tuple(field.strip().upper() for field in value.replace(",", " ").split() if field.strip())
    allowed = {"T", "E", "B"}
    if not fields or any(field not in allowed for field in fields):
        raise argparse.ArgumentTypeError("fields must be a comma- or space-separated subset of T,E,B")
    if len(set(fields)) != len(fields):
        raise argparse.ArgumentTypeError("fields must not contain duplicates")
    return fields


def build_parser(prog: str | None = None) -> argparse.ArgumentParser:
    """Build the command-line parser for the accuracy checker."""
    parser = argparse.ArgumentParser(
        prog=prog,
        description="Check stability of one CAMB ini file against a boosted-accuracy calculation.",
    )
    parser.add_argument("ini_file", help="CAMB ini file to load with camb.read_ini")
    parser.add_argument(
        "--no-validate",
        action="store_true",
        help="pass no_validate=True to camb.read_ini",
    )
    parser.add_argument(
        "--lmax",
        type=positive_int,
        help=(
            "maximum L to compare; default is the requested lensed-CMB/lensing-potential lmax "
            "(l_max_scalar-lens_output_margin) and common calculated lmax for other spectra"
        ),
    )
    parser.add_argument(
        "--set-for-lmax",
        type=positive_int,
        help="call params.set_for_lmax before running; if --lmax is unset, this is also used for comparison",
    )
    parser.add_argument(
        "--lens-output-margin",
        type=int,
        help="lens output margin to use for both runs; can be set with or without --set-for-lmax",
    )
    parser.add_argument(
        "--lens-potential-accuracy",
        type=float,
        help="lens_potential_accuracy to use for both runs; can be set with or without --set-for-lmax",
    )
    parser.add_argument(
        "--reference-lens-output-margin",
        type=int,
        help="lens output margin override for the boosted reference only; use this with sufficiently converged reference accuracy settings to probe lensed-spectrum support sensitivity near the output cutoff",
    )
    parser.add_argument(
        "--reference-lens-potential-accuracy",
        type=float,
        help="lens_potential_accuracy override for the boosted reference only",
    )
    parser.add_argument(
        "--mpk-npoints",
        type=positive_int,
        default=500,
        help="number of k samples for matter power comparison grid",
    )
    parser.add_argument(
        "--mpk-kmin",
        type=float,
        default=1e-4,
        help="minimum k/h for matter power comparison",
    )
    parser.add_argument(
        "--mpk-tolerance",
        type=float,
        default=None,
        help="override matter power tolerance for all k/h ranges",
    )
    parser.add_argument("--derived-tolerance", type=float, default=DERIVED_TOLERANCE)
    parser.add_argument(
        "--plot-dir",
        type=Path,
        help="write plots of fractional errors to this directory",
    )
    parser.add_argument(
        "--chi2",
        action="store_true",
        help="calculate a fiducial Gaussian CMB delta chi-squared for standard vs boosted C_L",
    )
    parser.add_argument(
        "--chi2-config",
        choices=tuple(DEFAULT_NOISE_CONFIGS) + ("custom",),
        default="so",
        help="noise configuration for --chi2",
    )
    parser.add_argument("--chi2-lmin", type=positive_int, default=2)
    parser.add_argument(
        "--chi2-lmax",
        type=positive_int,
        help="maximum L for --chi2; defaults to comparison lmax",
    )
    parser.add_argument("--chi2-fields", type=cmb_fields, default=("T", "E", "B"))
    parser.add_argument("--noise-muk-arcmin-t", type=float, help="temperature white noise for --chi2")
    parser.add_argument("--noise-muk-arcmin-p", type=float, help="polarization white noise for --chi2")
    parser.add_argument("--beam-fwhm-arcmin", type=float, help="Gaussian beam FWHM for --chi2")
    parser.add_argument("--fsky", type=float, help="sky fraction for --chi2")
    parser.add_argument(
        "--find-minimal-boosts",
        action="store_true",
        help="search for the lowest-cost boosted settings that pass against the high-accuracy run",
    )
    parser.add_argument(
        "--exhaustive-boost-search",
        action="store_true",
        help="continue boost search after a passing single-parameter path is found",
    )
    parser.add_argument(
        "--refine-accuracy-components",
        action="store_true",
        help="after --find-minimal-boosts, try AccuracyBoost=1 with underlying accuracy fields tweaked instead",
    )
    parser.add_argument(
        "--search-tolerance",
        type=positive_float,
        default=0.02,
        help="target precision for refining numeric boost values",
    )
    parser.add_argument(
        "--max-search-runs",
        type=positive_int,
        help="maximum candidate runs for boost search",
    )

    parser.add_argument(
        "--accuracy-boost",
        type=float,
        default=DEFAULT_ACCURACY_SETTINGS["AccuracyBoost"],
    )
    parser.add_argument(
        "--strict-reference",
        action="store_true",
        help="use a stricter boosted reference preset with AccuracyBoost=lSampleBoost=lAccuracyBoost=3 and min_l_logl_sampling=100000",
    )
    parser.add_argument(
        "--l-sample-boost",
        type=float,
        default=DEFAULT_ACCURACY_SETTINGS["lSampleBoost"],
    )
    parser.add_argument(
        "--l-accuracy-boost",
        type=float,
        default=DEFAULT_ACCURACY_SETTINGS["lAccuracyBoost"],
    )
    parser.add_argument("--int-tol-boost", type=float, default=DEFAULT_ACCURACY_SETTINGS["IntTolBoost"])
    parser.add_argument(
        "--do-late-rad-truncation",
        action=argparse.BooleanOptionalAction,
        default=DEFAULT_ACCURACY_SETTINGS["DoLateRadTruncation"],
    )
    return parser


def requested_accuracy_settings(args: argparse.Namespace) -> AccuracySettings:
    settings: AccuracySettings = {
        "AccuracyBoost": args.accuracy_boost,
        "lSampleBoost": args.l_sample_boost,
        "lAccuracyBoost": args.l_accuracy_boost,
        "IntTolBoost": args.int_tol_boost,
        "DoLateRadTruncation": args.do_late_rad_truncation,
        "min_l_logl_sampling": DEFAULT_ACCURACY_SETTINGS["min_l_logl_sampling"],
    }
    if args.strict_reference:
        settings |= {key: max(settings[key], value) for key, value in STRICT_REFERENCE_SETTINGS.items()}
    return settings


def apply_accuracy_settings(params, settings: AccuracySettings, *, boost_from_raw: bool = False) -> None:
    """Set accuracy parameters, or with boost_from_raw only increase them."""
    for key, value in settings.items():
        if key == "DoLateRadTruncation":
            params.DoLateRadTruncation = bool(value)
            continue
        target = params if key == "min_l_logl_sampling" else params.Accuracy
        current_value = getattr(target, key)
        setattr(target, key, type(current_value)(max(current_value, value) if boost_from_raw else value))


def apply_lensing_settings(
    params,
    *,
    set_for_lmax: int | None = None,
    lens_output_margin: int | None = None,
    lens_potential_accuracy: float | None = None,
) -> None:
    if set_for_lmax is None and lens_output_margin is None and lens_potential_accuracy is None:
        return

    lens_accuracy = 0.0 if lens_potential_accuracy is None else lens_potential_accuracy
    if set_for_lmax is not None:
        params.set_for_lmax(
            set_for_lmax,
            lens_output_margin=200 if lens_output_margin is None else lens_output_margin,
            lens_potential_accuracy=lens_accuracy,
            nonlinear=current_uses_nonlinear_lensing(params),
        )
        return

    current_margin = int(params.lens_output_margin) if params.DoLensing else 0
    target_lmax = int(params.max_l) - current_margin
    margin = int(params.lens_output_margin) if lens_output_margin is None else lens_output_margin
    max_eta_k = params.max_eta_k if lens_potential_accuracy is None else None
    params.set_for_lmax(
        max(1, target_lmax),
        max_eta_k=max_eta_k,
        lens_output_margin=margin,
        lens_potential_accuracy=lens_accuracy,
        nonlinear=current_uses_nonlinear_lensing(params),
    )


def current_uses_nonlinear_lensing(params) -> bool:
    return str(params.NonLinear) in {"NonLinear_lens", "NonLinear_both"}


def default_mpk_tolerance(params) -> float | MatterPowerToleranceSpec:
    high_precision = bool(params.Transfer.high_precision)
    nonlinear = str(params.NonLinear) in {"NonLinear_pk", "NonLinear_both"}
    if nonlinear:
        return HIGH_PRECISION_NONLINEAR_MPK_TOLERANCE_RANGES if high_precision else NONLINEAR_MPK_TOLERANCE_RANGES
    return MPK_TOLERANCE_RANGES if high_precision else LOW_PRECISION_MPK_TOLERANCE_RANGES


def run_params_case(
    params,
    label: str,
    *,
    lmax: int | None,
    mpk_kmin: float,
    mpk_npoints: int,
) -> RunOutput:
    import camb

    cpu_start = time.process_time()
    wall_start = time.perf_counter()
    results = camb.get_results(params)
    derived = results.get_derived_params() if params.WantDerivedParameters else {}
    lensed_cls = get_lensed_cls(results, lmax)
    lens_potential_cls = get_lens_potential_cls(results, lmax)
    # non-linear corrections to the matter power are only calculated here (results can have a larger Transfer.kmax)
    matter_power = get_matter_power(results, mpk_kmin, params.Transfer.kmax / params.h, mpk_npoints)
    cpu_time = time.process_time() - cpu_start
    wall_time = time.perf_counter() - wall_start

    return RunOutput(
        label=label,
        params=params,
        results=results,
        cpu_time=cpu_time,
        wall_time=wall_time,
        derived=derived,
        lensed_cls=lensed_cls,
        lens_potential_cls=lens_potential_cls,
        matter_power=matter_power,
    )


def run_timing_summary(run: RunOutput) -> str:
    return f"cpu={run.cpu_time:.2f}s wall={run.wall_time:.2f}s"


def get_lensed_cls(results, lmax: int | None) -> np.ndarray | None:
    params = results.Params
    # (total Cls do not include vector modes)
    if not (params.WantCls and params.Want_CMB and (params.WantScalars or params.WantTensors)):
        return None
    if bool(params.WantTensors) and not bool(params.WantScalars):
        tensor_lmax = int(params.max_l_tensor)
        lmax = tensor_lmax if lmax is None else min(lmax, tensor_lmax)
    elif bool(params.DoLensing):
        requested_lmax = max(0, int(params.max_l) - int(params.lens_output_margin))
        lmax = requested_lmax if lmax is None else min(lmax, requested_lmax)
    return results.get_total_cls(lmax)


def get_lens_potential_cls(results, lmax: int | None) -> np.ndarray | None:
    params = results.Params
    if not (params.WantCls and params.WantScalars and params.DoLensing and params.Want_CMB_lensing):
        return None
    requested_lmax = max(0, int(params.max_l) - int(params.lens_output_margin))
    lmax = requested_lmax if lmax is None else min(lmax, requested_lmax)
    return results.get_lens_potential_cls(lmax)


def get_matter_power(results, minkh: float, maxkh: float, npoints: int) -> MatterPowerData | None:
    """Matter power at the calculated k if Transfer.k_per_logint is set, otherwise interpolated to npoints in log k"""
    params = results.Params
    if not params.WantTransfer:
        return None
    nonlinear = str(params.NonLinear) in {"NonLinear_pk", "NonLinear_both"}
    if params.Transfer.k_per_logint != 0:
        k, z, pk = results.get_linear_matter_power_spectrum(nonlinear=nonlinear)
        mask = (k >= minkh) & (k <= maxkh)
        return MatterPowerData(k[mask], z, pk[:, mask]) if np.any(mask) else None
    interpolator, z, _ = results.get_matter_power_interpolator(nonlinear=nonlinear, return_z_k=True, silent=True)
    kmin = max(minkh, interpolator.kmin)
    kmax = min(maxkh, interpolator.kmax)
    if kmax <= kmin:
        return None
    k = np.geomspace(kmin, kmax, npoints)
    return MatterPowerData(k, z, interpolator.P(z, k))


def fractional_delta(values: np.ndarray, reference: np.ndarray, scale: np.ndarray | None = None) -> np.ndarray:
    """Difference relative to scale (by default the magnitude of the reference)"""
    scale = np.abs(reference) if scale is None else scale
    with np.errstate(divide="ignore", invalid="ignore"):
        delta = (values - reference) / scale
    delta[(scale == 0) & (values == reference)] = 0.0
    return delta


def normalized_te_delta(values: np.ndarray, reference: np.ndarray) -> np.ndarray:
    tt, ee, te = (reference[:, CL_COLUMNS[name]] for name in ("TT", "EE", "TE"))
    return fractional_delta(values[:, CL_COLUMNS["TE"]], te, np.sqrt(np.maximum(tt * ee, 0.0)))


def finite_stats(
    quantity: str, range_label: str, errors: np.ndarray, tolerance: float, locations: np.ndarray
) -> StatRow:
    """Maximum and rms of the errors (infinite, so failing, if any are not finite)"""
    finite = np.isfinite(errors)
    if not np.all(finite):
        location = str(locations[np.flatnonzero(~finite)[0]])
        return StatRow(quantity, range_label, math.inf, math.inf, tolerance, False, location)
    max_index = int(np.argmax(np.abs(errors)))
    max_abs = float(np.abs(errors[max_index]))
    rms = float(np.sqrt(np.mean(errors**2)))
    return StatRow(quantity, range_label, max_abs, rms, tolerance, max_abs <= tolerance, str(locations[max_index]))


def compare_derived(standard: RunOutput, reference: RunOutput, tolerance: float) -> list[StatRow]:
    rows = []
    for name, ref in reference.derived.items():
        error = abs(standard.derived[name] - ref) / (abs(ref) or 1.0)
        rows.append(StatRow(f"derived:{name}", "fractional", error, error, tolerance, error <= tolerance))
    return rows


def common_l_range(standard_cls: np.ndarray, reference_cls: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    n = min(len(standard_cls), len(reference_cls))
    return standard_cls[:n], reference_cls[:n]


def compare_cls(standard: RunOutput, reference: RunOutput) -> list[StatRow]:
    if standard.lensed_cls is None or reference.lensed_cls is None:
        return []
    standard_cls, reference_cls = common_l_range(standard.lensed_cls, reference.lensed_cls)
    ell = np.arange(len(standard_cls))
    if bool(standard.params.WantTensors) and not bool(standard.params.WantScalars):
        return compare_tensor_only_cls(standard_cls, reference_cls, ell, int(standard.params.max_l_tensor))

    tt_ee_ranges = tt_ee_tolerance_ranges(standard.params, int(ell[-1]))
    bb_ranges = tolerance_ranges(BB_TOLERANCES if standard.params.Accuracy.AccurateBB else INACCURATE_BB_TOLERANCES)
    rows = []
    for quantity in ("TT", "EE", "TE", "BB"):
        ranges = bb_ranges if quantity == "BB" else tt_ee_ranges
        rows.extend(compare_l_ranges(quantity, cl_errors(quantity, standard_cls, reference_cls), ell, ranges))
    return rows


def cl_errors(quantity: str, standard_cls: np.ndarray, reference_cls: np.ndarray) -> np.ndarray:
    if quantity == "TE":
        return normalized_te_delta(standard_cls, reference_cls)
    return fractional_delta(standard_cls[:, CL_COLUMNS[quantity]], reference_cls[:, CL_COLUMNS[quantity]])


def tt_ee_tolerance_ranges(params, lmax: int) -> list[RangeTolerance]:
    ranges = tolerance_ranges(TT_EE_TOLERANCES if params.DoLensing else UNLENSED_TT_EE_TOLERANCES)
    if not params.DoLensing or lmax >= LOW_LMAX_LENSED_EDGE_LMAX:
        return ranges
    edge_width = max(LOW_LMAX_LENSED_EDGE_MIN_WIDTH, math.ceil(LOW_LMAX_LENSED_EDGE_FRACTION * lmax))
    edge_start = max(0, lmax - edge_width + 1)
    ranges = [
        RangeTolerance(item.start, min(item.stop or edge_start, edge_start), item.tolerance)
        for item in ranges
        if item.start < edge_start
    ]
    return [
        *ranges,
        RangeTolerance(edge_start, None, LOW_LMAX_LENSED_EDGE_TOLERANCE, LOW_LMAX_LENSED_EDGE_LABEL),
    ]


def compare_tensor_only_cls(
    standard_cls: np.ndarray, reference_cls: np.ndarray, ell: np.ndarray, max_l_tensor: int
) -> list[StatRow]:
    ranges = [RangeTolerance(0, 600, 1.2e-1), RangeTolerance(600, None, 3e-2)]
    edge_start = max(200, max_l_tensor - TENSOR_ONLY_BB_EDGE_WIDTH) + 1
    bb_ranges = [
        RangeTolerance(0, edge_start, 2.5e-2),
        RangeTolerance(edge_start, None, TENSOR_ONLY_BB_EDGE_TOLERANCE, "lmax edge"),
    ]
    rows = []
    for quantity, column in CL_COLUMNS.items():
        errors = np.abs(cl_errors(quantity, standard_cls, reference_cls))
        # at high L errors only matter if the signal is not negligible compared to the peak
        signal = np.maximum(np.abs(standard_cls[:, column]), np.abs(reference_cls[:, column]))
        high_l = (ell >= TENSOR_ONLY_ABSOLUTE_LMIN) & (signal > 0)
        errors[high_l] = np.minimum(errors[high_l], signal[high_l] / np.max(signal[2:]))
        rows.extend(compare_l_ranges(quantity, errors, ell, bb_ranges if quantity == "BB" else ranges))
    return rows


def compare_lensing(standard: RunOutput, reference: RunOutput) -> list[StatRow]:
    if standard.lens_potential_cls is None or reference.lens_potential_cls is None:
        return []
    standard_cls, reference_cls = common_l_range(standard.lens_potential_cls, reference.lens_potential_cls)
    errors = fractional_delta(standard_cls[:, 0], reference_cls[:, 0])
    return compare_l_ranges("lens PP", errors, np.arange(len(errors)), tolerance_ranges(LENSING_TOLERANCES))


def compare_l_ranges(
    quantity: str, errors: np.ndarray, ell: np.ndarray, ranges: Iterable[RangeTolerance]
) -> list[StatRow]:
    rows = []
    for item in ranges:
        mask = (ell >= max(2, item.start)) & (ell < (item.stop or np.inf))
        if np.any(mask):
            selected_ell = ell[mask]
            label = f"{selected_ell[0]} <= L <= {selected_ell[-1]}" + (f" ({item.note})" if item.note else "")
            rows.append(finite_stats(quantity, label, errors[mask], item.tolerance, selected_ell))
    return rows


def matter_power_range_label(start: float | None, stop: float | None) -> str:
    if start is None:
        return "all z, all k/h" if stop is None else f"all z, k/h < {stop:.4g}"
    if stop is None:
        return f"all z, {start:.4g} <= k/h"
    return f"all z, {start:.4g} <= k/h < {stop:.4g}"


def compare_matter_power(
    standard: RunOutput, reference: RunOutput, tolerance: float | MatterPowerToleranceSpec
) -> list[StatRow]:
    if standard.matter_power is None or reference.matter_power is None:
        return []
    k, z, standard_pk, reference_pk = common_matter_power_grid(standard.matter_power, reference.matter_power)
    return compare_k_ranges("matter P(k)", fractional_delta(standard_pk, reference_pk), k, z, tolerance)


def compare_k_ranges(
    quantity: str, errors: np.ndarray, k: np.ndarray, z: np.ndarray, tolerance: float | MatterPowerToleranceSpec
) -> list[StatRow]:
    """Compare errors[z, k] to the tolerance, or to each tolerance in a list for ranges of k/h"""
    locations = np.array([[f"z={z_value:.6g}, k/h={k_value:.6g}" for k_value in k] for z_value in z])
    rows = []
    for start, stop, range_tolerance in [(None, None, tolerance)] if isinstance(tolerance, float) else tolerance:
        mask = (k >= (start or 0)) & (k < (stop or np.inf))
        if np.any(mask):
            label = matter_power_range_label(start, stop)
            rows.append(
                finite_stats(quantity, label, errors[:, mask].ravel(), range_tolerance, locations[:, mask].ravel())
            )
    return rows


def common_matter_power_grid(
    standard: MatterPowerData, reference: MatterPowerData
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """k, z, and the standard and (interpolated) reference power at the k of the standard run"""
    if standard.pk.shape[0] != reference.pk.shape[0] or not np.allclose(standard.z, reference.z):
        raise ValueError("Matter power redshift grids differ")
    mask = (standard.k >= reference.k[0] * (1 - 1e-8)) & (standard.k <= reference.k[-1] * (1 + 1e-8))
    if not np.any(mask):
        raise ValueError("Matter power k grids do not overlap")
    k = standard.k[mask]
    log_values = np.all(reference.pk > 0)
    spline = CubicSpline(np.log(reference.k), np.log(reference.pk) if log_values else reference.pk, axis=1)
    reference_pk = np.exp(spline(np.log(k))) if log_values else spline(np.log(k))
    return k, standard.z, standard.pk[:, mask], reference_pk


def compare_runs(
    standard: RunOutput,
    reference: RunOutput,
    *,
    derived_tolerance: float,
    mpk_tolerance: float | MatterPowerToleranceSpec,
) -> ComparisonResult:
    params = standard.params
    if params.WantCls and params.WantVectors and not (params.WantScalars or params.WantTensors):
        raise ValueError("Vector mode spectra are not compared")
    comparison = ComparisonResult(
        derived_rows=compare_derived(standard, reference, derived_tolerance),
        cl_rows=compare_cls(standard, reference),
        lensing_rows=compare_lensing(standard, reference),
        mpk_rows=compare_matter_power(standard, reference, mpk_tolerance),
    )
    if not comparison_rows(comparison):
        raise ValueError("No CMB, lensing or matter power spectra to compare (source windows are not compared)")
    return comparison


def compare_params_accuracy(
    params,
    *,
    reference_accuracy_settings: AccuracySettings | None = None,
    comparator_accuracy_settings: AccuracySettings | None = None,
    lmax: int | None = None,
    set_for_lmax: int | None = None,
    lens_output_margin: int | None = None,
    lens_potential_accuracy: float | None = None,
    reference_lens_output_margin: int | None = None,
    reference_lens_potential_accuracy: float | None = None,
    mpk_kmin: float = 1e-4,
    mpk_npoints: int = 500,
    derived_tolerance: float = DERIVED_TOLERANCE,
    mpk_tolerance: float | MatterPowerToleranceSpec | None = None,
    chi2_config: NoiseConfig | None = None,
    plot_dir: Path | None = None,
) -> AccuracyCheckResult:
    """Compare a :class:`~camb.model.CAMBparams` object against a higher-accuracy copy.

    The input parameters are copied before modification. The returned result
    includes both CAMB runs, row-wise comparison statistics, and optionally a
    fiducial CMB delta chi-squared estimate.
    """
    if mpk_tolerance is None:
        mpk_tolerance = default_mpk_tolerance(params)
    reference_accuracy_settings = reference_accuracy_settings or DEFAULT_ACCURACY_SETTINGS

    standard_params = params.copy()
    apply_lensing_settings(
        standard_params,
        set_for_lmax=set_for_lmax,
        lens_output_margin=lens_output_margin,
        lens_potential_accuracy=lens_potential_accuracy,
    )
    if comparator_accuracy_settings:
        apply_accuracy_settings(standard_params, comparator_accuracy_settings)

    reference_params = params.copy()
    apply_lensing_settings(
        reference_params,
        set_for_lmax=set_for_lmax,
        lens_output_margin=reference_lens_output_margin
        if reference_lens_output_margin is not None
        else lens_output_margin,
        lens_potential_accuracy=(
            reference_lens_potential_accuracy
            if reference_lens_potential_accuracy is not None
            else lens_potential_accuracy
        ),
    )
    apply_accuracy_settings(reference_params, reference_accuracy_settings, boost_from_raw=True)
    if int(reference_params.Transfer.k_per_logint) > 0:
        # Fixed transfer-output checks compare on the standard requested nodes.
        # Use a denser boosted native grid so reference interpolation is not the
        # limiting error for sparse requested output grids.
        reference_params.Transfer.k_per_logint = max(
            int(reference_params.Transfer.k_per_logint),
            REFERENCE_MIN_TRANSFER_K_PER_LOGINT,
        )

    lmax = lmax or set_for_lmax
    standard = run_params_case(
        standard_params,
        "standard",
        lmax=lmax,
        mpk_kmin=mpk_kmin,
        mpk_npoints=mpk_npoints,
    )
    reference = run_params_case(
        reference_params,
        "boosted",
        lmax=lmax,
        mpk_kmin=mpk_kmin,
        mpk_npoints=mpk_npoints,
    )
    comparison = compare_runs(
        standard,
        reference,
        derived_tolerance=derived_tolerance,
        mpk_tolerance=mpk_tolerance,
    )
    chi2 = calculate_cmb_delta_chi2(standard, reference, chi2_config) if chi2_config else None
    if plot_dir:
        plot_errors(standard, reference, plot_dir)
    return AccuracyCheckResult(standard=standard, reference=reference, comparison=comparison, chi2=chi2)


def chi2_noise_config(args: argparse.Namespace) -> NoiseConfig:
    values = {
        "noise_muK_arcmin_T": args.noise_muk_arcmin_t,
        "noise_muK_arcmin_P": args.noise_muk_arcmin_p,
        "fwhm_arcmin": args.beam_fwhm_arcmin,
        "fsky": args.fsky,
    }
    defaults = {"fsky": 1.0} if args.chi2_config == "custom" else DEFAULT_NOISE_CONFIGS[args.chi2_config]
    values = defaults | {key: value for key, value in values.items() if value is not None}
    if "noise_muK_arcmin_T" in values:
        values.setdefault("noise_muK_arcmin_P", values["noise_muK_arcmin_T"])
    missing = [name for name in ("noise_muK_arcmin_T", "noise_muK_arcmin_P", "fwhm_arcmin") if name not in values]
    if missing:
        raise ValueError(f"--chi2-config custom requires {', '.join(missing)}")
    if values["fsky"] <= 0:
        raise ValueError("--fsky must be positive")
    return NoiseConfig(
        name=args.chi2_config,
        **values,
        lmin=args.chi2_lmin,
        lmax=args.chi2_lmax or effective_lmax(args),
        fields=args.chi2_fields,
    )


def white_noise_from_muK_arcmin(noise_muK_arcmin: float) -> float:
    return (noise_muK_arcmin * np.pi / (180.0 * 60.0)) ** 2


def make_cmb_noise_spectra(ell: np.ndarray, config: NoiseConfig) -> dict[str, np.ndarray]:
    beam_sigma2 = np.radians(config.fwhm_arcmin / 60) ** 2 / (8 * np.log(2))
    dl_fac = ell * (ell + 1) / (2 * np.pi) * np.exp(ell * (ell + 1) * beam_sigma2)
    noise_t = dl_fac * white_noise_from_muK_arcmin(config.noise_muK_arcmin_T)
    noise_p = dl_fac * white_noise_from_muK_arcmin(config.noise_muK_arcmin_P)
    return {"T": noise_t, "E": noise_p, "B": noise_p}


def calculate_cmb_delta_chi2(standard: RunOutput, reference: RunOutput, config: NoiseConfig) -> ChiSquaredResult | None:
    if standard.lensed_cls is None or reference.lensed_cls is None:
        return None

    lmax_available = min(standard.lensed_cls.shape[0], reference.lensed_cls.shape[0]) - 1
    if config.lmax is not None:
        lmax_available = min(lmax_available, config.lmax)
    lmin = max(2, config.lmin)
    if lmax_available < lmin:
        return None

    standard_cls = standard.results.get_total_cls(lmax_available, CMB_unit="muK")
    reference_cls = reference.results.get_total_cls(lmax_available, CMB_unit="muK")
    ell = np.arange(lmax_available + 1)
    noise = make_cmb_noise_spectra(ell, config)

    delta_chi2 = 0.0
    worst_ell = lmin
    worst_delta_chi2 = -math.inf
    for multipole in range(lmin, lmax_available + 1):
        model_cov = cmb_covariance_at_l(standard_cls[multipole], noise, multipole, config.fields)
        fiducial_cov = cmb_covariance_at_l(reference_cls[multipole], noise, multipole, config.fields)
        ell_chi2 = gaussian_delta_chi2_at_l(model_cov, fiducial_cov, multipole, config.fsky)
        delta_chi2 += ell_chi2
        if ell_chi2 > worst_delta_chi2:
            worst_delta_chi2 = ell_chi2
            worst_ell = multipole

    return ChiSquaredResult(
        delta_chi2=delta_chi2,
        lmin=lmin,
        lmax=lmax_available,
        fields=config.fields,
        fsky=config.fsky,
        noise_muK_arcmin_T=config.noise_muK_arcmin_T,
        noise_muK_arcmin_P=config.noise_muK_arcmin_P,
        fwhm_arcmin=config.fwhm_arcmin,
        worst_ell=worst_ell,
        worst_delta_chi2=worst_delta_chi2,
    )


def cmb_covariance_at_l(cls: np.ndarray, noise: dict[str, np.ndarray], ell: int, fields: tuple[str, ...]) -> np.ndarray:
    covariance = np.zeros((len(fields), len(fields)))
    for i, field_i in enumerate(fields):
        for j, field_j in enumerate(fields):
            if i == j:
                covariance[i, j] = cls[CL_COLUMNS[field_i + field_i]] + noise[field_i][ell]
            elif {field_i, field_j} == {"T", "E"}:
                covariance[i, j] = cls[CL_COLUMNS["TE"]]
    return covariance


def gaussian_delta_chi2_at_l(
    model_cov: np.ndarray,
    fiducial_cov: np.ndarray,
    ell: int,
    fsky: float,
) -> float:
    sign_model, logdet_model = np.linalg.slogdet(model_cov)
    sign_fiducial, logdet_fiducial = np.linalg.slogdet(fiducial_cov)
    if sign_model <= 0 or sign_fiducial <= 0:
        return math.inf
    trace = np.trace(np.linalg.solve(model_cov, fiducial_cov))
    return float(fsky * (2 * ell + 1) * (trace + logdet_model - logdet_fiducial - model_cov.shape[0]))


def print_chi2_result(result: ChiSquaredResult | None, config_name: str) -> None:
    if result is None:
        print("\nFiducial CMB delta chi-squared: not calculated")
        return
    fields = ",".join(result.fields)
    print("\nFiducial CMB delta chi-squared:")
    print(
        f"  config={config_name}, fields={fields}, L={result.lmin}..{result.lmax}, "
        f"fsky={result.fsky:g}, beam={result.fwhm_arcmin:g} arcmin"
    )
    print(f"  noise T={result.noise_muK_arcmin_T:g} muK-arcmin, P={result.noise_muK_arcmin_P:g} muK-arcmin")
    print(
        f"  delta chi2={result.delta_chi2:.6g}; largest per-L contribution={result.worst_delta_chi2:.6g} at L={result.worst_ell}"
    )


def print_run_summary(standard: RunOutput, reference: RunOutput) -> None:
    print("Runs:")
    for run in (standard, reference):
        print(f"  {run.label}: {run_timing_summary(run)}")
    if reference.cpu_time:
        print(f"  cpu ratio {standard.label}/{reference.label}: {standard.cpu_time / reference.cpu_time:.3g}")
    if reference.wall_time:
        print(f"  wall ratio {standard.label}/{reference.label}: {standard.wall_time / reference.wall_time:.3g}")


def print_table(title: str, rows: list[StatRow]) -> None:
    if not rows:
        print(f"\n{title}: not calculated")
        return
    print(f"\n{title}:")
    print(f"  {'quantity':<20} {'range':<20} {'max abs':>12} {'rms':>12} {'tol':>12} status")
    for row in rows:
        status = "OK" if row.passed else "FAIL"
        print(
            f"  {row.quantity:<20} {row.range_label:<20} {row.max_abs:>12.4g} {row.rms:>12.4g} "
            f"{row.tolerance:>12.4g} {status} at {row.location}"
        )


def print_derived_table(rows: list[StatRow]) -> None:
    title = "Derived parameter fractional changes"
    if not rows:
        print(f"\n{title}: not calculated")
        return
    print(f"\n{title}:")
    print(f"  {'quantity':<20} {'frac change':>12} {'tol':>12} status")
    for row in rows:
        status = "OK" if row.passed else "FAIL"
        print(f"  {row.quantity:<20} {row.max_abs:>12.4g} {row.tolerance:>12.4g} {status}")


def print_comparison(comparison: ComparisonResult) -> None:
    print_derived_table(comparison.derived_rows)
    print_table("Lensed CMB spectra errors", comparison.cl_rows)
    print_comparison_notes(comparison)
    print_table("Lensing potential errors", comparison.lensing_rows)
    print_table("Matter power errors", comparison.mpk_rows)


def print_comparison_notes(comparison: ComparisonResult) -> None:
    low_lmax_edge_rows = [row for row in comparison.cl_rows if LOW_LMAX_LENSED_EDGE_LABEL in row.range_label]
    if low_lmax_edge_rows:
        quantities = ", ".join(sorted({row.quantity for row in low_lmax_edge_rows}))
        print(
            "\nNotes:"
            f"\n  Low-lmax lensed CMB edge tolerance {LOW_LMAX_LENSED_EDGE_TOLERANCE:.4g} "
            f"was used for {quantities}; this applies only to the final "
            f"max({LOW_LMAX_LENSED_EDGE_MIN_WIDTH}, ceil({LOW_LMAX_LENSED_EDGE_FRACTION:g}*lmax)) "
            f"multipoles when lmax < {LOW_LMAX_LENSED_EDGE_LMAX}."
        )


def failure_kmax_note(standard: RunOutput, reference: RunOutput) -> str | None:
    standard_kmax = standard.results.Params.Transfer.kmax
    reference_kmax = reference.results.Params.Transfer.kmax
    if not current_uses_nonlinear_lensing(standard.params) or reference_kmax <= standard_kmax * (1.0 + 1e-12):
        return None
    return (
        "The boosted nonlinear-lensing reference used a larger nonlinear-source "
        f"Transfer.kmax ({reference_kmax:.6g}) than the standard run ({standard_kmax:.6g}). "
        "Some failing high-L lensing/CMB rows may therefore reflect the changed nonlinear "
        "matter-power k range, not just numerical convergence at fixed kmax."
    )


def failure_summary(comparison: ComparisonResult) -> str:
    worst = comparison.worst_failure
    location = f" at {worst.location}" if worst.location else ""
    return (
        f"FAIL: worst failure is {worst.quantity} ({worst.range_label}) "
        f"max abs {worst.max_abs:.4g} > tol {worst.tolerance:.4g}{location}."
    )


def comparison_status(comparison: ComparisonResult) -> str:
    score = f"score={comparison_score(comparison):.4g}"
    return f"PASS {score}" if comparison.passed else f"{failure_summary(comparison)} ({score})"


def print_search_timing_summary(result: SearchResult) -> None:
    print(f"  selected timing: {run_timing_summary(result.run)}")
    fastest = result.fastest
    if fastest is not None and fastest.settings != result.settings:
        settings = format_settings(changed_settings(fastest.settings, result.settings))
        print(f"  fastest passing candidate seen: {run_timing_summary(fastest.run)} with {settings}")


def plot_errors(standard: RunOutput, reference: RunOutput, plot_dir: Path) -> None:
    import matplotlib.pyplot as plt

    plot_dir.mkdir(parents=True, exist_ok=True)

    def save_plot(xlabel: str, name: str) -> None:
        plt.axhline(0, color="black", linewidth=0.8)
        plt.xlabel(xlabel)
        plt.ylabel("fractional error")
        plt.legend()
        plt.tight_layout()
        path = plot_dir / name
        plt.savefig(path, dpi=150)
        plt.close()
        print(f"Wrote {path}")

    def plot_l_errors(errors: np.ndarray, label: str) -> None:
        ell = np.arange(len(errors))
        mask = (ell >= 2) & np.isfinite(errors)
        plt.semilogx(ell[mask], errors[mask], label=label, alpha=0.85)

    if standard.lensed_cls is not None and reference.lensed_cls is not None:
        std_cls, ref_cls = common_l_range(standard.lensed_cls, reference.lensed_cls)
        plt.figure(figsize=(9, 5))
        for quantity in CL_COLUMNS:
            label = "TE/sqrt(TT*EE)" if quantity == "TE" else quantity
            plot_l_errors(cl_errors(quantity, std_cls, ref_cls), label)
        save_plot("L", "lensed_cls_errors.png")

    if standard.lens_potential_cls is not None and reference.lens_potential_cls is not None:
        std_cls, ref_cls = common_l_range(standard.lens_potential_cls, reference.lens_potential_cls)
        plt.figure(figsize=(9, 5))
        plot_l_errors(fractional_delta(std_cls[:, 0], ref_cls[:, 0]), "PP")
        save_plot("L", "lens_potential_errors.png")

    if standard.matter_power is not None and reference.matter_power is not None:
        k, z, std_pk, ref_pk = common_matter_power_grid(standard.matter_power, reference.matter_power)
        plt.figure(figsize=(9, 5))
        for z_value, errors in zip(z, fractional_delta(std_pk, ref_pk)):
            plt.semilogx(k, errors, label=f"z={z_value:.4g}")
        save_plot("k/h", "matter_power_errors.png")


def settings_cost(settings: AccuracySettings, raw_settings: AccuracySettings) -> tuple[float, int]:
    """Cost used to choose between passing settings: the product of the boosts, then the number of changes."""
    return (
        math.prod(float(value) for key, value in settings.items() if key != "DoLateRadTruncation"),
        sum(value != raw_settings[key] for key, value in settings.items()),
    )


def raw_accuracy_settings(params) -> AccuracySettings:
    settings: AccuracySettings = {key: float(getattr(params.Accuracy, key)) for key in BASE_ACCURACY_KEYS}
    settings["DoLateRadTruncation"] = bool(params.DoLateRadTruncation)
    return settings


def component_accuracy_settings(params) -> AccuracySettings:
    settings = raw_accuracy_settings(params)
    settings["AccuracyBoost"] = 1.0
    unused = set()
    if abs(params.omk) <= OMEGA_K_FLAT:
        unused.add("NonFlatIntAccuracyBoost")
    if not current_uses_nonlinear_lensing(params):
        unused.add("NonlinSourceBoost")
    if not len(params.SourceWindows):
        unused |= {"KmaxBoost", "SourceLimberBoost"}
    for key in GLOBAL_BOOST_COMPONENT_KEYS:
        if key not in unused:
            settings[key] = float(getattr(params.Accuracy, key))
    return settings


def component_target_settings(raw_settings: AccuracySettings, target_settings: AccuracySettings) -> AccuracySettings:
    """Component settings with AccuracyBoost=1 that are at least as accurate as the target_settings."""
    target = dict(raw_settings)
    target["DoLateRadTruncation"] = target_settings.get("DoLateRadTruncation", raw_settings["DoLateRadTruncation"])
    for key in raw_settings:
        if key not in ("AccuracyBoost", "DoLateRadTruncation"):
            value = raw_settings[key]
            boosted_value = value * target_settings["AccuracyBoost"] if key in GLOBAL_BOOST_COMPONENT_KEYS else value
            target[key] = max(boosted_value, target_settings.get(key, value))
    return target


def accuracy_search_target_settings(
    raw_settings: AccuracySettings, requested_settings: AccuracySettings
) -> AccuracySettings:
    target = {key: max(raw_settings[key], requested_settings[key]) for key in BASE_ACCURACY_KEYS}
    target["DoLateRadTruncation"] = requested_settings["DoLateRadTruncation"]
    return target


class CandidateRunner:
    """Compares runs with candidate accuracy settings to the reference, remembering those already done."""

    def __init__(
        self, args: argparse.Namespace, params, reference: RunOutput, raw_settings: AccuracySettings, label: str = ""
    ):
        self.args = args
        self.params = params
        self.reference = reference
        self.raw_settings = raw_settings
        self.label = label
        self.runs_done = 0
        self.done: dict[tuple, tuple[ComparisonResult, RunOutput]] = {}
        self.fastest: SearchResult | None = None

    def __call__(self, settings: AccuracySettings) -> ComparisonResult | None:
        """Comparison for these settings, or None if the maximum number of runs has already been done."""
        key = settings_key(settings)
        if key not in self.done:
            if self.runs_done == self.args.max_search_runs:
                return None
            self.runs_done += 1
            print(f"  [{self.label}{self.runs_done}] {format_settings(changed_settings(settings, self.raw_settings))}")
            params = self.params.copy()
            apply_accuracy_settings(params, settings)
            run = run_params_case(
                params,
                "candidate",
                lmax=effective_lmax(self.args),
                mpk_kmin=self.args.mpk_kmin,
                mpk_npoints=self.args.mpk_npoints,
            )
            run.results = None  # (not needed again, and there can be many runs)
            comparison = compare_runs(
                run,
                self.reference,
                derived_tolerance=self.args.derived_tolerance,
                mpk_tolerance=self.args.mpk_tolerance,
            )
            self.done[key] = comparison, run
            if comparison.passed and (self.fastest is None or run.cpu_time < self.fastest.run.cpu_time):
                self.fastest = SearchResult(settings, comparison, run)
            print(f"      {run_timing_summary(run)}\n      {comparison_status(comparison)}")
        return self.done[key][0]

    def passes(self, settings: AccuracySettings) -> bool:
        comparison = self(settings)
        return comparison is not None and comparison.passed

    def result(self, settings: AccuracySettings) -> SearchResult:
        return SearchResult(settings, *self.done[settings_key(settings)], self.fastest)


def find_minimal_boosts(
    args: argparse.Namespace, standard: RunOutput, reference: RunOutput, high_accuracy_settings: AccuracySettings
) -> SearchResult | None:
    """Find the lowest-cost top-level boosts that pass, varying as few of them as possible."""
    raw_settings = raw_accuracy_settings(standard.params)
    target_settings = accuracy_search_target_settings(raw_settings, high_accuracy_settings)
    runner = CandidateRunner(args, standard.params, reference, raw_settings)

    late_rad_values = list(dict.fromkeys([raw_settings["DoLateRadTruncation"], target_settings["DoLateRadTruncation"]]))
    for late_rad_value in late_rad_values:
        settings = raw_settings | {"DoLateRadTruncation": late_rad_value}
        if runner.passes(settings):
            return runner.result(settings)

    boost_keys = [key for key in BASE_ACCURACY_KEYS if target_settings[key] > raw_settings[key]]
    passing: list[AccuracySettings] = []
    for subset_size in range(1, len(boost_keys) + 1):
        print(f"\nSearching {subset_size}-parameter boosts...")
        for late_rad_value in late_rad_values:
            for subset in itertools.combinations(boost_keys, subset_size):
                settings = raw_settings | {key: target_settings[key] for key in subset}
                settings["DoLateRadTruncation"] = late_rad_value
                if runner.passes(settings):
                    print(f"Found passing subset {subset}; refining within bracket.")
                    passing.append(refine_numeric_boosts(settings, raw_settings, runner, args.search_tolerance))
        if runner.runs_done == args.max_search_runs or (passing and not args.exhaustive_boost_search):
            break
    if runner.runs_done == args.max_search_runs:
        print("Search run budget exhausted.")
    if not passing:
        return None
    return runner.result(min(passing, key=lambda settings: settings_cost(settings, raw_settings)))


def refine_accuracy_components(
    args: argparse.Namespace, standard: RunOutput, reference: RunOutput, high_accuracy_settings: AccuracySettings
) -> SearchResult | None:
    """Find a minimal set of component accuracy settings that pass with AccuracyBoost=1."""
    target_settings = accuracy_search_target_settings(raw_accuracy_settings(standard.params), high_accuracy_settings)
    raw_settings = component_accuracy_settings(standard.params)
    settings = component_target_settings(raw_settings, target_settings)
    runner = CandidateRunner(args, standard.params, reference, raw_settings, "component ")

    print("\nRefining with AccuracyBoost=1 and component accuracy parameters...")
    if runner.passes(raw_settings):
        return runner.result(raw_settings)
    print("Checking all component targets...")
    comparison = runner(settings)
    if comparison is None:
        print("Component search run budget exhausted.")
        return None
    if not comparison.passed:
        print(
            "All component targets with AccuracyBoost=1 still fail; "
            "the passing run likely depends on direct AccuracyBoost effects."
        )
        print(failure_summary(comparison))
        return None

    print("Pruning unnecessary components from the all-target pass...")
    for key, raw_value in raw_settings.items():
        if settings[key] != raw_value and runner.passes(trial := settings | {key: raw_value}):
            settings = trial
    print("Refining the values of the remaining components...")
    return runner.result(refine_numeric_boosts(settings, raw_settings, runner, args.search_tolerance))


def changed_settings(settings: AccuracySettings, raw_settings: AccuracySettings) -> AccuracySettings:
    return {
        key: value
        for key, value in settings.items()
        if key in ("AccuracyBoost", "DoLateRadTruncation") or value != raw_settings[key]
    }


def refine_numeric_boosts(
    settings: AccuracySettings, raw_settings: AccuracySettings, runner: CandidateRunner, tolerance: float
) -> AccuracySettings:
    """Reduce the boosts of passing settings, to within about tolerance of the smallest values that pass."""
    keys = [key for key in settings if key != "DoLateRadTruncation" and settings[key] > raw_settings[key]]
    # reduce the boosts one at a time, starting from the initial values, and from reducing them all together
    starts = [settings]
    if len(keys) > 1:
        starts.append(bisect_boosts(settings, raw_settings, runner, tolerance, keys))
    best = settings
    for start in starts:
        for key_order in (keys, keys[::-1]):
            refined = start
            for key in key_order:
                refined = bisect_boosts(refined, raw_settings, runner, tolerance, [key])
            best = min(best, refined, key=lambda trial: settings_cost(trial, raw_settings))
    return best


def bisect_boosts(
    settings: AccuracySettings,
    raw_settings: AccuracySettings,
    runner: CandidateRunner,
    tolerance: float,
    keys: list[str],
) -> AccuracySettings:
    """Reduce the boosts for the given keys by the same fraction of their difference from the raw values."""
    passing = settings
    span = max(settings[key] - raw_settings[key] for key in keys)
    low, high = 0.0, 1.0
    while (high - low) * span > tolerance:
        mid = (low + high) / 2
        trial = settings | {key: raw_settings[key] + mid * (settings[key] - raw_settings[key]) for key in keys}
        if runner.passes(trial):
            passing = trial
            high = mid
        else:
            low = mid
    return passing


def settings_key(settings: AccuracySettings) -> tuple:
    return tuple(sorted(settings.items()))


def format_settings(settings: AccuracySettings) -> str:
    ordered_keys = [key for key in (*BASE_ACCURACY_KEYS, "DoLateRadTruncation") if key in settings]
    ordered_keys += sorted(key for key in settings if key not in ordered_keys)
    return ", ".join(
        f"{key}={settings[key] if isinstance(settings[key], bool) else format(settings[key], '.6g')}"
        for key in ordered_keys
    )


def effective_lmax(args: argparse.Namespace) -> int | None:
    return args.lmax or args.set_for_lmax


def main(argv: list[str] | None = None, *, prog: str | None = None) -> int:
    """Run the accuracy checker command-line interface."""
    import camb

    parser = build_parser(prog=prog)
    args = parser.parse_args(argv)
    high_accuracy_settings = requested_accuracy_settings(args)

    print(f"Input ini: {args.ini_file}")
    print(f"High-accuracy settings: {format_settings(high_accuracy_settings)}")

    base_params = camb.read_ini(args.ini_file, no_validate=args.no_validate)
    if args.mpk_tolerance is None:
        args.mpk_tolerance = default_mpk_tolerance(base_params)
    if args.reference_lens_output_margin is not None and base_params.DoLensing:
        print(
            "Note: --reference-lens-output-margin probes support sensitivity near the output cutoff, but it is not by "
            "itself a truth test unless the high-l reference spectra are also well converged."
        )
    noise_config = None
    if args.chi2:
        try:
            noise_config = chi2_noise_config(args)
        except ValueError as exc:
            parser.error(str(exc))
    result = compare_params_accuracy(
        base_params,
        reference_accuracy_settings=high_accuracy_settings,
        lmax=effective_lmax(args),
        set_for_lmax=args.set_for_lmax,
        lens_output_margin=args.lens_output_margin,
        lens_potential_accuracy=args.lens_potential_accuracy,
        reference_lens_output_margin=args.reference_lens_output_margin,
        reference_lens_potential_accuracy=args.reference_lens_potential_accuracy,
        mpk_kmin=args.mpk_kmin,
        mpk_npoints=args.mpk_npoints,
        derived_tolerance=args.derived_tolerance,
        mpk_tolerance=args.mpk_tolerance,
        chi2_config=noise_config,
        plot_dir=args.plot_dir,
    )
    standard = result.standard
    reference = result.reference
    comparison = result.comparison

    print_run_summary(standard, reference)
    print_comparison(comparison)

    if args.chi2:
        print_chi2_result(result.chi2, noise_config.name)

    if args.find_minimal_boosts:
        search_result = find_minimal_boosts(args, standard, reference, high_accuracy_settings)
        if search_result is None:
            print("\nNo passing candidate settings found.")
        else:
            print(f"\nMinimal passing settings from search: {format_settings(search_result.settings)}")
            print_search_timing_summary(search_result)
            print_comparison(search_result.comparison)
            if args.refine_accuracy_components:
                component_result = refine_accuracy_components(args, standard, reference, high_accuracy_settings)
                if component_result is None:
                    print("\nNo passing AccuracyBoost=1 component settings found.")
                else:
                    settings = changed_settings(component_result.settings, component_accuracy_settings(standard.params))
                    print(f"\nPassing AccuracyBoost=1 component settings: {format_settings(settings)}")
                    print_search_timing_summary(component_result)
                    print_comparison(component_result.comparison)
            return 0
    elif comparison.passed:
        print("\nPASS: standard results are stable against boosted accuracy settings.")
        return 0

    lensing_overrides = (
        args.lens_output_margin,
        args.lens_potential_accuracy,
        args.reference_lens_output_margin,
        args.reference_lens_potential_accuracy,
    )
    if all(value is None for value in lensing_overrides) and (note := failure_kmax_note(standard, reference)):
        print(f"\nNote: {note}")
    print(f"\n{failure_summary(comparison)}")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
