"""Make the .ini files of the text-output regression tests, run them, and compare the results to reference outputs."""

import argparse
import filecmp
import fnmatch
import itertools
import os
import re
import shutil
import stat
import subprocess
import sys
import tempfile
import time
from types import SimpleNamespace

import numpy as np

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(TESTS_DIR, "..", ".."))
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

from camb import check_accuracy, recombination
from camb.check_accuracy import RangeTolerance
from camb.inifile import IniFile

DEFAULT_BASE_SETTINGS = os.path.join(REPO_ROOT, "inifiles", "params.ini")
TRANSFER_CHECKED_COLUMNS = ["CDM", "baryon", "v_CDM", "v_b", "Weyl"]
TRANSFER_POWER_VAR_COLUMNS = {7: "total", 8: "no_nu", 9: "total_de"}  # if not already in TRANSFER_CHECKED_COLUMNS


def parse_override_assignment(text):
    key, equals, value = text.partition("=")
    if not equals or not key.strip():
        raise argparse.ArgumentTypeError("Overrides must use KEY=VALUE syntax")
    return key.strip(), value.strip()


def add_option(parser, *names, **kwargs):
    """Add option, with names that can be given with underscores or dashes"""
    parser.add_argument(
        *(f"--{name}" for name in names), *(f"--{n.replace('_', '-')}" for n in names if "_" in n), **kwargs
    )


def add_common_options(parser):
    add_option(parser, "out_files_dir", default="test_outputs", help="output files directory")
    add_option(parser, "base_settings", default=DEFAULT_BASE_SETTINGS, help="ini file with defaults for all tests")
    add_option(
        parser,
        "runner",
        choices=("module", "command"),
        default="module",
        help="use the compiled Python camb module or the command-line executable",
    )
    add_option(parser, "prog", default="./camb", help="executable to run when --runner=command")
    add_option(parser, "no_validate", action="store_true", help="skip ini validation")
    add_option(parser, "clean", action="store_true", help="delete the output directory before running")
    add_option(parser, "max_tests", type=int, help="maximum number of tests to run")
    add_option(parser, "no_sources", action="store_true", help="turn off CAMB sources tests")
    add_option(parser, "no_de", action="store_true", help="skip dark energy tests")
    add_option(
        parser,
        "override",
        "set",
        action="append",
        type=parse_override_assignment,
        default=[],
        metavar="KEY=VALUE",
        help="override an ini parameter for every test; can be repeated",
    )
    add_option(
        parser, "diff_tolerance", type=float, default=1.0, help="scale factor applied to the comparison tolerances"
    )
    add_option(parser, "verbose_diff_output", "verbose", action="store_true", help="print details of differences")


def build_parser():
    parser = argparse.ArgumentParser(description="Run CAMB tests")
    parser.add_argument("ini_dir", help="ini file directory")
    add_option(parser, "make_ini", action="store_true", help="make the ini files in ini_dir")
    add_option(parser, "no_run_test", action="store_true", help="don't run tests on files")
    add_option(parser, "diff_to", help="output directory to compare to, e.g. test_outputs2")
    add_option(
        parser,
        "boosted_reference",
        action="store_true",
        help="generate/run ini files with check_accuracy-style boosted reference accuracy settings",
    )
    add_option(
        parser,
        "strict_reference",
        action="store_true",
        help="raise the boosted reference preset to the strict check_accuracy settings (except with redshift windows)",
    )
    add_common_options(parser)
    return parser


logfile = None


def printlog(text):
    print(text, flush=True)
    with open(logfile, "a", encoding="utf-8") as f:
        f.write(text + "\n")


def set_ini_param(ini, key, value):
    if key not in ini.params:
        ini.readOrder.append(key)
    ini.params[key] = "FT"[value] if isinstance(value, bool) else str(value)


def apply_boosted_reference_settings(ini, strict):
    settings = check_accuracy.DEFAULT_ACCURACY_SETTINGS
    get_transfer = ini.bool("get_transfer")
    # Models with redshift windows are already converged with the default boosts, and need far more time and
    # memory with the strict ones
    use_strict = (strict or get_transfer) and not ini.int("num_redshiftwindows", 0)
    for key, name in (
        ("accuracy_boost", "AccuracyBoost"),
        ("l_sample_boost", "lSampleBoost"),
        ("l_accuracy_boost", "lAccuracyBoost"),
    ):
        value = max(ini.float(key, 1.0), settings[name])
        if use_strict:
            value = max(value, check_accuracy.STRICT_REFERENCE_SETTINGS[name])
        set_ini_param(ini, key, value)
    set_ini_param(ini, "min_l_logl_sampling", max(ini.int("min_l_logl_sampling", 0), settings["min_l_logl_sampling"]))
    if not ini.hasKey("do_late_rad_truncation"):
        set_ini_param(ini, "do_late_rad_truncation", settings["DoLateRadTruncation"])
    if get_transfer:
        k_per_logint = max(ini.int("transfer_k_per_logint", 0), check_accuracy.REFERENCE_MIN_TRANSFER_K_PER_LOGINT)
        set_ini_param(ini, "transfer_k_per_logint", k_per_logint)


def save_test_ini(ini, filename, args):
    for key, value in args.override:
        set_ini_param(ini, key, value)
    if args.boosted_reference:
        apply_boosted_reference_settings(ini, args.strict_reference)
    ini.saveFile(filename)


def remove_tree(path):
    def onerror(func, target, exc_info):
        for _ in range(10):
            try:
                os.chmod(target, stat.S_IWRITE | stat.S_IREAD)
            except OSError:
                pass
            try:
                func(target)
                return
            except PermissionError:
                time.sleep(0.2)
        raise exc_info[1]

    shutil.rmtree(path, onerror=onerror)


def run_ini(filename, args):
    """Run CAMB for the file, returning any error message"""
    try:
        if args.runner == "module":
            import camb

            try:
                camb.run_ini(filename, no_validate=args.no_validate)
            finally:
                # Cached Bessel tables (several GB for boosted 21cm models) would otherwise be kept for later tests
                camb.free_global_memory()
        else:
            subprocess.run([os.path.abspath(args.prog), filename], capture_output=True, text=True, check=True)
    except subprocess.CalledProcessError as error:
        return f"error {error.returncode}\n{error.stdout}{error.stderr}"
    except Exception as error:  # noqa: BLE001 - any failure of the test run itself is a failed test result
        return f"error {error}"


def get_inis(ini_dir):
    return sorted(os.path.join(ini_dir, name) for name in os.listdir(ini_dir) if fnmatch.fnmatch(name, "params_*.ini"))


def get_test_params(args):
    """List of [name, settings...] for each test"""
    params = []

    def add(name, *settings):
        params.append([name, *settings])

    def lmax_settings(lmax, max_eta_k=None):
        return [f"l_max_scalar = {lmax}", f"k_eta_max_scalar = {max_eta_k or lmax * 2.5}"]

    def output_redshifts(*redshifts, suffix="_z0"):
        settings = [f"transfer_num_redshifts = {len(redshifts)}"]
        settings += [f"transfer_redshift({i}) = {z}" for i, z in enumerate(redshifts, 1)]
        if len(redshifts) == 2:
            settings += [f"transfer_filename(2) = transfer_out{suffix}.dat"]
            settings += [f"transfer_matterpower(2) = matterpower{suffix}.dat"]
        return settings

    transfer = "get_transfer = T"
    transfer_only = ["get_scalar_cls = F", transfer]
    high_precision = "transfer_high_precision = T"

    add("base")
    for lmax in [2500, 3000, 4500, 6000]:
        add(f"lmax{lmax}", *lmax_settings(lmax))
    for lmax in [2500, 3000, 4500]:
        add(f"nonlin_lmax{lmax}", "do_nonlinear = 2", transfer, *lmax_settings(lmax))

    for lmax in [400, 600, 1000]:
        add(f"tensor_lmax{lmax}", "get_tensor_cls = T", f"l_max_tensor = {lmax}", f"k_eta_max_tensor = {lmax * 2}")
    tensor_only = ["get_scalar_cls = F", "get_tensor_cls = T"]
    for omk in [-0.05, 0.05]:
        add(f"tensor_omk_{omk}", *tensor_only, f"omk = {omk}")
    add("tensoronly", *tensor_only)
    add("tensor_transfer", *tensor_only, transfer, high_precision)
    add("vector", "get_scalar_cls = F", "get_vector_cls = T", "do_lensing = F", "omnuh2 = 0")
    add("isocurvature_cdm", "initial_condition = 2")
    add("isocurvature_neutrino_density", "initial_condition = 4")
    add("isocurvature_mixed", "initial_condition = 0", "initial_vector = -1 0.2 0 0.1 0")

    all_spectra = ["get_scalar_cls = T", "get_tensor_cls = T", transfer]
    add("all", *all_spectra)
    add("all_nonlin1", *all_spectra, "do_nonlinear = 1")
    add("all_nonlin2", *all_spectra, "do_nonlinear = 2")
    add("all_nonlinhigh", *all_spectra, "do_nonlinear = 2", high_precision)

    add("transfer_only", *transfer_only, "transfer_high_precision = F")
    add("transfer_highprec", *transfer_only, high_precision)
    add("transfer_delta10", *transfer_only, high_precision, "transfer_k_per_logint = 10", "transfer_matterpower(1) =")
    add("transfer_redshifts", *transfer_only, *output_redshifts(1, 0.7, suffix="2"))
    add("transfer_redshifts2", *transfer_only, *output_redshifts(0.7, 0, suffix="2"))
    add("transfer_nonu", *transfer_only, "transfer_power_var = 8")
    add(
        "raw_transfer_two_redshifts",
        *transfer_only,
        high_precision,
        "transfer_kmax = 5",
        "transfer_k_per_logint = 50",
        *output_redshifts(1.0, 0.0),
    )

    for version, name in [(5, "HMcode"), (6, "halomodel")]:
        add(name, "transfer_kmax = 100", f"halofit_version = {version}", "do_nonlinear = 1", transfer)
    for version, name in [(4, "takahashi"), (10, "HMcode2020_feedback")]:
        add(
            name,
            f"halofit_version = {version}",
            "do_nonlinear = 3",
            transfer,
            "transfer_kmax = 10",
            *output_redshifts(1.5, 0),
        )

    add("zre", "re_use_optical_depth = F", "re_redshift  = 8.5")
    add("noderived", "derived_parameters = F")
    add("no_rad_trunc", "do_late_rad_truncation = F")

    lpa_auto_4000 = [*lmax_settings(4200, 90000), "lens_output_margin = 200", "do_nonlinear = 2"]
    lpa_auto_6000 = [*lmax_settings(6200, 162000), "lens_output_margin = 200", "do_nonlinear = 2"]
    cosmorec = recombination.recfast_approx_model_params[recombination.recfast_cosmorec]
    recfast_cosmorec = [
        f"{'RECFAST_H_fudge' if key == 'RECFAST_fudge' else key} = {'T' if value is True else value}"
        for key, value in cosmorec.items()
    ]
    add("lmax4000_lpa_auto", *lpa_auto_4000, "ombh2 = 0.0222", "omch2 = 0.115", "scalar_spectral_index(1) = 0.965")
    add("lmax6000_lpa_auto", *lpa_auto_6000, "ombh2 = 0.0229", "omch2 = 0.109", "re_optical_depth = 0.06")
    add(
        "thetastar_lmax4000_lpa_auto",
        *lpa_auto_4000,
        "thetastar = 0.01039",
        "ombh2 = 0.0219",
        "omch2 = 0.118",
        "re_optical_depth = 0.06",
        *recfast_cosmorec,
    )
    add(
        "cosmomc_theta_lmax4000_lpa_auto",
        *lpa_auto_4000,
        "cosmomc_theta = 0.01043",
        "ombh2 = 0.0231",
        "omch2 = 0.108",
        "helium_fraction = 0.245",
        *recfast_cosmorec,
    )

    for acc in [1.1, 1.5, 2.2]:
        add(f"accuracy_boost{acc}", f"accuracy_boost = {acc}")
    for acc in [1, 1.5, 2]:
        add(f"l_accuracy_boost{acc}", f"l_accuracy_boost = {acc}")

    add("nu_massless", "omnuh2 = 0")
    for mnu in [0, 0.01, 0.03, 0.1]:
        add(f"nu_mass{mnu}", f"omnuh2 = {mnu / 100.0}", "massive_neutrinos = 3")
    add(
        "nu_masssplit",
        "omnuh2 = 0.03",
        "massive_neutrinos = 1 1",
        "nu_mass_fractions = 0.2 0.8",
        "nu_mass_degeneracies = 1 1",
        "nu_mass_eigenstates = 2",
        "massless_neutrinos = 1.046",
    )
    for omnuh2 in [0.0032, 0.00325, 0.0134, 0.02, 0.023, 0.024, 0.025, 0.03]:
        add(
            f"three_deg_omnuh2_{omnuh2:.5f}",
            f"omnuh2 = {omnuh2}",
            "massless_neutrinos = 0.046",
            "massive_neutrinos = 1 1 1",
            "nu_mass_fractions = 0.3333333333333333 0.3333333333333333 0.3333333333333333",
            "nu_mass_degeneracies = 1.0 1.0 1.0",
            "nu_mass_eigenstates = 3",
            "share_delta_neff = F",
            *lmax_settings(4200, 108000),
            "lens_output_margin = 200",
            "do_nonlinear = 2",
            *(["accurate_BB = T"] if omnuh2 == 0.0134 else []),
        )

    for par, vals in {
        "ombh2": [0.0219, 0.0226, 0.0253],
        "omch2": [0.1, 0.08, 0.15],
        "omk": [0, -0.03, 0.04, 0.001, -0.001],
        "hubble": [62, 67, 71, 78],
        "w": [-1.2, -1, -0.98, -0.75],
        "helium_fraction": [0.21, 0.23, 0.27],
        "scalar_spectral_index(1)": [0.94, 0.98],
        "scalar_nrun(1)": [-0.015, 0, 0.03],
        "re_optical_depth": [0.03, 0.05, 0.08, 0.11],
    }.items():
        for val in vals:
            add(f"{par}_{val:.3f}", transfer, "do_nonlinear = 1", high_precision, f"{par} = {val}")

    def add_omk(name, omk, digits):
        label = f"{name}_omk_{omk:+.{digits}g}".replace("+", "p").replace("-", "m").replace(".", "p")
        add(label, f"omk = {omk}", *lmax_settings(4200), "lens_output_margin = 200")

    for omk in [-0.03, -0.02, -0.01, -0.001, -1e-5, 0.0, 1e-5, 0.001, 0.01, 0.02, 0.03]:
        add_omk("nearflat", omk, 5)
    for omk in [-1e-6, -5.1e-7, 5.1e-7, 1e-6]:
        add_omk("pp_continuity", omk, 2)
    for omk in [-0.1, 0.15]:
        add(f"curved_omk_{omk}", f"omk = {omk}", "l_max_scalar = 2500", "do_nonlinear = 2")

    if not args.no_de:
        ppf = "dark_energy_model = PPF"
        for wa in [-0.3, -0.01, 0.5]:
            for w in [-1.2, -0.998, -0.7]:
                add(f"ppf_w{w}_wa{wa}", f"w = {w}", f"wa = {wa}", "do_nonlinear = 2", transfer, ppf)
        add("ppf_w-1.000_wa0.000", "w = -1.0", "wa = 0.0", "do_nonlinear = 1", transfer, high_precision, ppf)
        for name, w, wa in [
            ("cosmomc_theta_ppf_w-0p82_wa0p35", -0.82, 0.35),
            ("thetastar_ppf_w-1p2_wa0p5", -1.2, 0.5),
            ("thetastar_ppf_w-0p7_wa-0p3", -0.7, -0.3),
        ]:
            add(
                f"{name}_lmax4000",
                f"{name.split('_ppf')[0]} = 0.0104085",
                f"w = {w}",
                f"wa = {wa}",
                *lmax_settings(4200, 18000),
                "lens_output_margin = 200",
                "do_nonlinear = 3",
                transfer,
                high_precision,
                "transfer_kmax = 5",
                *output_redshifts(1.0, 0.5, 0.0),
                ppf,
                "ombh2 = 0.02237",
                "omch2 = 0.12",
                "omnuh2 = 0.000644866570625114",
                "re_optical_depth = 0.0544",
            )

        de_transfer = ["do_nonlinear = 2", transfer, "transfer_kmax = 5", *output_redshifts(1.0, 0)]
        for cs2 in [0, 0.01]:
            add(f"fluid_cs2_{cs2}", "w = -0.8", "wa = 0.1", f"cs2_lam = {cs2}", *de_transfer)
        add(
            "early_quintessence",
            "dark_energy_model = EarlyQuintessence",
            "EarlyQuintessence_n = 3",
            "EarlyQuintessence_use_zc = T",
            "EarlyQuintessence_zc = 3500",
            "EarlyQuintessence_fde_zc = 0.1",
            "EarlyQuintessence_theta_i = 2.8",
            *de_transfer,
        )
        add(
            "axion_effective_fluid",
            "dark_energy_model = AxionEffectiveFluid",
            "AxionEffectiveFluid_w_n = 0.5",
            "AxionEffectiveFluid_fde_zc = 0.1",
            "AxionEffectiveFluid_zc = 3500",
            "AxionEffectiveFluid_theta_i = 2.8",
            *de_transfer,
        )

    if not args.no_sources:
        add("delta_xe", "evolve_delta_xe = T", transfer, "do_nonlinear = 2", high_precision)

        def make_windows(*windows):
            settings = [f"num_redshiftwindows = {len(windows)}"]
            for i, (z, kind, bias, sigma, s) in enumerate(windows, 1):
                settings += [
                    f"redshift({i}) = {z}",
                    f"redshift_kind({i}) = {kind}",
                    f"redshift_bias({i}) = {bias}",
                    f"redshift_sigma({i}) = {sigma}",
                    f"redshift_dlog10Ndm({i}) = {s}",
                ]
            return settings

        def defaults(name):
            return f"DEFAULT({os.path.join(REPO_ROOT, 'inifiles', f'params_{name}.ini')})"

        source_lmax = lmax_settings(2500, 20000)
        counts = [defaults("counts"), *source_lmax]
        wide_counts = [*counts, *make_windows((0.3, "counts", 1.5, 0.06, 0.42), (1, "counts", 2, 0.3, 0))]
        for values in itertools.product("TF", repeat=4):
            options = zip(["counts_evolve", "DoRedshiftLensing", "counts_redshift", "evolve_delta_xe"], values)
            add("counts_opts_" + "_".join(values), *wide_counts, *(f"{name} = {value}" for name, value in options))
        add("counts_no_cmb_lmax2500", "want_CMB = F", *wide_counts)
        add("counts_1bin", *counts, *make_windows((0.15, "counts", 1.2, 0.04, -0.2)))
        window = (0.17, "counts", 1.2, 0.04, -0.2)
        add("counts_overlap", *counts, *make_windows(window, (0.2, "counts", 1.2, 0.04, -0.2)))
        add("counts_lens", *counts, *make_windows(window, (0.5, "lensing", 0, 0.07, 0.2)))
        add("lensing_base", defaults("lensing"), *source_lmax)
        add("21cm_base", defaults("21cm"), "l_max_scalar = 6000")
        add("21cm_base2", defaults("21cm"), transfer, "l_max_scalar = 6000")

    return params[: args.max_tests]


def list_files(file_dir):
    return {f for f in os.listdir(file_dir) if ".ini" not in f}


def make_ini_files(args):
    printlog("Making test ini files...")
    for filename in get_inis(args.ini_dir):
        os.remove(filename)
    for name, *settings in get_test_params(args):
        ini = IniFile()
        defaults = [args.base_settings]
        for setting in [
            "output_root=" + os.path.join(args.out_files_dir, f"params_{name}"),
            *settings,
            "scalar_output_file =",
            "total_output_file =",
        ]:
            if setting.startswith("DEFAULT("):
                defaults.insert(0, setting[len("DEFAULT(") : -1])
            else:
                key, value = setting.split("=", 1)
                set_ini_param(ini, key.strip(), value.strip())
        for filename in defaults:
            ini.readFile(filename, if_not_defined=True)
        if ini.hasKey("thetastar") or ini.hasKey("cosmomc_theta"):
            ini.delete_keys(["hubble"])
        save_test_ini(ini, os.path.join(args.ini_dir, f"params_{name}.ini"), args)
    printlog("Made test ini files.")


def run_inis(ini_files, args):
    files = list_files(args.out_files_dir)
    if files:
        printlog(f"Output directory is not empty (run with --clean to force delete): {args.out_files_dir}")
        return 1
    start = time.time()
    failed = []
    for ini in ini_files:
        printlog(os.path.basename(ini) + "...")
        ini_start = time.time()
        error = run_ini(ini, args)
        timing = time.time() - ini_start
        new_files = list_files(args.out_files_dir) - files
        files |= new_files
        if error or not new_files:
            failed.append(os.path.basename(ini))
            printlog(f"..failed in {timing:.2f}s, {error or 'no files produced'}")
        else:
            printlog(f"..OK, produced {len(new_files)} files in {timing:.2f}s")
    printlog(f"Done, {len(failed)} errors in {time.time() - start:.2f}s (outputs not checked yet)")
    if failed:
        printlog(f"Fails in : {failed}")
    return int(bool(failed))


def output_ini(output_dir, filename):
    """The parameters for an output file <root>_xxx.dat, from <root>_params.ini in the same directory"""
    root = filename
    while "_" in root:
        root = root.rsplit("_", 1)[0]
        path = os.path.join(output_dir, root + "_params.ini")
        if os.path.exists(path):
            return IniFile(path)
    return IniFile()


def is_boosted_reference(reference_ini, ini):
    return any(
        reference_ini.float(key, 1.0) > ini.float(key, 1.0)
        for key in ("accuracy_boost", "l_sample_boost", "l_accuracy_boost", "min_l_logl_sampling")
    )


def read_table(filename):
    """Dictionary of the columns of an output file, with the two-letter names of spectra like TE expanded to TxE"""
    with open(filename, encoding="utf-8") as f:
        names = f.readline().split()[1:]
        # fortran drops the E of three-digit exponents
        data = np.loadtxt([re.sub(r"(\d)([+-]\d)", r"\1E\2", line) for line in f], ndmin=2, unpack=True)
    return {re.sub("^([TEBP])([TEBP])$", r"\1x\2", name): column for name, column in zip(names, data, strict=True)}


def compare_k_table(filename, reference, new, ini):
    # (the transfer functions are linear)
    nonlinear = {1: "NonLinear_pk", 3: "NonLinear_both"}.get(ini.int("do_nonlinear", 0)) if "P" in new else None
    params = SimpleNamespace(
        NonLinear=nonlinear, Transfer=SimpleNamespace(high_precision=ini.bool("transfer_high_precision"))
    )
    tolerances = check_accuracy.default_mpk_tolerance(params)
    if "P" in new:
        columns = ["P"]
    else:
        power_column = TRANSFER_POWER_VAR_COLUMNS.get(ini.int("transfer_power_var", 7))
        columns = TRANSFER_CHECKED_COLUMNS + ([power_column] if power_column else [])
        tolerances = [(start, stop, tolerance / 2) for start, stop, tolerance in tolerances]

    redshift = 0.0
    for index, name in itertools.product(
        range(1, ini.int("transfer_num_redshifts", 1) + 1), ("transfer_filename", "transfer_matterpower")
    ):
        if filename.endswith("_" + ini.array_string(name, index, "")):
            redshift = ini.array_float("transfer_redshift", index, 0.0)
    rows = []
    for column in columns:
        k, z, values, reference_values = check_accuracy.common_matter_power_grid(
            *(
                check_accuracy.MatterPowerData(table["k/h"], np.array([redshift]), table[column][np.newaxis])
                for table in (new, reference)
            )
        )
        errors = check_accuracy.fractional_delta(values, reference_values)
        rows += check_accuracy.compare_k_ranges(column, errors, k, z, tolerances)
    return rows


def cmb_run_output(table, ini, want_scalars):
    params = SimpleNamespace(
        WantScalars=want_scalars,
        WantTensors=ini.bool("get_tensor_cls"),
        max_l_tensor=ini.int("l_max_tensor", 0),
        DoLensing=ini.bool("do_lensing", True),
        Accuracy=SimpleNamespace(AccurateBB=ini.bool("accurate_BB")),
    )
    cls = np.zeros((int(table["L"][-1]) + 1, 4))
    for (a, b), index in check_accuracy.CL_COLUMNS.items():
        cls[table["L"].astype(int), index] = table[f"{a}x{b}"]
    return check_accuracy.RunOutput("", params, lensed_cls=cls)


def compare_cl_column(reference, new, column, tolerance, lmax=None):
    """Compare a column to a fixed tolerance, relative to the auto spectra for cross-spectra like TxE"""
    scale = None
    if "x" in column:
        a, b = column.split("x")
        scale = np.sqrt(np.maximum(reference[f"{a}x{a}"] * reference[f"{b}x{b}"], 0))
    errors = check_accuracy.fractional_delta(new[column], reference[column], scale)
    ranges = [RangeTolerance(0, lmax + 1 if lmax else None, tolerance)]
    return check_accuracy.compare_l_ranges(column, errors, reference["L"].astype(int), ranges)


def compare_l_table(filename, reference, new, ini, boosted_reference):
    _, reference_rows, new_rows = np.intersect1d(reference["L"], new["L"], return_indices=True)
    reference = {name: column[reference_rows] for name, column in reference.items()}
    new = {name: column[new_rows] for name, column in new.items()}

    def compare(columns, tolerance, lmax=None):
        return [row for column in columns for row in compare_cl_column(reference, new, column, tolerance, lmax)]

    want_cmb = ini.bool("want_CMB", True)
    if filename.endswith(("lensedCls.dat", "lensedtotCls.dat", "tensCls.dat")):
        if not want_cmb:
            return []
        want_scalars = ini.bool("get_scalar_cls", True) and not filename.endswith("tensCls.dat")
        runs = [cmb_run_output(table, ini, want_scalars) for table in (new, reference)]
        return check_accuracy.compare_cls(*runs)
    if filename.endswith("vecCls.dat"):
        return compare(["TxT", "ExE", "BxB", "TxE"], 5e-2)
    if "sharp_cl_" in filename:
        return compare(["P", "P_vv"], 1e-3) + compare(["CL"], 2e-2)

    rows = []
    if want_cmb:
        rows = compare(["TxP"], 1.4e-2 if boosted_reference else 1e-2, lmax=100) + compare(["ExP"], 2e-2, lmax=60)
    if filename.endswith("lenspotentialCls.dat"):
        errors = check_accuracy.fractional_delta(new["PxP"], reference["PxP"])
        ranges = check_accuracy.tolerance_ranges(check_accuracy.LENSING_TOLERANCES)
        rows += check_accuracy.compare_l_ranges("lens PP", errors, new["L"].astype(int), ranges)
    elif filename.endswith("scalarCovCls.dat"):
        window_tolerance = 5e-3
        if boosted_reference:
            window_tolerance = 6e-2 if ini.bool("Do21cm") else 7e-3
        rows += compare(
            [name for name in new if re.match(r"(W\d+|P%s)xW" % ("|T|E" if want_cmb else ""), name)], window_tolerance
        )
    else:
        raise ValueError(f"No tolerances defined for {filename}")
    return rows


def output_mismatch(filename, reference_dir, args):
    """Whether values in the output file differ by more than the tolerances from those in the reference directory"""
    reference = read_table(os.path.join(reference_dir, filename))
    new = read_table(os.path.join(args.out_files_dir, filename))
    if missing := [name for name in reference if name not in new]:
        printlog(f"columns {missing} are missing in {filename}")
        return True
    ini = output_ini(args.out_files_dir, filename)
    if "k/h" in new:
        rows = compare_k_table(filename, reference, new, ini)
    else:
        # (the maximum L of lensed spectra can change slightly with the L sampling, and sharp_cl_ files have sparse L)
        truncated = new["L"][0] > reference["L"][0] or new["L"][-1] < 0.95 * reference["L"][-1]
        if truncated and "sharp_cl_" not in filename:
            printlog(f"L values are missing in {filename}")
            return True
        boosted_reference = is_boosted_reference(output_ini(reference_dir, filename), ini)
        rows = compare_l_table(filename, reference, new, ini, boosted_reference)
    # the default l sampling is for adiabatic acoustic peaks
    scale = args.diff_tolerance * (4 if "isocurvature" in filename else 1)
    failed = [row for row in rows if row.max_abs > row.tolerance * scale]
    if args.verbose_diff_output:
        for row in failed:
            printlog(
                f"mismatch in {filename}: {row.quantity} {row.range_label} "
                f"max {row.max_abs:g} > {row.tolerance * scale:g} at {row.location}"
            )
    return bool(failed)


def run_diff(args):
    printlog("Running diff_to...")
    reference_dir = os.path.join(args.ini_dir, args.diff_to)
    files = list_files(args.out_files_dir)
    reference_files = list_files(reference_dir)
    unmatched = sorted(files ^ reference_files)
    if unmatched:
        printlog("Missing/Extra files:")
        for name in unmatched:
            printlog("  " + name)
    _, different, _ = filecmp.cmpfiles(args.out_files_dir, reference_dir, sorted(files & reference_files))
    mismatched = [name for name in different if output_mismatch(name, reference_dir, args)]
    if mismatched:
        printlog("Files do not match:")
        for name in mismatched:
            printlog("  " + name)
    printlog(f"Done with {len(mismatched)} numerical accuracy mismatches and {len(unmatched)} extra/missing files")
    return int(bool(unmatched or mismatched))


def run_tests(args):
    if args.clean and os.path.exists(args.out_files_dir):
        remove_tree(args.out_files_dir)
    os.makedirs(args.out_files_dir, exist_ok=True)
    if args.make_ini:
        make_ini_files(args)
    if args.no_run_test:
        return 0
    if args.make_ini or not (args.override or args.boosted_reference):
        return run_inis(get_inis(args.ini_dir), args)
    with tempfile.TemporaryDirectory(prefix="test_ini_overrides_", dir=args.ini_dir) as override_dir:
        for filename in get_inis(args.ini_dir):
            save_test_ini(IniFile(filename), os.path.join(override_dir, os.path.basename(filename)), args)
        return run_inis(get_inis(override_dir), args)


def set_paths(args):
    global logfile

    args.ini_dir = os.path.abspath(args.ini_dir)
    args.base_settings = os.path.abspath(args.base_settings)
    args.out_files_dir = os.path.join(args.ini_dir, args.out_files_dir)
    os.makedirs(args.ini_dir, exist_ok=True)
    logfile = os.path.join(args.ini_dir, "test_results.log")


def main(argv=None):
    args = build_parser().parse_args(argv)
    set_paths(args)
    return run_diff(args) if args.diff_to else run_tests(args)


if __name__ == "__main__":
    raise SystemExit(main())
