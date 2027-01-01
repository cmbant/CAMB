from __future__ import annotations

import math
import os
import re
from ctypes import c_double

from . import model
from ._config import config
from .baseconfig import CAMB_Structure, CAMBValueError
from .inifile import IniFile
from .initialpower import InitialPowerLaw
from .nonlinear import PTHalofit, SecondOrderPK

# AccuracyParams written under legacy ini names; other boosts are read by field name in camb.f90
_legacy_accuracy_names = {"AccuracyBoost", "lAccuracyBoost", "lSampleBoost", "KmaxBoost"}
# Parameters saved in different units (without array indices)
_roundtrip_float_tolerance_paths = {"params.Transfer.kmax", "params.SourceWindows.sigma"}


class CambIniFile(IniFile):
    def set(self, key: str, value) -> None:
        if key not in self.params:
            self.readOrder.append(key)
        self.params[key] = format_value(value)

    def set_sequence(self, key: str, values) -> None:
        self.set(key, " ".join(format_value(value) for value in values))

    def write_fields(
        self,
        obj,
        *,
        names: tuple[str, ...] | list[str] | None = None,
        rename: dict[str, str] | None = None,
    ) -> None:
        rename = rename or {}
        if names is None:
            names = [name for name, _ in obj.get_all_fields() if not name.startswith("_")]
        for name in names:
            self.set(rename.get(name, name), getattr(obj, name))


def format_value(value) -> str:
    if isinstance(value, bool):
        return "T" if value else "F"
    if isinstance(value, str):
        return value
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        return repr(value)
    return str(value)


def _update_source_terms_ini(params: model.CAMBparams, state: CambIniFile) -> None:
    state.set("Do21cm", params.Do21cm)
    state.write_fields(
        params.SourceTerms,
        rename={
            "limber_phi_lmin": "limber_phiphi",
            "counts_lensing": "DoRedshiftLensing",
            "use_21cm_mK": "use_mK",
        },
    )
    state.set("Kmax_Boost", params.Accuracy.KmaxBoost)

    state.set("num_redshiftwindows", len(params.SourceWindows))
    for index, window in enumerate(params.SourceWindows, start=1):
        window.write_ini(state, index)


def _update_ini_state_from_params(params: model.CAMBparams, state: CambIniFile) -> None:
    state.set("get_scalar_cls", params.WantCls and params.WantScalars)
    state.set("get_vector_cls", params.WantCls and params.WantVectors)
    state.set("get_tensor_cls", params.WantCls and params.WantTensors)
    state.set("want_CMB", params.Want_CMB)
    state.set("want_CMB_lensing", params.Want_CMB_lensing)
    state.set("lensing_method", config.lensing_method)
    state.set("get_transfer", params.WantTransfer)
    state.set("do_nonlinear", params._NonLinear)
    state.set("evolve_baryon_cs", params.Evolve_baryon_cs)
    state.set("evolve_delta_xe", params.Evolve_delta_xe)
    state.set("evolve_delta_ts", params.Evolve_delta_Ts)
    state.set("l_min", params.min_l)
    state.set("use_physical", True)
    state.set("hubble", params.H0)
    state.set("ombh2", params.ombh2)
    state.set("omch2", params.omch2)
    state.set("omnuh2", params.omnuh2)
    state.set("omk", params.omk)
    state.set("temp_cmb", params.TCMB)
    state.set("helium_fraction", params.YHe)
    state.set("massless_neutrinos", params.num_nu_massless)
    state.set("nu_mass_eigenstates", params.nu_mass_eigenstates)
    if params.nu_mass_eigenstates:
        state.set_sequence("massive_neutrinos", params.nu_mass_numbers[: params.nu_mass_eigenstates])
    else:
        state.set("massive_neutrinos", 0)
    state.set("share_delta_neff", params.share_delta_neff)
    if params.num_nu_massive > 0:
        if not params.share_delta_neff:
            state.set_sequence("nu_mass_degeneracies", params.nu_mass_degeneracies[: params.nu_mass_eigenstates])
        state.set_sequence("nu_mass_fractions", params.nu_mass_fractions[: params.nu_mass_eigenstates])
    state.set("Alens", params.Alens)
    state.set("derived_parameters", params.WantDerivedParameters)
    state.set("accurate_polarization", params.Accuracy.AccuratePolarization)
    state.set("accurate_reionization", params.Accuracy.AccurateReionization)
    state.set("accurate_BB", params.Accuracy.AccurateBB)
    state.set("accuracy_boost", params.Accuracy.AccuracyBoost)
    state.set("l_accuracy_boost", params.Accuracy.lAccuracyBoost)
    state.set("l_sample_boost", params.Accuracy.lSampleBoost)
    for name, tp in params.Accuracy.get_all_fields():
        if tp is c_double and name not in _legacy_accuracy_names and getattr(params.Accuracy, name) != 1:
            state.set(name, getattr(params.Accuracy, name))
    state.set("min_l_logl_sampling", params.min_l_logl_sampling)
    state.set("do_late_rad_truncation", params.DoLateRadTruncation)
    state.set("massive_nu_approx", params._MassiveNuMethod)

    if params.WantCls and (params.WantScalars or params.WantVectors):
        state.set("l_max_scalar", params.max_l)
        state.set("k_eta_max_scalar", params.max_eta_k)
        state.set("lens_output_margin", params.lens_output_margin)
        if params.WantVectors:
            # Module state reflects the last vector ini read, which may differ from this params instance.
            state.set("vector_mode", 1 if config._magnetic else 0)
        if params.WantScalars:
            state.set("do_lensing", params.DoLensing)
    if params.WantCls and params.WantTensors:
        state.set("l_max_tensor", params.max_l_tensor)
        state.set("k_eta_max_tensor", params.max_eta_k_tensor)

    params.DarkEnergy.write_ini(state)
    params.Reion.write_ini(state)
    params.InitPower.write_ini(state)
    params.Recomb.write_ini(state)
    _update_source_terms_ini(params, state)

    if params.WantTransfer or (params.DoLensing and params.NonLinear in (model.NonLinear_lens, model.NonLinear_both)):
        state.set("transfer_high_precision", params.Transfer.high_precision)
    if params.WantTransfer:
        state.set("accurate_massive_neutrino_transfers", params.Transfer.accurate_massive_neutrinos)
        state.set("transfer_kmax", params.Transfer.kmax / (params.H0 / 100.0))
        state.set("transfer_k_per_logint", params.Transfer.k_per_logint)
        state.set("transfer_num_redshifts", params.Transfer.PK_num_redshifts)
        for index, redshift in enumerate(params.Transfer.PK_redshifts[: params.Transfer.PK_num_redshifts], start=1):
            state.set(f"transfer_redshift({index})", redshift)
        state.set("transfer_21cm_cl", params.transfer_21cm_cl)
        state.set("transfer_power_var", config.transfer_power_var)

    try:
        params.NonLinearModel.write_ini(state)
    except CAMBValueError:
        if params.NonLinear != model.NonLinear_none:
            raise

    state.set("initial_condition", params._scalar_initial_condition)
    if params.scalar_initial_condition == "initial_vector":
        state.set_sequence("initial_vector", params.InitialConditionVector)
    state.set("use_cl_spline_template", params.use_cl_spline_template)


def _roundtrip_expected_params(params: model.CAMBparams) -> model.CAMBparams:
    expected = params.copy()
    if not expected.WantCls:
        expected.WantScalars = False
        expected.WantVectors = False
        expected.WantTensors = False
    if not expected.WantScalars:
        expected.DoLensing = False  # only read for scalars
    if not (expected.WantScalars or expected.WantVectors):
        defaults = model.CAMBparams()
        expected.max_l = defaults.max_l
        expected.max_eta_k = defaults.max_eta_k
        expected.lens_output_margin = defaults.lens_output_margin
    if not expected.Reion.Reionization:
        # other reionization parameters are only read when Reionization is True
        expected.Reion = type(expected.Reion)()
        expected.Reion.Reionization = False
    elif expected.Reion.use_optical_depth:
        # only one of the optical depth and redshift is read (the redshift is set from the optical depth in results)
        expected.Reion.redshift = type(expected.Reion)().redshift
    else:
        expected.Reion.optical_depth = 0
    if not expected.WantTransfer:
        # only read for transfer functions, and set by the calculation (as in the parameters of results)
        expected.Transfer.kmax = model.CAMBparams().Transfer.kmax
    if any(window.source_type == "21cm" for window in expected.SourceWindows):
        expected.Do21cm = True  # as set by the calculation
    if not expected.WantTensors and isinstance(expected.InitPower, InitialPowerLaw):
        # tensor parameters only read for tensors
        expected.InitPower.r = 0
        expected.InitPower.nt = 0
        expected.InitPower.ntrun = 0
    if isinstance(expected.NonLinearModel, (PTHalofit, SecondOrderPK)):
        # always set by the model when initialized for a calculation
        expected.NonLinearModel.Min_kh_nonlinear = type(expected.NonLinearModel)().Min_kh_nonlinear
    if expected.scalar_initial_condition != "initial_adiabatic":
        expected.use_cl_spline_template = False  # always set by read_ini
    return expected


def _roundtrip_mismatch(actual, expected, path: str = "params") -> str | None:
    if isinstance(actual, dict) and isinstance(expected, dict):
        if actual.keys() != expected.keys():
            return f"{path} keys differ: {actual.keys()} != {expected.keys()}"
        for key in actual:
            if mismatch := _roundtrip_mismatch(actual[key], expected[key], f"{path}.{key}"):
                return mismatch
        return None
    if isinstance(actual, (list, tuple)) and isinstance(expected, (list, tuple)):
        if len(actual) != len(expected):
            return f"{path} lengths differ: {len(actual)} != {len(expected)}"
        for index, (actual_value, expected_value) in enumerate(zip(actual, expected, strict=True)):
            if mismatch := _roundtrip_mismatch(actual_value, expected_value, f"{path}[{index}]"):
                return mismatch
        return None
    if isinstance(actual, CAMB_Structure) and isinstance(expected, CAMB_Structure):
        return _roundtrip_mismatch(actual.__getstate__(), expected.__getstate__(), path)
    if re.sub(r"\[\d+\]", "", path) in _roundtrip_float_tolerance_paths and math.isclose(
        actual, expected, rel_tol=1e-12
    ):
        return None
    if actual != expected:
        return f"{path} differs: {actual!r} != {expected!r}"
    return None


def write_ini(
    params: model.CAMBparams,
    ini_filename,
    *,
    validate: bool = True,
) -> None:
    if not isinstance(params, model.CAMBparams):
        raise TypeError("params must be an instance of CAMBparams")

    ini_path = os.fspath(ini_filename)
    state = CambIniFile()
    _update_ini_state_from_params(params, state)
    state.saveFile(ini_path)
    if validate:
        from .camb import read_ini

        reparsed = read_ini(ini_path)
        expected = _roundtrip_expected_params(params)
        if repr(reparsed) == repr(expected):
            return
        if mismatch := _roundtrip_mismatch(reparsed, expected):
            raise CAMBValueError(f"Saved ini did not round-trip via read_ini ({ini_path}): {mismatch}")
