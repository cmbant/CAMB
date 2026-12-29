import math
from ctypes import POINTER, byref, c_bool, c_double, c_int

import numpy as np
from numpy.ctypeslib import ndpointer

from .baseconfig import (
    AllocatableObject,
    CAMBValueError,
    F2003Class,
    check_strictly_increasing,
    fortran_class,
    numpy_1d,
)


class NonLinearModel(F2003Class):
    """
    Abstract base class for non-linear correction models.
    """

    _fields_ = (("Min_kh_nonlinear", c_double, "minimum k/h at which to apply non-linear corrections"),)

    def write_ini(self, state) -> None:
        raise CAMBValueError(f"write_ini does not support non-linear model class {self.__class__.__name__}")

    def get_settings_key(self) -> str | None:
        """
        Get string which changes if any settings are changed, so that cached results have to be recalculated.
        Must be None (always recalculate) for models with settings that are not in the fields visible from python.
        """
        return repr(self)


halofit_original = "original"
halofit_bird = "bird"
halofit_peacock = "peacock"
halofit_takahashi = "takahashi"
halofit_mead = "mead"
halofit_halomodel = "halomodel"
halofit_casarini = "casarini"
halofit_mead2015 = "mead2015"
halofit_mead2016 = "mead2016"
halofit_mead2020 = "mead2020"
halofit_mead2020_feedback = "mead2020_feedback"

halofit_default = halofit_mead2020

halofit_version_names = {
    halofit_original: 1,
    halofit_bird: 2,
    halofit_peacock: 3,
    halofit_takahashi: 4,
    halofit_mead: 5,
    halofit_halomodel: 6,
    halofit_casarini: 7,
    halofit_mead2015: 8,
    halofit_mead2016: 5,
    halofit_mead2020: 9,
    halofit_mead2020_feedback: 10,
}


@fortran_class
class Halofit(NonLinearModel):
    r"""
    Various specific approximate non-linear correction models based on HaloFit.

    For the terms that depend on the neutrino fraction, only massive neutrinos that do not follow the cold matter at
    :math:`k=3\,h/{\rm Mpc}` are counted, using the calculated linear transfer functions. Heavy sterile neutrinos and
    warm dark matter are then treated as cold matter, though with the correct linear power spectrum. The models are only
    calibrated for the masses of standard neutrinos. With warm dark matter they give too much power at high
    redshift, where :class:`PTHalofit` (e.g. for CMB lensing) or :class:`SecondOrderPK` are better.
    """

    _fields_ = (
        ("halofit_version", c_int, {"names": halofit_version_names}),
        ("HMCode_A_baryon", c_double, "HMcode parameter A_baryon"),
        ("HMCode_eta_baryon", c_double, "HMcode parameter eta_baryon"),
        ("HMCode_logT_AGN", c_double, "HMcode parameter log10(T_AGN/K)"),
        (
            "HMCode_wiggle_max_fnu",
            c_double,
            (
                "for HMcode-2020, largest neutrino mass fraction for which the BAO wiggle is extracted once at "
                "z=0 and then scaled by the growth factor (rather than extracted at each redshift), "
                "provided the dark energy model's assume_scale_indep_lowz_growth() is also true; "
                "raise it for speed if scale-dependent growth is unimportant"
            ),
        ),
    )

    _fortran_class_module_ = "NonLinear"
    _fortran_class_name_ = "THalofit"

    def get_halofit_version(self):
        return self.halofit_version

    def write_ini(self, state, *, write_model_name: bool = True) -> None:
        if write_model_name:
            state.set("nonlinear_model", "Halofit")
        halofit_version = self.halofit_version
        if isinstance(halofit_version, str):
            halofit_version = halofit_version_names[halofit_version]
        state.set("halofit_version", halofit_version)
        state.write_fields(
            self,
            names=(
                "HMCode_A_baryon",
                "HMCode_eta_baryon",
                "HMCode_logT_AGN",
                "HMCode_wiggle_max_fnu",
            ),
            rename={
                "HMCode_A_baryon": "HMcode_A_baryon",
                "HMCode_eta_baryon": "HMcode_eta_baryon",
                "HMCode_logT_AGN": "HMcode_logT_AGN",
                "HMCode_wiggle_max_fnu": "HMcode_wiggle_max_fnu",
            },
        )

    def set_params(
        self,
        halofit_version=halofit_default,
        HMCode_A_baryon=3.13,
        HMCode_eta_baryon=0.603,
        HMCode_logT_AGN=7.8,
        HMCode_wiggle_max_fnu=0.01,
    ):
        """
        Set the halofit model for non-linear corrections.

        :param halofit_version: One of

            - original: `astro-ph/0207664 <https://arxiv.org/abs/astro-ph/0207664>`_
            - bird: `arXiv:1109.4416 <https://arxiv.org/abs/1109.4416>`_
            - peacock: `Peacock fit <http://www.roe.ac.uk/~jap/haloes/>`_
            - takahashi: `arXiv:1208.2701 <https://arxiv.org/abs/1208.2701>`_
            - mead: HMCode `arXiv:1602.02154 <https://arxiv.org/abs/1602.02154>`_
            - halomodel: basic halomodel
            - casarini: PKequal `arXiv:0810.0190 <https://arxiv.org/abs/0810.0190>`_, `arXiv:1601.07230 <https://arxiv.org/abs/1601.07230>`_
            - mead2015: original 2015 version of HMCode `arXiv:1505.07833 <https://arxiv.org/abs/1505.07833>`_
            - mead2016: Alias for 'mead'.
            - mead2020: 2020 version of HMcode `arXiv:2009.01858 <https://arxiv.org/abs/2009.01858>`_
            - mead2020_feedback: 2020 version of HMcode with baryonic feedback `arXiv:2009.01858 <https://arxiv.org/abs/2009.01858>`_
        :param HMCode_A_baryon: HMcode parameter A_baryon. Default 3.13.
                                Used only in models mead2015 and mead2016 (and its alias mead).
        :param HMCode_eta_baryon: HMcode parameter eta_baryon. Default 0.603.
                                Used only in mead2015 and mead2016 (and its alias mead).
        :param HMCode_logT_AGN: HMcode parameter logT_AGN. Default 7.8. Used only in model mead2020_feedback.
        :param HMCode_wiggle_max_fnu: Largest neutrino mass fraction for which HMcode-2020 reuses the
                                     growth-scaled BAO wiggle across redshifts. Default 0.01.
        """
        self.halofit_version = halofit_version
        self.HMCode_A_baryon = HMCode_A_baryon
        self.HMCode_eta_baryon = HMCode_eta_baryon
        self.HMCode_logT_AGN = HMCode_logT_AGN
        self.HMCode_wiggle_max_fnu = HMCode_wiggle_max_fnu


@fortran_class
class SPkNonLinear(NonLinearModel):
    """SP(k) baryon suppression model applied on top of a base non-linear model."""

    _fields_ = (
        ("BaseModel", AllocatableObject(NonLinearModel)),
        ("SPk_feedback", c_bool, "Enable SP(k) suppression"),
        ("SPk_SO", c_int, "SP(k) spherical overdensity (200 or 500)"),
        (
            "SPk_relation_kind",
            c_int,
            "SP(k) relation kind: 1=power_law, 2=cosmo_power_law, 3=double_power_law",
        ),
        ("SPk_fb_a", c_double, "Power-law relation normalization"),
        ("SPk_fb_pow", c_double, "Power-law relation exponent"),
        ("SPk_fb_pivot", c_double, "Power-law relation pivot mass [M_sun]"),
        ("SPk_alpha", c_double, "Relation alpha parameter (kinds 2/3)"),
        ("SPk_beta", c_double, "Relation beta parameter (kinds 2/3)"),
        ("SPk_gamma", c_double, "Relation gamma parameter (kinds 2/3)"),
        ("SPk_epsilon", c_double, "Relation epsilon parameter (kind 3)"),
        ("SPk_m_pivot", c_double, "Relation pivot mass [M_sun] (kind 3)"),
    )

    _fortran_class_module_ = "SPkNonLinear"
    _fortran_class_name_ = "TSPkNonLinear"

    def __init__(self, **kwargs):
        super().__init__()
        self.BaseModel = kwargs.pop("BaseModel", Halofit())
        self.set_params(**kwargs)

    def get_settings_key(self) -> str | None:
        if not self.BaseModel or (base_key := self.BaseModel.get_settings_key()) is None:
            return None
        return f"{super().get_settings_key()}:{base_key}"

    def _base_halofit(self) -> Halofit | None:
        """Halofit model used as the base model, or by a PTHalofit base model"""
        model = self.BaseModel
        if isinstance(model, PTHalofit):
            model = model.BaseModel
        return model if isinstance(model, Halofit) else None

    def _validate(self):
        if self.SPk_SO not in (200, 500):
            raise CAMBValueError("SPk_SO must be 200 or 500")
        if self.SPk_relation_kind not in (1, 2, 3):
            raise CAMBValueError(
                "SPk_relation_kind must be 1 (power_law), 2 (cosmo_power_law), or 3 (double_power_law)"
            )
        if self.SPk_relation_kind == 1 and self.SPk_fb_pivot <= 0:
            raise CAMBValueError("SPk_fb_pivot must be > 0 for power_law relation")
        if self.SPk_relation_kind == 3 and self.SPk_m_pivot <= 0:
            raise CAMBValueError("SPk_m_pivot must be > 0 for double_power_law relation")

        halofit = self._base_halofit()
        if self.SPk_feedback and halofit is not None:
            if isinstance(halofit.halofit_version, str):
                halofit_version_int = halofit_version_names[halofit.halofit_version]
            else:
                halofit_version_int = int(halofit.halofit_version)
            if halofit_version_int == halofit_version_names[halofit_mead2020_feedback]:
                raise CAMBValueError(
                    "SP(k) is not compatible with halofit_version='mead2020_feedback'. "
                    "Use halofit_version='mead2020' (or another non-feedback option) when enabling SPk_feedback."
                )

            hmcode_2015_2016_versions = {
                halofit_version_names[halofit_mead],
                halofit_version_names[halofit_mead2015],
                halofit_version_names[halofit_mead2016],
            }
            if halofit_version_int in hmcode_2015_2016_versions and (
                (not math.isclose(halofit.HMCode_A_baryon, 3.13, rel_tol=0.0, abs_tol=1e-12))
                or (not math.isclose(halofit.HMCode_eta_baryon, 0.603, rel_tol=0.0, abs_tol=1e-12))
            ):
                raise CAMBValueError(
                    "SP(k) cannot be combined with HMCode_A_baryon/HMCode_eta_baryon baryonic corrections in HMCode 2015/2016"
                )

    def set_params(
        self,
        SPk_feedback=False,
        SPk_SO=200,
        SPk_relation_kind=1,
        SPk_fb_a=1.0,
        SPk_fb_pow=0.0,
        SPk_fb_pivot=1.0,
        SPk_alpha=0.0,
        SPk_beta=0.0,
        SPk_gamma=0.0,
        SPk_epsilon=0.0,
        SPk_m_pivot=1.0,
        halofit_version=halofit_default,
        HMCode_A_baryon=3.13,
        HMCode_eta_baryon=0.603,
        HMCode_logT_AGN=7.8,
        HMCode_wiggle_max_fnu=0.01,
    ):
        """
        Configure the SP(k) baryon suppression model.

        References:
          - SP(k) model: `MNRAS 523, 2247 (2023) <https://doi.org/10.1093/mnras/stad1474>`_
          - pyspk: https://github.com/jemme07/pyspk

        The base model is evaluated first (Halofit by default), then SP(k)
        suppression is applied to CAMB's non-linear ratio as:

        ``sqrt(P_NL/P_L) -> sqrt(P_NL/P_L) * sqrt(SPk_suppression)``

        **SP(k) relation kinds:**

        - **kind=1** (power_law):
          ``f_b / (Omega_b/Omega_m) = SPk_fb_a * (M / SPk_fb_pivot)^SPk_fb_pow``

        - **kind=2** (cosmo_power_law):
          ``f_b / (Omega_b/Omega_m) = (exp(SPk_alpha)/100) * (M_500c/1e14)^(SPk_beta - 1) * (E(z)/E(0.3))^SPk_gamma``

        - **kind=3** (double_power_law):
          ``f_b / (Omega_b/Omega_m) = 0.5 * SPk_epsilon * ((M/SPk_m_pivot)^SPk_alpha + (M/SPk_m_pivot)^SPk_beta) * (E(z)/E(0.3))^SPk_gamma``

        :param SPk_feedback: If True, apply SP(k) suppression on top of the base model.
        :param SPk_SO: Spherical overdensity calibration (200 or 500).
        :param SPk_relation_kind: Relation type: 1 (power_law), 2 (cosmo_power_law), 3 (double_power_law).
        :param SPk_fb_a: Power-law normalization (kind=1).
        :param SPk_fb_pow: Power-law exponent (kind=1).
        :param SPk_fb_pivot: Power-law pivot mass in M_sun (kind=1).
        :param SPk_alpha: Alpha parameter (kinds 2, 3).
        :param SPk_beta: Beta parameter (kinds 2, 3).
        :param SPk_gamma: Gamma parameter (kinds 2, 3).
        :param SPk_epsilon: Epsilon parameter (kind=3).
        :param SPk_m_pivot: Pivot mass in M_sun (kind=3).
        :param halofit_version: Base Halofit version for the wrapped non-linear model (or in its PTHalofit model).
                                This and the HMCode parameters replace any previous settings of the base model.
        :param HMCode_A_baryon: HMcode A_baryon parameter (mead2015/2016 only). Default 3.13.
        :param HMCode_eta_baryon: HMcode eta_baryon parameter (mead2015/2016 only). Default 0.603.
        :param HMCode_logT_AGN: HMcode log10(T_AGN/K) parameter (mead2020_feedback only). Default 7.8.
        :param HMCode_wiggle_max_fnu: Largest neutrino mass fraction for reusing the HMcode-2020 BAO wiggle.
                                     Default 0.01.
        :return: Self, for fluent configuration.
        :raises camb.baseconfig.CAMBValueError: If parameters are invalid or incompatible with the base model.

        **Cobaya usage:**

        Cobaya passes keys from ``extra_args`` directly to ``set_params()``.
        Parameters under the theory ``params:`` block are also forwarded and can be sampled.

        - **extra_args** (fixed): ``non_linear_model``, ``halofit_version``, ``SPk_feedback``,
          ``SPk_SO``, ``SPk_relation_kind``, and pivot masses.
        - **params** (sampled): continuous relation parameters (e.g. ``SPk_fb_a``, ``SPk_fb_pow``).

        Example YAML (kind=3, double_power_law)::

            params:
              SPk_epsilon:
                prior: {min: 0.24, max: 0.35}
                ref: {dist: norm, loc: 0.30, scale: 0.02}
              SPk_alpha:
                prior: {min: -0.12, max: 0.34}
              SPk_beta:
                prior: {min: -0.74, max: 0.77}
              SPk_gamma:
                prior: {min: -0.5, max: 1.20}
              log10_SPk_m_pivot:
                prior: {min: 13, max: 14}
                drop: true
              SPk_m_pivot:
                value: "lambda log10_SPk_m_pivot: 10**log10_SPk_m_pivot"

            theory:
              camb:
                extra_args:
                  non_linear_model: SPkNonLinear
                  halofit_version: mead2020
                  SPk_feedback: true
                  SPk_SO: 200
                  SPk_relation_kind: 3

        **Boundary behavior:**

        - z outside [0, 3]: no suppression applied (identity).
        - k > 12 h/Mpc: suppression clamped to value at k = 12 (saturates).
        - f_b outside calibrated limits: ``nonlin_ratio`` set to NaN.

        NaN propagates through
        :meth:`~camb.results.CAMBdata.get_matter_power_interpolator`
        (Cobaya rejects the sample). If the NaN values are needed for CMB lensing or source windows, a
        :class:`~camb.baseconfig.CAMBError` is raised instead. Set priors to keep f_b in range.

        .. warning::
           :meth:`~camb.results.CAMBdata.get_matter_power_spectrum` does not
           preserve NaN — use
           :meth:`~camb.results.CAMBdata.get_linear_matter_power_spectrum`
           with ``nonlinear=True`` to inspect which (z, k) cells are invalid.

        Cannot be combined with ``halofit_version='mead2020_feedback'``.
        """
        if self.BaseModel is None:
            self.BaseModel = Halofit()
        halofit = self._base_halofit()
        if halofit is not None:
            halofit.set_params(
                halofit_version=halofit_version,
                HMCode_A_baryon=HMCode_A_baryon,
                HMCode_eta_baryon=HMCode_eta_baryon,
                HMCode_logT_AGN=HMCode_logT_AGN,
                HMCode_wiggle_max_fnu=HMCode_wiggle_max_fnu,
            )

        self.SPk_feedback = SPk_feedback
        self.SPk_SO = SPk_SO
        self.SPk_relation_kind = SPk_relation_kind
        self.SPk_fb_a = SPk_fb_a
        self.SPk_fb_pow = SPk_fb_pow
        self.SPk_fb_pivot = SPk_fb_pivot
        self.SPk_alpha = SPk_alpha
        self.SPk_beta = SPk_beta
        self.SPk_gamma = SPk_gamma
        self.SPk_epsilon = SPk_epsilon
        self.SPk_m_pivot = SPk_m_pivot
        self._validate()
        return self

    def write_ini(self, state) -> None:
        base_model = self.BaseModel
        if not isinstance(base_model, Halofit):
            raise CAMBValueError(
                f"write_ini does not support SPkNonLinear base model class {base_model.__class__.__name__}"
            )

        state.set("nonlinear_model", "SPkNonLinear")
        base_model.write_ini(state, write_model_name=False)
        state.write_fields(
            self,
            names=(
                "SPk_feedback",
                "SPk_SO",
                "SPk_relation_kind",
                "SPk_fb_a",
                "SPk_fb_pow",
                "SPk_fb_pivot",
                "SPk_alpha",
                "SPk_beta",
                "SPk_gamma",
                "SPk_epsilon",
                "SPk_m_pivot",
            ),
        )


@fortran_class
class PTHalofit(NonLinearModel):
    r"""
    One-loop perturbation theory on quasi-linear scales, combined with a :class:`Halofit` base model
    (by default HMcode-2020) for smaller scales.

    The perturbation theory power spectrum :math:`P_{\rm PT}` uses the one-loop integrals with infrared resummation
    of the BAO wiggles (`arXiv:1605.02149 <https://arxiv.org/abs/1605.02149>`_,
    `arXiv:2004.10607 <https://arxiv.org/abs/2004.10607>`_) and a counterterm
    :math:`\exp[-2 c_s^2 k^2 e^{-(k/k_{\rm cut})^4}]`, where :math:`k_{\rm cut}` is ``PT_cs2_kcut``. The counterterm has the
    form used in effective field theory (EFT), but its coefficient is a calibrated function of the linear power
    spectrum, rather than a free parameter.
    The combined result is

    .. math::

       P = P_{\rm base} \left(\frac{P_{\rm PT}}{P_{\rm base,dm}}\right)^{W(k)}, \qquad
       W(k) = e^{-(k/k_{\rm pt})^4},

    where :math:`P_{\rm base,dm}` is the base model without baryonic feedback (so feedback is kept if the base model
    includes it). The counterterm and transition scale are set at each redshift by
    :math:`\sigma_g(z)`, the rms linear density contrast smoothed with a Gaussian of width :math:`5\,{\rm Mpc}/h`:

    .. math::

       c_s^2 = {\tt PT\_cs2\_amp}\, \sigma_g^{\tt PT\_cs2\_pow}\, ({\rm Mpc}/h)^2, \qquad
       k_{\rm pt} = {\tt PT\_kpt\_amp}\, \sigma_g^{\tt PT\_kpt\_pow}\, h/{\rm Mpc}.

    The default parameters are an empirical fit to EuclidEmulator1 (`arXiv:1809.04695 <https://arxiv.org/abs/1809.04695>`_),
    EuclidEmulator2 (`arXiv:2010.11288 <https://arxiv.org/abs/2010.11288>`_) and
    BACCO (`arXiv:2004.06245 <https://arxiv.org/abs/2004.06245>`_) (for :math:`z\le 2`, 10 and 1.45 respectively), and
    also agree with the last two for massive neutrinos and :math:`w_0,w_a` dark energy. These are all for gravity only,
    so baryonic feedback is only from the base model. EuclidEmulator2 is less accurate for :math:`z>3`.
    For CMB lensing the largest improvement is from :math:`z>2`, where HMcode is several percent too low on
    quasi-linear scales.
    They have not been tested for models with a very different amplitude or shape of the power spectrum. At higher
    redshift the model tends to standard perturbation theory. Total matter power is used for the
    integrals, which is a good approximation for light neutrinos.

    Velocity and density-velocity power spectra (for ``v_newtonian_cdm`` and ``v_newtonian_baryon``, see
    :ref:`transfer-variables`) are combined in the same way, but with one-loop results used for
    :math:`k \lesssim k_{\rm pt}/4` (:math:`k_{\rm pt}/2` for the density-velocity correlation coefficient) and the fits
    to simulations of `arXiv:2605.13948 <https://arxiv.org/abs/2605.13948>`_ on smaller scales. They agree with the
    simulations of that paper to 1-2% for :math:`k < 0.45/{\rm Mpc}`, :math:`z<4` and :math:`\sigma_{12}<0.85`, and
    independent simulations (`arXiv:2608.16489 <https://arxiv.org/abs/2608.16489>`_) support the velocity power to about
    2-4% for :math:`k < 0.56/{\rm Mpc}` and :math:`z<1.6`, from its evolution and ratio to the density power.
    For :math:`k > 0.56/{\rm Mpc}` they are only an extrapolation, including at high redshift, and the velocity power is
    probably 5-20% too high for :math:`k` around :math:`1/{\rm Mpc}`. Results are for
    the volume-weighted velocity divergence, gravity only (baryonic feedback only affects the density).

    ``BaseModel`` is a :class:`Halofit` model. Use ``BaseModel=None`` to only use perturbation theory for the density, which
    is not useful on small scales at low redshift (velocities still use the fits to simulations).
    To include SP(k) baryonic feedback, use this model as the ``BaseModel`` of
    :class:`SPkNonLinear` (from Python only, not supported in .ini files).
    """

    _fields_ = (
        ("BaseModel", AllocatableObject(Halofit)),
        ("PT_cs2_amp", c_double, "counterterm for sigma_g=1, in (Mpc/h)^2"),
        ("PT_cs2_pow", c_double, "power of sigma_g for the counterterm"),
        ("PT_cs2_kcut", c_double, "wavenumber above which the counterterm is removed, in h/Mpc"),
        ("PT_kpt_amp", c_double, "transition scale for sigma_g=1, in h/Mpc"),
        ("PT_kpt_pow", c_double, "power of sigma_g for the transition scale"),
    )

    _fortran_class_module_ = "PTHalofit"
    _fortran_class_name_ = "TPTHalofit"

    def __init__(self, **kwargs):
        # use the default base model unless a model (or None) is given
        kwargs.setdefault("BaseModel", Halofit())
        super().__init__(**kwargs)

    def set_params(
        self,
        halofit_version=halofit_default,
        HMCode_A_baryon=3.13,
        HMCode_eta_baryon=0.603,
        HMCode_logT_AGN=7.8,
        HMCode_wiggle_max_fnu=0.01,
        PT_cs2_amp=4.0,
        PT_cs2_pow=2.6,
        PT_cs2_kcut=0.55,
        PT_kpt_amp=0.12,
        PT_kpt_pow=-1.5,
    ):
        """
        Set model parameters. The first parameters are for the base model (if it is not None).

        :param halofit_version: Halofit version for the base model, see :meth:`Halofit.set_params`
        :param HMCode_A_baryon: HMcode A_baryon parameter (mead2015/2016 only). Default 3.13.
        :param HMCode_eta_baryon: HMcode eta_baryon parameter (mead2015/2016 only). Default 0.603.
        :param HMCode_logT_AGN: HMcode log10(T_AGN/K) parameter (mead2020_feedback only). Default 7.8.
        :param HMCode_wiggle_max_fnu: Largest neutrino mass fraction for reusing the HMcode-2020 BAO wiggle.
                                     Default 0.01.
        :param PT_cs2_amp: counterterm for sigma_g=1, in (Mpc/h)^2
        :param PT_cs2_pow: power of sigma_g for the counterterm
        :param PT_cs2_kcut: wavenumber above which the counterterm is removed, in h/Mpc
        :param PT_kpt_amp: transition scale for sigma_g=1, in h/Mpc
        :param PT_kpt_pow: power of sigma_g for the transition scale
        """
        if PT_kpt_amp <= 0 or PT_cs2_kcut <= 0:
            raise CAMBValueError("PT_kpt_amp and PT_cs2_kcut must be positive")
        if self.BaseModel is not None:
            self.BaseModel.set_params(
                halofit_version=halofit_version,
                HMCode_A_baryon=HMCode_A_baryon,
                HMCode_eta_baryon=HMCode_eta_baryon,
                HMCode_logT_AGN=HMCode_logT_AGN,
                HMCode_wiggle_max_fnu=HMCode_wiggle_max_fnu,
            )
        self.PT_cs2_amp = PT_cs2_amp
        self.PT_cs2_pow = PT_cs2_pow
        self.PT_cs2_kcut = PT_cs2_kcut
        self.PT_kpt_amp = PT_kpt_amp
        self.PT_kpt_pow = PT_kpt_pow
        return self

    def write_ini(self, state) -> None:
        base_model = self.BaseModel
        if base_model is not None:
            base_model.write_ini(state, write_model_name=False)
        state.set("nonlinear_model", "PTHalofit")
        state.set("PT_use_base_model", base_model is not None)
        state.write_fields(self, names=("PT_cs2_amp", "PT_cs2_pow", "PT_cs2_kcut", "PT_kpt_amp", "PT_kpt_pow"))


@fortran_class
class SecondOrderPK(NonLinearModel):
    """
    Third-order (one-loop) standard Newtonian perturbation theory results for the non-linear correction.
    Only intended for use at high redshift where corrections are perturbative, it will not give
    sensible results at low redshift. See :class:`PTHalofit` for a perturbation theory model for use at low redshift.

    This only depends on the total linear matter power spectrum, so can also be used with warm or mixed dark matter (for
    wavenumbers where the linear power is not suppressed by orders of magnitude). Species that do not cluster, such as
    light neutrinos, are not treated separately, which makes the correction too small by a fraction of up to about twice
    their fraction of the matter.

    See Appendix F of `astro-ph/0702600 <https://arxiv.org/abs/astro-ph/0702600>`_ for equations and references.

    This includes the velocity and density-velocity power spectra for ``v_newtonian_cdm`` and ``v_newtonian_baryon``
    (see :ref:`transfer-variables`), and for 21cm power spectra.
    """

    _fortran_class_module_ = "SecondOrderPK"
    _fortran_class_name_ = "TSecondOrderPK"

    def set_params(self):
        pass

    def write_ini(self, state) -> None:
        state.set("nonlinear_model", "SecondOrderPK")


@fortran_class
class ExternalNonLinearRatio(NonLinearModel):
    """
    Non-linear model that applies a user-supplied ratio ``sqrt(P_NL/P_L)``
    from an external source, for example CCL or axionHMcode.

    Use :meth:`set_ratio` to provide the ratio grid, then assign the instance
    to ``params.NonLinearModel`` before calling :func:`camb.get_results`.
    This can also be used after computing time transfers, so lensed ``C_l``
    values are generated with a consistent external non-linear prescription.
    Requested ``k_h`` or ``z`` values outside the supplied grid are clamped to
    the nearest grid boundary.
    """

    _fortran_class_module_ = "ExternalNonLinearRatio"
    _fortran_class_name_ = "TExternalNonLinearRatio"

    def get_settings_key(self) -> None:
        return None  # the ratios are only stored in Fortran

    _methods_ = (
        (
            "SetRatio",
            [
                POINTER(c_int),
                POINTER(c_int),
                numpy_1d,
                numpy_1d,
                ndpointer(c_double, flags="F_CONTIGUOUS", ndim=2),
            ],
        ),
        ("ClearRatio", []),
    )

    def set_params(self):
        pass

    def set_ratio(self, k_h, z, ratio):
        """
        Set the non-linear ratio grid sqrt(P_NL/P_L).

        :param k_h: 1D array of k values in h/Mpc units (ascending)
        :param z: 1D array of redshift values (ascending)
        :param ratio: 2D array of sqrt(P_NL/P_L), shape (len(z), len(k_h)),
                      matching the convention of CAMB's get_matter_power_spectrum.
                      Values requested outside the supplied grid are clamped to
                      the nearest tabulated boundary.
        """
        k_h = np.ascontiguousarray(k_h, dtype=np.float64)
        z = np.ascontiguousarray(z, dtype=np.float64)
        ratio = np.asarray(ratio, dtype=np.float64)
        check_strictly_increasing("k_h", k_h)
        check_strictly_increasing("z", z)
        if ratio.shape != (len(z), len(k_h)):
            raise CAMBValueError(f"ratio shape {ratio.shape} must be (len(z), len(k_h)) = ({len(z)}, {len(k_h)})")
        # Fortran expects (nk, nz) column-major; C-order (nz, nk) has the same memory layout
        ratio_f = np.asfortranarray(ratio.T, dtype=np.float64)
        self.f_SetRatio(byref(c_int(len(k_h))), byref(c_int(len(z))), k_h, z, ratio_f)

    def clear_ratio(self):
        """
        Clear the stored ratio grid and release the interpolation data.
        """
        self.f_ClearRatio()
