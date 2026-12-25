import logging
from ctypes import POINTER, byref, c_bool, c_double, c_int

from .baseconfig import (
    AllocatableArrayDouble,
    AllocatableArrayInt,
    CAMBError,
    CAMBValueError,
    F2003Class,
    check_strictly_increasing,
    f_pointer,
    fortran_class,
    np,
    numpy_1d,
)

logger = logging.getLogger(__name__)


class DarkEnergyModel(F2003Class):
    """
    Abstract base class for dark energy model implementations.
    """

    _fields_ = (("__is_cosmological_constant", c_bool), ("__num_perturb_equations", c_int))

    def validate_params(self) -> None:
        pass

    def write_ini(self, state) -> None:
        raise CAMBValueError(f"write_ini does not support dark energy class {self.__class__.__name__}")


class DarkEnergyEqnOfState(DarkEnergyModel):
    """
    Abstract base class for models using w and wa parameterization with use w(a) = w + (1-a)*wa parameterization,
    or call set_w_a_table to set another tabulated w(a). If tabulated w(a) is used, w and wa are set
    to approximate values at z=0.

    """

    _fortran_class_module_ = "DarkEnergyInterface"
    _fortran_class_name_ = "TDarkEnergyEqnOfState"

    _fields_ = (
        ("w", c_double, "w(0)"),
        ("wa", c_double, "-dw/da(0)"),
        ("cs2", c_double, "fluid rest-frame sound speed squared"),
        ("use_tabulated_w", c_bool, "using an interpolated tabulated w(a) rather than w, wa above"),
        ("__no_perturbations", c_bool, "turn off perturbations (unphysical, so hidden in Python)"),
    )

    _methods_ = (("SetWTable", [numpy_1d, numpy_1d, POINTER(c_int)]),)

    def set_params(self, w=-1.0, wa=0, cs2=1.0, use_tabulated_w=False, wde_a_array=None, wde_w_array=None):
        """
         Set the parameters so that P(a)/rho(a) = w(a) = w + (1-a)*wa

        :param w: w(0)
        :param wa: -dw/da(0)
        :param cs2: fluid rest-frame sound speed squared
        :param use_tabulated_w: whether use interpolated w
        :param wde_a_array: array of scale factors
        :param wde_w_array: array of w(a)
        """
        self.use_tabulated_w = use_tabulated_w
        if self.use_tabulated_w:
            if w != -1.0 or wa != 0:
                raise ValueError("cannot use w, wa as well as use_tabulated_w")
            self.set_w_a_table(wde_a_array, wde_w_array)
        else:
            self.w = w
            self.wa = wa
        self.cs2 = cs2
        self.validate_params()

    def validate_params(self):
        if not self.use_tabulated_w:
            if not (np.isfinite(self.w) and np.isfinite(self.wa)):
                raise CAMBError("dark energy w and wa must be finite")
            if self.wa + self.w > 0:
                raise CAMBError("dark energy model has w + wa > 0, giving w>0 at high redshift")
        if not (0 <= self.cs2 < np.inf):
            raise CAMBError("dark energy cs2 must be finite and non-negative")

    def set_w_a_table(self, a, w) -> "DarkEnergyEqnOfState":
        """
        Set w(a) from numerical values (used as cubic spline). This is slower if there are sharp features,
        as they limit the time steps.

        :param a: array of scale factors
        :param w: array of w(a)
        :return: self
        """
        a = np.ascontiguousarray(a, dtype=np.float64)
        w = np.ascontiguousarray(w, dtype=np.float64)

        if len(a) != len(w):
            raise CAMBValueError("Dark energy w(a) table non-equal sized arrays")
        check_strictly_increasing("Dark energy w(a) table a", a, positive=True)
        if not np.all(np.isfinite(w)):
            raise CAMBValueError("Dark energy w(a) table must be finite")
        if not np.isclose(a[-1], 1):
            raise CAMBValueError("Dark energy w(a) arrays must end at a=1")

        self.f_SetWTable(a, w, byref(c_int(len(a))))
        return self

    def write_ini(self, state) -> None:
        if self.use_tabulated_w:
            raise CAMBValueError("write_ini cannot serialize tabulated dark energy")
        state.set("dark_energy_model", getattr(self, "_ini_name", self.__class__.__name__))
        state.write_fields(self, names=("w", "wa"))
        state.set("cs2_lam", self.cs2)

    def __getstate__(self):
        if self.use_tabulated_w:
            raise TypeError("Cannot save class with splines")
        return super().__getstate__()


@fortran_class
class DarkEnergyFluid(DarkEnergyEqnOfState):
    """
    Class implementing the w, wa or splined w(a) parameterization using the constant sound-speed single fluid model
    (as for single-field quintessence).

    The velocity equation is singular as w -> -1, so the fluid velocity perturbation is held fixed where
    abs(1 + w) <= 5e-7 and switched on smoothly up to abs(1 + w) = 1e-6. Models whose w(a) only comes within
    ~1e-6 of -1 over part of the evolution can therefore be significantly biased on large scales.

    """

    _fortran_class_module_ = "DarkEnergyFluid"
    _fortran_class_name_ = "TDarkEnergyFluid"
    _ini_name = "fluid"

    def validate_params(self) -> None:
        super().validate_params()
        # w(a) = w + wa(1-a) is monotonic, so only crosses -1 if its values at a=1 and a=0 are either side
        w0, w_early = 1 + self.w, 1 + self.w + self.wa
        if not self.use_tabulated_w and ((w0 < -1e-6 and w_early > 1e-6) or (w_early < -1e-6 and w0 > 1e-6)):
            raise CAMBError("fluid dark energy model does not support w crossing -1")

    def set_w_a_table(self, a, w) -> "DarkEnergyEqnOfState":
        # Check that the w array does not cross -1.
        if np.sign(1 + np.max(w)) - np.sign(1 + np.min(w)) == 2:
            raise CAMBError("fluid dark energy model does not support w crossing -1")
        one_plus_w = np.abs(1 + np.asarray(w))
        if np.min(one_plus_w) < 1e-6 < np.max(one_plus_w):
            logger.warning(
                "fluid dark energy: abs(1 + w) goes below 1e-6, where the fluid velocity is frozen; "
                "results are biased on large scales"
            )
        return super().set_w_a_table(a, w)


@fortran_class
class DarkEnergyPPF(DarkEnergyEqnOfState):
    """
    Class implementing the w, wa or splined w(a) parameterization in the PPF perturbation approximation
    (`arXiv:0808.3125 <https://arxiv.org/abs/0808.3125>`_)
    Use inherited methods to set parameters or interpolation table.

    Note PPF is not a physical model and just designed to allow crossing -1 in an ad hoc smooth way. For models
    with w>-1 but far from cosmological constant, it can give quite different answers to the fluid model with c_s^2=1.

    """

    # cannot declare c_Gamma_ppf directly here as have not defined all fields in DarkEnergyEqnOfState (TCubicSpline)
    _fortran_class_module_ = "DarkEnergyPPF"
    _fortran_class_name_ = "TDarkEnergyPPF"
    _ini_name = "ppf"


@fortran_class
class AxionEffectiveFluid(DarkEnergyModel):
    """
    Example implementation of a specific (early) dark energy fluid model
    (`arXiv:1806.10608 <https://arxiv.org/abs/1806.10608>`_).
    Not well tested, but should serve to demonstrate how to make your own custom classes.
    """

    _fields_ = (
        ("w_n", c_double, "effective equation of state parameter"),
        ("fde_zc", c_double, "energy density fraction at z=zc"),
        ("zc", c_double, "decay transition redshift (not same as peak of energy density fraction)"),
        ("theta_i", c_double, "initial condition field value"),
    )

    _fortran_class_name_ = "TAxionEffectiveFluid"
    _fortran_class_module_ = "DarkEnergyFluid"

    def set_params(self, w_n, fde_zc, zc, theta_i=None):
        self.w_n = w_n
        self.fde_zc = fde_zc
        self.zc = zc
        if theta_i is not None:
            self.theta_i = theta_i

    def write_ini(self, state) -> None:
        state.set("dark_energy_model", "AxionEffectiveFluid")
        state.write_fields(
            self,
            names=("w_n", "fde_zc", "zc", "theta_i"),
            rename={
                "w_n": "AxionEffectiveFluid_w_n",
                "fde_zc": "AxionEffectiveFluid_fde_zc",
                "zc": "AxionEffectiveFluid_zc",
                "theta_i": "AxionEffectiveFluid_theta_i",
            },
        )


# base class for scalar field quintessence models
class Quintessence(DarkEnergyModel):
    r"""
    Abstract base class for single scalar field quintessence models.

    For each model the field value and derivative are stored and splined at sampled scale factor values.

    To implement a new model, need to define a new derived class in Fortran,
    defining Vofphi and setting up initial conditions and interpolation tables (see TEarlyQuintessence as example).

    """

    _fields_ = (
        ("DebugLevel", c_int),
        ("astart", c_double),
        ("integrate_tol", c_double),
        ("sampled_a", AllocatableArrayDouble),
        ("phi_a", AllocatableArrayDouble),
        ("phidot_a", AllocatableArrayDouble),
        ("__nbins", c_int),
        ("__dloga", c_double),
        ("__log_astart", c_double),
        ("__bin_start", AllocatableArrayInt),
        ("__ddphi_a", AllocatableArrayDouble),
        ("__ddphidot_a", AllocatableArrayDouble),
        ("__grhov", c_double),
        ("__state", f_pointer),
    )
    _fortran_class_module_ = "Quintessence"

    def write_ini(self, state) -> None:
        raise CAMBValueError(f"write_ini does not support dark energy class {self.__class__.__name__}")

    def __getstate__(self):
        raise TypeError("Cannot save class with splines")


@fortran_class
class EarlyQuintessence(Quintessence):
    r"""
    Example early quintessence (axion-like, as `arXiv:1908.06995 <https://arxiv.org/abs/1908.06995>`_) with potential

     V(\phi) = m^2f^2 (1 - cos(\phi/f))^n + \Lambda_{cosmological constant}

    .. warning::
        For :math:`n` close to 2 the field perturbations can grow resonantly by many orders of magnitude in a narrow
        range of :math:`k`, becoming non-linear. Linear results are then not reliable, in particular CMB power spectra at
        :math:`L < 300`, and do not converge if the accuracy is increased. This is worse for high zc (it is large
        for :math:`n=2`, zc=3000 and theta_i=2.8 even if fde_zc=0.003, but not for zc=1000).

    """

    _fields_ = (
        ("n", c_double, "power index for potential"),
        ("f", c_double, r"f/Mpl (sqrt(8\piG)f); only used for initial search value when use_zc is True"),
        (
            "m",
            c_double,
            "mass parameter in reduced Planck mass units; only used for initial search value when use_zc is True",
        ),
        ("theta_i", c_double, "phi/f initial field value"),
        (
            "frac_lambda0",
            c_double,
            (
                "fraction of the dark energy density today in the cosmological constant "
                "(set below 1 to compensate early dark energy remaining today, so H(z=0) matches H0)"
            ),
        ),
        ("use_zc", c_bool, "solve for f, m to get specific critical redshift zc and fde_zc"),
        ("zc", c_double, "redshift of peak fractional early dark energy density (output if use_zc is False)"),
        ("fde_zc", c_double, "fraction of early dark energy density to total at peak (output if use_zc is False)"),
        ("npoints", c_int, "baseline number of log-spaced points in scale factor for the background field table"),
        ("min_steps_per_osc", c_int, "minimum number of table steps between turning points of the oscillating field"),
        (
            "fde",
            AllocatableArrayDouble,
            "after initialized, the calculated background early dark energy fractions at sampled_a",
        ),
        (
            "late_perturbation_tol",
            c_double,
            (
                "in matter domination, stop evolving the field perturbations once the estimated fractional error "
                "from using their sub-horizon solution is below this (divided by AccuracyBoost); zero to always evolve"
            ),
        ),
    )
    _fortran_class_name_ = "TEarlyQuintessence"

    def set_params(self, n, f=0.05, m=5e-54, theta_i=3.1, use_zc=True, zc=None, fde_zc=None):
        r"""
        Set the parameters of the potential and initial field value.

        :param n: power index for the potential (:math:`n\ge 1`). Note that perturbations can grow resonantly
                  for :math:`n` significantly less than 3, especially close to 2, in which case linear results are not
                  reliable (a warning is printed if :math:`n` is within 0.15 of 2).
        :param f: :math:`f/M_{\rm pl}`; only the starting value for the search if use_zc is True
        :param m: mass parameter in reduced Planck mass units; only the starting value for the search if use_zc is True
        :param theta_i: initial field value :math:`\phi/f` (must be non-zero for there to be any early dark energy)
        :param use_zc: solve for f and m to give the required zc and fde_zc
        :param zc: redshift of the first peak of the early dark energy density fraction (if use_zc)
        :param fde_zc: peak early dark energy density as fraction of the total (if use_zc)
        """
        self.n = n
        self.f = f
        self.m = m
        self.theta_i = theta_i
        self.use_zc = use_zc
        if use_zc:
            if zc is None or fde_zc is None:
                raise ValueError("must set zc and fde_zc if using 'use_zc'")
            self.zc = zc
            self.fde_zc = fde_zc
        self.validate_params()

    def validate_params(self) -> None:
        # (written so that NaN values fail)
        if not self.n >= 1:
            raise CAMBError("EarlyQuintessence requires n >= 1")
        if not (self.f > 0 and self.m > 0):
            raise CAMBError("EarlyQuintessence requires f > 0 and m > 0")
        if not np.isfinite(self.frac_lambda0):
            raise CAMBError("EarlyQuintessence frac_lambda0 must be finite")
        if self.use_zc:
            if not self.zc > 0:
                raise CAMBError("EarlyQuintessence zc must be positive")
            if not 0 < self.fde_zc < 1:
                raise CAMBError("EarlyQuintessence fde_zc must be between 0 and 1")
            if not abs(self.theta_i) > 0:
                raise CAMBError("EarlyQuintessence theta_i must be non-zero")

    # only the parameters are pickled, not the computed background tables (which can have >1e5 points)
    _pickle_exclude = ("sampled_a", "phi_a", "phidot_a", "fde")

    def __getstate__(self) -> dict:
        return super(Quintessence, self).__getstate__()

    def write_ini(self, state) -> None:
        state.set("dark_energy_model", "EarlyQuintessence")
        names = ["n", "f", "m", "theta_i", "frac_lambda0", "use_zc", "zc", "fde_zc", "astart", "integrate_tol"]
        names += ["npoints", "min_steps_per_osc", "late_perturbation_tol", "DebugLevel"]
        state.write_fields(self, names=names, rename={name: "EarlyQuintessence_" + name for name in names})


# short names for models that support w/wa
F2003Class._class_names.update({"fluid": DarkEnergyFluid, "ppf": DarkEnergyPPF})
