import os
from ctypes import c_bool, c_char, c_double, c_int

from .baseconfig import CAMBError, import_property

# flat_corr is a flat-sky approximation, harmonic has been removed (gives an error), and all the others are now the same
# curved-sky method
lensing_method_curv_corr = 1
lensing_method_flat_corr = 2
lensing_method_harmonic = 3
lensing_method_curv_corr_full = 4
lensing_method_optimized = 5


class _config:
    # print feedback if > 0 (note in Jupyter notebook this will appear in the terminal, not the notebook)
    FeedbackLevel = import_property(c_int, "config", "FeedbackLevel")

    # if True, the Fortran code prints warnings (e.g. low-resolution, narrow window, parameter sanity checks)
    print_fortran_warnings = import_property(c_bool, "config", "print_fortran_warnings")

    enable_olver_map_integration = import_property(c_bool, "config", "enable_olver_map_integration")

    enable_olver_source_integration = import_property(c_bool, "config", "enable_olver_source_integration")

    # evolve groups of neighbouring scalar k modes together, vectorizing over modes (False to evolve one at a time)
    batched_k_evolution = import_property(c_bool, "config", "batched_k_evolution")

    # if > 0, evolve all scalar multipoles up to this l (at most 255) rather than using damped modes for l > 3,
    # for testing. Accuracy.lAccuracyBoost > 2 also does this, with l increasing with lAccuracyBoost.
    full_hierarchy_lmax = import_property(c_int, "config", "full_hierarchy_lmax")

    # print additional timing and progress (when FeedbackLevel>0)
    DebugMsgs = import_property(c_bool, "config", "DebugMsgs")

    global_error_flag = import_property(c_int, "config", "global_error_flag")

    ThreadNum = import_property(c_int, "config", "threadnum")

    DoTensorNeutrinos = import_property(c_bool, "gaugeinterface", "dotensorneutrinos")

    # non-zero for magnetic vector modes (vector_mode=1 in ini files); read-only, also needs vec_sig0 set
    _magnetic = import_property(c_double, "gaugeinterface", "magnetic")

    DebugParam = import_property(c_double, "config", "debugparam")

    lensing_method = import_property(c_int, "lensing", "lensing_method")

    lensing_sanity_check_amplitude = import_property(c_double, "lensing", "lensing_sanity_check_amplitude")
    # lensing_sanity_check_amplitude.value = 1e-7 by default, will error if  (2*L+1)L(L+1)/4pi C_phi_phi > lensing_
    # sanity_check_amplitude at L=10
    # increase to large number to prevent sanity check (but lensing requires realistic amplitude as non-linear)

    transfer_power_var = import_property(c_int, "transfer", "transfer_power_var")

    @property
    def AccuracyTarget(self):
        # removed option, so that old scripts setting it to zero do not silently get different results
        return 1

    @AccuracyTarget.setter
    def AccuracyTarget(self, value):
        if value <= 0:
            raise CAMBError("AccuracyTarget = 0 is no longer supported (use CAMB 2.1.0 or earlier)")

    @property
    def lensing_includes_tensors(self):
        # removed option, which only worked with the old harmonic lensing method
        return False

    @lensing_includes_tensors.setter
    def lensing_includes_tensors(self, value):
        if value:
            raise CAMBError("lensing_includes_tensors is no longer supported (use correlations.lensed_cls)")

    _global_error_message = import_property(c_char * 1024, "config", "global_error_message")

    def global_error_message(self):
        return bytearray(self._global_error_message).decode("ascii").strip()

    def check_global_error(self, reference=""):
        if code := self.global_error_flag:
            self.global_error_flag = 0
            if reference:
                reference = f"Error in Fortran called from {reference}:\n"
            else:
                reference = ""
            if err := config.global_error_message():
                raise CAMBError(reference + f"{err}")
            else:
                raise CAMBError(reference + f"Error code: {code}")

    def __repr__(self):
        s = ""
        for x in dir(self):
            if x[0] != "_":
                value = getattr(self, x)
                if not callable(value):
                    s += f"{x} = {value}\n"
        return s


config = _config()

if os.environ.get("BINDER_LAUNCH_HOST"):
    config.ThreadNum = 1  # binder is very slow with more than 1 CPU, force 1 by default
