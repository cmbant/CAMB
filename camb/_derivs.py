"""
Parameter derivatives of the scalar sources and matter transfer functions, calculated by evolving the base model
together with slightly displaced models (see fortran/equations_derivs.f90).
"""

from collections.abc import Sequence
from ctypes import addressof, byref, c_char, c_double, c_int, c_void_p
from dataclasses import dataclass

import numpy as np

from . import model
from ._config import config
from .baseconfig import CAMBError, camblib
from .results import CAMBdata

# Default displacement of the displaced models, in units of the step of the neighbouring models
DEFAULT_EPS = 1e-5


@dataclass
class ScalarDerivatives:
    """
    Sources and transfer functions of a model and their derivatives with respect to np parameters. Arrays are indexed
    in the Fortran order (wavenumber index first for sources).

    Derivatives are at fixed k' = q (or q_trans): the model with the parameter changed is evaluated at wavenumber
    k'*D(base)/D(model), D = tau0 - tau_maxvis, so that the phases in the line of sight integral do not change.
    """

    q: np.ndarray  #: source wavenumbers in Mpc^-1
    tau: np.ndarray  #: conformal time of the sources in Mpc
    S: np.ndarray  #: sources, S[q, source, time]
    dS: np.ndarray  #: derivatives of the sources at fixed conformal time and k', dS[q, source, time, parameter]
    q_trans: np.ndarray  #: transfer function wavenumbers in Mpc^-1
    T: np.ndarray  #: matter transfer outputs as in MatterTransferData, T[variable, q_trans, redshift index]
    dT: (
        np.ndarray
    )  #: derivatives of the transfer outputs at fixed redshift and k', dT[variable, q_trans, redshift, parameter]
    dtau0: np.ndarray  #: derivatives of the conformal time today
    dtau_maxvis: np.ndarray  #: derivatives of the conformal time of maximum visibility
    dlnD: np.ndarray  #: derivatives of log(tau0 - tau_maxvis)
    base_sources: np.ndarray  #: S as calculated by the ordinary evolution


def _pointers(models: Sequence[CAMBdata]):
    return (c_void_p * len(models))(*[addressof(data) for data in models])


def unsupported_reason(base: CAMBdata, plus: Sequence[CAMBdata], minus: Sequence[CAMBdata]) -> str | None:
    """
    Why :func:`scalar_derivatives` cannot be used for these models, or None if it can.
    """
    if len(plus) != len(minus) or not len(plus):
        raise ValueError("plus and minus must be non-empty and of the same length")
    reason = (c_char * 128)()
    camblib.__handles_MOD_cambdata_derivativesunsupported(
        byref(base), byref(c_int(len(plus))), _pointers(plus), _pointers(minus), reason
    )
    return reason.raw.decode().strip() or None


def scalar_derivatives(
    base: CAMBdata,
    plus: Sequence[CAMBdata],
    minus: Sequence[CAMBdata],
    steps: Sequence[float],
    eps: float = DEFAULT_EPS,
) -> ScalarDerivatives:
    """
    Calculate the sources and transfer functions of base, and their derivatives with respect to parameters.

    :param base: result of get_transfer_functions(params, only_time_sources=True), whose k and time grids are used
    :param plus: for each parameter, a model with the parameter larger by steps[i], with background and thermal
        history calculated (e.g. from get_background)
    :param minus: models with the parameter smaller by steps[i]
    :param steps: the parameter steps
    :param eps: displacement of the evolved displaced models in units of the step
    :return: :class:`ScalarDerivatives`
    """
    npar = len(plus)
    reason = unsupported_reason(base, plus, minus)
    if reason:
        raise CAMBError("Parameter derivatives: " + reason)
    if len(steps) != npar:
        raise ValueError("One step is needed for each parameter")

    dims = (c_int * 5)()
    camblib.__handles_MOD_cambdata_derivativeshape(byref(base), dims)
    nq, nsrc, ntau, nqt, nz = dims
    ntransfer = model.Transfer_max

    def array(*shape):
        return np.zeros(shape, order="F")

    result = ScalarDerivatives(
        q=array(nq),
        tau=array(ntau),
        S=array(nq, nsrc, ntau),
        dS=array(nq, nsrc, ntau, npar),
        q_trans=array(nqt),
        T=array(ntransfer, nqt, nz),
        dT=array(ntransfer, nqt, nz, npar),
        dtau0=array(npar),
        dtau_maxvis=array(npar),
        dlnD=array(npar),
        base_sources=array(nq, nsrc, ntau),
    )
    h = np.array(steps, dtype=np.float64)

    function = camblib.__handles_MOD_cambdata_scalarderivatives
    function.restype = c_int
    if function(
        byref(base),
        byref(c_int(npar)),
        dims,
        _pointers(plus),
        _pointers(minus),
        h.ctypes.data_as(c_void_p),
        byref(c_double(eps)),
        *[
            x.ctypes.data_as(c_void_p)
            for x in (
                result.q,
                result.tau,
                result.q_trans,
                result.S,
                result.dS,
                result.T,
                result.dT,
                result.dtau0,
                result.dtau_maxvis,
                result.dlnD,
                result.base_sources,
            )
        ],
    ):
        config.check_global_error("scalar_derivatives")
    return result
