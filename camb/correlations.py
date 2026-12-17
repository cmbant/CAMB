r"""
Functions to transform CMB angular power spectra into correlation functions (cl2corr)
and vice versa (corr2cl), and calculate lensed power spectra from unlensed ones.

The lensed power spectrum functions are not intended to replace those calculated by default when getting CAMB results,
but may be useful for tests, e.g. using different lensing potential power spectra, partially-delensed
lensing power spectra, etc.

These functions are all pure python/scipy, and operate and return cls including
factors :math:`\ell(\ell+1)/2\pi` (for CMB) and :math:`[L(L+1)]^2/2\pi` (for lensing).

A. Lewis December 2016
"""

import os.path as osp
from functools import cache
from itertools import product
from math import comb, factorial
from typing import NamedTuple

import numpy as np
from scipy.interpolate import make_interp_spline
from scipy.special import gammaln, ive

try:
    from scipy.special import legendre_p_all

    def legendrep(n, z):
        return legendre_p_all(n, z, diff_n=1)

except ImportError:
    from scipy.special import lpn as legendrep


try:
    from .mathutils import gauss_legendre, legendre_polynomials
except ImportError:
    # use np.polynomial.legendre/scipy if can't load fast native (so can use module without compiling camb)
    # Fortran versions are much faster than current np.polynomial and per-point scipy
    gauss_legendre = None  # type: ignore
    legendre_polynomials = None  # type: ignore

_gauss_legendre_cache: dict[int, tuple[np.ndarray, np.ndarray]] = {}
_lensing_template_cache = None

# as Fortran config: multipole range of the high-L template data, and the range it is continued to (for the lensing
# potential needed by lensed C_l at output L up to about _template_data_lmax)
_template_data_lmax = 8000
_template_lmax = 20000
_template_phi_index_dl = 1000
_template_cl_slope_dl = 500


def _lensing_template():
    """
    High-L template TT, EE, BB, TE, PP (as Fortran CheckLoadedHighLTemplate): the data to L=_template_data_lmax,
    continued to _template_lmax with [L(L+1)]^2 C_L^phi/2pi a power law in L and the unlensed C_l decaying
    exponentially, with slopes from the last few hundred L of the data.
    """
    global _lensing_template_cache
    if _lensing_template_cache is None:
        template = osp.join(osp.dirname(__file__), "HighLExtrapTemplate_lenspotentialCls.dat")
        if not osp.exists(template):
            template = osp.abspath(
                osp.join(osp.dirname(__file__), "..", "fortran", "HighLExtrapTemplate_lenspotentialCls.dat")
            )
        data = np.loadtxt(template)
        data = data[data[:, 0] <= _template_data_lmax]
        lt = _template_data_lmax
        if int(data[-1, 0]) < lt:
            raise ValueError(f"High-L lensing template must go to L={lt}")
        template_cls = np.zeros((_template_lmax + 1, 5))
        ell = data[:, 0].astype(int)
        template_cls[ell, :4] = data[:, 1:5]
        template_cls[ell, 4] = data[:, 5]
        tt_lo, tt_hi = template_cls[lt - _template_cl_slope_dl, 0], template_cls[lt, 0]
        cl_slope = min(-1e-4, np.log(tt_hi / tt_lo) / _template_cl_slope_dl) if tt_lo > 0 and tt_hi > 0 else -0.002
        phi_lo, phi_hi = template_cls[lt - _template_phi_index_dl, 4], template_cls[lt, 4]
        phi_index = (
            min(-1.0, np.log(phi_hi / phi_lo) / np.log(lt / (lt - _template_phi_index_dl)))
            if phi_lo > 0 and phi_hi > 0
            else -2.0
        )
        ell = np.arange(lt + 1, _template_lmax + 1)
        template_cls[lt + 1 :, :4] = template_cls[lt, :4] * np.exp(cl_slope * (ell - lt))[:, None]
        template_cls[lt + 1 :, 4] = template_cls[lt, 4] * (ell / lt) ** phi_index
        template_cls.flags.writeable = False
        _lensing_template_cache = template_cls
    return _lensing_template_cache


def _fit_template_tail(
    cls, lcut, lmax, s, template, fit_window=600, min_fit_l=200, max_shift=40, blend_l=150.0, max_slope=3e-3
):
    """
    TT, EE, TE for lcut < L <= lmax from the high-L template at (L - shift)/s, fitted to cls over the last
    (up to) fit_window multipoles below lcut, as Fortran FitTemplateTail (see there for the method).
    Returns None if lcut is too low to fit, the fit window extends beyond the template, or the template is not
    positive where it is fitted.
    """
    l0 = max(min_fit_l, lcut - min(fit_window, lcut - min_fit_l))
    if lcut - l0 < 100 or (lcut + max_shift + 1) / s >= _template_data_lmax - 1:
        return None
    ls = np.arange(l0, lcut + 1, dtype=np.float64)
    tt, ee, te = cls[l0 : lcut + 1, 0], cls[l0 : lcut + 1, 1], cls[l0 : lcut + 1, 3]
    if np.any(tt <= 0) or np.any(ee <= 0):
        return None
    template_ell = np.arange(template.shape[0])
    lt_hi = min(template.shape[0] - 1, int((lcut + max_shift + 1) / s) + 1)
    lt_lo = max(2, min(lt_hi, int((l0 - max_shift - 1) / s)))
    if np.any(template[lt_lo : lt_hi + 1, :2] <= 0):
        return None

    def tmpl(lt, ix):
        return np.interp(np.minimum(lt, template_ell[-1]), template_ell, template[:, ix])

    x = ls - lcut
    n = len(x)
    sx, sxx = np.sum(x), np.sum(x**2)

    def log_ratio_fit(col, delta):
        y = np.log(cls[l0 : lcut + 1, col] / tmpl((ls - delta) / s, col))
        sy, sxy = np.sum(y), np.sum(x * y)
        b = (n * sxy - sx * sy) / (n * sxx - sx**2)
        c0 = (sy - b * sx) / n
        return c0, b, np.sum((y - c0 - b * x) ** 2), y[-1] - c0

    rss = [log_ratio_fit(1, float(i))[2] for i in range(-max_shift, max_shift + 1)]
    ee_shift = float(np.argmin(rss) - max_shift)
    if abs(ee_shift) < max_shift:
        r = [log_ratio_fit(1, ee_shift + i)[2] for i in (-1, 0, 1)]
        den = r[0] - 2 * r[1] + r[2]
        if den > 0:
            ee_shift += (r[0] - r[2]) / (2 * den)
    ell = np.arange(lcut + 1, lmax + 1, dtype=np.float64)
    w = np.exp(-(ell - lcut) / blend_l)
    tail = np.empty((len(ell), 3))
    for k, shift in ((0, 0.0), (1, ee_shift)):
        c0, b, _, jump = log_ratio_fit(k, shift)
        b = min(max_slope, max(-max_slope, b))
        tail[:, k] = tmpl((ell - shift) / s, k) * np.exp(c0 + b * (ell - lcut) + jump * w)

    def te_basis(lt):
        def r(lt):
            # template correlation coefficient (zero where the template EE is not positive)
            ttee = tmpl(lt, 0) * tmpl(lt, 1)
            return np.clip(tmpl(lt, 3) / np.sqrt(np.where(ttee > 0, ttee, 1.0)), -1, 1) * (ttee > 0)

        return np.stack([r(lt), r(lt + 0.5 / s) - r(lt - 0.5 / s), np.ones_like(lt)], axis=-1)

    basis = te_basis((ls - ee_shift) / s)
    r_model = te / np.sqrt(tt * ee)
    coef = np.linalg.solve(basis.T @ basis, basis.T @ r_model)
    r_jump = r_model[-1] - basis[-1] @ coef
    r_pred = np.clip(te_basis((ell - ee_shift) / s) @ coef + r_jump * w, -0.99, 0.99)
    tail[:, 2] = r_pred * np.sqrt(np.maximum(0.0, tail[:, 0] * tail[:, 1]))
    return tail


def _fit_phi_tail(clpp, lcut, lmax, template, fit_window=600, min_fit_l=200, blend_l=150.0, max_index=3.0):
    """
    Lensing potential for lcut < L <= lmax from the high-L template, with log(clpp/template) fitted by a straight
    line in log(L) over the last (up to) fit_window multipoles below lcut, as Fortran FitPhiTail.
    Returns None if lcut is too low to fit or beyond the (extended) template, or the spectra are not positive.
    """
    l0 = max(min_fit_l, lcut - min(fit_window, lcut - min_fit_l))
    if lcut - l0 < 100 or lcut >= _template_lmax:
        return None
    if np.any(clpp[l0 : lcut + 1] <= 0) or np.any(template[l0 : lmax + 1, 4] <= 0):
        return None
    x = np.log(np.arange(l0, lcut + 1, dtype=np.float64) / lcut)
    y = np.log(clpp[l0 : lcut + 1] / template[l0 : lcut + 1, 4])
    n, sx, sxx, sy, sxy = len(x), np.sum(x), np.sum(x**2), np.sum(y), np.sum(x * y)
    b = (n * sxy - sx * sy) / (n * sxx - sx**2)
    c0 = (sy - b * sx) / n
    jump = y[-1] - c0
    b = min(max_index, max(-max_index, b))
    xe = np.arange(1, lmax - lcut + 1, dtype=np.float64)
    return template[lcut + 1 : lmax + 1, 4] * np.exp(c0 + b * np.log1p(xe / lcut) + jump * np.exp(-xe / blend_l))


def _extrapolate_lensing_inputs(cls, clpp, lmax, template_l_scale=1.0):
    cls_lmax = cls.shape[0] - 1
    clpp_lmax = clpp.shape[0] - 1
    if lmax <= cls_lmax and lmax <= clpp_lmax:
        return cls, clpp

    template = _lensing_template()
    if lmax >= template.shape[0]:
        raise ValueError(f"High-L lensing template only goes to lmax={template.shape[0] - 1}")

    cls_out = np.zeros((lmax + 1, 4), dtype=np.float64)
    cls_out[: min(cls_lmax, lmax) + 1] = cls[: min(cls_lmax, lmax) + 1]
    clpp_out = np.zeros(lmax + 1, dtype=np.float64)
    clpp_out[: min(clpp_lmax, lmax) + 1] = clpp[: min(clpp_lmax, lmax) + 1]

    if lmax > cls_lmax:
        if cls_lmax < 2:
            raise ValueError("CMB cls must include l>=2 to extrapolate with the high-L template")
        # TT, EE and TE template, with acoustic peaks at about L/template_l_scale, fitted to the supplied cls
        # below cls_lmax (as Fortran PrepareLensedCLSpectra)
        tail = _fit_template_tail(cls, cls_lmax, lmax, template_l_scale, template)
        if tail is None:
            # too few multipoles to fit, or template not usable for a fit: rescale to match the supplied cls at
            # cls_lmax (as Fortran, using the TT template shape for EE where the template EE is inconsistent)
            ell = np.arange(cls_lmax, lmax + 1) / template_l_scale
            template_ell = np.arange(template.shape[0])
            tail = np.stack([np.interp(ell, template_ell, template[:, ix]) for ix in (0, 1, 3)], axis=1)
            tt, ee, te = cls_out[cls_lmax, 0], cls_out[cls_lmax, 1], cls_out[cls_lmax, 3]
            tt_scale = tt / tail[0, 0]
            if not tail[0, 1] / tail[0, 0] > 0.2 * ee / tt:
                ee_scale = ee / tail[0, 0]
                r_cut = np.clip(te / np.sqrt(max(tt * ee, np.finfo(float).tiny)), -0.99, 0.99)
                tail = tail[1:]
                tt_tail, ee_tail = tail[:, 0] * tt_scale, tail[:, 0] * ee_scale
                decay = np.exp(-np.arange(1, lmax - cls_lmax + 1) / 150.0)
                tail = np.stack([tt_tail, ee_tail, r_cut * decay * np.sqrt(tt_tail * ee_tail)], axis=1)
            else:
                ee_scale = ee / tail[0, 1]
                te_scale = np.sqrt(max(0.0, tt_scale * ee_scale))
                tail = tail[1:] * [tt_scale, ee_scale, te_scale]
        cls_out[cls_lmax + 1 :, [0, 1, 3]] = tail
        cls_out[cls_lmax + 1 :, 2] = template[cls_lmax + 1 : lmax + 1, 2]

    if lmax > clpp_lmax:
        if clpp_lmax < 2:
            raise ValueError("clpp must include l>=2 to extrapolate with the high-L template")
        tail = _fit_phi_tail(clpp, clpp_lmax, lmax, template)
        if tail is None:
            # too few multipoles to fit: rescale to match clpp at clpp_lmax
            clpp_scale = clpp_out[clpp_lmax] / template[clpp_lmax, 4] if template[clpp_lmax, 4] > 0 else 0.0
            tail = template[clpp_lmax + 1 : lmax + 1, 4] * clpp_scale
        clpp_out[clpp_lmax + 1 :] = tail

    return cls_out, clpp_out


def _cached_gauss_legendre(npoints, cache=True):
    if cache and npoints in _gauss_legendre_cache:
        return _gauss_legendre_cache[npoints]
    else:
        if gauss_legendre is not None:
            xvals = np.empty(npoints)
            weights = np.empty(npoints)
            gauss_legendre(xvals, weights, npoints)
            xvals.flags.writeable = False
            weights.flags.writeable = False
        else:
            xvals, weights = np.polynomial.legendre.leggauss(npoints)
        if cache:
            _gauss_legendre_cache[npoints] = xvals, weights
        return xvals, weights


def _apodize_theta_width(theta_max, lmax, apodize_point_width):
    if theta_max is None or apodize_point_width <= 0:
        return 0.0
    return min(theta_max, 4.8 * float(apodize_point_width) * np.pi / lmax)


def _c2_apodized_weight(weight, theta, theta_max, apodize_theta_width):
    if apodize_theta_width <= 0 or theta <= theta_max - apodize_theta_width:
        return weight
    taper = np.clip((theta_max - theta) / apodize_theta_width, 0.0, 1.0)
    return weight * taper**3 * (10.0 + taper * (-15.0 + 6.0 * taper))


def _low_l_ee_taper(lmax):
    # Smoothstep from zero at l=2 to one at l>=20, matching the Fortran LowLEELensingTaper.
    # Used to remove the reionization-bump EE from the lensing kernel, whose low-L lensed
    # BB contribution is otherwise window-sensitive with a truncated integration range.
    taper = np.clip((np.arange(2, lmax + 1, dtype=np.float64) - 2) / 18, 0, 1)
    return taper**2 * (3 - 2 * taper)


def legendre_funcs(lmax, x, m=(0, 2), lfacs=None, lfacs2=None, lrootfacs=None):
    r"""
    Utility function to return array of Legendre and :math:`d_{mn}` functions for all :math:`\ell` up to lmax.
    Note that :math:`d_{mn}` arrays start at :math:`\ell_{\rm min} = \max(m,n)`, so returned arrays are different sizes

    :param lmax: maximum :math:`\ell`
    :param x: scalar value of :math:`\cos(\theta)` at which to evaluate
    :param m: m values to calculate :math:`d_{m,n}`, etc. as relevant
    :param lfacs: optional pre-computed :math:`\ell(\ell+1)` float array
    :param lfacs2: optional pre-computed :math:`(\ell+2)*(\ell-1)` float array
    :param lrootfacs: optional pre-computed sqrt(lfacs*lfacs2) array
    :return: :math:`(P,P'),(d_{11},d_{-1,1}), (d_{20}, d_{22}, d_{2,-2})` as requested, where P starts
             at :math:`\ell=0`, but spin functions start at :math:`\ell=\ell_{\rm min}`
    """
    if legendre_polynomials is not None:
        allP, alldP = legendre_polynomials(x, lmax)
    else:
        allP, alldP = legendrep(lmax, x)
    # Polarization functions all start at L=2
    fac1 = 1 - x
    fac2 = 1 + x
    res = []
    if 0 in m:
        res.append((allP, alldP))

    if 1 in m:
        lfacs1 = np.arange(1, lmax + 1, dtype=np.float64)
        lfacs1 *= 1 + lfacs1
        d11 = fac1 * alldP[1:] / lfacs1 + allP[1:]
        dm11 = fac2 * alldP[1:] / lfacs1 - allP[1:]
        res.append((d11, dm11))

    if 2 in m:
        if lfacs is None:
            ls = np.arange(2, lmax + 1, dtype=np.float64)
            lfacs = ls * (ls + 1)
            lfacs2 = (ls + 2) * (ls - 1)
            lrootfacs = np.sqrt(lfacs * lfacs2)
        P = allP[2:]
        dP = alldP[2:]

        fac = fac1 / fac2
        d22 = (((4 * x - 8) / fac2 + lfacs) * P + 4 * fac * (fac2 + (x - 2) / lfacs) * dP) / lfacs2
        if x > 0.998:
            # for stability use series at small angles (thanks Pavel Motloch)
            d2m2 = np.empty(lmax - 1)
            indser = int(np.sqrt((400.0 + 3 / (1 - x**2)) / 150)) - 1
            d2m2[indser:] = (
                (lfacs[indser:] - (4 * x + 8) / fac1) * P[indser:]
                + 4 / fac * (-fac1 + (x + 2) / lfacs[indser:]) * dP[indser:]
            ) / lfacs2[indser:]
            sin2 = 1 - x**2
            d2m2[:indser] = lfacs[:indser] * lfacs2[:indser] * sin2**2 / 7680 * (20 + sin2 * (16 - lfacs[:indser]))
        else:
            d2m2 = ((lfacs - (4 * x + 8) / fac1) * P + 4 / fac * (-fac1 + (x + 2) / lfacs) * dP) / lfacs2
        d20 = (2 * x * dP - lfacs * P) / lrootfacs
        res.append((d20, d22, d2m2))

    return res


def cl2corr(cls, xvals, lmax=None):
    r"""
    Get the correlation function from the power spectra, evaluated at points cos(theta) = xvals.
    Use roots of Legendre polynomials (np.polynomial.legendre.leggauss) for accurate back integration with corr2cl.
    Note currently does not work at xvals=1 (can easily calculate that as special case!).

    :param cls: 2D array cls(L,ix), with L (:math:`\equiv \ell`) starting at zero and ix-0,1,2,3 in
                order TT, EE, BB, TE. cls should include :math:`\ell(\ell+1)/2\pi` factors.
    :param xvals: array of :math:`\cos(\theta)` values at which to calculate correlation function.
    :param lmax: optional maximum L to use from the cls arrays
    :return: 2D array of corrs[i, ix], where ix=0,1,2,3 are T, Q+U, Q-U and cross
    """

    if lmax is None:
        lmax = cls.shape[0] - 1
    xvals = np.asarray(xvals)
    ls = np.arange(0, lmax + 1, dtype=np.float64)
    corrs = np.zeros((len(xvals), 4))
    lfacs = ls * (ls + 1)
    lfacs[0] = 1
    facs = (2 * ls + 1) / (4 * np.pi) * 2 * np.pi / lfacs

    ct = facs * cls[: lmax + 1, 0]
    # For polarization, all arrays start at 2
    cp = facs[2:] * (cls[2 : lmax + 1, 1] + cls[2 : lmax + 1, 2])
    cm = facs[2:] * (cls[2 : lmax + 1, 1] - cls[2 : lmax + 1, 2])
    cc = facs[2:] * cls[2 : lmax + 1, 3]
    ls = ls[2:]
    lfacs = lfacs[2:]
    lfacs2 = (ls + 2) * (ls - 1)
    lrootfacs = np.sqrt(lfacs * lfacs2)
    for i, x in enumerate(xvals):
        (P, _), (d20, d22, d2m2) = legendre_funcs(lmax, x, [0, 2], lfacs, lfacs2, lrootfacs)
        corrs[i, 0] = np.dot(ct, P)  # T
        corrs[i, 1] = np.dot(cp, d22)  # Q+U
        corrs[i, 2] = np.dot(cm, d2m2)  # Q-U
        corrs[i, 3] = np.dot(cc, d20)  # cross

    return corrs


def gauss_legendre_correlation(cls, lmax=None, sampling_factor=1):
    r"""
    Transform power spectrum cls into correlation functions evaluated at the
    roots of the Legendre polynomials for Gauss-Legendre quadrature. Returns correlation function array,
    evaluation points and weights.
    Result can be passed to corr2cl for accurate back transform.

    :param cls: 2D array cls(L,ix), with L (:math:`\equiv \ell`) starting at zero and ix=0,1,2,3 in
                order TT, EE, BB, TE. Should include :math:`\ell(\ell+1)/2\pi` factors.
    :param lmax: optional maximum L to use
    :param sampling_factor: uses Gauss-Legendre with degree lmax*sampling_factor+1
    :return: corrs, xvals, weights; corrs[i, ix] is 2D array where ix=0,1,2,3 are T, Q+U, Q-U and cross
    """

    if lmax is None:
        lmax = cls.shape[0] - 1
    xvals, weights = _cached_gauss_legendre(int(sampling_factor * lmax) + 1)
    return cl2corr(cls, xvals, lmax), xvals, weights


def corr2cl(corrs, xvals, weights, lmax):
    r"""
    Transform from correlation functions to power spectra.
    Note that using cl2corr followed by corr2cl is generally very accurate (< 1e-5 relative error) if
    xvals, weights = np.polynomial.legendre.leggauss(lmax+1)

    :param corrs: 2D array, corrs[i, ix], where ix=0,1,2,3 are T, Q+U, Q-U and cross
    :param xvals: values of :math:`\cos(\theta)` at which corrs stores values
    :param weights: weights for integrating each point in xvals. Typically from np.polynomial.legendre.leggauss
    :param lmax: maximum :math:`\ell` to calculate :math:`C_\ell`
    :return: array of power spectra, cl[L, ix], where L starts at zero and ix=0,1,2,3 in order TT, EE, BB, TE.
      They include :math:`\ell(\ell+1)/2\pi` factors.
    """
    # For polarization, all arrays start at 2
    ls = np.arange(2, lmax + 1, dtype=np.float64)
    lfacs = ls * (ls + 1)
    lfacs2 = (ls + 2) * (ls - 1)
    lrootfacs = np.sqrt(lfacs * lfacs2)
    cls = np.zeros((lmax + 1, 4))
    for i, (x, weight) in enumerate(zip(xvals, weights)):
        (P, _), (d20, d22, d2m2) = legendre_funcs(lmax, x, [0, 2], lfacs, lfacs2, lrootfacs)
        cls[:, 0] += (weight * corrs[i, 0]) * P
        T2 = (corrs[i, 1] * weight / 2) * d22
        T4 = (corrs[i, 2] * weight / 2) * d2m2
        cls[2:, 1] += T2 + T4
        cls[2:, 2] += T2 - T4
        cls[2:, 3] += (weight * corrs[i, 3]) * d20

    cls[1, :] *= 2
    cls[2:, :] = (cls[2:, :].T * lfacs).T

    return cls


def lensing_correlations(clpp, xvals, lmax=None, return_cgl=False):
    r"""
    Get the :math:`\sigma^2(x)` and :math:`C_{{\rm gl},2}(x)` functions from the lensing power spectrum

    :param clpp: array of :math:`[L(L+1)]^2 C_L^{\phi\phi}/2\pi` lensing potential power spectrum (zero based)
    :param xvals: array of :math:`\cos(\theta)` values at which to calculate correlation function.
    :param lmax: optional maximum L to use from the clpp array
    :param return_cgl: also return :math:`C_{\rm gl}(x)`, the common-mode deflection correlator, which
        comes for free from :math:`\sigma^2(x) = C_{\rm gl}(0)-C_{\rm gl}(x)`. The
        kernels in this module use it in different ways: LC1 retains it through ``sigma2``, while
        LC2 and exact-rotation backends also use the explicit common-mode correlator.
    :return: array of :math:`\sigma^2(x)`, array of :math:`C_{{\rm gl},2}(x)`, and if ``return_cgl``
        also array of :math:`C_{\rm gl}(x)`
    """
    if lmax is None:
        lmax = clpp.shape[0] - 1
    elif lmax >= clpp.shape[0]:
        raise ValueError("lmax must be less than the length of clpp")
    xvals = np.asarray(xvals)
    shape = xvals.shape
    xvals = np.atleast_1d(xvals)
    ls = np.arange(1, lmax + 1, dtype=np.float64)
    cldd = clpp[1 : lmax + 1] / (ls * (ls + 1))
    cphil3 = (2 * ls + 1) * cldd / 2  # (2*L+1)L(L+1)/4pi C_phi_phi
    sigmasq = np.zeros(xvals.shape)
    Cg2 = np.zeros(xvals.shape)
    llp1 = ls * (ls + 1)
    for i, x in enumerate(xvals):
        P, dP = legendrep(lmax, x)
        fac1 = 1 - x
        fac2 = 1 + x
        d_11 = fac1 * dP[1:] / llp1 + P[1:]
        d_m11 = fac2 * dP[1:] / llp1 - P[1:]
        sigmasq[i] = np.dot(1 - d_11, cphil3)
        Cg2[i] = np.dot(d_m11, cphil3)
    if return_cgl:
        return sigmasq.reshape(shape), Cg2.reshape(shape), (np.sum(cphil3) - sigmasq).reshape(shape)
    return sigmasq.reshape(shape), Cg2.reshape(shape)


def lensing_R(clpp, lmax=None):
    r"""
    Get :math:`R \equiv \frac{1}{2} \langle |\nabla \phi|^2\rangle`

    :param clpp: array of :math:`[L(L+1)]^2 C_L^{\phi\phi}/2\pi` lensing potential power spectrum
    :param lmax: optional maximum L to use from the cls arrays
    :return: R
    """
    if lmax is None:
        lmax = clpp.shape[0] - 1
    elif lmax >= clpp.shape[0]:
        raise ValueError("lmax must be less than the length of clpp")
    ls = np.arange(1, lmax + 1, dtype=np.float64)
    cldd = clpp[1 : lmax + 1] / (ls * (ls + 1))
    cphil3 = (2 * ls + 1) * cldd / 4
    return np.sum(cphil3)


def lensed_correlations(
    cls,
    clpp,
    xvals,
    weights=None,
    lmax=None,
    delta=False,
    theta_max=None,
    apodize_point_width=10,
    low_l_ee_taper=False,
):
    r"""
    Get the lensed correlation function from the unlensed power spectra, evaluated at
    points :math:`\cos(\theta)` = xvals.
    Use roots of Legendre polynomials (np.polynomial.legendre.leggauss) for accurate back integration with corr2cl.
    Note currently does not work at xvals=1 (can easily calculate that as special case!).

    To get the lensed cls efficiently, set weights to the integral weights for each x value, then function returns
    lensed correlations and lensed cls.

    Uses the non-perturbative curved-sky results from Eqs 9.12 and 9.16-9.18 of
    `astro-ph/0601594 <https://arxiv.org/abs/astro-ph/0601594>`_, to second order in :math:`C_{{\rm gl},2}`

    :param cls: 2D array of unlensed cls(L,ix), with L (:math:`\equiv\ell`) starting at zero and ix=0,1,2,3 in
                order TT, EE, BB, TE. cls should include :math:`\ell(\ell+1)/2\pi` factors.
    :param clpp: array of :math:`[L(L+1)]^2 C_L^{\phi\phi}/2\pi` lensing potential power spectrum (zero based)
    :param xvals: array of :math:`\cos(\theta)` values at which to calculate correlation function.
    :param weights: if given also return lensed :math:`C_\ell`, otherwise just lensed correlations
    :param lmax: optional maximum L to use from the cls arrays
    :param delta: if true, calculate the difference between lensed and unlensed (default False)
    :param theta_max: maximum angle (in radians) to keep in the correlation functions
    :param apodize_point_width: scale factor for the fixed-angle C2 apodization at the truncation cut;
        the default corresponds to a transition width of about 48*pi/lmax
    :param low_l_ee_taper: smoothly taper the reionization-bump EE (l<20) out of the lensing kernel, matching
        the Fortran short-range convention; otherwise its low-L lensed BB is window-sensitive when theta_max is set
    :return: 2D array of corrs[i, ix], where ix=0,1,2,3 are T, Q+U, Q-U and cross;
        if weights is not None, then return corrs, lensed_cls
    """

    if lmax is None:
        lmax = cls.shape[0] - 1
    xvals = np.asarray(xvals)
    ls = np.arange(0, lmax + 1, dtype=np.float64)
    lfacs = ls * (ls + 1)
    lfacsall = lfacs.copy()
    lfacs[0] = 1
    cldd = clpp[1 : lmax + 1] / lfacs[1:]
    cphil3 = (2 * ls[1:] + 1) * cldd / 2  # (2*L+1)L(L+1)/4pi C_phi_phi
    facs = (2 * ls + 1) / (4 * np.pi) * 2 * np.pi / lfacs

    ct = facs * cls[: lmax + 1, 0]
    # For polarization, all arrays start at 2
    ee = cls[2 : lmax + 1, 1]
    if low_l_ee_taper:
        # taper only the convolution kernel; any unlensed EE added back is unchanged
        ee = ee * _low_l_ee_taper(lmax)
    cp = facs[2:] * (ee + cls[2 : lmax + 1, 2])
    cm = facs[2:] * (ee - cls[2 : lmax + 1, 2])
    cc = facs[2:] * cls[2 : lmax + 1, 3]
    ls = ls[2:]
    lfacs = lfacs[2:]
    lfacs2 = (ls + 2) * (ls - 1)
    lrootfacs = np.sqrt(lfacs * lfacs2)
    rootfac1 = np.sqrt(lfacs2)
    rootfac2 = np.sqrt((ls[1:] + 3) * (ls[1:] - 2))
    rootrat = lfacs2[1:] / rootfac1[1:] / rootfac2
    rootfac3 = np.sqrt((ls[2:] - 3) * (ls[2:] + 4))
    if weights is not None:
        lensedcls = np.zeros((lmax + 1, 4))
    if delta:
        delta_diff = 1
    else:
        delta_diff = 0

    if theta_max is not None:
        xmin = np.cos(theta_max)
        imin = np.searchsorted(xvals, xmin)  # assume xvals sorted
        apodize_theta_width = _apodize_theta_width(theta_max, lmax, apodize_point_width)
    else:
        imin = 0
        apodize_theta_width = 0.0

    corrs = np.zeros((len(xvals[imin:]), 4))

    for i, x in enumerate(xvals[imin:]):
        (P, dP), (d11, dm11), (d20, d22, d2m2) = legendre_funcs(lmax, x, [0, 1, 2], lfacs, lfacs2, lrootfacs)
        sigma2 = np.dot(1 - d11, cphil3)
        Cg2 = np.dot(dm11, cphil3)

        c2fac = lfacsall[1:] * Cg2 / 2
        c2fac2 = c2fac[1:] ** 2
        fac = np.exp(-lfacsall * sigma2 / 2)
        difffac = fac - delta_diff
        f = ct * fac
        # T (don't really need the term second order Cg2 here, but include for consistency)
        corrs[i, 0] = (
            np.dot(ct * difffac, P)
            + np.dot(f[1:], c2fac * (dm11 + c2fac * P[1:] / 4))
            + np.dot(f[2:], c2fac2 * d2m2) / 4
        )
        sinth = np.sqrt(1 - x**2)
        sinfac = 4 / sinth
        fac1 = 1 - x
        fac2 = 1 + x
        d1m2 = sinth / rootfac1 * (dP[2:] - 2 / fac1 * dm11[1:])
        d12 = sinth / rootfac1 * (dP[2:] - 2 / fac2 * d11[1:])
        d1m3 = -(x + 0.5) * sinfac * d1m2[1:] / rootfac2 - rootrat * dm11[2:]
        d2m3 = (-fac2 * d2m2[1:] * sinfac - rootfac1[1:] * d1m2[1:]) / rootfac2
        d3m3 = (-(x + 1.5) * d2m3 * sinfac - rootfac1[1:] * d1m3) / rootfac2
        d13 = (x - 0.5) * sinfac * d12[1:] / rootfac2 - rootrat * d11[2:]
        d04 = ((-lfacs[2:] + (18 * x**2 + 6) / sinth**2) * d20[2:] - 6 * x * lfacs2[2:] * dP[4:] / lrootfacs[2:]) / (
            rootfac2[1:] * rootfac3
        )
        d2m4 = (-(6 * x + 4) / sinth * d2m3[1:] - rootfac2[1:] * d2m2[2:]) / rootfac3
        d4m4 = (-7 / 5.0 * (lfacs[2:] - 6) * d2m2[2:] + 12 / 5.0 * (-lfacs[2:] + (9 * x + 26) / fac1) * d3m3[1:]) / (
            lfacs[2:] - 12
        )
        # + (second order Cg2 terms are needed for <1% accuracy on BB)
        f = cp * fac[2:]
        corrs[i, 1] = (
            np.dot(cp * difffac[2:], d22)
            + np.dot(f[1:], c2fac[2:] * d13)
            + (np.dot(f, c2fac2 * d22) + np.dot(f[2:], c2fac2[2:] * d04)) / 4
        )
        # -
        f = cm * fac[2:]
        corrs[i, 2] = (
            np.dot(cm * difffac[2:], d2m2)
            + (np.dot(f, c2fac[1:] * dm11[1:]) + np.dot(f[1:], c2fac[2:] * d3m3)) / 2
            + (np.dot(f, c2fac2 * (2 * d2m2 + P[2:])) + np.dot(f[2:], c2fac2[2:] * d4m4)) / 8
        )

        # cross
        f = cc * fac[2:]
        corrs[i, 3] = (
            np.dot(cc * difffac[2:], d20)
            + (np.dot(f, c2fac[1:] * d11[1:]) + np.dot(f[1:], c2fac[2:] * d1m3)) / 2
            + (3 * np.dot(f, c2fac2 * d20) + np.dot(f[2:], c2fac2[2:] * d2m4)) / 8
        )
        if weights is not None:
            weight = weights[i + imin]
            if apodize_theta_width > 0.0:
                weight = _c2_apodized_weight(weight, np.arccos(x), theta_max, apodize_theta_width)

            lensedcls[:, 0] += (weight * corrs[i, 0]) * P
            T2 = (corrs[i, 1] * weight / 2) * d22
            T4 = (corrs[i, 2] * weight / 2) * d2m2
            lensedcls[2:, 1] += T2 + T4
            lensedcls[2:, 2] += T2 - T4
            lensedcls[2:, 3] += (weight * corrs[i, 3]) * d20

    if weights is not None:
        lensedcls[1, :] *= 2
        lensedcls[2:, :] = (lensedcls[2:, :].T * lfacs).T
        return corrs, lensedcls
    else:
        return corrs


def lensed_cls(
    cls,
    clpp,
    lmax=None,
    lmax_lensed=None,
    sampling_factor=1.4,
    delta_cls=False,
    theta_max=np.pi / 32,
    apodize_point_width=10,
    leggaus=True,
    cache=True,
    use_lensing_template=False,
    low_l_ee_taper=False,
    template_l_scale=1.0,
):
    r"""
    Get the lensed power spectra from the unlensed power spectra and the lensing potential power.
    Uses the non-perturbative curved-sky results from Eqs 9.12 and 9.16-9.18 of
    `astro-ph/0601594 <https://arxiv.org/abs/astro-ph/0601594>`_, to second order in :math:`C_{{\rm gl},2}`.

    Correlations are calculated for Gauss-Legendre integration if leggaus=True; this slows it by several seconds,
    but will be must faster on subsequent calls with the same lmax*sampling_factor.
    If Gauss-Legendre is not used, sampling_factor needs to be about 2 times larger for same accuracy.

    For a reference implementation with the full integral range and no apodization set theta_max=None.

    By default this function does not pad high :math:`\ell` with a smooth fit; for accurate results it should be
    called with lmax high enough that input cls are effectively band limited (lmax >= 2500, or higher for accurate
    BB to small scales). Set ``use_lensing_template=True`` to extend inputs above their supplied maximum using
    CAMB's high-L lensing template, matching the Fortran lensing convention.
    Usually lmax truncation errors are far larger than other numerical errors for lmax<4000.
    For a faster result use get_lensed_cls_with_spectrum.

    :param cls: 2D array of unlensed cls(L,ix), with L starting at zero and ix=0,1,2,3 in order TT, EE, BB, TE.
        cls should include :math:`\ell(\ell+1)/2\pi` factors.
    :param clpp: array of :math:`[L(L+1)]^2 C_L^{\phi\phi}/2\pi` lensing potential power spectrum (zero based)
    :param lmax: optional maximum L to use from the cls arrays
    :param lmax_lensed: optional maximum L for the returned cl array (lmax_lensed <= lmax)
    :param sampling_factor: npoints = int(sampling_factor*lmax)+1
    :param delta_cls: if true, return the difference between lensed and unlensed (optional, default False)
    :param theta_max: maximum angle (in radians) to keep in the correlation functions; default: pi/32
    :param apodize_point_width: if theta_max is set, scale the fixed-angle C2 apodization around the cut;
        the default corresponds to a transition width of about 48*pi/lmax
    :param leggaus: whether to use Gauss-Legendre integration (default True)
    :param cache: if leggaus = True, set cache to save the x values and weights between calls (most of the time)
    :param use_lensing_template: if True, allow lmax above the input arrays by extrapolating TT, EE, TE and PP
        with the bundled high-L template scaled at the last supplied multipole
    :param template_l_scale: if use_lensing_template, evaluate the TT, EE and TE template at about L/template_l_scale
        (with the template then fitted to the supplied cls over the last few hundred L),
        aligning its acoustic peaks with the model's; use :meth:`~.results.CAMBdata.lensing_template_l_scale`
        to match the Fortran code
    :param low_l_ee_taper: smoothly taper the reionization-bump EE (l<20) out of the lensing kernel, matching
        the Fortran short-range convention; otherwise its low-L lensed BB is window-sensitive when theta_max is set
    :return: 2D array of cls[L, ix], with L starting at zero and ix=0,1,2,3 in order TT, EE, BB, TE.
        cls include :math:`\ell(\ell+1)/2\pi` factors.
    """
    if lmax is None:
        lmax = cls.shape[0] - 1
    cls = np.asarray(cls)
    clpp = np.asarray(clpp)
    if cls.ndim == 2 and cls.shape[1] > 4:
        # only TT, EE, BB, TE columns are used; tolerate extra trailing columns
        cls = cls[:, :4]
    if use_lensing_template:
        cls, clpp = _extrapolate_lensing_inputs(cls, clpp, lmax, template_l_scale)
    elif lmax >= cls.shape[0] or lmax >= clpp.shape[0]:
        raise ValueError("lmax is larger than the input arrays; set use_lensing_template=True to extrapolate")
    npoints = int(sampling_factor * lmax) + 1
    if leggaus:
        xvals, weights = _cached_gauss_legendre(npoints, cache)
    else:
        theta = np.arange(1, npoints + 1) * np.pi / (npoints + 1)
        xvals = np.cos(theta[::-1])
        weights = np.pi / (npoints + 1) * np.sin(theta)
    _, lensedcls = lensed_correlations(
        cls,
        clpp,
        xvals,
        weights,
        lmax,
        delta=True,
        theta_max=theta_max,
        apodize_point_width=apodize_point_width,
        low_l_ee_taper=low_l_ee_taper,
    )
    if not delta_cls:
        lensedcls += cls[: lmax + 1, :]
    if lmax_lensed is not None:
        return lensedcls[: lmax_lensed + 1, :]
    else:
        return lensedcls


def lensed_cl_derivatives(cls, clpp, lmax=None, theta_max=np.pi / 32, apodize_point_width=10, sampling_factor=1.4):
    r"""
    Get derivative dcl of lensed :math:`D_\ell\equiv \ell(\ell+1)C_\ell/2\pi` with respect to :math:`\log(C^{\phi}_L)`.
    To leading order (and hence not actually accurate), the lensed correction to power spectrum is
    is given by dcl[ix,:,:].dot(np.ones(clpp.shape)).

    Uses the non-perturbative curved-sky results from Eqs 9.12 and 9.16-9.18 of
    `astro-ph/0601594 <https://arxiv.org/abs/astro-ph/0601594>`_, to second order in :math:`C_{{\rm gl},2}`

    :param cls: 2D array of unlensed cls(L,ix), with L starting at zero and ix=0,1,2,3 in order TT, EE, BB, TE.
        cls should include :math:`\ell(\ell+1)/2\pi` factors.
    :param clpp: array of :math:`[L(L+1)]^2 C_L^{\phi\phi}/2\pi` lensing potential power spectrum (zero based)
    :param lmax: optional maximum L to use from the cls arrays
    :param theta_max: maximum angle (in radians) to keep in the correlation functions
    :param apodize_point_width: if theta_max is set, scale the fixed-angle C2 apodization around the cut;
        the default corresponds to a transition width of about 48*pi/lmax
    :param sampling_factor: npoints = int(sampling_factor*lmax)+1
    :return: array dCL[ix, ell, L], where ix=0,1,2,3 are T, EE, BB, TE and result
               is :math:`d[D^{\rm ix}_\ell]/ d (\log C^{\phi}_L)`

    """

    if lmax is None:
        lmax = cls.shape[0] - 1
    npoints = int(sampling_factor * lmax) + 1
    xvals, weights = _cached_gauss_legendre(npoints)

    ls = np.arange(0, lmax + 1, dtype=np.float64)
    lfacs = ls * (ls + 1)
    lfacsall = lfacs.copy()
    lfacs[0] = 1
    cldd = clpp[1 : lmax + 1] / lfacs[1:]
    cphil3 = (2 * ls[1:] + 1) * cldd / 2  # (2*L+1)L(L+1)/4pi C_phi_phi
    facs = (2 * ls + 1) / (4 * np.pi) * 2 * np.pi / lfacs

    ct = facs * cls[: lmax + 1, 0]
    # For polarization, all arrays start at 2
    cp = facs[2:] * (cls[2 : lmax + 1, 1] + cls[2 : lmax + 1, 2])
    cm = facs[2:] * (cls[2 : lmax + 1, 1] - cls[2 : lmax + 1, 2])
    cc = facs[2:] * cls[2 : lmax + 1, 3]
    ls = ls[2:]
    lfacs = lfacs[2:]
    lfacs2 = (ls + 2) * (ls - 1)
    lrootfacs = np.sqrt(lfacs * lfacs2)
    rootfac1 = np.sqrt(lfacs2)
    rootfac2 = np.sqrt((ls[1:] + 3) * (ls[1:] - 2))
    rootrat = lfacs2[1:] / rootfac1[1:] / rootfac2
    rootfac3 = np.sqrt((ls[2:] - 3) * (ls[2:] + 4))
    dcl = np.zeros((4, lmax + 1, lmax + 1))

    if theta_max is not None:
        xmin = np.cos(theta_max)
        imin = np.searchsorted(xvals, xmin)  # assume xvals sorted
        apodize_theta_width = _apodize_theta_width(theta_max, lmax, apodize_point_width)
    else:
        imin = 0
        apodize_theta_width = 0.0

    corrs = np.zeros((4, lmax + 1))

    for i, x in enumerate(xvals[imin:]):
        (P, dP), (d11, dm11), (d20, d22, d2m2) = legendre_funcs(lmax, x, [0, 1, 2], lfacs, lfacs2, lrootfacs)
        sigma2 = np.dot(1 - d11, cphil3)
        dsigma2 = 1 - d11
        Cg2 = np.dot(dm11, cphil3)
        dCg2 = dm11

        c2fac = lfacsall[1:] * Cg2 / 2
        c2fac2 = c2fac[1:] ** 2
        fac = np.exp(-lfacsall * sigma2 / 2)
        f = -lfacsall / 2 * ct * fac
        orderfac = 1  # set to zero to neglect second order in cg2 (doesn't make much difference)
        # T (don't really need the term second order Cg2 here, but include for consistency)
        corr = (
            np.dot(f[1:], P[1:] + c2fac * (dm11 + orderfac * c2fac * P[1:] / 4))
            + orderfac * np.dot(f[2:], c2fac2 * d2m2) / 4
        )
        f = -f
        corr2 = (
            np.dot(f[1:], (dm11 + orderfac * 2 * c2fac * P[1:] / 4))
            + orderfac * 2 * np.dot(f[2:], c2fac[1:] * d2m2) / 4
        )
        corrs[0, 1:] = (dsigma2 * corr + dCg2 * corr2) * cphil3
        sinth = np.sqrt(1 - x**2)
        sinfac = 4 / sinth
        fac1 = 1 - x
        fac2 = 1 + x
        d1m2 = sinth / rootfac1 * (dP[2:] - 2 / fac1 * dm11[1:])
        d12 = sinth / rootfac1 * (dP[2:] - 2 / fac2 * d11[1:])
        d1m3 = -(x + 0.5) * sinfac * d1m2[1:] / rootfac2 - rootrat * dm11[2:]
        d2m3 = (-fac2 * d2m2[1:] * sinfac - rootfac1[1:] * d1m2[1:]) / rootfac2
        d3m3 = (-(x + 1.5) * d2m3 * sinfac - rootfac1[1:] * d1m3) / rootfac2
        d13 = (x - 0.5) * sinfac * d12[1:] / rootfac2 - rootrat * d11[2:]
        d04 = ((-lfacs[2:] + (18 * x**2 + 6) / sinth**2) * d20[2:] - 6 * x * lfacs2[2:] * dP[4:] / lrootfacs[2:]) / (
            rootfac2[1:] * rootfac3
        )
        d2m4 = (-(6 * x + 4) / sinth * d2m3[1:] - rootfac2[1:] * d2m2[2:]) / rootfac3
        d4m4 = (-7 / 5.0 * (lfacs[2:] - 6) * d2m2[2:] + 12 / 5.0 * (-lfacs[2:] + (9 * x + 26) / fac1) * d3m3[1:]) / (
            lfacs[2:] - 12
        )
        # + (second order Cg2 terms are needed for <1% accuracy on BB)
        f = -lfacsall[2:] / 2 * cp * fac[2:]
        corr = (
            np.dot(f, d22)
            + np.dot(f[1:], c2fac[2:] * d13)
            + orderfac * (np.dot(f, c2fac2 * d22) + np.dot(f[2:], c2fac2[2:] * d04)) / 4
        )
        f = lfacsall[2:] / 2 * cp * fac[2:]
        corr2 = np.dot(f[1:], d13) + orderfac * 2 * (np.dot(f, c2fac[1:] * d22) + np.dot(f[2:], c2fac[3:] * d04)) / 4
        corrs[1, 1:] = (dsigma2 * corr + dCg2 * corr2) * cphil3
        # -
        f = -lfacsall[2:] / 2 * cm * fac[2:]
        corr = (
            np.dot(f, d2m2)
            + (np.dot(f, c2fac[1:] * dm11[1:]) + np.dot(f[1:], c2fac[2:] * d3m3)) / 2
            + orderfac * (np.dot(f, c2fac2 * (2 * d2m2 + P[2:])) + np.dot(f[2:], c2fac2[2:] * d4m4)) / 8
        )
        f = -f
        corr2 = (np.dot(f, dm11[1:]) + np.dot(f[1:], d3m3)) / 2 + orderfac * 2 * (
            np.dot(f, c2fac[1:] * (2 * d2m2 + P[2:])) + np.dot(f[2:], c2fac[3:] * d4m4)
        ) / 8

        corrs[2, 1:] = (dsigma2 * corr + dCg2 * corr2) * cphil3

        # cross
        f = -lfacsall[2:] / 2 * cc * fac[2:]
        corr = (
            np.dot(f, d20)
            + (np.dot(f, c2fac[1:] * d11[1:]) + np.dot(f[1:], c2fac[2:] * d1m3)) / 2
            + orderfac * (3 * np.dot(f, c2fac2 * d20) + np.dot(f[2:], c2fac2[2:] * d2m4)) / 8
        )
        f = -f
        corr2 = (np.dot(f, d11[1:]) + np.dot(f[1:], d1m3)) / 2 + orderfac * 2 * (
            3 * np.dot(f, c2fac[1:] * d20) + np.dot(f[2:], c2fac[3:] * d2m4)
        ) / 8

        corrs[3, 1:] = (dsigma2 * corr + dCg2 * corr2) * cphil3

        weight = weights[i + imin]
        if apodize_theta_width > 0.0:
            weight = _c2_apodized_weight(weight, np.arccos(x), theta_max, apodize_theta_width)

        dcl[0, :, :] += np.outer(P, (weight * corrs[0, :]))
        T2 = np.outer(d22, (corrs[1, :] * weight / 2))
        T4 = np.outer(d2m2, (corrs[2, :] * weight / 2))
        dcl[1, 2:, :] += T2 + T4
        dcl[2, 2:, :] += T2 - T4
        dcl[3, 2:, :] += np.outer(d20, (weight * corrs[3, :]))

    # put into ell(ell+1)C_ell/2pi units [two pi cancels from correlation integral]
    dcl[:, 1, :] *= 2
    for i in range(dcl.shape[0]):
        dcl[i, 2:, :] = (dcl[i, 2:, :].T * lfacs).T
    return dcl


def lensed_cl_derivative_unlensed(clpp, lmax=None, theta_max=np.pi / 32, apodize_point_width=10, sampling_factor=1.4):
    r"""
    Get derivative dcl of lensed minus unlensed power :math:`D_\ell \equiv \ell(\ell+1)\Delta C_\ell/2\pi` with respect
    to :math:`\ell(\ell+1)C^{\rm unlens}_\ell/2\pi`

    The difference in power in the lensed spectrum is given by dCL[ix, :, :].dot(cl),
    where cl is the appropriate :math:`\ell(\ell+1)C^{\rm unlens}_\ell/2\pi`.

    Uses the non-perturbative curved-sky results from Eqs 9.12 and 9.16-9.18 of
    `astro-ph/0601594 <https://arxiv.org/abs/astro-ph/0601594>`_, to second order in :math:`C_{{\rm gl},2}`

    :param clpp: array of :math:`[L(L+1)]^2 C_L^{\phi\phi}/2\pi` lensing potential power spectrum (zero based)
    :param lmax: optional maximum L to use from the clpp array
    :param theta_max: maximum angle (in radians) to keep in the correlation functions
    :param apodize_point_width: if theta_max is set, scale the fixed-angle C2 apodization around the cut;
        the default corresponds to a transition width of about 48*pi/lmax
    :param sampling_factor: npoints = int(sampling_factor*lmax)+1
    :return: array dCL[ix, ell, L], where ix=0,1,2,3 are TT, EE, BB, TE and result is
         :math:`d\left(\Delta D^{\rm ix}_\ell\right) / d D^{{\rm unlens},j}_L` where j[ix] are TT, EE, EE, TE

    """

    if lmax is None:
        lmax = clpp.shape[0] - 1
    npoints = int(sampling_factor * lmax) + 1
    xvals, weights = _cached_gauss_legendre(npoints)

    ls = np.arange(0, lmax + 1, dtype=np.float64)
    lfacs = ls * (ls + 1)
    lfacsall = lfacs.copy()
    lfacs[0] = 1
    cldd = clpp[1 : lmax + 1] / lfacs[1:]
    cphil3 = (2 * ls[1:] + 1) * cldd / 2  # (2*L+1)L(L+1)/4pi C_phi_phi
    facs = (2 * ls + 1) / (4 * np.pi) * 2 * np.pi / lfacs

    ct = facs
    # For polarization, all arrays start at 2
    cp = facs[2:]
    cm = facs[2:]
    cc = facs[2:]
    ls = ls[2:]
    lfacs = lfacs[2:]
    lfacs2 = (ls + 2) * (ls - 1)
    lrootfacs = np.sqrt(lfacs * lfacs2)
    rootfac1 = np.sqrt(lfacs2)
    rootfac2 = np.sqrt((ls[1:] + 3) * (ls[1:] - 2))
    rootrat = lfacs2[1:] / rootfac1[1:] / rootfac2
    rootfac3 = np.sqrt((ls[2:] - 3) * (ls[2:] + 4))
    dcl = np.zeros((4, lmax + 1, lmax + 1))

    if theta_max is not None:
        xmin = np.cos(theta_max)
        imin = np.searchsorted(xvals, xmin)  # assume xvals sorted
        apodize_theta_width = _apodize_theta_width(theta_max, lmax, apodize_point_width)
    else:
        imin = 0
        apodize_theta_width = 0.0

    corr = np.zeros((4, lmax + 1))

    for i, x in enumerate(xvals[imin:]):
        (P, dP), (d11, dm11), (d20, d22, d2m2) = legendre_funcs(lmax, x, [0, 1, 2], lfacs, lfacs2, lrootfacs)
        sigma2 = np.dot(1 - d11, cphil3)
        Cg2 = np.dot(dm11, cphil3)

        c2fac = lfacsall[1:] * Cg2 / 2
        c2fac2 = c2fac[1:] ** 2
        fac = np.exp(-lfacsall * sigma2 / 2)
        difffac = fac - 1
        f = ct * fac
        # T (don't really need the term second order Cg2 here, but include for consistency)
        corr[0, :] = ct * difffac * P
        corr[0, 1:] += f[1:] * c2fac * (dm11 + c2fac * P[1:] / 4)
        corr[0, 2:] += f[2:] * c2fac2 * d2m2 / 4

        sinth = np.sqrt(1 - x**2)
        sinfac = 4 / sinth
        fac1 = 1 - x
        fac2 = 1 + x
        d1m2 = sinth / rootfac1 * (dP[2:] - 2 / fac1 * dm11[1:])
        d12 = sinth / rootfac1 * (dP[2:] - 2 / fac2 * d11[1:])
        d1m3 = -(x + 0.5) * sinfac * d1m2[1:] / rootfac2 - rootrat * dm11[2:]
        d2m3 = (-fac2 * d2m2[1:] * sinfac - rootfac1[1:] * d1m2[1:]) / rootfac2
        d3m3 = (-(x + 1.5) * d2m3 * sinfac - rootfac1[1:] * d1m3) / rootfac2
        d13 = (x - 0.5) * sinfac * d12[1:] / rootfac2 - rootrat * d11[2:]
        d04 = ((-lfacs[2:] + (18 * x**2 + 6) / sinth**2) * d20[2:] - 6 * x * lfacs2[2:] * dP[4:] / lrootfacs[2:]) / (
            rootfac2[1:] * rootfac3
        )
        d2m4 = (-(6 * x + 4) / sinth * d2m3[1:] - rootfac2[1:] * d2m2[2:]) / rootfac3
        d4m4 = (-7 / 5.0 * (lfacs[2:] - 6) * d2m2[2:] + 12 / 5.0 * (-lfacs[2:] + (9 * x + 26) / fac1) * d3m3[1:]) / (
            lfacs[2:] - 12
        )
        # + (second order Cg2 terms are needed for <1% accuracy on BB)

        f = cp * fac[2:]
        corr[1, 2:] = cp * difffac[2:] * d22 + f * c2fac2 * d22 / 4
        corr[1, 3:] += f[1:] * c2fac[2:] * d13
        corr[1, 4:] += f[2:] * c2fac2[2:] * d04 / 4

        # -
        f = cm * fac[2:]
        corr[2, 2:] = cm * difffac[2:] * d2m2 + f * c2fac[1:] * dm11[1:] / 2 + f * c2fac2 * (2 * d2m2 + P[2:]) / 8
        corr[2, 3:] += f[1:] * c2fac[2:] * d3m3 / 2
        corr[2, 4:] += f[2:] * c2fac2[2:] * d4m4 / 8

        # cross
        f = cc * fac[2:]
        corr[3, 2:] = cc * difffac[2:] * d20 + f * c2fac[1:] * d11[1:] / 2 + 3 / 8.0 * f * c2fac2 * d20
        corr[3, 3:] += f[1:] * c2fac[2:] * d1m3 / 2
        corr[3, 4:] += f[2:] * c2fac2[2:] * d2m4 / 8

        weight = weights[i + imin]
        if apodize_theta_width > 0.0:
            weight = _c2_apodized_weight(weight, np.arccos(x), theta_max, apodize_theta_width)

        dcl[0, :, :] += np.outer(P, (weight * corr[0, :]))
        T2 = np.outer(d22, (corr[1, :] * weight / 2))
        T4 = np.outer(d2m2, (corr[2, :] * weight / 2))
        dcl[1, 2:, :] += T2 + T4
        dcl[2, 2:, :] += T2 - T4
        dcl[3, 2:, :] += np.outer(d20, (weight * corr[3, :]))

    # put into ell(ell+1)C_ell/2pi units [two pi cancels from correlation integral]
    dcl[:, 1, :] *= 2
    for i in range(dcl.shape[0]):
        dcl[i, 2:, :] = (dcl[i, 2:, :].T * lfacs).T
    return dcl


# --- Spherical Gaussian common-damping response engine --------------------------------------------


class _ResponseBlock(NamedTuple):
    m: int
    n: int
    deriv: int = 0


class _ResponseTerm(NamedTuple):
    coeff: complex
    c_power: int
    block1: _ResponseBlock
    block2: _ResponseBlock
    wigner_pair: tuple[int, int]


def _advance_scalar_cd_path(block, helicity_step):
    """Advance one signed scalar derivative path in the common-damping block basis."""
    if helicity_step not in (-1, 1):
        raise ValueError("helicity_step must be -1 or 1")
    moving_towards_zero = block.m != 0 and (helicity_step > 0) != (block.m > 0)
    return _ResponseBlock(block.m + helicity_step, 0, block.deriv + moving_towards_zero)


@cache
def _generate_scalar_cd_response_terms(channel):
    r"""Generate the scalar CD tables from signed derivative paths and Wick contractions.

    Every retained factor of ``c`` inserts either ``(-,+)`` or ``(+,-)`` on the two source legs.
    The ``1/p!`` expansion coefficient supplies the Wick multiplicity at covariance order ``p``.
    Tagged response paths are then appended and collected by common-damping block and Wigner pair.
    This construction is independent of the compact per-channel coefficient equations in the paper.
    """
    response_paths = {
        "N0": (((), (), 1),),
        "R1_parallel": (((-1,), (), 1), ((1,), (), 1)),
        "R1_perp": (((-1,), (), -1), ((1,), (), 1)),
        "H0": (((-1, 1), (), 1), ((1, -1), (), 1)),
        "H2": (((-1, -1), (), 1), ((1, 1), (), 1)),
        "G0": (((-1,), (-1,), 1), ((1,), (1,), 1)),
        "G2": (((-1,), (1,), 1), ((1,), (-1,), 1)),
    }
    if channel not in response_paths:
        raise ValueError(f"unsupported scalar CD response channel: {channel}")

    coefficients = {}
    origin = _ResponseBlock(0, 0)
    for c_power in range(3):
        covariance_coefficient = (-1) ** c_power / factorial(c_power)
        for covariance_path in product((-1, 1), repeat=c_power):
            for response_path1, response_path2, response_coefficient in response_paths[channel]:
                block1 = origin
                block2 = origin
                for helicity_step in covariance_path + response_path1:
                    block1 = _advance_scalar_cd_path(block1, helicity_step)
                for helicity_step in tuple(-step for step in covariance_path) + response_path2:
                    block2 = _advance_scalar_cd_path(block2, helicity_step)

                wigner_pair = (
                    sum(covariance_path) + sum(response_path1),
                    -sum(covariance_path) + sum(response_path2),
                )

                # When one anisotropic contraction closes against the opposite-helicity member of
                # the scalar STF Hessian, retain its symmetrized rank-two kappa chain eta_2 rather
                # than reducing it to the legacy high-l eta_1**2 path. This gives the finite-l
                # coefficient 2*c*eta_1**2*eta_2 multiplying d_11.
                if (
                    channel == "H2"
                    and c_power == 1
                    and response_path1[0] == response_path1[1]
                    and covariance_path[0] == -response_path1[0]
                ):
                    response_helicity = response_path1[0]
                    block1 = _ResponseBlock(2 * response_helicity, 0, 1)
                    block2 = origin

                key = (c_power, block1, block2, wigner_pair)
                coefficients[key] = coefficients.get(key, 0) + covariance_coefficient * response_coefficient

    terms = (
        _ResponseTerm(coefficient, c_power, block1, block2, wigner_pair)
        for (c_power, block1, block2, wigner_pair), coefficient in coefficients.items()
        if coefficient
    )
    return tuple(
        sorted(
            terms,
            key=lambda term: (
                term.c_power,
                term.wigner_pair,
                term.block1,
                term.block2,
                term.coeff,
            ),
        )
    )


def _response_block(ell, S, m, n, deriv=0):
    """Evaluate a common-damping response block and its first two ``S`` derivatives."""
    if deriv not in (0, 1, 2):
        raise ValueError("deriv must be 0, 1, or 2")
    ell = np.asarray(ell, dtype=np.float64)
    S = np.asarray(S, dtype=np.float64)
    lam = ell * (ell + 1)
    prefactor = np.ones_like(ell)
    for r in range(min(m, n), max(m, n)):
        prefactor *= np.sqrt(np.clip(lam - r * (r + 1), 0, None))
    k = abs(m - n)
    prefactor *= (-1) ** max(m - n, 0) / 2**k
    prefactor = np.where(ell >= max(abs(m), abs(n)), prefactor, 0)
    rate = lam / 4
    return prefactor * (-rate) ** deriv * np.exp(-rate * S)


def _wigner_d_rows(lmax, xvals, pairs):
    """Yield requested fixed-index Wigner-d rows while retaining only two preceding l rows."""
    xvals = np.atleast_1d(np.asarray(xvals, dtype=np.float64))
    pairs = tuple(dict.fromkeys(pairs))
    cosb2 = np.sqrt(np.clip((1 + xvals) / 2, 0, 1))
    sinb2 = np.sqrt(np.clip((1 - xvals) / 2, 0, 1))
    zeros = np.zeros_like(xvals)
    states = {pair: [None, None] for pair in pairs}
    for ell in range(lmax + 1):
        rows = {}
        for pair in pairs:
            a, b = pair
            jmin = max(abs(a), abs(b))
            if ell < jmin:
                row = zeros
            elif ell <= jmin + 1:
                row = _wigner_d_seed(ell, a, b, cosb2, sinb2)
            else:
                prev2, prev1 = states[pair]
                numerator = (2 * ell - 1) * (ell * (ell - 1) * xvals - a * b) * prev1 - ell * np.sqrt(
                    ((ell - 1) ** 2 - a**2) * ((ell - 1) ** 2 - b**2)
                ) * prev2
                denominator = (ell - 1) * np.sqrt((ell**2 - a**2) * (ell**2 - b**2))
                row = numerator / denominator
            if ell >= jmin:
                states[pair] = [states[pair][1], row]
            rows[pair] = row
        yield ell, rows


def _wigner_d_low_index(lmax, xvals, pairs):
    r"""Return requested low-index :math:`d^l_{mn}` arrays, zero below their allowed minimum l."""
    xvals = np.atleast_1d(np.asarray(xvals, dtype=np.float64))
    pairs = tuple(dict.fromkeys(pairs))
    result = {pair: np.zeros((lmax + 1, xvals.size)) for pair in pairs}
    for ell, rows in _wigner_d_rows(lmax, xvals, pairs):
        for pair, row in rows.items():
            result[pair][ell] = row
    return result


@cache
def _response_terms(s, t, channel):
    """Reduced global Hermite term templates through second order in ``C_gl,2``."""
    B = _ResponseBlock
    scalar_channels = ("N0", "R1_parallel", "R1_perp", "H0", "H2", "G0", "G2")
    if (s, t) == (0, 0) and channel in scalar_channels:
        return _generate_scalar_cd_response_terms(channel)
    if channel == "N0":
        return (
            _ResponseTerm(1, 0, B(s, s), B(t, t), (s, t)),
            _ResponseTerm(-1, 1, B(s - 1, s), B(t + 1, t), (s - 1, t + 1)),
            _ResponseTerm(-1, 1, B(s + 1, s), B(t - 1, t), (s + 1, t - 1)),
            _ResponseTerm(0.5, 2, B(s - 2, s), B(t + 2, t), (s - 2, t + 2)),
            _ResponseTerm(1, 2, B(s, s, 1), B(t, t, 1), (s, t)),
            _ResponseTerm(0.5, 2, B(s + 2, s), B(t - 2, t), (s + 2, t - 2)),
        )
    if channel in ("H0", "H2", "G0", "G2"):
        raise ValueError(f"{channel} is currently implemented only for scalar source pairs")
    if channel not in ("R1_parallel", "R1_perp"):
        raise ValueError(f"unsupported response channel: {channel}")
    parallel = (
        _ResponseTerm(1, 0, B(s - 1, s), B(t, t), (s - 1, t)),
        _ResponseTerm(1, 0, B(s + 1, s), B(t, t), (s + 1, t)),
        _ResponseTerm(-1, 1, B(s - 2, s), B(t + 1, t), (s - 2, t + 1)),
        _ResponseTerm(-1, 1, B(s, s, 1), B(t - 1, t), (s, t - 1)),
        _ResponseTerm(-1, 1, B(s, s, 1), B(t + 1, t), (s, t + 1)),
        _ResponseTerm(-1, 1, B(s + 2, s), B(t - 1, t), (s + 2, t - 1)),
        _ResponseTerm(0.5, 2, B(s - 3, s), B(t + 2, t), (s - 3, t + 2)),
        _ResponseTerm(1, 2, B(s - 1, s, 1), B(t, t, 1), (s - 1, t)),
        _ResponseTerm(0.5, 2, B(s - 1, s, 1), B(t + 2, t), (s - 1, t + 2)),
        _ResponseTerm(0.5, 2, B(s + 1, s, 1), B(t - 2, t), (s + 1, t - 2)),
        _ResponseTerm(1, 2, B(s + 1, s, 1), B(t, t, 1), (s + 1, t)),
        _ResponseTerm(0.5, 2, B(s + 3, s), B(t - 2, t), (s + 3, t - 2)),
    )
    if channel == "R1_parallel":
        return parallel
    # These are real +-1 signs, not phases: R1_perp is the real Cartesian transverse component
    # (Eq. exact-endpoint-vector-response), obtained from the same term magnitudes as R1_parallel.
    perpendicular_signs = (-1, 1, 1, 1, -1, -1, -1, -1, 1, -1, 1, 1)
    return tuple(term._replace(coeff=sign * abs(term.coeff)) for term, sign in zip(parallel, perpendicular_signs))


def _eval_response_term_tables(lmax, xvals, S, c, source_cl, tables):
    """Evaluate reduced response term tables together, sharing blocks and Wigner recurrences."""
    xvals = np.atleast_1d(np.asarray(xvals, dtype=np.float64))
    S = np.asarray(S, dtype=np.float64)
    c = np.asarray(c, dtype=np.float64)
    all_terms = tuple(term for terms in tables.values() for term in terms)
    pairs = tuple(dict.fromkeys(term.wigner_pair for term in all_terms))
    blocks = tuple(dict.fromkeys(block for term in all_terms for block in (term.block1, term.block2)))
    result = {
        channel: np.zeros(
            xvals.size,
            dtype=np.complex128 if any(term.coeff.imag for term in terms) or np.iscomplexobj(source_cl) else np.float64,
        )
        for channel, terms in tables.items()
    }
    for ell, wigner_rows in _wigner_d_rows(lmax, xvals, pairs):
        if source_cl[ell] == 0:
            continue
        block_cache = {block: _response_block(ell, S, block.m, block.n, block.deriv) for block in blocks}
        source_weight = (2 * ell + 1) / (4 * np.pi) * source_cl[ell]
        for channel, terms in tables.items():
            kernel = np.zeros_like(result[channel])
            for term in terms:
                kernel += (
                    term.coeff
                    * c**term.c_power
                    * block_cache[term.block1]
                    * block_cache[term.block2]
                    * wigner_rows[term.wigner_pair]
                )
            result[channel] += source_weight * kernel
    return {channel: np.real_if_close(chi) for channel, chi in result.items()}


def _eval_response_terms(lmax, xvals, S, c, source_cl, terms):
    """Evaluate one reduced response term table as a separation-space correlation."""
    return _eval_response_term_tables(lmax, xvals, S, c, source_cl, {"result": terms})["result"]


def _wigner_d_transforms(lmax, xvals, weights, correlations):
    """Inverse one-dimensional Wigner transforms, sharing recurrences for all requested pairs."""
    weighted = {pair: np.asarray(weights) * chi for pair, chi in correlations.items()}
    result = {
        pair: np.zeros(lmax + 1, dtype=np.result_type(weighted_chi, np.float64))
        for pair, weighted_chi in weighted.items()
    }
    for ell, rows in _wigner_d_rows(lmax, xvals, correlations):
        for pair in correlations:
            result[pair][ell] = 2 * np.pi * np.dot(rows[pair], weighted[pair])
    return {pair: np.real_if_close(cl) for pair, cl in result.items()}


def _wigner_d_transform(lmax, xvals, weights, chi, pair):
    """Inverse one-dimensional Wigner transform without retaining a full d grid."""
    return _wigner_d_transforms(lmax, xvals, weights, {pair: chi})[pair]


def _wigner_d_transform_right_hand_sides(lmax, xvals, weights, correlations, pair):
    """Inverse-transform many correlation right-hand sides while sharing one Wigner recurrence."""
    correlations = np.asarray(correlations)
    if correlations.ndim != 2 or correlations.shape[0] != np.size(xvals):
        raise ValueError("correlations must have shape (n_beta, n_right_hand_side)")
    weighted = np.asarray(weights)[:, None] * correlations
    result = np.zeros((lmax + 1, correlations.shape[1]), dtype=np.result_type(correlations, np.float64))
    for ell, rows in _wigner_d_rows(lmax, xvals, (pair,)):
        result[ell] = 2 * np.pi * rows[pair] @ weighted
    return np.real_if_close(result)


def _wigner_d_transform_paired_right_hand_sides(lmax, xvals, weights, correlations, pairs):
    """Inverse-transform right-hand sides with possibly different, repeated Wigner pairs."""
    correlations = np.asarray(correlations)
    pairs = tuple(pairs)
    if correlations.ndim != 2 or correlations.shape != (np.size(xvals), len(pairs)):
        raise ValueError("correlations must have shape (n_beta, n_right_hand_side)")
    weighted = np.asarray(weights)[:, None] * correlations
    result = np.zeros((lmax + 1, len(pairs)), dtype=np.result_type(correlations, np.float64))
    for ell, rows in _wigner_d_rows(lmax, xvals, pairs):
        for right_hand_side, pair in enumerate(pairs):
            result[ell, right_hand_side] = 2 * np.pi * np.dot(rows[pair], weighted[:, right_hand_side])
    return np.real_if_close(result)


def lensed_response_correlations(
    cl_xy,
    s,
    t,
    clpp,
    xvals,
    lmax=None,
    channels=("N0", "R1_parallel", "R1_perp"),
    sigma2=None,
    Cg2=None,
):
    r"""Spherical Gaussian remapping and response correlations for one source-spin pair.

    The response uses Gaussian Hermite scores reduced to finite common-damping term tables. It retains
    ``sigma2`` non-perturbatively and :math:`C_{{\rm gl},2}` through second order, using the same
    isotropic-variance exponent as the ordinary lensed-correlation calculation. ``R1_parallel`` and
    ``R1_perp`` are Cartesian first-endpoint response components. The scalar second-response channels
    ``H0``, ``H2``, ``G0``, and ``G2`` are also available when ``s=t=0``. Use
    :func:`lensed_spin_response_cls` for normalized first-response helicity spectra.
    """
    cl_xy = np.asarray(cl_xy)
    clpp = np.asarray(clpp)
    if lmax is None:
        lmax = cl_xy.shape[0] - 1
    if lmax >= len(cl_xy) or lmax >= len(clpp):
        raise ValueError("lmax is larger than the input spectra")
    xvals = np.asarray(xvals, dtype=np.float64)
    ell = np.arange(lmax + 1, dtype=np.float64)
    lfacs = ell * (ell + 1)
    safe_lfacs = lfacs.copy()
    safe_lfacs[0] = 1
    source_cl = cl_xy[: lmax + 1] * (2 * np.pi / safe_lfacs)
    source_cl = np.array(source_cl, copy=True)
    source_cl[0] = 0
    if sigma2 is None or Cg2 is None:
        sigma2, Cg2 = lensing_correlations(clpp, xvals, lmax)
    tables = {channel: _response_terms(s, t, channel) for channel in channels}
    return _eval_response_term_tables(lmax, xvals, sigma2, Cg2, source_cl, tables)


def lensed_spin_response_cls(
    cl_xy,
    s,
    t,
    clpp,
    xvals,
    weights,
    lmax=None,
    sigma2=None,
    Cg2=None,
    include_n0=True,
):
    r"""Return truncated spherical ``N0`` and first-response spectra for spins ``s,t``."""
    if lmax is None:
        lmax = len(cl_xy) - 1
    channels = ("N0", "R1_parallel", "R1_perp") if include_n0 else ("R1_parallel", "R1_perp")
    correlations = lensed_response_correlations(
        cl_xy,
        s,
        t,
        clpp,
        xvals,
        lmax,
        channels=channels,
        sigma2=sigma2,
        Cg2=Cg2,
    )
    ell = np.arange(lmax + 1, dtype=np.float64)
    lfacs = ell * (ell + 1)
    r_parallel = correlations["R1_parallel"]
    r_perp = correlations["R1_perp"]
    response_pairs = {
        (s + 1, t): -(r_parallel + r_perp),
        (s - 1, t): -(r_parallel - r_perp),
    }
    raw_response_cls = _wigner_d_transforms(lmax, xvals, weights, response_pairs)
    weight_minus = _kappa_plus(ell, s)
    weight_plus = _kappa_minus(ell, s)
    c_minus = np.real_if_close(
        np.divide(
            raw_response_cls[s + 1, t],
            weight_minus,
            out=np.zeros_like(raw_response_cls[s + 1, t]),
            where=weight_minus != 0,
        )
        * lfacs
        / (2 * np.pi)
    )
    c_plus = np.real_if_close(
        np.divide(
            raw_response_cls[s - 1, t],
            weight_plus,
            out=np.zeros_like(raw_response_cls[s - 1, t]),
            where=weight_plus != 0,
        )
        * lfacs
        / (2 * np.pi)
    )
    result = {
        "R1_minus": c_minus,
        "R1_plus": c_plus,
        "R1_parallel": np.real_if_close((c_minus + c_plus) / 2),
        "R1_perp": np.real_if_close((c_minus - c_plus) / 2),
    }
    if include_n0:
        n0_cl = _wigner_d_transform(lmax, xvals, weights, correlations["N0"], (s, t))
        result["N0"] = np.real_if_close(n0_cl * lfacs / (2 * np.pi))
    return result


# --- Local curved-sky derivative spectra ----------------------------------------------------------
#
# This is the source-derivative/local-geodesic hierarchy from the response note. It remains useful as
# a transparent high-l reference, but is deliberately kept separate from the globally spherical
# Gaussian Hermite response above.
#
# The local functions work, like the rest of this module, to second order in C_{gl,2} (the same
# perturbative order used by lensed_correlations), evaluated via the generic spin-pair remapping
# kernel of that note (its Sec. 12, "Numerical implementation"), rather than hand-derived per-spectrum
# Bessel-sum formulas: for a target spin pair (u, v), I_0(A)~1+A^2/4, I_{\pm1}(A)~A/2,
# I_{\pm2}(A)~A^2/8 are used to combine 5 Wigner-d sequences d^l_{u,v}, d^l_{u\pm1,v\mp1},
# d^l_{u\pm2,v\mp2} (Eq. numerical-G-kernel there). This makes the same small set of building blocks
# (a generic Wigner-d recursion and a generic symmetrized-derivative-weight recursion) serve any spin
# pair or derivative order, at the cost of not reusing the existing hand-optimized closed-form TT/EE/
# BB/TE kernels used elsewhere in this file.
#
# This one-index sum is obtained from the generic-spin two-index Lewis--Challinor kernel (Sec. 9.2
# of the response note), whose scalar case is LC06 Eq. (9.10), by removing the common-mode Wigner
# index shift and analytically summing its Bessel index:
# exp(-B) sum_{mu,nu} I_mu(B) I_nu(A) d^l_{u+mu+nu, v+mu-nu}, with B = l(l+1)C_gl/2, A =
# l(l+1)C_{gl,2}/2. The resummed common mode remains in exp[-l(l+1)sigma2/2]; LC1 therefore does not
# set C_gl(beta) to zero. lensing_correlations(..., return_cgl=True) supplies explicit C_gl for LC2.
# Note the offset sums run formally over all integers: the finite range comes from Wigner support
# (|first index| <= l and |second index| <= l), which for non-zero spins is not the same as
# restricting the offset itself to [-l, l]. The streamed kernel below enforces that per shifted pair
# via its own jmin = max(|a|, |b|) rather than a shared offset bound.


def _wigner_d_seed(j, mp, m, cosb2, sinb2):
    r"""
    Closed-form value of the Wigner (small) d-matrix element :math:`d^j_{m',m}(\beta)`, used to seed
    the upward recursion in :func:`_wigner_d_grid` at the two lowest allowed :math:`l` (:math:`l=j`
    and :math:`l=j+1`, with :math:`j=\max(|m'|,|m|)`). ``cosb2``, ``sinb2`` are
    :math:`\cos(\beta/2), \sin(\beta/2)` (both non-negative for :math:`\beta\in(0,\pi)`).
    """
    smin = max(0, m - mp)
    smax = min(j + m, j - mp)
    logpref = 0.5 * (gammaln(j + mp + 1) + gammaln(j - mp + 1) + gammaln(j + m + 1) + gammaln(j - m + 1))
    total = np.zeros_like(cosb2)
    for s in range(smin, smax + 1):
        logterm = logpref - (
            gammaln(j + m - s + 1) + gammaln(s + 1) + gammaln(mp - m + s + 1) + gammaln(j - mp - s + 1)
        )
        term = np.exp(logterm) if (mp - m + s) % 2 == 0 else -np.exp(logterm)
        cexp = 2 * j + m - mp - 2 * s
        sexp = mp - m + 2 * s
        if cexp:
            term = term * cosb2**cexp
        if sexp:
            term = term * sinb2**sexp
        total = total + term
    return total


def _wigner_d_grid(lmax, xvals, a, b):
    r"""
    Wigner (small) d-matrix elements :math:`d^l_{ab}(\beta)` for integer spins a, b and
    :math:`l=0,\ldots,l_{\rm max}` (zero for :math:`l<\max(|a|,|b|)`), at :math:`\cos\beta` = xvals.

    Uses the standard three-term recursion in l (stable upward recursion; degenerates to the
    ordinary Legendre-polynomial recursion for a=b=0), seeded at the two lowest allowed l by
    :func:`_wigner_d_seed`. The sign/phase convention matches the :math:`d_{mn}` functions already
    used elsewhere in this module: equal to the arrays returned by :func:`legendre_funcs` at
    (a,b) = (0,0), (1,1), (-1,1), (2,0), (2,2), (2,-2).

    :param lmax: maximum l
    :param xvals: array of :math:`\cos\beta` values
    :param a, b: integer Wigner-d spin (magnetic-index) labels
    :return: array of shape (lmax+1, len(xvals))
    """
    xvals = np.asarray(xvals, dtype=np.float64)
    jmin = max(abs(a), abs(b))
    out = np.zeros((lmax + 1, xvals.shape[0]))
    if jmin > lmax:
        return out
    cosb2 = np.sqrt(np.clip((1 + xvals) / 2, 0, 1))
    sinb2 = np.sqrt(np.clip((1 - xvals) / 2, 0, 1))
    out[jmin] = _wigner_d_seed(jmin, a, b, cosb2, sinb2)
    if jmin + 1 <= lmax:
        out[jmin + 1] = _wigner_d_seed(jmin + 1, a, b, cosb2, sinb2)
    for ell in range(jmin + 2, lmax + 1):
        num = (2 * ell - 1) * (ell * (ell - 1) * xvals - a * b) * out[ell - 1] - ell * np.sqrt(
            ((ell - 1) ** 2 - a**2) * ((ell - 1) ** 2 - b**2)
        ) * out[ell - 2]
        den = (ell - 1) * np.sqrt((ell**2 - a**2) * (ell**2 - b**2))
        out[ell] = num / den
    return out


def _stream_kernel_chi(lmax, xvals, u, v, sigma2, Cg2, Sl, need_d0=True, d0_init=None):
    r"""
    Streamed evaluation of the lensing remapping correlation function

    .. math::
        \chi(x)=\sum_{l} \frac{2l+1}{4\pi} e^{-l(l+1)\sigma^2(x)/2}\Big[d^l_{u,v}(x)
        +\tfrac12 A(l,x)\big(d^l_{u+1,v-1}(x)+d^l_{u-1,v+1}(x)\big)
        +\tfrac18 A(l,x)^2\big(d^l_{u+2,v-2}(x)+2d^l_{u,v}(x)
        +d^l_{u-2,v+2}(x)\big)\Big]S_l

    with :math:`A(l,x)=l(l+1)C_{{\rm gl},2}(x)/2` (Eq. numerical-G-kernel of the generalized-derivative-
    spectra note), for :math:`x` = xvals and l=0..lmax.

    This is mathematically identical to combining 5 full :func:`_wigner_d_grid` arrays, but the four
    *shifted* Wigner-d sequences
    (:math:`u\pm1,v\mp1` and :math:`u\pm2,v\mp2`) are advanced l by l keeping only their last two rows
    (the three-term recursion only ever needs those), rather than kept as full ``(lmax+1, len(xvals))``
    arrays. The base-pair sequence can still be returned for validator compatibility, but production
    callers use a separate streaming inverse pass and request ``need_d0=False``. At lmax=4000 a single
    full grid is already about 180 MB with the default sampling factor.

    :param need_d0: if True (default) also return the full base-pair grid :math:`d^l_{u,v}(x)`
        for compatibility/debugging; production callers should use False
    :param d0_init: optional precomputed full base-pair grid :math:`d^l_{u,v}(x)` (e.g. from a
        validator/debug call); if given, its own recursion is skipped
    :return: (d0, chi) where d0 is the ``(lmax+1, len(xvals))`` base-pair grid (equal to ``d0_init`` if
        that was given; None if ``need_d0`` is False and no ``d0_init`` was given) and chi has shape
        ``(len(xvals),)``
    """
    xvals = np.asarray(xvals, dtype=np.float64)
    sigma2 = np.asarray(sigma2, dtype=np.float64)
    Cg2 = np.asarray(Cg2, dtype=np.float64)
    npts = xvals.shape[0]
    cosb2 = np.sqrt(np.clip((1 + xvals) / 2, 0, 1))
    sinb2 = np.sqrt(np.clip((1 - xvals) / 2, 0, 1))

    shifted = {"p": (u + 1, v - 1), "m": (u - 1, v + 1), "pp": (u + 2, v - 2), "mm": (u - 2, v + 2)}
    jmins = {key: max(abs(a), abs(b)) for key, (a, b) in shifted.items()}
    prev1: dict = dict.fromkeys(shifted)
    prev2: dict = dict.fromkeys(shifted)

    compute_d0 = d0_init is None
    d0 = d0_init if d0_init is not None else (np.zeros((lmax + 1, npts)) if need_d0 else None)
    d0_jmin = max(abs(u), abs(v))
    d0_prev1 = d0_prev2 = None
    chi = np.zeros(npts, dtype=np.result_type(Sl, np.float64))

    for ell in range(lmax + 1):
        lfac = ell * (ell + 1)
        A_row = 0.5 * lfac * Cg2
        fac_row = np.exp(-0.5 * lfac * sigma2)

        if compute_d0:
            if ell < d0_jmin:
                row0 = np.zeros(npts)
            elif ell == d0_jmin or ell == d0_jmin + 1:
                row0 = _wigner_d_seed(ell, u, v, cosb2, sinb2)
            else:
                num = (2 * ell - 1) * (ell * (ell - 1) * xvals - u * v) * d0_prev1 - ell * np.sqrt(
                    ((ell - 1) ** 2 - u**2) * ((ell - 1) ** 2 - v**2)
                ) * d0_prev2
                den = (ell - 1) * np.sqrt((ell**2 - u**2) * (ell**2 - v**2))
                row0 = num / den
            if ell >= d0_jmin:
                d0_prev2, d0_prev1 = d0_prev1, row0
            if need_d0:
                d0[ell] = row0
        else:
            row0 = d0[ell]

        rows = {}
        for key, (a, b) in shifted.items():
            jmin = jmins[key]
            if ell < jmin:
                row = None
            elif ell == jmin or ell == jmin + 1:
                row = _wigner_d_seed(ell, a, b, cosb2, sinb2)
            else:
                p1, p2 = prev1[key], prev2[key]
                num = (2 * ell - 1) * (ell * (ell - 1) * xvals - a * b) * p1 - ell * np.sqrt(
                    ((ell - 1) ** 2 - a**2) * ((ell - 1) ** 2 - b**2)
                ) * p2
                den = (ell - 1) * np.sqrt((ell**2 - a**2) * (ell**2 - b**2))
                row = num / den
            if row is not None:
                prev2[key] = prev1[key]
                prev1[key] = row
            rows[key] = row if row is not None else np.zeros(npts)

        kernel_row = (
            row0 + 0.5 * A_row * (rows["p"] + rows["m"]) + (A_row**2 / 8.0) * (rows["pp"] + 2 * row0 + rows["mm"])
        )
        chi += ((2 * ell + 1) / (4 * np.pi) * fac_row * kernel_row) * Sl[ell]

    return d0, chi


def _bessel_order_cutoff(max_argument, tolerance, max_order, name):
    """Return an inclusive scaled-modified-Bessel cutoff with an explicit convergence failure."""
    if tolerance <= 0:
        raise ValueError("bessel_tolerance must be positive")
    if max_order < 0:
        raise ValueError("bessel_max_order must be non-negative")
    max_argument = float(abs(max_argument))
    if max_argument == 0:
        return 0
    # Above the argument, I_n(x) decreases monotonically with n. Require three small consecutive
    # coefficients so a coefficient that happens to be small near the turnover cannot stop the sum.
    first_small = None
    for order in range(max_order + 3):
        coefficient = abs(ive(order, max_argument))
        if order >= max_argument and coefficient < tolerance:
            if first_small is None:
                first_small = order
            if order - first_small == 2:
                return max(0, first_small - 1)
        else:
            first_small = None
    raise RuntimeError(
        f"{name} modified-Bessel sum did not converge by order {max_order}; "
        "increase bessel_max_order or loosen bessel_tolerance"
    )


def _stream_bessel_kernel_chi(
    lmax,
    xvals,
    u,
    v,
    sigma2,
    Cg2,
    Sl,
    *,
    Cgl=None,
    backend="bessel_1index",
    bessel_tolerance=1e-12,
    bessel_max_order=32,
):
    r"""Stream a full one- or two-index local Gaussian remapping correlation.

    ``bessel_1index`` evaluates Eq. (generic-lensed-correlation) of the handoff. ``bessel_2index``
    evaluates its generic-spin Lewis--Challinor extension, including the explicit common-mode
    correlator ``Cgl``. Scaled modified Bessel functions keep the Gaussian/Bessel product stable.
    Only recurrence state for the active Wigner pairs is retained.
    """
    if backend not in ("bessel_1index", "bessel_2index"):
        raise ValueError("backend must be 'bessel_1index' or 'bessel_2index'")
    xvals = np.atleast_1d(np.asarray(xvals, dtype=np.float64))
    sigma2 = np.asarray(sigma2, dtype=np.float64)
    Cg2 = np.asarray(Cg2, dtype=np.float64)
    Sl = np.asarray(Sl)
    if xvals.shape != sigma2.shape or xvals.shape != Cg2.shape:
        raise ValueError("xvals, sigma2, and Cg2 must have the same shape")
    if backend == "bessel_2index":
        if Cgl is None:
            raise ValueError("Cgl is required by the bessel_2index backend")
        Cgl = np.asarray(Cgl, dtype=np.float64)
        if Cgl.shape != xvals.shape:
            raise ValueError("Cgl must have the same shape as xvals")

    max_lam = lmax * (lmax + 1)
    nu_cut = _bessel_order_cutoff(
        0.5 * max_lam * np.max(np.abs(Cg2)), bessel_tolerance, bessel_max_order, "anisotropic"
    )
    if backend == "bessel_1index":
        offsets = tuple(range(-nu_cut, nu_cut + 1))
        pairs = tuple((u + nu, v - nu) for nu in offsets)
    else:
        mu_cut = _bessel_order_cutoff(
            0.5 * max_lam * np.max(np.abs(Cgl)), bessel_tolerance, bessel_max_order, "common-mode"
        )
        offsets = tuple((mu, nu) for mu in range(-mu_cut, mu_cut + 1) for nu in range(-nu_cut, nu_cut + 1))
        pairs = tuple((u + mu + nu, v + mu - nu) for mu, nu in offsets)

    chi = np.zeros(xvals.size, dtype=np.result_type(Sl, np.float64))
    for ell, rows in _wigner_d_rows(lmax, xvals, pairs):
        if Sl[ell] == 0:
            continue
        lam = ell * (ell + 1)
        A = 0.5 * lam * Cg2
        kernel = np.zeros(xvals.size, dtype=np.float64)
        if backend == "bessel_1index":
            scale = np.exp(-0.5 * lam * sigma2 + np.abs(A))
            for nu in offsets:
                pair = (u + nu, v - nu)
                if ell >= max(abs(pair[0]), abs(pair[1])):
                    kernel += ive(abs(nu), A) * rows[pair]
        else:
            B = 0.5 * lam * Cgl
            scale = np.exp(-0.5 * lam * sigma2 - B + np.abs(B) + np.abs(A))
            for mu, nu in offsets:
                pair = (u + mu + nu, v + mu - nu)
                if ell >= max(abs(pair[0]), abs(pair[1])):
                    kernel += ive(abs(mu), B) * ive(abs(nu), A) * rows[pair]
        chi += (2 * ell + 1) / (4 * np.pi) * Sl[ell] * scale * kernel
    return chi


@cache
def _standard_normal_hermite_grid(order):
    """Product Gauss--Hermite nodes and weights for a four-dimensional standard normal."""
    if order < 2:
        raise ValueError("exact_cubature_order must be at least 2")
    nodes, weights = np.polynomial.hermite.hermgauss(order)
    mesh = np.meshgrid(*(4 * [np.sqrt(2) * nodes]), indexing="ij")
    weight_mesh = np.meshgrid(*(4 * [weights]), indexing="ij")
    points = np.column_stack([axis.ravel() for axis in mesh])
    product_weights = np.prod(weight_mesh, axis=0).ravel() / np.pi**2
    points.flags.writeable = False
    product_weights.flags.writeable = False
    return points, product_weights


@cache
def _positive_compositions(total, dimensions):
    """Return ordered compositions of ``total`` into ``dimensions`` positive integers."""
    if dimensions == 1:
        return ((total,),) if total >= 1 else ()
    return tuple(
        (first,) + remainder
        for first in range(1, total - dimensions + 2)
        for remainder in _positive_compositions(total - first, dimensions - 1)
    )


@cache
def _standard_normal_smolyak_grid(level, dimensions=4):
    r"""Smolyak sparse grid built from odd-order Gauss--Hermite rules for standard normals.

    One-dimensional level ``i`` uses the ``2*i-1`` point Gauss--Hermite rule. The rules are not
    nested, but equal tensor nodes are merged exactly. This is a transparent sparse reference that
    avoids embedding a hard-coded Genz--Keister table and remains directly checkable against the
    tensor-product rule.
    """
    if level < 1:
        raise ValueError("exact_sparse_level must be at least 1")
    if dimensions < 1:
        raise ValueError("dimensions must be at least 1")

    rules = {}
    for one_dimensional_level in range(1, level + 1):
        order = 2 * one_dimensional_level - 1
        nodes, weights = np.polynomial.hermite.hermgauss(order)
        nodes = np.sqrt(2) * nodes
        nodes[np.abs(nodes) < 8 * np.finfo(np.float64).eps] = 0
        rules[one_dimensional_level] = nodes, weights / np.sqrt(np.pi)

    q = level + dimensions - 1
    accumulated = {}
    for index_sum in range(max(dimensions, q - dimensions + 1), q + 1):
        combination_coefficient = (-1) ** (q - index_sum) * comb(dimensions - 1, q - index_sum)
        for multi_index in _positive_compositions(index_sum, dimensions):
            selected_rules = tuple(rules[index] for index in multi_index)
            index_ranges = tuple(range(rule[0].size) for rule in selected_rules)
            for node_indices in product(*index_ranges):
                point = tuple(float(selected_rules[axis][0][node]) for axis, node in enumerate(node_indices))
                weight = combination_coefficient * np.prod(
                    tuple(selected_rules[axis][1][node] for axis, node in enumerate(node_indices))
                )
                accumulated[point] = accumulated.get(point, 0) + weight

    cancellation_scale = max(abs(weight) for weight in accumulated.values())
    threshold = 64 * np.finfo(np.float64).eps * cancellation_scale
    retained = tuple((point, weight) for point, weight in accumulated.items() if abs(weight) > threshold)
    points = np.asarray(tuple(point for point, _ in retained), dtype=np.float64)
    weights = np.asarray(tuple(weight for _, weight in retained), dtype=np.float64)
    points.flags.writeable = False
    weights.flags.writeable = False
    return points, weights


def _endpoint_rotation_matrices(alpha_parallel, alpha_perp):
    r"""Return :math:`R_z(\varphi)R_y(r)R_z(-\varphi)` for Cartesian tangent deflections."""
    alpha_parallel = np.asarray(alpha_parallel, dtype=np.float64)
    alpha_perp = np.asarray(alpha_perp, dtype=np.float64)
    radius = np.hypot(alpha_parallel, alpha_perp)
    direction_parallel = np.divide(alpha_parallel, radius, out=np.ones_like(radius), where=radius != 0)
    direction_perp = np.divide(alpha_perp, radius, out=np.zeros_like(radius), where=radius != 0)
    cosine = np.cos(radius)
    sine = np.sin(radius)
    cp = direction_parallel
    sp = direction_perp
    rotations = np.empty(radius.shape + (3, 3), dtype=np.float64)
    rotations[..., 0, 0] = cp**2 * cosine + sp**2
    rotations[..., 0, 1] = cp * sp * (cosine - 1)
    rotations[..., 0, 2] = cp * sine
    rotations[..., 1, 0] = rotations[..., 0, 1]
    rotations[..., 1, 1] = sp**2 * cosine + cp**2
    rotations[..., 1, 2] = sp * sine
    rotations[..., 2, 0] = -cp * sine
    rotations[..., 2, 1] = -sp * sine
    rotations[..., 2, 2] = cosine
    return rotations


def _integer_unit_power(value, exponent):
    """Integer powers of unit complex phases, including negative exponents."""
    return value**exponent if exponent >= 0 else np.conjugate(value) ** (-exponent)


def _relative_rotation_spin_phase(rotations, u, v):
    """Extract the regular Wigner spin phase, with analytic limits at both Euler poles."""
    xgamma = np.clip(rotations[..., 2, 2], -1, 1)
    phase = np.empty(xgamma.shape, dtype=np.complex128)
    numerator1 = rotations[..., 0, 2] - 1j * rotations[..., 1, 2]
    numerator2 = -rotations[..., 2, 0] - 1j * rotations[..., 2, 1]
    norm1 = np.abs(numerator1)
    norm2 = np.abs(numerator2)
    regular = (norm1 > 1e-12) & (norm2 > 1e-12)
    p1 = np.ones(xgamma.shape, dtype=np.complex128)
    p2 = np.ones(xgamma.shape, dtype=np.complex128)
    # Normalize each complex numerator directly. This is algebraically the same division by
    # sin(gamma), but avoids magnifying cancellation in 1-G33**2 near an Euler pole.
    p1[regular] = numerator1[regular] / norm1[regular]
    p2[regular] = numerator2[regular] / norm2[regular]
    phase[regular] = _integer_unit_power(p1[regular], u) * _integer_unit_power(p2[regular], v)

    north = ~regular & (xgamma >= 0)
    phase[north] = 0
    if u == v:
        z_phase = rotations[north, 0, 0] - 1j * rotations[north, 1, 0]
        phase[north] = _integer_unit_power(z_phase, u)

    south = ~regular & (xgamma < 0)
    phase[south] = 0
    if u == -v:
        z_phase = -rotations[south, 0, 0] + 1j * rotations[south, 1, 0]
        phase[south] = _integer_unit_power(z_phase, u)
    return xgamma, phase


def _source_spin_correlation(lmax, xvals, source_cl, pair):
    """Forward Wigner transform of an unweighted harmonic source spectrum."""
    source_cl = np.asarray(source_cl)
    result = np.zeros(np.size(xvals), dtype=np.result_type(source_cl, np.float64))
    for ell, rows in _wigner_d_rows(lmax, xvals, (pair,)):
        result += (2 * ell + 1) / (4 * np.pi) * source_cl[ell] * rows[pair]
    return result


def _source_spin_interpolator(lmax, source_cl, pair, source_oversampling):
    """Build the high-order local interpolant used by the exact rotation pullback."""
    source_points = max(2 * lmax + 1, int(source_oversampling * lmax) + 1, 65)
    gamma_grid = np.linspace(0, np.pi, source_points)
    source_xi = _source_spin_correlation(lmax, np.cos(gamma_grid), source_cl, pair)
    # Wigner correlations are smooth trigonometric polynomials in gamma. A local quintic B-spline
    # sharply reduces interpolation leakage into small lensing-generated channels compared with a
    # cubic spline, without the O(N_source*N_query) cost of global band-limited interpolation.
    return source_xi, make_interp_spline(gamma_grid, source_xi, k=5)


def _source_spin_interpolators(lmax, source_cls, pairs, source_oversampling):
    """Build several source interpolants with one shared Wigner recurrence sweep."""
    source_cls = np.asarray(source_cls)
    pairs = tuple(pairs)
    if source_cls.ndim != 2 or source_cls.shape != (len(pairs), lmax + 1):
        raise ValueError("source_cls must have shape (n_correlation, lmax+1)")
    source_points = max(2 * lmax + 1, int(source_oversampling * lmax) + 1, 65)
    gamma_grid = np.linspace(0, np.pi, source_points)
    source_xi = np.zeros((len(pairs), source_points), dtype=np.result_type(source_cls, np.float64))
    for ell, rows in _wigner_d_rows(lmax, np.cos(gamma_grid), pairs):
        prefactor = (2 * ell + 1) / (4 * np.pi)
        for correlation_index, pair in enumerate(pairs):
            source_xi[correlation_index] += prefactor * source_cls[correlation_index, ell] * rows[pair]
    return source_xi, tuple(make_interp_spline(gamma_grid, values, k=5) for values in source_xi)


def _exact_rotation_correlations(
    lmax,
    xvals,
    pairs,
    source_cls,
    tau2,
    c_parallel,
    c_perp,
    *,
    cubature_order=5,
    cubature_backend="product",
    sparse_level=4,
    source_oversampling=16,
):
    """Batch exact finite-rotation correlations with shared geometry and Wigner sweeps."""
    pairs = tuple(pairs)
    source_cls = np.asarray(source_cls)
    if source_cls.ndim != 2 or source_cls.shape != (len(pairs), lmax + 1):
        raise ValueError("source_cls must have shape (n_correlation, lmax+1)")
    xvals = np.atleast_1d(np.asarray(xvals, dtype=np.float64))
    c_parallel = np.asarray(c_parallel, dtype=np.float64)
    c_perp = np.asarray(c_perp, dtype=np.float64)
    if c_parallel.shape != xvals.shape or c_perp.shape != xvals.shape:
        raise ValueError("deflection cross-correlators must have the same shape as xvals")

    covariance_scale = max(float(tau2), np.max(np.abs(c_parallel)), np.max(np.abs(c_perp)), np.finfo(float).tiny)
    eigenvalues = np.column_stack((tau2 + c_parallel, tau2 - c_parallel, tau2 + c_perp, tau2 - c_perp))
    if np.min(eigenvalues) < -5e-11 * covariance_scale:
        raise ValueError("endpoint deflection covariance is not positive semidefinite")
    eigenvalues = np.clip(eigenvalues, 0, None)
    if not np.any(eigenvalues):
        return np.column_stack(
            tuple(_source_spin_correlation(lmax, xvals, source_cl, pair) for source_cl, pair in zip(source_cls, pairs))
        )

    source_xi, source_interpolators = _source_spin_interpolators(lmax, source_cls, pairs, source_oversampling)
    if cubature_backend == "product":
        normal_points, normal_weights = _standard_normal_hermite_grid(cubature_order)
    elif cubature_backend == "smolyak":
        normal_points, normal_weights = _standard_normal_smolyak_grid(sparse_level)
    else:
        raise ValueError("cubature_backend must be 'product' or 'smolyak'")

    inv_sqrt_two = 1 / np.sqrt(2)
    result = np.zeros((xvals.size, len(pairs)), dtype=np.result_type(source_xi, np.complex128))
    unique_pairs = tuple(dict.fromkeys(pairs))
    for index, xbeta in enumerate(xvals):
        modes = normal_points * np.sqrt(eigenvalues[index])
        alpha1_parallel = (modes[:, 0] + modes[:, 1]) * inv_sqrt_two
        alpha1_perp = (modes[:, 2] + modes[:, 3]) * inv_sqrt_two
        alpha2_parallel = (modes[:, 0] - modes[:, 1]) * inv_sqrt_two
        alpha2_perp = (modes[:, 2] - modes[:, 3]) * inv_sqrt_two
        rotation1 = _endpoint_rotation_matrices(alpha1_parallel, alpha1_perp)
        rotation2 = _endpoint_rotation_matrices(alpha2_parallel, alpha2_perp)
        beta = np.arccos(np.clip(xbeta, -1, 1))
        cbeta, sbeta = np.cos(beta), np.sin(beta)
        baseline = np.array(((cbeta, 0, sbeta), (0, 1, 0), (-sbeta, 0, cbeta)))
        relative = np.einsum("...ji,jk,...kl->...il", rotation1, baseline, rotation2, optimize=True)
        xgamma = np.clip(relative[..., 2, 2], -1, 1)
        gamma = np.arccos(xgamma)
        phases = {pair: _relative_rotation_spin_phase(relative, *pair)[1] for pair in unique_pairs}
        for correlation_index, pair in enumerate(pairs):
            result[index, correlation_index] = np.dot(
                normal_weights, phases[pair] * source_interpolators[correlation_index](gamma)
            )
    return np.real_if_close(result)


def _prepare_mode_covariance_directions(mode_covariance_directions, xvals):
    r"""Normalize common/difference covariance directions to ``(n_direction, n_beta, 4)``."""
    directions = np.asarray(mode_covariance_directions, dtype=np.float64)
    if directions.shape == (4,):
        directions = np.broadcast_to(directions, (1, xvals.size, 4))
    elif directions.shape == (xvals.size, 4):
        directions = directions[None, ...]
    elif directions.ndim != 3 or directions.shape[1:] != (xvals.size, 4):
        raise ValueError("mode_covariance_directions must have shape (4,), (n_beta, 4), or (n_direction, n_beta, 4)")
    return directions


def _lensing_mode_covariance_directions(clpp_directions, xvals, lmax):
    r"""Map lensing-spectrum directions to diagonal common/difference mode variances."""
    directions = np.asarray(clpp_directions, dtype=np.float64)
    if directions.ndim == 1:
        directions = directions[None, :]
    elif directions.ndim != 2:
        raise ValueError("clpp_directions must be one- or two-dimensional")
    if directions.shape[1] <= lmax:
        raise ValueError("clpp_directions do not contain all multipoles through lmax")

    mode_directions = np.empty((directions.shape[0], xvals.size, 4), dtype=np.float64)
    for direction_index, clpp_direction in enumerate(directions):
        delta_sigma2, delta_cg2, delta_cgl = lensing_correlations(clpp_direction, xvals, lmax, return_cgl=True)
        delta_cgl0 = delta_sigma2 + delta_cgl
        if not np.allclose(delta_cgl0, delta_cgl0[0], rtol=2e-11, atol=2e-15):
            raise ValueError("directional Cgl + sigma2 must be independent of separation")
        delta_tau2 = float(np.mean(delta_cgl0)) / 2
        delta_parallel = (delta_cgl - delta_cg2) / 2
        delta_perpendicular = (delta_cgl + delta_cg2) / 2
        mode_directions[direction_index] = np.column_stack(
            (
                delta_tau2 + delta_parallel,
                delta_tau2 - delta_parallel,
                delta_tau2 + delta_perpendicular,
                delta_tau2 - delta_perpendicular,
            )
        )
    return mode_directions


def _lensing_mode_covariance_vjp(mode_covariance_cotangent, xvals, lmax):
    r"""Transpose the common/difference covariance map back to CAMB's lensing spectrum."""
    mode_covariance_cotangent = np.asarray(mode_covariance_cotangent)
    if mode_covariance_cotangent.shape != (xvals.size, 4):
        raise ValueError("mode_covariance_cotangent must have shape (n_beta, 4)")
    ell = np.arange(1, lmax + 1, dtype=np.float64)
    lensing_scale = (2 * ell + 1) / (2 * ell * (ell + 1))
    result = np.zeros(lmax + 1, dtype=np.result_type(mode_covariance_cotangent, np.float64))
    for index, xbeta in enumerate(xvals):
        legendre, derivative = legendrep(lmax, xbeta)
        d11 = (1 - xbeta) * derivative[1:] / (ell * (ell + 1)) + legendre[1:]
        dm11 = (1 + xbeta) * derivative[1:] / (ell * (ell + 1)) - legendre[1:]
        mode_cotangent = mode_covariance_cotangent[index]
        isotropic = np.sum(mode_cotangent)
        parallel = mode_cotangent[0] - mode_cotangent[1] + mode_cotangent[2] - mode_cotangent[3]
        perpendicular = -mode_cotangent[0] + mode_cotangent[1] + mode_cotangent[2] - mode_cotangent[3]
        result[1:] += 0.5 * lensing_scale * (isotropic + parallel * d11 + perpendicular * dm11)
    return np.real_if_close(result)


def _exact_rotation_correlation(
    lmax,
    xvals,
    u,
    v,
    source_cl,
    tau2,
    c_parallel,
    c_perp,
    *,
    cubature_order=5,
    cubature_backend="product",
    sparse_level=4,
    source_oversampling=16,
    mean_response_order=0,
    mean_shift=None,
    mode_covariance_directions=None,
    return_mode_covariance_gradient=False,
):
    r"""Exact finite-rotation Gaussian correlation pullback from the v30 response note.

    ``mode_covariance_directions`` contains absolute variance changes in the diagonal basis
    ``(common_parallel, difference_parallel, common_perpendicular, difference_perpendicular)``.
    Each requested direction is evaluated with the whitened Price weight, reusing the ordinary
    finite-rotation samples without forming a dense covariance Jacobian.
    """
    if mean_response_order not in (0, 1, 2):
        raise ValueError("mean_response_order must be 0, 1, or 2")
    if mean_shift is None:
        mean_shift = np.zeros(4)
    mean_shift = np.asarray(mean_shift, dtype=np.float64)
    if mean_shift.shape != (4,):
        raise ValueError("mean_shift must have four endpoint Cartesian components")
    xvals = np.atleast_1d(np.asarray(xvals, dtype=np.float64))
    c_parallel = np.asarray(c_parallel, dtype=np.float64)
    c_perp = np.asarray(c_perp, dtype=np.float64)
    if c_parallel.shape != xvals.shape or c_perp.shape != xvals.shape:
        raise ValueError("deflection cross-correlators must have the same shape as xvals")
    covariance_directions = None
    if mode_covariance_directions is not None:
        covariance_directions = _prepare_mode_covariance_directions(mode_covariance_directions, xvals)
    needs_covariance_response = covariance_directions is not None or return_mode_covariance_gradient
    covariance_scale = max(float(tau2), np.max(np.abs(c_parallel)), np.max(np.abs(c_perp)), np.finfo(np.float64).tiny)
    eigenvalues = np.column_stack((tau2 + c_parallel, tau2 - c_parallel, tau2 + c_perp, tau2 - c_perp))
    if np.min(eigenvalues) < -5e-11 * covariance_scale:
        raise ValueError("endpoint deflection covariance is not positive semidefinite")
    eigenvalues = np.clip(eigenvalues, 0, None)

    # With no background deflection the pullback is exactly the ordinary source correlation; this
    # also avoids asking an interpolant to reproduce the identity transform.
    if (
        not np.any(eigenvalues)
        and mean_response_order == 0
        and not np.any(mean_shift)
        and not needs_covariance_response
    ):
        return _source_spin_correlation(lmax, xvals, source_cl, (u, v))
    if mean_response_order and np.any(eigenvalues <= 0):
        raise ValueError("exact mean-score responses require a positive-definite endpoint covariance at every node")
    if covariance_directions is not None:
        support_tolerance = 64 * np.finfo(np.float64).eps * covariance_scale
        null_support = eigenvalues <= support_tolerance
        direction_scale = max(float(np.max(np.abs(covariance_directions))), np.finfo(np.float64).tiny)
        if np.any(
            np.abs(covariance_directions) * null_support[None, ...] > 64 * np.finfo(np.float64).eps * direction_scale
        ):
            raise ValueError("mode covariance directions must vanish on zero-variance Gaussian modes")
    elif return_mode_covariance_gradient:
        support_tolerance = 64 * np.finfo(np.float64).eps * covariance_scale
        if np.any(eigenvalues <= support_tolerance):
            raise ValueError("a complete mode covariance gradient requires positive-definite Gaussian support")

    source_xi, source_interpolator = _source_spin_interpolator(lmax, source_cl, (u, v), source_oversampling)

    if cubature_backend == "product":
        normal_points, normal_weights = _standard_normal_hermite_grid(cubature_order)
    elif cubature_backend == "smolyak":
        normal_points, normal_weights = _standard_normal_smolyak_grid(sparse_level)
    else:
        raise ValueError("cubature_backend must be 'product' or 'smolyak'")
    inv_sqrt_two = 1 / np.sqrt(2)
    result = np.zeros(xvals.size, dtype=np.result_type(source_xi, np.complex128))
    first_response = None
    second_response = None
    if mean_response_order:
        first_response = np.zeros((xvals.size, 4), dtype=np.result_type(source_xi, np.complex128))
    if mean_response_order == 2:
        second_response = np.zeros((xvals.size, 4, 4), dtype=np.result_type(source_xi, np.complex128))
    covariance_jvp = None
    mode_covariance_gradient = None
    if needs_covariance_response:
        mode_covariance_gradient = np.zeros((xvals.size, 4), dtype=np.result_type(source_xi, np.complex128))
    if covariance_directions is not None:
        covariance_jvp = np.zeros(
            (xvals.size, covariance_directions.shape[0]), dtype=np.result_type(source_xi, np.complex128)
        )
    endpoint_to_modes = inv_sqrt_two * np.array(
        ((1, 1, 0, 0), (0, 0, 1, 1), (1, -1, 0, 0), (0, 0, 1, -1)), dtype=np.float64
    )
    for index, xbeta in enumerate(xvals):
        modes = normal_points * np.sqrt(eigenvalues[index])
        alpha1_parallel = (modes[:, 0] + modes[:, 1]) * inv_sqrt_two + mean_shift[0]
        alpha1_perp = (modes[:, 2] + modes[:, 3]) * inv_sqrt_two + mean_shift[1]
        alpha2_parallel = (modes[:, 0] - modes[:, 1]) * inv_sqrt_two + mean_shift[2]
        alpha2_perp = (modes[:, 2] - modes[:, 3]) * inv_sqrt_two + mean_shift[3]
        rotation1 = _endpoint_rotation_matrices(alpha1_parallel, alpha1_perp)
        rotation2 = _endpoint_rotation_matrices(alpha2_parallel, alpha2_perp)
        beta = np.arccos(np.clip(xbeta, -1, 1))
        cbeta, sbeta = np.cos(beta), np.sin(beta)
        baseline = np.array(((cbeta, 0, sbeta), (0, 1, 0), (-sbeta, 0, cbeta)))
        relative = np.einsum("...ji,jk,...kl->...il", rotation1, baseline, rotation2, optimize=True)
        xgamma, phase = _relative_rotation_spin_phase(relative, u, v)
        gamma = np.arccos(xgamma)
        integrand = phase * source_interpolator(gamma)
        weighted_integrand = normal_weights * integrand
        result[index] = np.sum(weighted_integrand)
        if needs_covariance_response:
            inverse_eigenvalues = np.divide(
                1,
                eigenvalues[index],
                out=np.zeros_like(eigenvalues[index]),
                where=eigenvalues[index] > support_tolerance,
            )
            price_scores = 0.5 * (normal_points**2 - 1) * inverse_eigenvalues
            mode_covariance_gradient[index] = weighted_integrand @ price_scores
            if covariance_directions is not None:
                covariance_jvp[index] = covariance_directions[:, index, :] @ mode_covariance_gradient[index]
        if mean_response_order:
            whitened_directions = endpoint_to_modes / np.sqrt(eigenvalues[index])
            score1 = normal_points @ whitened_directions.T
            first_response[index] = weighted_integrand @ score1
            if mean_response_order == 2:
                for first in range(4):
                    for second in range(first, 4):
                        score2 = score1[:, first] * score1[:, second] - np.dot(
                            whitened_directions[first], whitened_directions[second]
                        )
                        value = np.dot(weighted_integrand, score2)
                        second_response[index, first, second] = value
                        second_response[index, second, first] = value
    if mean_response_order == 0 and not needs_covariance_response:
        return np.real_if_close(result)
    response = {"N0": np.real_if_close(result)}
    if mean_response_order:
        response["mean_first"] = np.real_if_close(first_response)
    if mean_response_order == 2:
        response["mean_second"] = np.real_if_close(second_response)
    if covariance_directions is not None:
        response["covariance_jvp"] = np.real_if_close(covariance_jvp)
    if return_mode_covariance_gradient:
        response["mode_covariance_gradient"] = np.real_if_close(mode_covariance_gradient)
    return response


def exact_gaussian_spin_response_correlations(
    cl_xy,
    s,
    t,
    clpp,
    xvals,
    lmax=None,
    *,
    response_order=2,
    cubature_order=5,
    cubature_backend="product",
    sparse_level=4,
    source_oversampling=16,
    sigma2=None,
    Cg2=None,
    Cgl=None,
    mode_covariance_directions=None,
    clpp_directions=None,
    return_mode_covariance_gradient=False,
):
    r"""Exact Gaussian finite-rotation correlation and Cartesian mean-score responses.

    The four score indices are ``(endpoint1_parallel, endpoint1_perp, endpoint2_parallel,
    endpoint2_perp)``. ``mean_first`` contains derivatives with respect to those endpoint means;
    ``mean_second`` contains their symmetric Hessian. These raw correlation-space tensors are the
    convention-safe primitive from which helicity, H/G, and external-lens response channels are built.

    ``cubature_backend="product"`` uses a four-dimensional tensor-product Gauss--Hermite rule of
    one-dimensional order ``cubature_order``. ``cubature_backend="smolyak"`` instead uses the sparse
    common/difference grid selected by ``sparse_level``.

    Set either ``mode_covariance_directions`` or ``clpp_directions`` to evaluate matrix-free Price
    Jacobian--vector products on the same samples. The former contains absolute changes in the four
    diagonal mode variances, with shape ``(4,)``, ``(n_beta, 4)``, or
    ``(n_direction, n_beta, 4)``. The latter contains one or more directions in the input
    :math:`D_L^{\phi\phi}` convention, with shape ``(lmax+1,)`` or ``(n_direction, lmax+1)``. The
    returned ``covariance_jvp`` has shape ``(n_beta, n_direction)``.

    ``return_mode_covariance_gradient=True`` additionally returns the four local derivatives
    :math:`\partial\chi(\beta)/\partial\lambda_a(\beta)`. This requires positive-definite support
    and is primarily the reverse-mode primitive used by
    :func:`exact_gaussian_spin_covariance_vjp_cls`.
    """
    cl_xy = np.asarray(cl_xy)
    clpp = np.asarray(clpp)
    if lmax is None:
        lmax = len(cl_xy) - 1
    if lmax >= len(cl_xy) or lmax >= len(clpp):
        raise ValueError("lmax is larger than the input spectra")
    xvals = np.asarray(xvals, dtype=np.float64)
    ell = np.arange(lmax + 1, dtype=np.float64)
    ell_factor = ell * (ell + 1)
    ell_factor[0] = 1
    source_cl = np.array(cl_xy[: lmax + 1] * 2 * np.pi / ell_factor, copy=True)
    source_cl[0] = 0
    if sigma2 is None or Cg2 is None or Cgl is None:
        sigma2, Cg2, Cgl = lensing_correlations(clpp, xvals, lmax, return_cgl=True)
    if mode_covariance_directions is not None and clpp_directions is not None:
        raise ValueError("specify only one of mode_covariance_directions and clpp_directions")
    if clpp_directions is not None:
        mode_covariance_directions = _lensing_mode_covariance_directions(clpp_directions, xvals, lmax)
    cgl0 = np.asarray(Cgl) + np.asarray(sigma2)
    if not np.allclose(cgl0, cgl0[0], rtol=2e-11, atol=2e-15):
        raise ValueError("Cgl + sigma2 must be independent of separation")
    return _exact_rotation_correlation(
        lmax,
        xvals,
        s,
        t,
        source_cl,
        float(np.mean(cgl0)) / 2,
        (np.asarray(Cgl) - np.asarray(Cg2)) / 2,
        (np.asarray(Cgl) + np.asarray(Cg2)) / 2,
        cubature_order=cubature_order,
        cubature_backend=cubature_backend,
        sparse_level=sparse_level,
        source_oversampling=source_oversampling,
        mean_response_order=response_order,
        mode_covariance_directions=mode_covariance_directions,
        return_mode_covariance_gradient=return_mode_covariance_gradient,
    )


def _scalar_exact_mean_response_channels(mean_second):
    r"""Decompose a scalar endpoint-mean Hessian into the exact :math:`H/G` channels."""
    mean_second = np.asarray(mean_second)
    if mean_second.ndim < 2 or mean_second.shape[-2:] != (4, 4):
        raise ValueError("mean_second must end in the four endpoint Cartesian score indices")
    h_parallel = mean_second[..., 0, 0]
    h_perpendicular = mean_second[..., 1, 1]
    g_parallel = (mean_second[..., 0, 2] + mean_second[..., 2, 0]) / 2
    g_perpendicular = (mean_second[..., 1, 3] + mean_second[..., 3, 1]) / 2
    return {
        "H0_exact": np.real_if_close((h_parallel + h_perpendicular) / 2),
        "H2_exact": np.real_if_close((h_parallel - h_perpendicular) / 2),
        "G0_exact": np.real_if_close((g_parallel + g_perpendicular) / 2),
        "G2_exact": np.real_if_close((g_parallel - g_perpendicular) / 2),
    }


def exact_gaussian_scalar_response_correlations(
    cl_tt,
    clpp,
    xvals,
    lmax=None,
    *,
    cubature_order=5,
    cubature_backend="product",
    sparse_level=4,
    source_oversampling=16,
    sigma2=None,
    Cg2=None,
    Cgl=None,
    mode_covariance_directions=None,
    clpp_directions=None,
    return_mode_covariance_gradient=False,
):
    r"""Return the exact finite-rotation scalar correlation and its four mean-response channels.

    The keys ``H0_exact``, ``H2_exact``, ``G0_exact``, and ``G2_exact`` are the same-leg and split-leg
    endpoint-mean Hessian coefficients in Eq. ``exact-global-HG-tensor-decomposition`` of the v30
    response note. They are exact Gaussian mean-response correlations, not the normalized local
    source-descendant spectra returned by :func:`lensed_scalar_second_derivative_cls` and not the
    approximate common-damping response tables returned by :func:`lensed_response_correlations`.

    The returned ``N0`` entry and all four response entries are functions of the supplied ``xvals``.
    If ``mode_covariance_directions`` or ``clpp_directions`` is supplied, the result also includes
    the exact ``covariance_jvp`` described by :func:`exact_gaussian_spin_response_correlations`.
    """
    response = exact_gaussian_spin_response_correlations(
        cl_tt,
        0,
        0,
        clpp,
        xvals,
        lmax,
        response_order=2,
        cubature_order=cubature_order,
        cubature_backend=cubature_backend,
        sparse_level=sparse_level,
        source_oversampling=source_oversampling,
        sigma2=sigma2,
        Cg2=Cg2,
        Cgl=Cgl,
        mode_covariance_directions=mode_covariance_directions,
        clpp_directions=clpp_directions,
        return_mode_covariance_gradient=return_mode_covariance_gradient,
    )
    result = {"N0": response["N0"], **_scalar_exact_mean_response_channels(response["mean_second"])}
    if "covariance_jvp" in response:
        result["covariance_jvp"] = response["covariance_jvp"]
    if "mode_covariance_gradient" in response:
        result["mode_covariance_gradient"] = response["mode_covariance_gradient"]
    return result


def exact_gaussian_spin_covariance_jvp_cls(
    cl_xy,
    s,
    t,
    clpp,
    xvals,
    weights,
    lmax=None,
    *,
    mode_covariance_directions=None,
    clpp_directions=None,
    cubature_order=5,
    cubature_backend="product",
    sparse_level=4,
    source_oversampling=16,
    sigma2=None,
    Cg2=None,
    Cgl=None,
):
    r"""Return exact finite-rotation spectrum JVPs for deflection-covariance directions.

    Inputs and outputs use CAMB's :math:`D_l=l(l+1)C_l/(2\pi)` convention. The covariance
    directions have the conventions documented by :func:`exact_gaussian_spin_response_correlations`.
    The result has shape ``(lmax+1, n_direction)``. All directions share the source interpolant,
    finite-rotation samples, and outer Wigner recurrence.
    """
    if mode_covariance_directions is None and clpp_directions is None:
        raise ValueError("a mode_covariance_directions or clpp_directions input is required")
    response = exact_gaussian_spin_response_correlations(
        cl_xy,
        s,
        t,
        clpp,
        xvals,
        lmax,
        response_order=0,
        cubature_order=cubature_order,
        cubature_backend=cubature_backend,
        sparse_level=sparse_level,
        source_oversampling=source_oversampling,
        sigma2=sigma2,
        Cg2=Cg2,
        Cgl=Cgl,
        mode_covariance_directions=mode_covariance_directions,
        clpp_directions=clpp_directions,
    )
    if lmax is None:
        lmax = len(cl_xy) - 1
    raw_jvp = _wigner_d_transform_right_hand_sides(
        lmax, np.asarray(xvals), np.asarray(weights), response["covariance_jvp"], (s, t)
    )
    ell = np.arange(lmax + 1, dtype=np.float64)
    return np.real_if_close(raw_jvp * (ell * (ell + 1) / (2 * np.pi))[:, None])


def exact_gaussian_spin_covariance_vjp_cls(
    cl_xy,
    s,
    t,
    clpp,
    xvals,
    weights,
    output_cotangent,
    lmax=None,
    *,
    cubature_order=5,
    cubature_backend="product",
    sparse_level=4,
    source_oversampling=16,
    sigma2=None,
    Cg2=None,
    Cgl=None,
):
    r"""Apply the transpose exact covariance Jacobian to one lensed-spectrum cotangent.

    This is the reverse counterpart of :func:`exact_gaussian_spin_covariance_jvp_cls`. It returns
    ``J.T @ output_cotangent`` in the input :math:`D_L^{\phi\phi}` convention without constructing
    the dense matrix ``J``. The forward and reverse spectrum arrays use CAMB's
    :math:`D_l=l(l+1)C_l/(2\pi)` convention.
    """
    cl_xy = np.asarray(cl_xy)
    if lmax is None:
        lmax = len(cl_xy) - 1
    output_cotangent = np.asarray(output_cotangent)
    if output_cotangent.shape != (lmax + 1,):
        raise ValueError("output_cotangent must have shape (lmax+1,)")
    xvals = np.asarray(xvals, dtype=np.float64)
    weights = np.asarray(weights, dtype=np.float64)
    if weights.shape != xvals.shape:
        raise ValueError("weights must have the same shape as xvals")

    response = exact_gaussian_spin_response_correlations(
        cl_xy,
        s,
        t,
        clpp,
        xvals,
        lmax,
        response_order=0,
        cubature_order=cubature_order,
        cubature_backend=cubature_backend,
        sparse_level=sparse_level,
        source_oversampling=source_oversampling,
        sigma2=sigma2,
        Cg2=Cg2,
        Cgl=Cgl,
        return_mode_covariance_gradient=True,
    )
    ell_factor = np.arange(lmax + 1, dtype=np.float64)
    ell_factor *= ell_factor + 1
    correlation_cotangent = np.zeros(xvals.size, dtype=np.result_type(output_cotangent, np.float64))
    for ell, rows in _wigner_d_rows(lmax, xvals, ((s, t),)):
        correlation_cotangent += weights * rows[s, t] * ell_factor[ell] * output_cotangent[ell]
    mode_cotangent = correlation_cotangent[:, None] * response["mode_covariance_gradient"]
    return _lensing_mode_covariance_vjp(mode_cotangent, xvals, lmax)


def _kappa_plus(ls, s):
    ls = np.asarray(ls, dtype=np.float64)
    return np.sqrt(np.clip(ls * (ls + 1) - s * (s + 1), 0, None))


def _kappa_minus(ls, s):
    ls = np.asarray(ls, dtype=np.float64)
    return -np.sqrt(np.clip(ls * (ls + 1) - s * (s - 1), 0, None))


def _symmetrized_derivative_weight(lmax, s, order, r):
    r"""
    Symmetrized spin-derivative harmonic weight :math:`\lambda_{ls}^{N,r}` for l=0..lmax
    (Eq. sym-derivative-weight of the generalized-derivative-spectra note), built from the recursion
    :math:`\lambda^{N+1,r}_{ls}=\frac{N+1+r}{2(N+1)}\kappa^+_{l,s+r-1}\lambda^{N,r-1}_{ls}
    +\frac{N+1-r}{2(N+1)}\kappa^-_{l,s+r+1}\lambda^{N,r+1}_{ls}`, with :math:`\lambda^{0,0}_{ls}=1`.
    ``order`` is the derivative order N (>=0); ``r`` the net helicity (-N,...,N in steps of 2).
    """
    if order == 0:
        return np.ones(lmax + 1)
    table = {(0, 0): np.ones(lmax + 1)}
    for n in range(order):
        for rr in range(-(n + 1), n + 2, 2):
            term1 = np.zeros(lmax + 1)
            if (n, rr - 1) in table:
                term1 = (n + 1 + rr) / (2 * (n + 1)) * _kappa_plus(np.arange(lmax + 1), s + rr - 1) * table[n, rr - 1]
            term2 = np.zeros(lmax + 1)
            if (n, rr + 1) in table:
                term2 = (n + 1 - rr) / (2 * (n + 1)) * _kappa_minus(np.arange(lmax + 1), s + rr + 1) * table[n, rr + 1]
            table[n + 1, rr] = term1 + term2
    return table[order, r]


def local_lensed_derivative_spectrum(
    cl_xy,
    s,
    t,
    clpp,
    xvals,
    weights=None,
    lmax=None,
    deriv_x=(1, 1),
    deriv_y=(0, 0),
    normalized=True,
    sigma2=None,
    Cg2=None,
    Cgl=None,
    wigner_cache=None,
    remapping_backend="quadratic_common",
    bessel_tolerance=1e-12,
    bessel_max_order=32,
    exact_cubature_order=5,
    exact_cubature_backend="product",
    exact_sparse_level=4,
    exact_source_oversampling=16,
):
    r"""
    Curved-sky lensed source-derivative ("gradient hierarchy") spectrum: the :math:`N=p+q` rung of
    the source-derivative hierarchy. The default remapping is evaluated to second order in
    :math:`C_{{\rm gl},2}`; the Bessel and exact-rotation backends provide the handoff's reference
    alternatives.

    Given the unlensed cross-spectrum :math:`C_l^{XY}(s,t)` of a spin-s field X and spin-t field Y,
    returns the lensed spectrum of the symmetrized-derivative descendants
    :math:`\mathscr S_{p,r}X,\ \mathscr S_{q,w}Y`. ``deriv_x=deriv_y=(0,0)`` (N=0) reproduces the
    local Gaussian remapping spectrum of that spin pair; ``deriv_x=(1,\pm1)``,
    ``deriv_y=(0,0)`` (N=1) gives the Appendix-C local lensed-gradient descendants; N=2 combinations
    (e.g. ``deriv_x=(2,0)`` or ``deriv_x=deriv_y=(1,\pm1)``)
    give the curved-sky H0/H2/G0/G2 Hessian and gradient-gradient channels of that note's Sec. 11.6.

    :param cl_xy: unlensed :math:`D_l=l(l+1)C_l^{XY}(s,t)/2\pi` cross spectrum (zero-based array,
        as elsewhere in this module) of a spin-s field X and spin-t field Y
    :param s, t: integer spin weights of the source fields X, Y
    :param clpp: array of :math:`[L(L+1)]^2C_L^{\phi\phi}/2\pi` lensing potential power spectrum
    :param xvals: array of :math:`\cos\beta` values (e.g. Gauss-Legendre nodes from
        :func:`gauss_legendre_correlation`)
    :param weights: integration weights for xvals; if None only the correlation function
        :math:`\chi(\beta)` is returned (as in :func:`lensed_correlations`)
    :param lmax: maximum output L (also used for the internal l-sum); default from cl_xy
    :param deriv_x: (p, r), the symmetrized derivative order and net helicity applied to X
    :param deriv_y: (q, w), the symmetrized derivative order and net helicity applied to Y
    :param normalized: if True (default) divide by the output derivative weights, so the unlensed
        limit is cl_xy itself; if False return the unnormalized :math:`\widetilde C_L` (safer where
        the derivative weight can vanish, e.g. at the lowest few L; see that note's Sec. 12.2)
    :param sigma2, Cg2, Cgl: optional precomputed deflection correlators from
        :func:`lensing_correlations`. ``Cgl`` is required only by the two-index and exact-rotation
        backends and is computed from ``clpp`` when omitted.
    :param wigner_cache: deprecated compatibility argument. Production transforms now use two
        streaming Wigner passes and never retain a full ``(lmax+1, n_beta)`` grid.
    :param remapping_backend: ``"quadratic_common"`` (the CAMB-compatible five-Wigner baseline),
        ``"bessel_1index"`` (the full anisotropic Bessel sum), ``"bessel_2index"`` (the generic-spin
        Lewis--Challinor sum including ``Cgl``), or ``"exact_rotation"`` (finite-rotation Gaussian
        correlation pullback).
    :param bessel_tolerance: absolute tolerance for scaled modified-Bessel coefficient tails
    :param bessel_max_order: maximum allowed order in either Bessel index
    :param exact_cubature_order: one-dimensional Gauss--Hermite order used by the product exact cubature
    :param exact_cubature_backend: ``"product"`` or sparse common/difference ``"smolyak"``
    :param exact_sparse_level: Smolyak level used by the sparse exact cubature
    :param exact_source_oversampling: angular source-correlation samples per source multipole for the
        exact pullback interpolant
    :return: :math:`\chi(\beta)` array if weights is None; otherwise the lensed spectrum, in the same
        :math:`D_L=L(L+1)C_L/2\pi` convention as cl_xy if normalized, else the raw
        :math:`\widetilde C_L` of Eq. general-fullsky-derivative-spectrum (l=0..lmax)
    """
    cl_xy = np.asarray(cl_xy)
    clpp = np.asarray(clpp)
    if lmax is None:
        lmax = cl_xy.shape[0] - 1
    if lmax >= len(cl_xy) or lmax >= len(clpp):
        raise ValueError("lmax is larger than the input spectra")
    if remapping_backend not in ("quadratic_common", "bessel_1index", "bessel_2index", "exact_rotation"):
        raise ValueError(
            "remapping_backend must be 'quadratic_common', 'bessel_1index', 'bessel_2index', or 'exact_rotation'"
        )
    xvals = np.asarray(xvals, dtype=np.float64)
    ls = np.arange(0, lmax + 1, dtype=np.float64)
    lfacs = ls * (ls + 1)
    lfacs_safe = lfacs.copy()
    lfacs_safe[0] = 1
    Cl = np.array(cl_xy[: lmax + 1] * (2 * np.pi / lfacs_safe), copy=True)
    Cl[0] = 0

    p, r = deriv_x
    q, w = deriv_y
    for name, order, helicity in (("deriv_x", p, r), ("deriv_y", q, w)):
        if order < 0 or abs(helicity) > order or (order - helicity) % 2:
            raise ValueError(f"{name} must contain order >= 0 and helicity -order,-order+2,...,order")
    wx = _symmetrized_derivative_weight(lmax, s, p, r)
    wy = _symmetrized_derivative_weight(lmax, t, q, w)
    Sl = wx * wy * Cl

    u = s + r
    v = t + w

    needs_cgl = remapping_backend in ("bessel_2index", "exact_rotation")
    if sigma2 is None or Cg2 is None or (needs_cgl and Cgl is None):
        sigma2, Cg2, calculated_cgl = lensing_correlations(clpp, xvals, lmax, return_cgl=True)
        if Cgl is None:
            Cgl = calculated_cgl

    if remapping_backend == "quadratic_common":
        _, chi = _stream_kernel_chi(lmax, xvals, u, v, sigma2, Cg2, Sl, need_d0=False)
    elif remapping_backend in ("bessel_1index", "bessel_2index"):
        chi = _stream_bessel_kernel_chi(
            lmax,
            xvals,
            u,
            v,
            sigma2,
            Cg2,
            Sl,
            Cgl=Cgl,
            backend=remapping_backend,
            bessel_tolerance=bessel_tolerance,
            bessel_max_order=bessel_max_order,
        )
    else:
        cgl0 = np.asarray(Cgl) + np.asarray(sigma2)
        if not np.allclose(cgl0, cgl0[0], rtol=2e-11, atol=2e-15):
            raise ValueError("Cgl + sigma2 must be independent of separation")
        tau2 = float(np.mean(cgl0)) / 2
        c_parallel = (np.asarray(Cgl) - np.asarray(Cg2)) / 2
        c_perp = (np.asarray(Cgl) + np.asarray(Cg2)) / 2
        chi = _exact_rotation_correlation(
            lmax,
            xvals,
            u,
            v,
            Sl,
            tau2,
            c_parallel,
            c_perp,
            cubature_order=exact_cubature_order,
            cubature_backend=exact_cubature_backend,
            sparse_level=exact_sparse_level,
            source_oversampling=exact_source_oversampling,
        )

    if weights is None:
        return chi

    # Second streaming pass: no full base Wigner grid is retained.
    CL = _wigner_d_transform(lmax, xvals, weights, chi, (u, v))
    if normalized:
        denom = wx * wy
        CL = np.divide(CL, denom, out=np.zeros_like(CL), where=denom != 0)
        CL = CL * lfacs / (2 * np.pi)
    return CL


def curved_sky_gradient_spectrum(*args, **kwargs):
    """Compatibility name for :func:`local_lensed_derivative_spectrum`.

    This function implements the local/source-derivative backend, not the globally spherical Gaussian
    response. New response calculations should use :func:`lensed_response_correlations` or
    :func:`lensed_spin_response_cls`.
    """
    return local_lensed_derivative_spectrum(*args, **kwargs)


def fortran_lensed_scalar_second_derivative_cls(
    cl_tt,
    clpp,
    lmax=None,
    lmax_lensed=None,
    sampling_factor=1.4,
    remapping_backend="quadratic_common",
    bessel_tolerance=1e-12,
    bessel_max_order=32,
):
    r"""Evaluate the four scalar :math:`N=2` source spectra with the fused Fortran transform."""
    from ctypes import POINTER, byref, c_double, c_int

    from .baseconfig import lib_import, numpy_1d, numpy_2d

    cl_tt = np.ascontiguousarray(cl_tt, dtype=np.float64)
    clpp = np.ascontiguousarray(clpp, dtype=np.float64)
    if cl_tt.ndim != 1 or clpp.ndim != 1:
        raise ValueError("cl_tt and clpp must be one-dimensional arrays")
    if lmax is None:
        lmax = min(cl_tt.shape[0], clpp.shape[0]) - 1
    if lmax >= cl_tt.shape[0] or lmax >= clpp.shape[0]:
        raise ValueError("lmax is larger than the input spectra")
    if lmax_lensed is None:
        lmax_lensed = lmax
    if lmax_lensed > lmax:
        raise ValueError("lmax_lensed must not exceed lmax")
    if sampling_factor <= 0:
        raise ValueError("sampling_factor must be positive")
    if remapping_backend not in ("quadratic_common", "bessel_1index", "bessel_2index"):
        raise ValueError("the Fortran implementation supports 'quadratic_common', 'bessel_1index', or 'bessel_2index'")
    if bessel_tolerance <= 0:
        raise ValueError("bessel_tolerance must be positive")
    if bessel_max_order < 0:
        raise ValueError("bessel_max_order must be non-negative")

    cl_tt = np.ascontiguousarray(cl_tt[: lmax + 1])
    clpp = np.ascontiguousarray(clpp[: lmax + 1])
    result = np.zeros((lmax_lensed + 1, 4), dtype=np.float64)
    lmax_arg = c_int(lmax)
    lmax_lensed_arg = c_int(lmax_lensed)
    sampling_arg = c_double(sampling_factor)
    if remapping_backend == "quadratic_common":
        scalar_second = lib_import("lensing", "", "curvedskyscalarsecondfromcls")
        scalar_second.argtypes = [numpy_1d, numpy_1d, POINTER(c_int), POINTER(c_int), POINTER(c_double), numpy_2d]
        scalar_second(
            cl_tt,
            clpp,
            byref(lmax_arg),
            byref(lmax_lensed_arg),
            byref(sampling_arg),
            result,
        )
    else:
        suffix = "lc1" if remapping_backend == "bessel_1index" else "lc2"
        scalar_second = lib_import("lensing", "", f"curvedskyscalarsecondfromcls{suffix}")
        scalar_second.argtypes = [
            numpy_1d,
            numpy_1d,
            POINTER(c_int),
            POINTER(c_int),
            POINTER(c_double),
            POINTER(c_double),
            POINTER(c_int),
            numpy_2d,
        ]
        tolerance_arg = c_double(bessel_tolerance)
        max_order_arg = c_int(bessel_max_order)
        scalar_second(
            cl_tt,
            clpp,
            byref(lmax_arg),
            byref(lmax_lensed_arg),
            byref(sampling_arg),
            byref(tolerance_arg),
            byref(max_order_arg),
            result,
        )
    return result


def lensed_scalar_second_derivative_cls(
    cl_tt,
    clpp,
    lmax=None,
    lmax_lensed=None,
    sampling_factor=1.4,
    cache=True,
    remapping_backend="quadratic_common",
    implementation="python",
    **backend_kwargs,
):
    r"""Return the four allocation-resolved scalar N=2 spectra ``H0, H2, G0, G2``.

    ``H`` puts both source derivatives on the first leg; ``G`` puts one on each leg. The result uses
    the normalized :math:`D_L` convention and has shape ``(lmax_lensed + 1, 4)``. Set
    ``implementation="fortran"`` for the fused production implementation of the quadratic, LC1,
    or LC2 remapping backend. Boundary modes with
    a vanishing derivative normalization are returned as zero; use
    :func:`local_lensed_derivative_spectrum` with ``normalized=False`` for raw boundary channels.
    """
    if implementation == "fortran":
        return fortran_lensed_scalar_second_derivative_cls(
            cl_tt,
            clpp,
            lmax=lmax,
            lmax_lensed=lmax_lensed,
            sampling_factor=sampling_factor,
            remapping_backend=remapping_backend,
            **backend_kwargs,
        )
    if implementation != "python":
        raise ValueError("implementation must be 'python' or 'fortran'")
    cl_tt = np.asarray(cl_tt)
    clpp = np.asarray(clpp)
    if lmax is None:
        lmax = len(cl_tt) - 1
    if lmax >= len(cl_tt) or lmax >= len(clpp):
        raise ValueError("lmax is larger than the input spectra")
    if lmax_lensed is not None and lmax_lensed > lmax:
        raise ValueError("lmax_lensed must not exceed lmax")
    xvals, weights = _cached_gauss_legendre(int(sampling_factor * lmax) + 1, cache)
    sigma2, Cg2, Cgl = lensing_correlations(clpp, xvals, lmax, return_cgl=True)
    common = {
        "clpp": clpp,
        "xvals": xvals,
        "weights": weights,
        "lmax": lmax,
        "sigma2": sigma2,
        "Cg2": Cg2,
        "Cgl": Cgl,
        "remapping_backend": remapping_backend,
        **backend_kwargs,
    }
    channels = (
        local_lensed_derivative_spectrum(cl_tt, 0, 0, deriv_x=(2, 0), deriv_y=(0, 0), **common),
        local_lensed_derivative_spectrum(cl_tt, 0, 0, deriv_x=(2, 2), deriv_y=(0, 0), **common),
        local_lensed_derivative_spectrum(cl_tt, 0, 0, deriv_x=(1, 1), deriv_y=(1, 1), **common),
        local_lensed_derivative_spectrum(cl_tt, 0, 0, deriv_x=(1, 1), deriv_y=(1, -1), **common),
    )
    result = np.real_if_close(np.column_stack(channels))
    if lmax_lensed is not None:
        return result[: lmax_lensed + 1]
    return result


def fortran_lensed_gradient_cls(
    cls,
    clpp,
    lmax=None,
    lmax_lensed=None,
    sampling_factor=1.4,
    remapping_backend="quadratic_common",
    bessel_tolerance=1e-12,
    bessel_max_order=32,
):
    r"""Evaluate the curved-sky source-gradient spectra with the fused Fortran transform.

    This is the compiled counterpart of ``lensed_gradient_cls(..., response_backend="source")`` for
    the ``"quadratic_common"``, all-order ``"bessel_1index"`` (LC1), and all-order
    ``"bessel_2index"`` (LC2) remapping backends. It performs a
    full-range Gauss--Legendre transform and shares the deflection covariance and symmetry-reduced
    Wigner-d recurrences across all six output channels. No flat-sky replacement, angular
    interpolation, multipole interpolation, or truncated angular range is used.

    ``"bessel_2index"`` implements the finite-support LC2 sum as printed in the v30 note. It is an
    approximation reference, not the exact finite-rotation backend, and retains the note's small
    coincidence-normalization residual at low-ell spin-support boundaries.

    Inputs and outputs use the same :math:`D_l` conventions as :func:`lensed_gradient_cls`.
    """
    from ctypes import POINTER, byref, c_double, c_int

    from .baseconfig import lib_import, numpy_1d, numpy_2d

    cls = np.ascontiguousarray(cls, dtype=np.float64)
    clpp = np.ascontiguousarray(clpp, dtype=np.float64)
    if cls.ndim != 2 or cls.shape[1] < 4:
        raise ValueError("cls must be a two-dimensional array with TT, EE, BB, and TE columns")
    if lmax is None:
        lmax = min(cls.shape[0], clpp.shape[0]) - 1
    if lmax >= cls.shape[0] or lmax >= clpp.shape[0]:
        raise ValueError("lmax is larger than the input spectra")
    if lmax_lensed is None:
        lmax_lensed = lmax
    if lmax_lensed > lmax:
        raise ValueError("lmax_lensed must not exceed lmax")
    if sampling_factor <= 0:
        raise ValueError("sampling_factor must be positive")
    if remapping_backend not in ("quadratic_common", "bessel_1index", "bessel_2index"):
        raise ValueError("the Fortran implementation supports 'quadratic_common', 'bessel_1index', or 'bessel_2index'")
    if bessel_tolerance <= 0:
        raise ValueError("bessel_tolerance must be positive")
    if bessel_max_order < 0:
        raise ValueError("bessel_max_order must be non-negative")

    cls = np.ascontiguousarray(cls[: lmax + 1, :4])
    clpp = np.ascontiguousarray(clpp[: lmax + 1])
    result = np.zeros((lmax_lensed + 1, 6), dtype=np.float64)
    lmax_arg = c_int(lmax)
    lmax_lensed_arg = c_int(lmax_lensed)
    sampling_arg = c_double(sampling_factor)
    if remapping_backend == "quadratic_common":
        curved_grads = lib_import("lensing", "", "curvedskycgradsfromcls")
        curved_grads.argtypes = [numpy_2d, numpy_1d, POINTER(c_int), POINTER(c_int), POINTER(c_double), numpy_2d]
        curved_grads(
            cls,
            clpp,
            byref(lmax_arg),
            byref(lmax_lensed_arg),
            byref(sampling_arg),
            result,
        )
    else:
        suffix = "lc1" if remapping_backend == "bessel_1index" else "lc2"
        curved_grads = lib_import("lensing", "", f"curvedskycgradsfromcls{suffix}")
        curved_grads.argtypes = [
            numpy_2d,
            numpy_1d,
            POINTER(c_int),
            POINTER(c_int),
            POINTER(c_double),
            POINTER(c_double),
            POINTER(c_int),
            numpy_2d,
        ]
        tolerance_arg = c_double(bessel_tolerance)
        max_order_arg = c_int(bessel_max_order)
        curved_grads(
            cls,
            clpp,
            byref(lmax_arg),
            byref(lmax_lensed_arg),
            byref(sampling_arg),
            byref(tolerance_arg),
            byref(max_order_arg),
            result,
        )
    return result


def _exact_lensed_gradient_cls(
    cls,
    xvals,
    weights,
    lmax,
    lmax_lensed,
    sigma2,
    Cg2,
    Cgl,
    cubature_order,
    cubature_backend,
    sparse_level,
    source_oversampling,
):
    """Evaluate all exact N=1 helicity channels while sharing their angular geometry."""
    ell = np.arange(lmax + 1, dtype=np.float64)
    ell_factor = ell * (ell + 1)
    ell_factor_safe = ell_factor.copy()
    ell_factor_safe[0] = 1
    requests = []

    def add_request(name, cl_source, s, t, helicity):
        source_cl = np.array(cl_source[: lmax + 1] * (2 * np.pi / ell_factor_safe), copy=True)
        source_cl[0] = 0
        source_spin = -s
        derivative_weight = _symmetrized_derivative_weight(lmax, source_spin, 1, helicity)
        pair = (source_spin + helicity, t)
        requests.append((name, helicity, pair, derivative_weight, derivative_weight * source_cl))

    TT = cls[: lmax + 1, 0]
    EE = cls[: lmax + 1, 1]
    BB = cls[: lmax + 1, 2]
    TE = cls[: lmax + 1, 3]
    # For real parity-even spectra, simultaneously reflecting both source spins and the
    # derivative helicity gives the same normalized spectrum. Evaluate one representative from
    # each reflection pair and reconstruct its partner exactly. Besides halving the work, this
    # prevents last-bit reflection noise from leaking into the small B/transverse combinations.
    add_request("TT", TT, 0, 0, 1)
    for t in (2, -2):
        source = EE - t / 2 * BB
        for helicity in (1, -1):
            add_request(f"PP_2_{t}", source, 2, t, helicity)
    for helicity in (1, -1):
        add_request("TP_2", TE, 2, 0, helicity)

    cgl0 = np.asarray(Cgl) + np.asarray(sigma2)
    if not np.allclose(cgl0, cgl0[0], rtol=2e-11, atol=2e-15):
        raise ValueError("Cgl + sigma2 must be independent of separation")
    chi = _exact_rotation_correlations(
        lmax,
        xvals,
        tuple(request[2] for request in requests),
        np.asarray(tuple(request[4] for request in requests)),
        float(np.mean(cgl0)) / 2,
        (np.asarray(Cgl) - np.asarray(Cg2)) / 2,
        (np.asarray(Cgl) + np.asarray(Cg2)) / 2,
        cubature_order=cubature_order,
        cubature_backend=cubature_backend,
        sparse_level=sparse_level,
        source_oversampling=source_oversampling,
    )
    raw_spectra = _wigner_d_transform_paired_right_hand_sides(
        lmax, xvals, weights, chi, tuple(request[2] for request in requests)
    )
    spectra = {}
    for request_index, (name, helicity, _, derivative_weight, _) in enumerate(requests):
        normalized = np.divide(
            raw_spectra[:, request_index],
            derivative_weight,
            out=np.zeros_like(raw_spectra[:, request_index]),
            where=derivative_weight != 0,
        )
        spectra[name, helicity] = normalized * ell_factor / (2 * np.pi)
    spectra["TT", -1] = spectra["TT", 1]
    for t in (2, -2):
        for helicity in (1, -1):
            spectra[f"PP_-2_{-t}", -helicity] = spectra[f"PP_2_{t}", helicity]
    for helicity in (1, -1):
        spectra["TP_-2", -helicity] = spectra["TP_2", helicity]

    def parallel_perpendicular(name):
        return (spectra[name, 1] + spectra[name, -1]) / 2, (spectra[name, 1] - spectra[name, -1]) / 2

    cpar_TT, _ = parallel_perpendicular("TT")
    cpar_PP = {}
    cperp_PP = {}
    for s in (2, -2):
        for t in (2, -2):
            cpar_PP[s, t], cperp_PP[s, t] = parallel_perpendicular(f"PP_{s}_{t}")
    cpar_TP = {}
    cperp_TP = {}
    for s in (2, -2):
        cpar_TP[s], cperp_TP[s] = parallel_perpendicular(f"TP_{s}")

    columns = (
        cpar_TT,
        0.25 * (cpar_PP[2, 2] + cpar_PP[2, -2] + cpar_PP[-2, 2] + cpar_PP[-2, -2]),
        0.25 * (-cpar_PP[2, 2] + cpar_PP[2, -2] + cpar_PP[-2, 2] - cpar_PP[-2, -2]),
        -0.5 * (cperp_PP[2, 2] - cperp_PP[-2, -2]),
        0.5 * (cpar_TP[2] + cpar_TP[-2]),
        0.5 * (-cperp_TP[2] + cperp_TP[-2]),
    )
    result = np.real_if_close(np.column_stack(columns))
    result[: min(3, lmax + 1), 1:] = 0
    if lmax_lensed is not None:
        return result[: lmax_lensed + 1]
    return result


def lensed_gradient_cls(
    cls,
    clpp,
    lmax=None,
    lmax_lensed=None,
    sampling_factor=1.4,
    cache=True,
    response_backend="source",
    remapping_backend="quadratic_common",
    bessel_tolerance=1e-12,
    bessel_max_order=32,
    exact_cubature_order=5,
    exact_cubature_backend="product",
    exact_sparse_level=4,
    exact_source_oversampling=16,
    implementation="python",
):
    r"""
    Curved-sky lensed-gradient responses, i.e. the counterpart of the flat-sky spectra returned by
    :meth:`.results.CAMBdata.get_lensed_gradient_cls` (Appendix C of arXiv:1101.2234). These are the
    non-perturbative one-endpoint responses entering the CMB lensing
    bispectrum (e.g. arXiv:1101.2234, arXiv:1906.08760), evaluated here on the sphere rather than in
    the flat-sky approximation. The default source and common-Hermite backends retain
    :math:`C_{{\rm gl},2}` through second order; full-Bessel and exact finite-rotation source remapping
    are selectable references.

    ``response_backend="common_hermite"`` means the Gaussian mean-shift/Hermite response identities
    evaluated in the same curved-sky
    correlation-function approximation already used for the ordinary lensed spectra (isotropic variance
    kept non-perturbatively, inter-point covariance expanded through second order in
    :math:`C_{{\rm gl},2}`, with one common damping exponent). That shared scheme is what makes scalar
    N=0 a direct regression target against :func:`lensed_correlations`. Set ``response_backend="source"``
    for source-derivative spectra, with ``remapping_backend`` selecting their remapping accuracy. This
    remains the default while the Hermite response is experimental. The old names ``"global"`` and
    ``"local"`` remain accepted as compatibility aliases.

    Checked against :meth:`.results.CAMBdata.get_lensed_gradient_cls` in the high-l flat-sky limit for
    typical :math:`\Lambda\rm CDM`-plus-lensing spectra, for both ``response_backend`` choices. The
    spectra with an unlensed part agree at sub-percent level once the input bandlimit is converged. The
    purely lensing-generated B grad B, PP_perp and TP_perp spectra have percent-level geometric
    differences and are more sensitive to input truncation and zero crossings. The flat-sky TE kernels
    also retain one fewer order in :math:`C_{{\rm gl},2}`, so not every residual difference is a
    curvature correction. The ``"common_hermite"`` and ``"source"`` backends agree with each other
    to much higher precision than either agrees with the flat-sky limit when the source backend is
    ``"quadratic_common"``.

    The normalized polarization responses are not defined at :math:`L=2`, where one of the output
    derivative weights vanishes. The polarization-related columns are set to zero there. Use the
    unnormalized response correlations directly when constructing a response that needs that boundary mode.

    :param cls: 2D array of unlensed cls(L,ix), with L starting at zero and ix=0,1,2,3 in order
        TT, EE, BB, TE. cls should include :math:`\ell(\ell+1)/2\pi` factors.
    :param clpp: array of :math:`[L(L+1)]^2C_L^{\phi\phi}/2\pi` lensing potential power spectrum
        (zero based)
    :param lmax: optional maximum L to use from the cls arrays
    :param lmax_lensed: optional maximum L for the returned array (lmax_lensed <= lmax). For accurate results near
        a high output cutoff, provide source spectra beyond that cutoff by setting ``lmax > lmax_lensed``; the
        derivative-weighted lensing-only channels require especially generous input padding.
    :param sampling_factor: Gauss-Legendre integration uses degree int(sampling_factor*lmax)+1
    :param cache: cache the Gauss-Legendre nodes/weights between calls (as in :func:`lensed_cls`)
    :param response_backend: ``"source"`` (default) for source-derivative spectra or
        ``"common_hermite"`` for the common-damping Gaussian Hermite response
    :param remapping_backend: source-remapping backend passed to
        :func:`local_lensed_derivative_spectrum`; ignored by ``"common_hermite"``
    :param bessel_tolerance: scaled Bessel tail tolerance for a Bessel remapping backend
    :param bessel_max_order: maximum Bessel order before a convergence diagnostic is raised
    :param exact_cubature_order: one-dimensional order for product Gauss--Hermite exact remapping
    :param exact_cubature_backend: ``"product"`` or sparse common/difference ``"smolyak"``
    :param exact_sparse_level: Smolyak level for sparse exact remapping
    :param exact_source_oversampling: source-correlation angular oversampling for exact remapping
    :param implementation: ``"python"`` (default) for the reference implementation, or ``"fortran"``
        for the fused compiled transform. The Fortran path supports ``response_backend="source"``
        with ``remapping_backend="quadratic_common"``, ``"bessel_1index"``, or ``"bessel_2index"``.
    :return: array cls_grad[0:lmax+1, 0:6], with columns T grad T, E grad E, B grad B, PP_perp,
        T grad E, TP_perp (the same six spectra, in the same order and :math:`D_l` convention, as the
        first six columns of :meth:`.results.CAMBdata.get_lensed_gradient_cls`)
    """
    if lmax is None:
        lmax = cls.shape[0] - 1
    cls = np.asarray(cls)
    clpp = np.asarray(clpp)
    if cls.ndim != 2 or cls.shape[1] < 4:
        raise ValueError("cls must be a two-dimensional array with TT, EE, BB, and TE columns")
    if lmax >= cls.shape[0] or lmax >= clpp.shape[0]:
        raise ValueError("lmax is larger than the input spectra")
    if lmax_lensed is not None and lmax_lensed > lmax:
        raise ValueError("lmax_lensed must not exceed lmax")
    response_backend = {"global": "common_hermite", "local": "source"}.get(response_backend, response_backend)
    if response_backend not in ("common_hermite", "source"):
        raise ValueError("response_backend must be 'source' or 'common_hermite'")
    if implementation not in ("python", "fortran"):
        raise ValueError("implementation must be 'python' or 'fortran'")
    if implementation == "fortran":
        if response_backend != "source" or remapping_backend not in (
            "quadratic_common",
            "bessel_1index",
            "bessel_2index",
        ):
            raise ValueError(
                "the Fortran implementation requires response_backend='source' and remapping_backend "
                "'quadratic_common', 'bessel_1index', or 'bessel_2index'"
            )
        return fortran_lensed_gradient_cls(
            cls,
            clpp,
            lmax,
            lmax_lensed,
            sampling_factor,
            remapping_backend,
            bessel_tolerance,
            bessel_max_order,
        )
    npoints = int(sampling_factor * lmax) + 1
    xvals, weights = _cached_gauss_legendre(npoints, cache)

    TT = cls[: lmax + 1, 0]
    EE = cls[: lmax + 1, 1]
    BB = cls[: lmax + 1, 2]
    TE = cls[: lmax + 1, 3]
    clpp_l = clpp[: lmax + 1]

    sigma2, Cg2, Cgl = lensing_correlations(clpp_l, xvals, lmax, return_cgl=True)

    if response_backend == "source" and remapping_backend == "exact_rotation":
        return _exact_lensed_gradient_cls(
            cls,
            xvals,
            weights,
            lmax,
            lmax_lensed,
            sigma2,
            Cg2,
            Cgl,
            exact_cubature_order,
            exact_cubature_backend,
            exact_sparse_level,
            exact_source_oversampling,
        )

    def cpar_cperp(cl_source, s, t):
        if response_backend == "source":
            common = {
                "clpp": clpp_l,
                "xvals": xvals,
                "weights": weights,
                "lmax": lmax,
                "deriv_y": (0, 0),
                "sigma2": sigma2,
                "Cg2": Cg2,
                "Cgl": Cgl,
                "remapping_backend": remapping_backend,
                "bessel_tolerance": bessel_tolerance,
                "bessel_max_order": bessel_max_order,
                "exact_cubature_order": exact_cubature_order,
                "exact_cubature_backend": exact_cubature_backend,
                "exact_sparse_level": exact_sparse_level,
                "exact_source_oversampling": exact_source_oversampling,
            }
            c_minus = local_lensed_derivative_spectrum(cl_source, -s, t, deriv_x=(1, 1), **common)
            c_plus = local_lensed_derivative_spectrum(cl_source, -s, t, deriv_x=(1, -1), **common)
            return (c_minus + c_plus) / 2, (c_minus - c_plus) / 2
        # The master response differentiates the opposite-spin first field. The reduced global engine
        # returns the same normalized helicity half-sum/difference used by the Appendix-C assembly.
        response = lensed_spin_response_cls(
            cl_source,
            -s,
            t,
            clpp_l,
            xvals,
            weights,
            lmax,
            sigma2=sigma2,
            Cg2=Cg2,
            include_n0=False,
        )
        return response["R1_parallel"], response["R1_perp"]

    cpar_TT, _ = cpar_cperp(TT, 0, 0)

    # Spin-basis P = E+iB cross spectra (Eq. first-response-bispectrum-pipeline step 3), with EB=0:
    # C_l^{PP}(a,b) = C_l^EE + (a/2)(b/2) C_l^BB for a,b = +-2.
    def pp_source(a, b):
        return EE + (a * b / 4.0) * BB

    cpar_PP = {}
    cperp_PP = {}
    for sp in (2, -2):
        for tp in (2, -2):
            cpar_PP[sp, tp], cperp_PP[sp, tp] = cpar_cperp(pp_source(-sp, tp), sp, tp)

    # Physical T/E/B projections (Eq. camb-fullsky-first-gradient-combinations), with
    # u_E(+-2) = 1/2, u_B(+-2) = +-1/(2i):
    EE_grad = 0.25 * (cpar_PP[2, 2] + cpar_PP[2, -2] + cpar_PP[-2, 2] + cpar_PP[-2, -2])
    BB_grad = 0.25 * (-cpar_PP[2, 2] + cpar_PP[2, -2] + cpar_PP[-2, 2] - cpar_PP[-2, -2])
    # PP_perp is the transverse part of <grad P, P>, not the transverse projection of
    # <grad E, E>.  It therefore comes from the equal-spin PP correlations.  The reflected
    # (-2, -2) channel has the opposite transverse orientation; averaging the two also makes
    # the convention explicit and suppresses numerical reflection-symmetry noise.
    PPperp = -0.5 * (cperp_PP[2, 2] - cperp_PP[-2, -2])

    cpar_TP = {}
    cperp_TP = {}
    for sp in (2, -2):
        cpar_TP[sp], cperp_TP[sp] = cpar_cperp(TE, sp, 0)

    TgradE = 0.5 * (cpar_TP[2] + cpar_TP[-2])
    # Match the epsilon_12=+1 transverse orientation used by CAMB's flat-sky API.
    TPperp = 0.5 * (-cperp_TP[2] + cperp_TP[-2])

    out = np.zeros((lmax + 1, 6))
    out[:, 0] = cpar_TT
    out[:, 1] = EE_grad
    out[:, 2] = BB_grad
    out[:, 3] = PPperp
    out[:, 4] = TgradE
    out[:, 5] = TPperp
    out[: min(3, lmax + 1), 1:] = 0
    if lmax_lensed is not None:
        return out[: lmax_lensed + 1]
    return out
