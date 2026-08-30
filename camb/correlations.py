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
from typing import NamedTuple

import numpy as np
from scipy.special import gammaln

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


def _lensing_template():
    global _lensing_template_cache
    if _lensing_template_cache is None:
        template = osp.join(osp.dirname(__file__), "HighLExtrapTemplate_lenspotentialCls.dat")
        if not osp.exists(template):
            template = osp.abspath(
                osp.join(osp.dirname(__file__), "..", "fortran", "HighLExtrapTemplate_lenspotentialCls.dat")
            )
        data = np.loadtxt(template)
        lmax = int(data[-1, 0])
        template_cls = np.zeros((lmax + 1, 5))
        ell = data[:, 0].astype(int)
        template_cls[ell, :4] = data[:, 1:5]
        template_cls[ell, 4] = data[:, 5]
        template_cls.flags.writeable = False
        _lensing_template_cache = template_cls
    return _lensing_template_cache


def _extrapolate_lensing_inputs(cls, clpp, lmax):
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
        tt_scale = cls_out[cls_lmax, 0] / template[cls_lmax, 0]
        ee_scale = cls_out[cls_lmax, 1] / template[cls_lmax, 1]
        te_scale = np.sqrt(max(0.0, tt_scale * ee_scale))
        cls_out[cls_lmax + 1 :, 0] = template[cls_lmax + 1 : lmax + 1, 0] * tt_scale
        cls_out[cls_lmax + 1 :, 1] = template[cls_lmax + 1 : lmax + 1, 1] * ee_scale
        cls_out[cls_lmax + 1 :, 2] = template[cls_lmax + 1 : lmax + 1, 2]
        cls_out[cls_lmax + 1 :, 3] = template[cls_lmax + 1 : lmax + 1, 3] * te_scale

    if lmax > clpp_lmax:
        if clpp_lmax < 2:
            raise ValueError("clpp must include l>=2 to extrapolate with the high-L template")
        clpp_scale = clpp_out[clpp_lmax] / template[clpp_lmax, 4]
        clpp_out[clpp_lmax + 1 :] = template[clpp_lmax + 1 : lmax + 1, 4] * clpp_scale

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
        comes for free from :math:`\sigma^2(x) = C_{\rm gl}(0)-C_{\rm gl}(x)`. It is not needed by the
        kernels in this module, which drop it (they are the :math:`C_{\rm gl}\to 0` specialization of
        the two-index Lewis-Challinor form), but it is the only extra covariance input a two-index
        kernel would need.
    :return: array of :math:`\sigma^2(x)`, array of :math:`C_{{\rm gl},2}(x)`, and if ``return_cgl``
        also array of :math:`C_{\rm gl}(x)`
    """
    if lmax is None:
        lmax = clpp.shape[0] - 1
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
        return sigmasq, Cg2, np.sum(cphil3) - sigmasq
    return sigmasq, Cg2


def lensing_R(clpp, lmax=None):
    r"""
    Get :math:`R \equiv \frac{1}{2} \langle |\nabla \phi|^2\rangle`

    :param clpp: array of :math:`[L(L+1)]^2 C_L^{\phi\phi}/2\pi` lensing potential power spectrum
    :param lmax: optional maximum L to use from the cls arrays
    :return: R
    """
    if lmax is None:
        lmax = clpp.shape[0] - 1
    ls = np.arange(1, lmax + 1, dtype=np.float64)
    cldd = clpp[1:] / (ls * (ls + 1))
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
        cls, clpp = _extrapolate_lensing_inputs(cls, clpp, lmax)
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
        if (s, t) != (0, 0):
            raise ValueError(f"{channel} is currently implemented only for scalar source pairs")
        scalar_second_response = {
            "H0": (
                _ResponseTerm(2, 0, B(0, 0, 1), B(0, 0), (0, 0)),
                _ResponseTerm(-2, 1, B(-1, 0, 1), B(1, 0), (-1, 1)),
                _ResponseTerm(-2, 1, B(1, 0, 1), B(-1, 0), (1, -1)),
                _ResponseTerm(1, 2, B(-2, 0, 1), B(2, 0), (-2, 2)),
                _ResponseTerm(2, 2, B(0, 0, 2), B(0, 0, 1), (0, 0)),
                _ResponseTerm(1, 2, B(2, 0, 1), B(-2, 0), (2, -2)),
            ),
            "H2": (
                _ResponseTerm(1, 0, B(-2, 0), B(0, 0), (-2, 0)),
                _ResponseTerm(1, 0, B(2, 0), B(0, 0), (2, 0)),
                _ResponseTerm(-1, 1, B(-3, 0), B(1, 0), (-3, 1)),
                _ResponseTerm(-1, 1, B(-1, 0, 1), B(-1, 0), (-1, -1)),
                _ResponseTerm(-1, 1, B(1, 0, 1), B(1, 0), (1, 1)),
                _ResponseTerm(-1, 1, B(3, 0), B(-1, 0), (3, -1)),
                _ResponseTerm(0.5, 2, B(-4, 0), B(2, 0), (-4, 2)),
                _ResponseTerm(1, 2, B(-2, 0, 1), B(0, 0, 1), (-2, 0)),
                _ResponseTerm(0.5, 2, B(0, 0, 2), B(-2, 0), (0, -2)),
                _ResponseTerm(0.5, 2, B(0, 0, 2), B(2, 0), (0, 2)),
                _ResponseTerm(1, 2, B(2, 0, 1), B(0, 0, 1), (2, 0)),
                _ResponseTerm(0.5, 2, B(4, 0), B(-2, 0), (4, -2)),
            ),
            "G0": (
                _ResponseTerm(1, 0, B(-1, 0), B(-1, 0), (-1, -1)),
                _ResponseTerm(1, 0, B(1, 0), B(1, 0), (1, 1)),
                _ResponseTerm(-1, 1, B(-2, 0), B(0, 0, 1), (-2, 0)),
                _ResponseTerm(-1, 1, B(0, 0, 1), B(-2, 0), (0, -2)),
                _ResponseTerm(-1, 1, B(0, 0, 1), B(2, 0), (0, 2)),
                _ResponseTerm(-1, 1, B(2, 0), B(0, 0, 1), (2, 0)),
                _ResponseTerm(0.5, 2, B(-3, 0), B(1, 0, 1), (-3, 1)),
                _ResponseTerm(1, 2, B(-1, 0, 1), B(-1, 0, 1), (-1, -1)),
                _ResponseTerm(0.5, 2, B(-1, 0, 1), B(3, 0), (-1, 3)),
                _ResponseTerm(0.5, 2, B(1, 0, 1), B(-3, 0), (1, -3)),
                _ResponseTerm(1, 2, B(1, 0, 1), B(1, 0, 1), (1, 1)),
                _ResponseTerm(0.5, 2, B(3, 0), B(-1, 0, 1), (3, -1)),
            ),
            "G2": (
                _ResponseTerm(1, 0, B(-1, 0), B(1, 0), (-1, 1)),
                _ResponseTerm(1, 0, B(1, 0), B(-1, 0), (1, -1)),
                _ResponseTerm(-1, 1, B(-2, 0), B(2, 0), (-2, 2)),
                _ResponseTerm(-2, 1, B(0, 0, 1), B(0, 0, 1), (0, 0)),
                _ResponseTerm(-1, 1, B(2, 0), B(-2, 0), (2, -2)),
                _ResponseTerm(0.5, 2, B(-3, 0), B(3, 0), (-3, 3)),
                _ResponseTerm(1.5, 2, B(-1, 0, 1), B(1, 0, 1), (-1, 1)),
                _ResponseTerm(1.5, 2, B(1, 0, 1), B(-1, 0, 1), (1, -1)),
                _ResponseTerm(0.5, 2, B(3, 0), B(-3, 0), (3, -3)),
            ),
        }
        return scalar_second_response[channel]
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
# This one-index sum is the C_gl(beta) -> 0 specialization of the generic-spin two-index
# Lewis-Challinor kernel (Sec. 9.2 of the response note), whose scalar case is LC06 Eq. (9.10):
# exp(-B) sum_{mu,nu} I_mu(B) I_nu(A) d^l_{u+mu+nu, v+mu-nu}, with B = l(l+1)C_gl/2, A =
# l(l+1)C_{gl,2}/2. Dropping the B index matches CAMB's existing lensed-spectrum baseline; it is not a
# convergence requirement, and lensing_correlations(..., return_cgl=True) already supplies C_gl.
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

    This is mathematically identical to combining 5 full :func:`_wigner_d_grid` arrays as in an
    earlier version of this function, but the four *shifted* Wigner-d sequences
    (:math:`u\pm1,v\mp1` and :math:`u\pm2,v\mp2`) are advanced l by l keeping only their last two rows
    (the three-term recursion only ever needs those), rather than kept as full ``(lmax+1, len(xvals))``
    arrays. Only the base-pair sequence :math:`d^l_{u,v}` is (optionally) stored in full, since callers
    need it a second time for the L-space back-transform. This matters at realistic lmax: a single full
    grid is already about (lmax+1)*len(xvals)*8 bytes (~180 MB at lmax=4000 with this module's default
    ``sampling_factor``), and callers such as :func:`lensed_gradient_cls` need several different (u, v)
    spin pairs, so keeping all 5 grids per pair fully materialized scales to many GB at lmax=4000.

    :param need_d0: if True (default) also return the full base-pair grid :math:`d^l_{u,v}(x)`
        (needed by the caller for the L-space back-transform); if False, only ``chi`` is computed and
        the base-pair grid is not retained (saves the one remaining full-size array, for callers that
        only want the correlation function itself)
    :param d0_init: optional precomputed full base-pair grid :math:`d^l_{u,v}(x)` (e.g. from a
        previous call at the same lmax, xvals, u, v, via ``wigner_cache`` in
        :func:`curved_sky_gradient_spectrum`); if given, its own recursion is skipped and the supplied
        rows are used directly (only the four shifted pairs are then streamed)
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
    chi = np.zeros(npts)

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
    wigner_cache=None,
):
    r"""
    Local-geodesic curved-sky lensed derivative ("gradient hierarchy") spectrum: the :math:`N=p+q` rung of
    the source-derivative hierarchy, evaluated to second order in :math:`C_{{\rm gl},2}` (see the
    module-level note above).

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
    :param sigma2, Cg2: optional precomputed deflection correlators from :func:`lensing_correlations`
        (avoids recomputing them on repeated calls for the same clpp, xvals)
    :param wigner_cache: optional dict used to cache the base-pair Wigner-d grid :math:`d^l_{u,v}(x)`
        (keyed by (lmax, u, v)) across repeated calls, e.g. for different (s, t, deriv_x, deriv_y) at
        the same lmax and xvals that happen to share the same final spin pair (u, v) = (s+r, t+w). The
        four *shifted* grids the kernel also needs are never cached (or even fully materialized): see
        :func:`_stream_kernel_chi`. Pass a dict here (reused across calls) to enable it; leave as None
        to recompute every time, which bounds working memory to about one ``(lmax+1, len(xvals))``
        array regardless of how many distinct spin pairs a caller like :func:`lensed_gradient_cls` ends
        up needing
    :return: :math:`\chi(\beta)` array if weights is None; otherwise the lensed spectrum, in the same
        :math:`D_L=L(L+1)C_L/2\pi` convention as cl_xy if normalized, else the raw
        :math:`\widetilde C_L` of Eq. general-fullsky-derivative-spectrum (l=0..lmax)
    """
    if lmax is None:
        lmax = cl_xy.shape[0] - 1
    if lmax >= len(cl_xy) or lmax >= len(clpp):
        raise ValueError("lmax is larger than the input spectra")
    xvals = np.asarray(xvals, dtype=np.float64)
    ls = np.arange(0, lmax + 1, dtype=np.float64)
    lfacs = ls * (ls + 1)
    lfacs_safe = lfacs.copy()
    lfacs_safe[0] = 1
    Cl = np.asarray(cl_xy[: lmax + 1], dtype=np.float64) * (2 * np.pi / lfacs_safe)
    Cl[0] = 0

    p, r = deriv_x
    q, w = deriv_y
    wx = _symmetrized_derivative_weight(lmax, s, p, r)
    wy = _symmetrized_derivative_weight(lmax, t, q, w)
    Sl = wx * wy * Cl

    u = s + r
    v = t + w

    if sigma2 is None or Cg2 is None:
        sigma2, Cg2 = lensing_correlations(clpp, xvals, lmax)

    need_d0 = weights is not None
    d0_init = None
    cache_key = None
    if wigner_cache is not None:
        cache_key = (lmax, u, v)
        d0_init = wigner_cache.get(cache_key)

    d0, chi = _stream_kernel_chi(lmax, xvals, u, v, sigma2, Cg2, Sl, need_d0=need_d0, d0_init=d0_init)
    if wigner_cache is not None and d0_init is None and d0 is not None:
        wigner_cache[cache_key] = d0

    if weights is None:
        return chi

    CL = 2 * np.pi * d0.dot(np.asarray(weights) * chi)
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


def lensed_gradient_cls(
    cls,
    clpp,
    lmax=None,
    lmax_lensed=None,
    sampling_factor=1.4,
    cache=True,
    response_backend="local",
):
    r"""
    Curved-sky lensed-gradient responses, i.e. the counterpart of the flat-sky spectra returned by
    :meth:`.results.CAMBdata.get_lensed_gradient_cls` (Appendix C of arXiv:1101.2234). These are the
    non-perturbative one-endpoint responses entering the CMB lensing
    bispectrum (e.g. arXiv:1101.2234, arXiv:1906.08760), evaluated here on the sphere rather than in
    the flat-sky approximation, to second order in :math:`C_{{\rm gl},2}` (see module-level note
    above).

    ``response_backend="global"`` does not mean the exact finite-rotation remapping kernel: it means the
    exact Gaussian mean-shift/Hermite response identities evaluated in the same curved-sky
    correlation-function approximation already used for the ordinary lensed spectra (isotropic variance
    kept non-perturbatively, inter-point covariance expanded through second order in
    :math:`C_{{\rm gl},2}`, with one common damping exponent). That shared scheme is what makes scalar
    N=0 a direct regression target against :func:`lensed_correlations`. Set ``response_backend="local"``
    for the established source-derivative/local-geodesic evaluator, which remains the default while the
    spherical response is experimental.

    Checked against :meth:`.results.CAMBdata.get_lensed_gradient_cls` in the high-l flat-sky limit for
    typical :math:`\Lambda\rm CDM`-plus-lensing spectra, for both ``response_backend`` choices. The
    spectra with an unlensed part agree at sub-percent level once the input bandlimit is converged. The
    purely lensing-generated B grad B, PP_perp and TP_perp spectra have percent-level geometric
    differences and are more sensitive to input truncation and zero crossings. The flat-sky TE kernels
    also retain one fewer order in :math:`C_{{\rm gl},2}`, so not every residual difference is a
    curvature correction. The ``"global"`` and ``"local"`` backends agree with each other to much
    higher precision than either agrees with the flat-sky limit.

    The normalized polarization responses are not defined at :math:`L=2`, where one of the output
    derivative weights vanishes. The polarization-related columns are set to zero there. Use the
    unnormalized response correlations directly when constructing a response that needs that boundary mode.

    :param cls: 2D array of unlensed cls(L,ix), with L starting at zero and ix=0,1,2,3 in order
        TT, EE, BB, TE. cls should include :math:`\ell(\ell+1)/2\pi` factors.
    :param clpp: array of :math:`[L(L+1)]^2C_L^{\phi\phi}/2\pi` lensing potential power spectrum
        (zero based)
    :param lmax: optional maximum L to use from the cls arrays
    :param lmax_lensed: optional maximum L for the returned array (lmax_lensed <= lmax)
    :param sampling_factor: Gauss-Legendre integration uses degree int(sampling_factor*lmax)+1
    :param cache: cache the Gauss-Legendre nodes/weights between calls (as in :func:`lensed_cls`)
    :param response_backend: ``"local"`` (default) for the established source-derivative/local-geodesic
        evaluator or ``"global"`` for the experimental spherical Gaussian Hermite response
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
    if response_backend not in ("global", "local"):
        raise ValueError("response_backend must be 'global' or 'local'")
    npoints = int(sampling_factor * lmax) + 1
    xvals, weights = _cached_gauss_legendre(npoints, cache)

    TT = cls[: lmax + 1, 0]
    EE = cls[: lmax + 1, 1]
    BB = cls[: lmax + 1, 2]
    TE = cls[: lmax + 1, 3]
    clpp_l = clpp[: lmax + 1]

    sigma2, Cg2 = lensing_correlations(clpp_l, xvals, lmax)

    def cpar_cperp(cl_source, s, t):
        if response_backend == "local":
            common = {
                "clpp": clpp_l,
                "xvals": xvals,
                "weights": weights,
                "lmax": lmax,
                "deriv_y": (0, 0),
                "sigma2": sigma2,
                "Cg2": Cg2,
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
