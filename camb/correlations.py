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


def _template_at(ell, template, ix):
    """
    Template at non-integer L using four-point cubic interpolation, clamped to its maximum (as Fortran HighLTemplateAt)
    """
    ell = np.minimum(ell, len(template) - 1)
    cl = template[:, ix]
    lo = np.clip(ell.astype(int), 1, len(cl) - 2)
    x = np.maximum(ell - lo, 0.0)
    result = (1 - x) * cl[lo] + x * cl[lo + 1]
    cubic = (lo >= 3) & (lo + 2 < len(cl))
    lo, x = lo[cubic], x[cubic]
    result[cubic] = (
        (x + 1) * (1 - x) * (1 - x / 2) * cl[lo]
        + x * (x + 1) * (2 - x) / 2 * cl[lo + 1]
        - x * (1 - x) * ((2 - x) * cl[lo - 1] + (x + 1) * cl[lo + 2]) / 6
    )
    return result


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
    lt_hi = min(template.shape[0] - 1, int((lcut + max_shift + 1) / s) + 1)
    lt_lo = max(2, min(lt_hi, int((l0 - max_shift - 1) / s)))
    if np.any(template[lt_lo : lt_hi + 1, :2] <= 0):
        return None

    def tmpl(lt, ix):
        return _template_at(lt, template, ix)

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


def _fit_phi_tail(
    clpp,
    lcut,
    lmax,
    template,
    fit_window=600,
    min_fit_l=200,
    blend_l=150.0,
    max_index=3.0,
    far_fac=1.2,
    max_far_index=0.25,
):
    """
    Lensing potential for lcut < L <= lmax from the high-L template, with log(clpp/template) fitted by a straight
    line in log(L) over the last (up to) fit_window multipoles below lcut (with slope at most max_far_index above
    far_fac*lcut), as Fortran FitPhiTail.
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
    ratio = 1 + xe / lcut
    log_fit = b * np.log(np.minimum(ratio, far_fac)) + min(b, max_far_index) * np.log(np.maximum(ratio / far_fac, 1))
    return template[lcut + 1 : lmax + 1, 4] * np.exp(c0 + log_fit + jump * np.exp(-xe / blend_l))


def _extrapolate_lensing_inputs(cls, clpp, lmax, template_l_scale=1.0, lmax_phi=None):
    # cls to lmax, and clpp to lmax_phi >= lmax (default lmax)
    lmax_phi = lmax if lmax_phi is None else lmax_phi
    cls_lmax = cls.shape[0] - 1
    clpp_lmax = clpp.shape[0] - 1
    if lmax <= cls_lmax and lmax_phi <= clpp_lmax:
        return cls, clpp

    template = _lensing_template()
    if lmax_phi >= template.shape[0]:
        raise ValueError(f"High-L lensing template only goes to lmax={template.shape[0] - 1}")

    cls_out = np.zeros((lmax + 1, 4), dtype=np.float64)
    cls_out[: min(cls_lmax, lmax) + 1] = cls[: min(cls_lmax, lmax) + 1]
    clpp_out = np.zeros(lmax_phi + 1, dtype=np.float64)
    clpp_out[: min(clpp_lmax, lmax_phi) + 1] = clpp[: min(clpp_lmax, lmax_phi) + 1]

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
            tail = np.stack([_template_at(ell, template, ix) for ix in (0, 1, 3)], axis=1)
            tt, ee, te = cls_out[cls_lmax, 0], cls_out[cls_lmax, 1], cls_out[cls_lmax, 3]
            tt_scale = tt / tail[0, 0]
            if not tail[0, 1] / tail[0, 0] > 0.2 * ee / tt:
                ee_scale = ee / tail[0, 0]
                r_cut = np.clip(te / np.sqrt(max(tt * ee, np.finfo(float).tiny)), -0.99, 0.99)
                tail = tail[1:]
                tt_tail, ee_tail = tail[:, 0] * tt_scale, tail[:, 0] * ee_scale
                decay = np.exp(-np.arange(1, lmax - cls_lmax + 1) / 150.0)
                tail = np.stack([tt_tail, ee_tail, r_cut * decay * np.sqrt(np.maximum(0, tt_tail * ee_tail))], axis=1)
            else:
                ee_scale = ee / tail[0, 1]
                te_scale = np.sqrt(max(0.0, tt_scale * ee_scale))
                tail = tail[1:] * [tt_scale, ee_scale, te_scale]
        cls_out[cls_lmax + 1 :, [0, 1, 3]] = tail
        cls_out[cls_lmax + 1 :, 2] = template[cls_lmax + 1 : lmax + 1, 2]

    if lmax_phi > clpp_lmax:
        if clpp_lmax < 2:
            raise ValueError("clpp must include l>=2 to extrapolate with the high-L template")
        tail = _fit_phi_tail(clpp, clpp_lmax, lmax_phi, template)
        if tail is None:
            # too few multipoles to fit: rescale to match clpp at clpp_lmax
            clpp_scale = clpp_out[clpp_lmax] / template[clpp_lmax, 4] if template[clpp_lmax, 4] > 0 else 0.0
            tail = template[clpp_lmax + 1 : lmax_phi + 1, 4] * clpp_scale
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
    return min(theta_max / 4, 4.8 * float(apodize_point_width) * np.pi / lmax)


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


def lensing_correlations(clpp, xvals, lmax=None):
    r"""
    Get the :math:`\sigma^2(x)` and :math:`C_{{\rm gl},2}(x)` functions from the lensing power spectrum

    :param clpp: array of :math:`[L(L+1)]^2 C_L^{\phi\phi}/2\pi` lensing potential power spectrum (zero based)
    :param xvals: array of :math:`\cos(\theta)` values at which to calculate correlation function.
    :param lmax: optional maximum L to use from the clpp array
    :return: array of :math:`\sigma^2(x)`, array of :math:`C_{{\rm gl},2}(x)`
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
    poly_func = legendre_polynomials if legendre_polynomials is not None else lambda x, lmax: legendrep(lmax, x)
    for i, x in enumerate(xvals):
        P, dP = poly_func(x, lmax)
        fac1 = 1 - x
        fac2 = 1 + x
        d_11 = fac1 * dP[1:] / llp1 + P[1:]
        d_m11 = fac2 * dP[1:] / llp1 - P[1:]
        sigmasq[i] = np.dot(1 - d_11, cphil3)
        Cg2[i] = np.dot(d_m11, cphil3)
    return sigmasq.reshape(shape), Cg2.reshape(shape)


def _deflection_correlations(clpp, xvals, lmax_phi, npoints):
    # sigma^2 and C_gl,2 from lensing_correlations with clpp up to lmax_phi, as in Fortran
    # LensedSpinCorrelationTransforms: an integration with npoints points would alias power scattered to high l by
    # lenses at L > npoints, so only the total deflection variance from these is included
    lmax_defl = min(lmax_phi, npoints)
    sigma2, cg2 = lensing_correlations(clpp, xvals, lmax_defl)
    ls = np.arange(lmax_defl + 1, lmax_phi + 1, dtype=np.float64)
    return sigma2 + np.sum((2 * ls + 1) / (2 * ls * (ls + 1)) * clpp[lmax_defl + 1 : lmax_phi + 1]), cg2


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
    lmax_phi=None,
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
        the default corresponds to a transition width of about 48*pi/lmax, at most theta_max/4
    :param low_l_ee_taper: smoothly taper the reionization-bump EE (l<20) out of the lensing kernel, matching
        the Fortran short-range convention; otherwise its low-L lensed BB is window-sensitive when theta_max is set
    :param lmax_phi: optional maximum L to use from clpp, if larger than lmax. If weights is set, only
        the total deflection variance is included for L > len(xvals), as the integration would alias these.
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
    use_highl_phi = lmax_phi is not None and lmax_phi > lmax
    if use_highl_phi:
        if lmax_phi >= clpp.shape[0]:
            raise ValueError("lmax_phi must be less than the length of clpp")
        # only need to truncate if integrating
        npoints = lmax_phi if weights is None else len(xvals)
        sigma2_all, Cg2_all = _deflection_correlations(clpp, xvals[imin:], lmax_phi, npoints)

    for i, x in enumerate(xvals[imin:]):
        (P, dP), (d11, dm11), (d20, d22, d2m2) = legendre_funcs(lmax, x, [0, 1, 2], lfacs, lfacs2, lrootfacs)
        if use_highl_phi:
            sigma2, Cg2 = sigma2_all[i], Cg2_all[i]
        else:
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
    lmax_phi=None,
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
    CAMB's high-L lensing template, matching the Fortran lensing convention if ``lmax_phi=20000``.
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
        the default corresponds to a transition width of about 48*pi/lmax, at most theta_max/4
    :param leggaus: whether to use Gauss-Legendre integration (default True)
    :param cache: if leggaus = True, set cache to save the x values and weights between calls (most of the time)
    :param use_lensing_template: if True, allow lmax above the input arrays by extrapolating TT, EE, TE and PP
        with the bundled high-L template, fitted to the supplied spectra over their last few hundred multipoles
    :param template_l_scale: if use_lensing_template, evaluate the TT, EE and TE template at about L/template_l_scale
        (with the template then fitted to the supplied cls over the last few hundred L),
        aligning its acoustic peaks with the model's; use :meth:`~.results.CAMBdata.lensing_template_l_scale`
        to match the Fortran code
    :param low_l_ee_taper: smoothly taper the reionization-bump EE (l<20) out of the lensing kernel, matching
        the Fortran short-range convention; otherwise its low-L lensed BB is window-sensitive when theta_max is set
    :param lmax_phi: optional maximum L of the lensing potential, if larger than lmax (default: lmax). Smaller-scale
        lenses reduce the lensed cls at high L by increasing the deflection variance, by about 1e-3 at L=3500
        from L>7000. Use 20000 to match the Fortran code.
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
    lmax_phi = lmax if lmax_phi is None else max(lmax, lmax_phi)
    if use_lensing_template:
        cls, clpp = _extrapolate_lensing_inputs(cls, clpp, lmax, template_l_scale, lmax_phi)
    elif lmax >= cls.shape[0] or lmax_phi >= clpp.shape[0]:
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
        lmax_phi=lmax_phi,
    )
    if not delta_cls:
        lensedcls += cls[: lmax + 1, :]
    if lmax_lensed is not None:
        return lensedcls[: lmax_lensed + 1, :]
    else:
        return lensedcls


def _canonical_wigner_indices(m, mp):
    # d^l_{m mp} = phase * d^l_{a b} with a = max(|m|, |mp|), using
    # d_{m mp} = (-1)^(m-mp) d_{mp m} = (-1)^(m-mp) d_{-m,-mp} = d_{-mp,-m}
    sign = -1 if (m - mp) % 2 else 1
    if abs(m) >= abs(mp):
        return (m, mp, 1) if m >= 0 else (-m, -mp, sign)
    return (mp, m, sign) if mp > 0 else (-mp, -m, 1)


def _wigner_d_rows(pairs, x, lmax):
    r"""
    Generator over l = 0..lmax of arrays d[p, :] = :math:`d^l_{a_p b_p}(x)` for canonical pairs :math:`a_p\ge |b_p|`,
    using the three-term recurrence in l from :math:`d^a_{ab}=(-1)^{a-b}\sqrt{(2a)!/((a+b)!(a-b)!)}\,
    \cos(\beta/2)^{a+b}\sin(\beta/2)^{a-b}` (convention :math:`d^1_{10} = -\sin\beta/\sqrt{2}`).
    """
    a = np.array([p[0] for p in pairs])[:, np.newaxis]
    b = np.array([p[1] for p in pairs])[:, np.newaxis]
    cos_half, sin_half = np.sqrt((1 + x) / 2), np.sqrt((1 - x) / 2)
    norm = (-1.0) ** (a - b) * np.exp((gammaln(2 * a + 1) - gammaln(a + b + 1) - gammaln(a - b + 1)) / 2)
    seed = norm * cos_half ** (a + b) * sin_half ** (a - b)
    d_prev = np.zeros((len(pairs), len(x)))
    d = np.where(a == 0, seed, 0.0)
    yield d
    max_a = int(np.max(a)) if len(pairs) else 0
    for l in range(lmax):
        lp1 = l + 1
        if l >= max_a and l > 0:
            den = l * np.sqrt((lp1**2 - a**2) * (lp1**2 - b**2.0))
            rec_x = (2 * l + 1) * l * lp1 / den
            rec_c = -(2 * l + 1) * a * b / den
            rec_b = -lp1 * np.sqrt((l**2 - a**2) * (l**2 - b**2.0)) / den
            d_new = (rec_x * x + rec_c) * d + rec_b * d_prev
        else:
            d_new = np.zeros_like(d)
            active = (a < lp1)[:, 0]
            if np.any(active):
                if l == 0:
                    d_new[active] = x * d[active]
                else:
                    aa, bb = a[active], b[active]
                    den = l * np.sqrt((lp1**2 - aa**2) * (lp1**2 - bb**2.0))
                    rec_x = (2 * l + 1) * l * lp1 / den
                    rec_c = -(2 * l + 1) * aa * bb / den
                    rec_b = -lp1 * np.sqrt((l**2 - aa**2) * (l**2 - bb**2.0)) / den
                    d_new[active] = (rec_x * x + rec_c) * d[active] + rec_b * d_prev[active]
            seeding = (a == lp1)[:, 0]
            if np.any(seeding):
                d_new[seeding] = seed[seeding]
        d_prev, d = d, d_new
        yield d


def _derivative_weights(lfacs, s, sign):
    # nu^+_{l,s} = sqrt(l(l+1) - s(s+1)) (eth) and nu^-_{l,s} = -sqrt(l(l+1) - s(s-1)) (ethbar),
    # zero where l < max(|s|, |s+-1|)
    return sign * np.sqrt(np.maximum(0, lfacs - s * (s + sign)))


# Lensed spin channels: (u, v) spins of the two remapped fields V and W, the unlensed source spectrum
# (0: TT, 1: EE-BB, 2: EE+BB, 3: TE as <(P^*)^* Y> for P^* = -(Q - iU), with harmonic coefficients E - iB), and the
# derivatives applied to each leg as (s, sign) with sign +1 for eth, -1 for ethbar, 0 for none; nu^{(1)}_l nu^{(2)}_l
# C_l is the unlensed spectrum <V^*_{lm} W_{lm}>.
# Nine gradient channels: eth T with T, (eth, ethbar) of P^* with P (v=2) and P^* (v=-2), (eth, ethbar) of P^*
# with T, and eth T with eth T and with ethbar T.
_gradient_channels = (
    ((1, 0), 0, (0, 1), (0, 0)),
    ((-1, 2), 1, (-2, 1), (2, 0)),
    ((-3, 2), 1, (-2, -1), (2, 0)),
    ((-1, -2), 2, (-2, 1), (-2, 0)),
    ((-3, -2), 2, (-2, -1), (-2, 0)),
    ((-1, 0), 3, (-2, 1), (0, 0)),
    ((-3, 0), 3, (-2, -1), (0, 0)),
    ((1, 1), 0, (0, 1), (0, 1)),
    ((1, -1), 0, (0, 1), (0, -1)),
)

# Spectra of lensed_gradient_cls (rows) from the lensed-minus-unlensed spectra of the nine gradient channels
_gradient_combinations = np.array(
    [
        [1, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, 1 / 4, 1 / 4, 1 / 4, 1 / 4, 0, 0, 0, 0],
        [0, -1 / 4, -1 / 4, 1 / 4, 1 / 4, 0, 0, 0, 0],
        [0, -1 / 2, 1 / 2, 0, 0, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 1 / 2, 1 / 2, 0, 0],
        [0, 0, 0, 0, 0, -1 / 2, 1 / 2, 0, 0],
        [0, 0, 0, 0, 0, 0, 0, 1, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 1],
    ]
)

# Channels without derivatives, and the TT, EE, BB, TE spectra from them
_lensed_channels = (
    ((0, 0), 0, (0, 0), (0, 0)),
    ((2, 2), 2, (2, 0), (2, 0)),
    ((2, -2), 1, (2, 0), (-2, 0)),
    ((2, 0), 3, (2, 0), (0, 0)),
)
_lensed_combinations = np.array([[1, 0, 0, 0], [0, 1 / 2, 1 / 2, 0], [0, 1 / 2, -1 / 2, 0], [0, 0, 0, 1]])

# Twelve gradient-gradient channels, one derivative on each leg (see lensed_gradient_gradient_cls)
_gradient_gradient_channels = (
    ((1, 1), 0, (0, 1), (0, 1)),
    ((1, -1), 0, (0, 1), (0, -1)),
    ((-1, -1), 2, (-2, 1), (-2, 1)),
    ((-3, -3), 2, (-2, -1), (-2, -1)),
    ((-1, -3), 2, (-2, 1), (-2, -1)),
    ((-1, 1), 1, (-2, 1), (2, -1)),
    ((-1, 3), 1, (-2, 1), (2, 1)),
    ((-3, 3), 1, (-2, -1), (2, 1)),
    ((-1, -1), 3, (-2, 1), (0, -1)),
    ((-1, 1), 3, (-2, 1), (0, 1)),
    ((-3, -1), 3, (-2, -1), (0, -1)),
    ((-3, 1), 3, (-2, -1), (0, 1)),
)


def _channel_weights(channels, lfacs):
    # nu^{(1)}_l nu^{(2)}_l for each channel (one where a leg has no derivative)
    w = np.ones((len(channels), len(lfacs)))
    for c, (_, _, d1, d2) in enumerate(channels):
        for s, sign in (d1, d2):
            if sign:
                w[c] *= _derivative_weights(lfacs, s, sign)
    return w


def _channel_wigner_pairs(channels):
    # canonical pairs, and for each channel (u, v) the index in pairs and phase of d^l_{u+n, v-n} for n = -2..2
    pairs = []
    ix = np.zeros((len(channels), 5), dtype=int)
    phase = np.zeros(ix.shape)
    for c, ((u, v), *_) in enumerate(channels):
        for n in range(-2, 3):
            a, b, phase[c, n + 2] = _canonical_wigner_indices(u + n, v - n)
            if (a, b) not in pairs:
                pairs.append((a, b))
            ix[c, n + 2] = pairs.index((a, b))
    return pairs, ix, phase


def _lensing_integration_points(lmax, sampling_factor, theta_max, apodize_point_width, cache=True):
    # cos(theta) values and (apodized) weights for theta < theta_max, and the number of points for the full range
    npoints = int(sampling_factor * lmax) + 1
    xvals, weights = _cached_gauss_legendre(npoints, cache)
    if theta_max is not None:
        keep = xvals >= np.cos(theta_max)
        xvals, weights = xvals[keep], weights[keep].copy()
        apodize_theta_width = _apodize_theta_width(theta_max, lmax, apodize_point_width)
        for i, x in enumerate(xvals):
            weights[i] = _c2_apodized_weight(weights[i], np.arccos(x), theta_max, apodize_theta_width)
    return xvals, weights, npoints


def _lensed_channel_cls(
    channels,
    cls,
    clpp,
    lmax,
    lmax_lensed,
    sampling_factor,
    theta_max,
    apodize_point_width,
    cache,
    use_lensing_template,
    low_l_ee_taper,
    template_l_scale,
    lmax_phi,
):
    r"""
    Lensed spectra :math:`\langle\tilde V^*_{LM}\tilde W_{LM}\rangle/(\nu^{(1)}_L\nu^{(2)}_L)` of the channels,
    as :math:`D_L` (zero where the weight vanishes), and the untapered (extrapolated if requested) unlensed
    cls[: lmax_out + 1] (TT, EE, BB, TE).
    Gaussian deflections, deflection variance kept non-perturbatively and :math:`C_{{\rm gl},2}` to second order.
    """
    if lmax is None:
        lmax = cls.shape[0] - 1
    cls = np.asarray(cls)[:, :4]
    clpp = np.asarray(clpp)
    lmax_phi = lmax if lmax_phi is None else max(lmax, lmax_phi)
    if use_lensing_template:
        cls, clpp = _extrapolate_lensing_inputs(cls, clpp, lmax, template_l_scale, lmax_phi)
    elif lmax >= cls.shape[0] or lmax_phi >= clpp.shape[0]:
        raise ValueError("lmax is larger than the input arrays; set use_lensing_template=True to extrapolate")
    lmax_out = lmax if lmax_lensed is None else lmax_lensed
    if lmax_out > lmax:
        raise ValueError("lmax_lensed must be <= lmax")
    xvals, weights, npoints = _lensing_integration_points(lmax, sampling_factor, theta_max, apodize_point_width, cache)
    sigma2, cg2 = _deflection_correlations(clpp, xvals, lmax_phi, npoints)

    ls = np.arange(lmax + 1, dtype=np.float64)
    lfacs = ls * (ls + 1)
    # (2l+1)/4pi C_l from D_l
    facs = np.zeros(lmax + 1)
    facs[1:] = (2 * ls[1:] + 1) / (2 * lfacs[1:])
    ee = cls[: lmax + 1, 1].copy()
    if low_l_ee_taper:
        ee[2:] *= _low_l_ee_taper(lmax)
    spectra = np.array([cls[: lmax + 1, 0], ee - cls[: lmax + 1, 2], ee + cls[: lmax + 1, 2], cls[: lmax + 1, 3]])
    spectra[1:, :2] = 0
    kinds = [ch[1] for ch in channels]
    source = _channel_weights(channels, lfacs) * facs * spectra[kinds]

    pairs, ix, phase = _channel_wigner_pairs(channels)

    # lensed-minus-unlensed correlation functions chi[c, x], then their transforms with d^L_{uv}
    chi = np.zeros((len(channels), len(xvals)))
    expsig = np.exp(-sigma2)
    expl = np.ones(len(xvals))
    facexp = np.ones(len(xvals))
    for l, d in enumerate(_wigner_d_rows(pairs, xvals, lmax)):
        if l > 0:
            expl *= expsig
            facexp *= expl
        dc = phase[:, :, np.newaxis] * d[ix]
        aniso = lfacs[l] * cg2 / 2
        kernel = (facexp * (1 + aniso**2 / 4) - 1) * dc[:, 2] + facexp * (
            aniso / 2 * (dc[:, 1] + dc[:, 3]) + aniso**2 / 8 * (dc[:, 0] + dc[:, 4])
        )
        chi += source[:, l, np.newaxis] * kernel
    chi *= weights * phase[:, 2, np.newaxis]
    out_pairs = []
    out_ix = np.empty(len(channels), dtype=int)
    for c in range(len(channels)):
        p = pairs[ix[c, 2]]
        if p not in out_pairs:
            out_pairs.append(p)
        out_ix[c] = out_pairs.index(p)
    corr = np.empty((lmax_out + 1, len(channels)))
    for l, d in enumerate(_wigner_d_rows(out_pairs, xvals, lmax_out)):
        corr[l] = np.sum(chi * d[out_ix], axis=1)
    kappa = _channel_weights(channels, lfacs[: lmax_out + 1]).T
    corr = np.divide(corr, kappa, out=np.zeros_like(corr), where=kappa != 0) * lfacs[: lmax_out + 1, np.newaxis]
    return corr, cls[: lmax_out + 1]


def lensed_gradient_cls(
    cls,
    clpp,
    lmax=None,
    lmax_lensed=None,
    sampling_factor=1.4,
    theta_max=None,
    apodize_point_width=10,
    cache=True,
    use_lensing_template=False,
    low_l_ee_taper=False,
    template_l_scale=1.0,
    lmax_phi=None,
):
    r"""
    Get the full-sky lensed gradient power spectra, the curved-sky versions of the flat-sky spectra returned by
    :meth:`.results.CAMBdata.get_lensed_gradient_cls` (with the same column order, sign conventions and
    :math:`\ell(\ell+1)/2\pi` factors). Python reference implementation of the Fortran calculation used by
    :meth:`.results.CAMBdata.get_lensed_gradient_cls` with ``full_sky=True``, with the same curved-sky
    approximation as :func:`lensed_cls`: Gaussian deflections, isotropic deflection variance kept non-perturbatively,
    :math:`C_{{\rm gl},2}` to second order.

    For a spin-s field X, :math:`\eth X` and :math:`\bar\eth X` have harmonic coefficients
    :math:`\kappa^\pm_{\ell s}X_{\ell m}` with :math:`\kappa^+_{\ell s}=\sqrt{\ell(\ell+1)-s(s+1)}` and
    :math:`\kappa^-_{\ell s}=-\sqrt{\ell(\ell+1)-s(s-1)}`. Their lensed cross-spectra with Y (both lensed by the
    same deflection), divided by :math:`\kappa_L`, give :math:`C^\pm_L`, and :math:`C^\parallel=(C^++C^-)/2`,
    :math:`C^\perp=(C^--C^+)/2` for :math:`X=T` and the spin -2 polarization :math:`P^*=-(Q-iU)`, with harmonic
    coefficients :math:`E-iB` for the CAMB/HEALPix sign of E and B (and with the sign of Eq. C20 of
    `1101.2234 <https://arxiv.org/abs/1101.2234>`_ corrected). The last two columns are the lensed spectra of
    :math:`\eth T` with :math:`\eth T` and with :math:`\bar\eth T` divided by L(L+1) and -L(L+1).
    At L = 2 the spin -3 field :math:`\bar\eth P^*` has no modes (:math:`\kappa^-_{2,-2}=0`), so its spectra are
    set equal to those of :math:`\eth P^*`: :math:`C^\parallel=C^+` and :math:`C^\perp=0` there (:math:`C^-_2`
    only enters responses multiplied by :math:`\kappa^-_{2,-2}`). Polarization columns are zero at L < 2.

    :param cls: 2D array of unlensed cls(L,ix), with L starting at zero and ix=0,1,2,3 in order TT, EE, BB, TE.
        cls should include :math:`\ell(\ell+1)/2\pi` factors.
    :param clpp: array of :math:`[L(L+1)]^2 C_L^{\phi\phi}/2\pi` lensing potential power spectrum (zero based)
    :param lmax: optional maximum L to use from the cls arrays
    :param lmax_lensed: optional maximum L for the returned cl array (lmax_lensed <= lmax)
    :param sampling_factor: Gauss-Legendre integration with npoints = int(sampling_factor*lmax)+1
    :param theta_max: maximum angle (in radians) of the lensed-minus-unlensed correlation functions;
        default None for the full range (the Fortran code uses pi/32 unless AccurateBB)
    :param apodize_point_width: if theta_max is set, scale the C2 apodization around the cut (as :func:`lensed_cls`)
    :param cache: save the Gauss-Legendre points and weights between calls
    :param use_lensing_template: extend the inputs above their supplied maximum with the high-L template,
        as :func:`lensed_cls`
    :param low_l_ee_taper: taper the reionization-bump EE out of the lensing kernel, as :func:`lensed_cls`
    :param template_l_scale: L scaling of the template, as :func:`lensed_cls`
    :param lmax_phi: maximum L of the lensing potential, as :func:`lensed_cls`
    :return: array cls[L, ix] with ix=0..7 :math:`T\nabla T`, :math:`E\nabla E`, :math:`B\nabla B`,
        :math:`PP_\perp`, :math:`T\nabla E`, :math:`TP_\perp`, :math:`(\nabla T)^2`, :math:`\nabla T\nabla T`
    """
    corr, unlensed = _lensed_channel_cls(
        _gradient_channels,
        cls,
        clpp,
        lmax,
        lmax_lensed,
        sampling_factor,
        theta_max,
        apodize_point_width,
        cache,
        use_lensing_template,
        low_l_ee_taper,
        template_l_scale,
        lmax_phi,
    )
    lmax_out = corr.shape[0] - 1
    if lmax_out >= 2:
        corr[2, [2, 4, 6]] = corr[2, [1, 3, 5]]

    res = corr @ _gradient_combinations.T
    res[:, [0, 1, 2, 4, 6, 7]] += unlensed[:, [0, 1, 2, 3, 0, 0]]
    res[0] = 0
    res[: min(2, lmax_out + 1), 1:6] = 0
    return res


def lensed_gradient_gradient_cls(
    cls,
    clpp,
    lmax=None,
    lmax_lensed=None,
    sampling_factor=1.4,
    theta_max=None,
    apodize_point_width=10,
    cache=True,
    use_lensing_template=False,
    low_l_ee_taper=False,
    template_l_scale=1.0,
    lmax_phi=None,
):
    r"""
    Get the full-sky lensed gradient-gradient spectra, the lensed cross-spectra of the remapped gradients of
    the unlensed fields on both legs, which give the non-perturbative second-order response of the lensed CMB
    covariance to two lensing modes. Python reference implementation of
    :meth:`.results.CAMBdata.get_lensed_gradient_gradient_cls` with ``full_sky=True`` (same columns, units and
    curved-sky approximation as :func:`lensed_gradient_cls`).

    For :math:`P^*=-(Q-iU)` (spin -2, harmonic coefficients :math:`E-iB` with the CAMB/HEALPix sign of E and B),
    :math:`P=-(Q+iU)` and :math:`T`, each column
    is the lensed spectrum :math:`\langle\tilde V^*_{LM}\tilde W_{LM}\rangle` of the remapped derivative fields
    :math:`V` and :math:`W` (spins u, v), divided by the product of their derivative weights
    :math:`\kappa^\pm_{L,s}` (:math:`\pm\sqrt{L(L+1)-s(s\pm1)}` for :math:`\eth` and :math:`\bar\eth` of a spin-s
    field), so that it equals the given unlensed spectrum without lensing:

    ===  ==========  ==========================================  ============
    ix   (u, v)      V, W                                        unlensed
    ===  ==========  ==========================================  ============
    0    (1, 1)      :math:`\eth T`, :math:`\eth T`              TT
    1    (1, -1)     :math:`\eth T`, :math:`\bar\eth T`          TT
    2    (-1, -1)    :math:`\eth P^*`, :math:`\eth P^*`          EE+BB
    3    (-3, -3)    :math:`\bar\eth P^*`, :math:`\bar\eth P^*`  EE+BB
    4    (-1, -3)    :math:`\eth P^*`, :math:`\bar\eth P^*`      EE+BB
    5    (-1, 1)     :math:`\eth P^*`, :math:`\bar\eth P`        EE-BB
    6    (-1, 3)     :math:`\eth P^*`, :math:`\eth P`            EE-BB
    7    (-3, 3)     :math:`\bar\eth P^*`, :math:`\eth P`        EE-BB
    8    (-1, -1)    :math:`\eth P^*`, :math:`\bar\eth T`        TE
    9    (-1, 1)     :math:`\eth P^*`, :math:`\eth T`            TE
    10   (-3, -1)    :math:`\bar\eth P^*`, :math:`\bar\eth T`    TE
    11   (-3, 1)     :math:`\bar\eth P^*`, :math:`\eth T`        TE
    ===  ==========  ==========================================  ============

    Columns 0 and 1 are the :math:`(\nabla T)^2` and :math:`\nabla T\nabla T` columns of
    :func:`lensed_gradient_cls`. The other orderings of the derivatives and legs are equal to these by complex
    conjugation and parity. In the flat-sky limit the spectrum of a channel depends only on :math:`|v-u|` and on the
    unlensed spectrum, so columns 2 and 3 become equal, as do columns 9 and 10. At L=2 the spin :math:`\pm3` fields
    have no modes; their columns are set equal to those with the corresponding spin :math:`\pm1` field
    (3 and 4 to 2, 6 and 7 to 5, 10 to 8 and 11 to 9). Polarization columns are zero at L < 2.

    :param cls: 2D array of unlensed cls(L,ix), with L starting at zero and ix=0,1,2,3 in order TT, EE, BB, TE.
        cls should include :math:`\ell(\ell+1)/2\pi` factors.
    :param clpp: array of :math:`[L(L+1)]^2 C_L^{\phi\phi}/2\pi` lensing potential power spectrum (zero based)
    :param lmax: optional maximum L to use from the cls arrays
    :param lmax_lensed: optional maximum L for the returned cl array (lmax_lensed <= lmax)
    :param sampling_factor: Gauss-Legendre integration with npoints = int(sampling_factor*lmax)+1
    :param theta_max: maximum angle (in radians) of the lensed-minus-unlensed correlation functions;
        default None for the full range (the Fortran code uses pi/32 unless AccurateBB)
    :param apodize_point_width: if theta_max is set, scale the C2 apodization around the cut (as :func:`lensed_cls`)
    :param cache: save the Gauss-Legendre points and weights between calls
    :param use_lensing_template: extend the inputs above their supplied maximum with the high-L template,
        as :func:`lensed_cls`
    :param low_l_ee_taper: taper the reionization-bump EE out of the lensing kernel, as :func:`lensed_cls`
    :param template_l_scale: L scaling of the template, as :func:`lensed_cls`
    :param lmax_phi: maximum L of the lensing potential, as :func:`lensed_cls`
    :return: array cls[L, ix] with ix=0..11 the columns above, including :math:`\ell(\ell+1)/2\pi` factors
    """
    corr, c = _lensed_channel_cls(
        _gradient_gradient_channels,
        cls,
        clpp,
        lmax,
        lmax_lensed,
        sampling_factor,
        theta_max,
        apodize_point_width,
        cache,
        use_lensing_template,
        low_l_ee_taper,
        template_l_scale,
        lmax_phi,
    )
    unlensed = np.array([c[:, 0], c[:, 1] - c[:, 2], c[:, 1] + c[:, 2], c[:, 3]])
    res = corr + unlensed[[ch[1] for ch in _gradient_gradient_channels]].T
    if res.shape[0] > 2:
        res[2, [3, 4, 6, 7, 10, 11]] = res[2, [2, 2, 5, 5, 8, 9]]
    res[0] = 0
    res[: min(2, res.shape[0]), 2:] = 0
    return res


def _lensed_channel_derivatives(
    channels,
    combinations,
    clpp,
    lmax,
    theta_max,
    apodize_point_width,
    sampling_factor,
    lmax_lensed,
    lmax_phi,
    bin_weights,
    cls=None,
):
    r"""
    Derivatives of the combinations (rows) of the lensed spectra :math:`D_\ell` of the channels, as calculated by
    :func:`_lensed_channel_cls`. If cls is given these are with respect to :math:`\log(C^\phi_L)`, otherwise
    derivatives of lensed minus unlensed spectra with respect to the unlensed :math:`D_L` of each channel.

    :return: array[combination, ell, L], or array[combination, ell, bin] if there are bin_weights[bin, L]
    """
    lmax_out = lmax if lmax_lensed is None else lmax_lensed
    if lmax_out > lmax:
        raise ValueError("lmax_lensed must be <= lmax")
    lmax_phi = lmax if lmax_phi is None else max(lmax, lmax_phi)
    if lmax_phi >= len(clpp) or cls is not None and lmax >= len(cls):
        raise ValueError("lmax or lmax_phi is larger than the input arrays")
    n_out = lmax + 1 if cls is None else lmax_phi + 1
    if bin_weights is not None:
        if bin_weights.shape[1:] != (n_out,):
            raise ValueError(f"bin_weights must be a 2D array [bin, L] for L = 0 to {n_out - 1}")
        n_out = bin_weights.shape[0]
    all_xvals, all_weights, npoints = _lensing_integration_points(lmax, sampling_factor, theta_max, apodize_point_width)
    # only the total deflection variance is included for L > npoints, as in _deflection_correlations
    lmax_defl = min(lmax_phi, npoints)
    ls = np.arange(lmax_phi + 1, dtype=np.float64)
    lfacs = ls * (ls + 1)
    facs = np.zeros(lmax_phi + 1)
    facs[1:] = (2 * ls[1:] + 1) / (2 * lfacs[1:])
    cphil3 = np.zeros(lmax_phi + 1)
    cphil3[1:] = facs[1:] * np.asarray(clpp)[1 : lmax_phi + 1]  # (2*L+1)L(L+1)/4pi C_phi_phi
    lfacs, facs = lfacs[: lmax + 1], facs[: lmax + 1]

    kappa = _channel_weights(channels, lfacs)
    source = kappa * facs
    kinds = np.array([ch[1] for ch in channels])
    if cls is not None:
        tt, ee, bb, te = np.asarray(cls)[: lmax + 1, :4].T
        source *= np.array([tt, ee - bb, ee + bb, te])[kinds]
    # (after multiplying, as the unused elements of cls may be NaN)
    source[:, 0] = 0
    source[kinds > 0, 1] = 0
    out_facs = np.divide(lfacs, kappa, out=np.zeros_like(kappa), where=kappa != 0)[:, : lmax_out + 1]

    pairs, ix, phase = _channel_wigner_pairs(channels)
    lfacs = lfacs[:, np.newaxis]
    dcl = np.zeros((len(combinations), lmax_out + 1, n_out))
    # blocks of points, to limit the memory needed for the full angular range
    block = 256
    for start in range(0, len(all_xvals), block):
        xvals, weights = all_xvals[start : start + block], all_weights[start : start + block]
        d = np.empty((len(pairs), lmax + 1, len(xvals)))
        for l, row in enumerate(_wigner_d_rows(pairs, xvals, lmax)):
            d[:, l] = row
        # derivatives of sigma^2 and C_gl,2 with respect to log C^phi_L
        dsigma2, dcg2 = np.ones((lmax_phi + 1, len(xvals))), np.zeros((lmax_phi + 1, len(xvals)))
        for l, (d11, d1m1) in enumerate(_wigner_d_rows([(1, 1), (1, -1)], xvals, lmax_defl)):
            dsigma2[l] -= d11
            dcg2[l] = d1m1
        dsigma2 *= cphil3[:, np.newaxis]
        dcg2 *= cphil3[:, np.newaxis]
        sigma2, cg2 = np.sum(dsigma2, axis=0), np.sum(dcg2, axis=0)
        if cls is not None and bin_weights is not None:
            dsigma2, dcg2 = bin_weights @ dsigma2, bin_weights @ dcg2
        exponent = -lfacs * sigma2 / 2
        facexp = np.exp(exponent)
        aniso = lfacs * cg2 / 2
        # lensed kernel for the log C^phi derivatives, otherwise lensed minus unlensed
        isotropic = facexp if cls is not None else np.expm1(exponent)
        central = isotropic + facexp * aniso**2 / 4
        for c in range(len(channels)):
            dm2, dm1, d0, d1, d2 = (phase[c, n] * d[ix[c, n]] for n in range(5))
            kernel = central * d0 + facexp * (aniso / 2 * (dm1 + d1) + aniso**2 / 8 * (dm2 + d2))
            if cls is None:
                dchi = source[c, :, np.newaxis] * kernel
                if bin_weights is not None:
                    dchi = bin_weights @ dchi
            else:
                f = source[c] * lfacs[:, 0] / 2
                dchi_dsigma2 = -f @ kernel
                dchi_dcg2 = f @ (facexp * (aniso / 2 * d0 + (dm1 + d1) / 2 + aniso / 4 * (dm2 + d2)))
                dchi = dchi_dsigma2 * dsigma2 + dchi_dcg2 * dcg2
            deriv = (out_facs[c, :, np.newaxis] * d0[: lmax_out + 1] * weights) @ dchi.T
            for i in np.flatnonzero(combinations[:, c]):
                dcl[i] += combinations[i, c] * deriv
    return dcl


def lensed_cl_derivatives(
    cls,
    clpp,
    lmax=None,
    theta_max=np.pi / 32,
    apodize_point_width=10,
    sampling_factor=1.4,
    lmax_lensed=None,
    lmax_phi=None,
    bin_weights=None,
):
    r"""
    Get derivative dcl of lensed :math:`D_\ell\equiv \ell(\ell+1)C_\ell/2\pi` with respect to :math:`\log(C^{\phi}_L)`.
    To first order in lensing power, the lensing correction is the sum of the unbinned derivatives over L.
    The :math:`\ell=0` row is zero in these units, even though :func:`lensed_cls` returns an unscaled monopole.

    Uses the non-perturbative curved-sky results from Eqs 9.12 and 9.16-9.18 of
    `astro-ph/0601594 <https://arxiv.org/abs/astro-ph/0601594>`_, to second order in :math:`C_{{\rm gl},2}`

    :param cls: 2D array of unlensed cls(L,ix), with L starting at zero and ix=0,1,2,3 in order TT, EE, BB, TE.
        cls should include :math:`\ell(\ell+1)/2\pi` factors.
    :param clpp: array of :math:`[L(L+1)]^2 C_L^{\phi\phi}/2\pi` lensing potential power spectrum (zero based)
    :param lmax: optional maximum L to use from the cls arrays
    :param theta_max: maximum angle (in radians) to keep in the correlation functions, or None for the full range
    :param apodize_point_width: if theta_max is set, scale the fixed-angle C2 apodization around the cut;
        the default corresponds to a transition width of about 48*pi/lmax, at most theta_max/4
    :param sampling_factor: npoints = int(sampling_factor*lmax)+1
    :param lmax_lensed: optional maximum :math:`\ell` of the lensed spectra (lmax_lensed <= lmax)
    :param lmax_phi: optional maximum L of the lensing potential, if larger than lmax, as :func:`lensed_cls`.
        Derivatives then extend to lmax_phi. Only the deflection variance is included for L > npoints.
    :param bin_weights: optional array (or sparse matrix) [bin, L] of weights for L=0 to lmax (or lmax_phi if larger),
        to return dCL[ix, ell, bin], the sum of bin_weights[bin, L] dCL[ix, ell, L] over L, without using memory for
        all L. With weights of one in each bin, these are derivatives for the log amplitude of
        :math:`C^\phi_L` in the bin.
    :return: array dCL[ix, ell, L], where ix=0,1,2,3 are TT, EE, BB, TE and result
               is :math:`d[D^{\rm ix}_\ell]/ d (\log C^{\phi}_L)`

    """
    return _lensed_channel_derivatives(
        _lensed_channels,
        _lensed_combinations,
        clpp,
        len(cls) - 1 if lmax is None else lmax,
        theta_max,
        apodize_point_width,
        sampling_factor,
        lmax_lensed,
        lmax_phi,
        bin_weights,
        cls,
    )


def lensed_cl_derivative_unlensed(
    clpp,
    lmax=None,
    theta_max=np.pi / 32,
    apodize_point_width=10,
    sampling_factor=1.4,
    lmax_lensed=None,
    lmax_phi=None,
    bin_weights=None,
):
    r"""
    Get derivative dcl of lensed minus unlensed power :math:`D_\ell \equiv \ell(\ell+1)\Delta C_\ell/2\pi` with respect
    to :math:`L(L+1)C^{\rm unlens}_L/2\pi`

    Without unlensed BB or binning, the lensing correction is dCL[ix] @ cl, where cl is the unlensed
    spectrum j[ix] below. For nonzero unlensed BB, also add dCL[2] @ BB to EE and dCL[1] @ BB to BB.
    The :math:`\ell=0` row is zero in these units, even though :func:`lensed_cls` returns an unscaled monopole.

    Uses the non-perturbative curved-sky results from Eqs 9.12 and 9.16-9.18 of
    `astro-ph/0601594 <https://arxiv.org/abs/astro-ph/0601594>`_, to second order in :math:`C_{{\rm gl},2}`

    With theta_max set, the result is only accurate when summed over L with spectra that are smooth in L. Use
    theta_max=None for the derivatives for individual L or bins of L (e.g. for lensing covariances).

    :param clpp: array of :math:`[L(L+1)]^2 C_L^{\phi\phi}/2\pi` lensing potential power spectrum (zero based)
    :param lmax: maximum unlensed input L (default len(clpp) - 1)
    :param theta_max: maximum angle (in radians) to keep in the correlation functions, or None for the full range
    :param apodize_point_width: if theta_max is set, scale the fixed-angle C2 apodization around the cut;
        the default corresponds to a transition width of about 48*pi/lmax, at most theta_max/4
    :param sampling_factor: npoints = int(sampling_factor*lmax)+1
    :param lmax_lensed: optional maximum :math:`\ell` of the lensed spectra (lmax_lensed <= lmax)
    :param lmax_phi: optional maximum L of the lensing potential, if larger than lmax, as :func:`lensed_cls`
        (set lmax explicitly to use this option). Only the deflection variance is included for L > npoints.
    :param bin_weights: optional array (or sparse matrix) [bin, L] of weights for L=0 to lmax, to return
        dCL[ix, ell, bin], the sum of bin_weights[bin, L] dCL[ix, ell, L] over L, without using memory for all L
    :return: array dCL[ix, ell, L], where ix=0,1,2,3 are TT, EE, BB, TE and result is
         :math:`d\left(\Delta D^{\rm ix}_\ell\right) / d D^{{\rm unlens},j}_L` where j[ix] are TT, EE, EE, TE

    """
    return _lensed_channel_derivatives(
        _lensed_channels,
        _lensed_combinations,
        clpp,
        len(clpp) - 1 if lmax is None else lmax,
        theta_max,
        apodize_point_width,
        sampling_factor,
        lmax_lensed,
        lmax_phi,
        bin_weights,
    )


def _set_gradient_derivatives_l2(dcl):
    # There are no spin -3 modes at L=2, where lensed_gradient_cls uses the spin -1 derivative for both
    if dcl.shape[1] > 2:
        dcl[[1, 2, 4], 2] *= 2
        dcl[[3, 5], 2] = 0
    return dcl


def lensed_gradient_cl_derivatives(
    cls,
    clpp,
    lmax=None,
    theta_max=np.pi / 32,
    apodize_point_width=10,
    sampling_factor=1.4,
    lmax_lensed=None,
    lmax_phi=None,
    bin_weights=None,
):
    r"""
    Get derivatives of the full-sky lensed gradient spectra :math:`D_\ell\equiv \ell(\ell+1)C_\ell/2\pi`, as
    calculated by :func:`lensed_gradient_cls`, with respect to :math:`\log(C^{\phi}_L)`. The gradient spectra are the
    non-perturbative response functions for CMB lensing, so this can be used for the dependence of the lensing
    responses on the lensing potential power. The equivalent of :func:`lensed_cl_derivatives` for the lensed spectra.

    There is no high-L template extension, so lmax should be larger than the maximum :math:`\ell` needed.
    The result has 8 (lmax_lensed+1) elements for each L (1 GB for lmax=4000), so use lmax_lensed if only lower
    :math:`\ell` are needed, or bin_weights for bins of L.

    :param cls: 2D array of unlensed cls(L,ix), with L starting at zero and ix=0,1,2,3 in order TT, EE, BB, TE.
        cls should include :math:`\ell(\ell+1)/2\pi` factors.
    :param clpp: array of :math:`[L(L+1)]^2 C_L^{\phi\phi}/2\pi` lensing potential power spectrum (zero based)
    :param lmax: optional maximum L to use from the cls arrays
    :param theta_max: maximum angle (in radians) to keep in the correlation functions, or None for the full range.
        The default pi/32 matches the usual Fortran cut. Use None to match the default of
        :func:`lensed_gradient_cls` or for small lmax where the cut can exclude all quadrature points.
    :param apodize_point_width: if theta_max is set, scale the fixed-angle C2 apodization around the cut;
        the default corresponds to a transition width of about 48*pi/lmax, at most theta_max/4
    :param sampling_factor: npoints = int(sampling_factor*lmax)+1
    :param lmax_lensed: optional maximum :math:`\ell` of the gradient spectra (lmax_lensed <= lmax)
    :param lmax_phi: optional maximum L of the lensing potential, if larger than lmax, as :func:`lensed_cls`.
        Derivatives then extend to lmax_phi. Only the deflection variance is included for L > npoints.
    :param bin_weights: optional array (or sparse matrix) [bin, L] of weights for L=0 to lmax (or lmax_phi if larger),
        to return dCL[ix, ell, bin], the sum of bin_weights[bin, L] dCL[ix, ell, L] over L, without using memory for
        all L. With weights of one in each bin, these are derivatives for the log amplitude of
        :math:`C^\phi_L` in the bin.
    :return: array dCL[ix, ell, L] of :math:`d[D^{\rm ix}_\ell]/ d (\log C^{\phi}_L)`, where ix=0..7 are
        :math:`T\nabla T`, :math:`E\nabla E`, :math:`B\nabla B`, :math:`PP_\perp`, :math:`T\nabla E`,
        :math:`TP_\perp`, :math:`(\nabla T)^2`, :math:`\nabla T\nabla T`
    """
    return _set_gradient_derivatives_l2(
        _lensed_channel_derivatives(
            _gradient_channels,
            _gradient_combinations,
            clpp,
            len(cls) - 1 if lmax is None else lmax,
            theta_max,
            apodize_point_width,
            sampling_factor,
            lmax_lensed,
            lmax_phi,
            bin_weights,
            cls,
        )
    )


def lensed_gradient_cl_derivative_unlensed(
    clpp,
    lmax=None,
    theta_max=np.pi / 32,
    apodize_point_width=10,
    sampling_factor=1.4,
    lmax_lensed=None,
    lmax_phi=None,
    bin_weights=None,
):
    r"""
    Get derivatives of the full-sky lensed gradient spectra minus the unlensed spectra,
    :math:`\Delta D_\ell \equiv \ell(\ell+1)\Delta C_\ell/2\pi`, with respect to
    :math:`L(L+1)C^{\rm unlens}_L/2\pi`. The equivalent of :func:`lensed_cl_derivative_unlensed` for the
    spectra of :func:`lensed_gradient_cls`.

    The gradient spectra are linear in the unlensed spectra, so without unlensed BB or binning they are given by
    dCL[ix, :, :].dot(cl), where cl is the unlensed spectrum j[ix] below, plus the unlensed TT, EE, TE, TT, TT for
    ix=0,1,4,6,7. Derivatives of :math:`E\nabla E`, :math:`B\nabla B` and :math:`PP_\perp` with respect to unlensed BB
    are dCL[2], dCL[1] and -dCL[3]. Add back the unlensed BB itself for ix=2.

    With theta_max set, the result is only accurate when summed over L with spectra that are smooth in L. Use
    theta_max=None for the derivatives for individual L or bins of L (e.g. for lensing covariances).

    :param clpp: array of :math:`[L(L+1)]^2 C_L^{\phi\phi}/2\pi` lensing potential power spectrum (zero based)
    :param lmax: maximum unlensed input L (default len(clpp) - 1)
    :param theta_max: maximum angle (in radians) to keep in the correlation functions, or None for the full range.
        The default pi/32 matches the usual Fortran cut. Use None to match the default of
        :func:`lensed_gradient_cls` or for small lmax where the cut can exclude all quadrature points.
    :param apodize_point_width: if theta_max is set, scale the fixed-angle C2 apodization around the cut;
        the default corresponds to a transition width of about 48*pi/lmax, at most theta_max/4
    :param sampling_factor: npoints = int(sampling_factor*lmax)+1
    :param lmax_lensed: optional maximum :math:`\ell` of the gradient spectra (lmax_lensed <= lmax)
    :param lmax_phi: optional maximum L of the lensing potential, if larger than lmax, as :func:`lensed_cls`
        (set lmax explicitly to use this option). Only the deflection variance is included for L > npoints.
    :param bin_weights: optional array (or sparse matrix) [bin, L] of weights for L=0 to lmax, to return
        dCL[ix, ell, bin], the sum of bin_weights[bin, L] dCL[ix, ell, L] over L, without using memory for all L
    :return: array dCL[ix, ell, L] of :math:`d\left(\Delta D^{\rm ix}_\ell\right) / d D^{{\rm unlens},j}_L`, where
        ix=0..7 are the spectra of :func:`lensed_gradient_cl_derivatives` and j[ix] are TT, EE, EE, EE, TE, TE, TT, TT
    """
    return _set_gradient_derivatives_l2(
        _lensed_channel_derivatives(
            _gradient_channels,
            _gradient_combinations,
            clpp,
            len(clpp) - 1 if lmax is None else lmax,
            theta_max,
            apodize_point_width,
            sampling_factor,
            lmax_lensed,
            lmax_phi,
            bin_weights,
        )
    )
