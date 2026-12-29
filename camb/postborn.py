from functools import cache

import numpy as np
from scipy.interpolate import CubicSpline, InterpolatedUnivariateSpline, RectBivariateSpline

from . import camb, model
from .mathutils import threej


def get_field_rotation_power(
    params,
    kmax=100,
    lmax=20000,
    non_linear=True,
    z_source=None,
    k_per_logint=None,
    acc=1,
    lsamp=None,
    flat=False,
    definition="curl",
):
    r"""
    Get field rotation power spectrum, :math:`C_L^{\omega\omega}`,
    following `arXiv:1605.05662 <https://arxiv.org/abs/1605.05662>`_. Uses the lowest Limber approximation.

    By default this uses the full-sky mode coupling. There are two definitions of the rotation, which only differ on
    large scales (by 3% at L=2 and 0.04% at L=100 for the CMB, or more for nearby sources):

    - ``definition="curl"`` (default): half the curl of the deflection angle on the sphere. This is the definition for
      codes that use a curl potential :math:`\Omega` for the deflection, such as lenspyx, with
      :math:`C_L^{\Omega\Omega} = 4 C_L^{\omega\omega}/[L(L+1)]^2`.
    - ``definition="magnification"``: the antisymmetric part of the magnification matrix, which is the rotation of
      images with respect to directions parallel transported along the light ray.

    In the Limber approximation

    .. math::

        C_L^{\omega\omega} = 4\sum_{l+l'+L\,{\rm odd}} \frac{(2l+1)(2l'+1)}{4\pi}\, l(l+1)\,l'(l'+1)
        \begin{pmatrix} l & l' & L \\ 1 & -1 & 0 \end{pmatrix}^2
        \int_0^{\chi_s} \frac{{\rm d}\chi}{\chi^2} P_l(\chi) \int_0^\chi \frac{{\rm d}\chi'}{\chi'^2} P_{l'}(\chi') A^2,

    where :math:`P_l(\chi)` is the power spectrum of the Weyl potential at :math:`k=(l+1/2)/\chi`. With
    :math:`W(\chi,\chi_s) = 1/\chi - 1/\chi_s` (:math:`\chi` is the more distant lens) and
    :math:`D = [l(l+1) + l'(l'+1) - L(L+1)]/2`,

    .. math::

        A_{\rm curl} = D\, W(\chi,\chi_s) W(\chi',\chi) + 1/\chi^2, \qquad
        A_{\rm magnification} = (D - 1)\, W(\chi,\chi_s) W(\chi',\chi).

    The :math:`1/\chi^2` is from the radial gradient of the potential, which also deflects rays that are no longer
    radial (neglecting the time dependence of the potential). The magnification result has no contribution from dipole lenses,
    which have no shear. The flat-sky result is too low on large scales (by 39% at L=2, 13% at L=10 and 2% at L=100).

    :param params: :class:`.model.CAMBparams` instance with cosmological parameters etc.
    :param kmax: maximum k (in :math:`{\rm Mpc}^{-1}` units)
    :param lmax: maximum L
    :param non_linear: include non-linear corrections
    :param z_source: redshift of source. If None, use peak of CMB visibility for CMB lensing
    :param k_per_logint: sampling to use in k
    :param acc: accuracy setting, increase to test stability
    :param lsamp: array of L values to compute output at (interpolated between integers if needed). If not set, set to sampling good for interpolation
    :param flat: use the flat-sky approximation of arXiv:1605.05662, where both definitions are the same (for
                 comparison; it is not much faster)
    :param definition: "curl" for half the curl of the deflection angle, or "magnification" for the rotation in the
                       magnification matrix
    :return: :math:`L`, :math:`C_L^{\omega\omega}`: the L sample values and corresponding rotation power
    """

    results = camb.get_background(params)
    if z_source:
        chi_source = results.comoving_radial_distance(z_source)
    else:
        chi_source = results.tau0 - results.tau_maxvis
        z_source = results.redshift_at_comoving_radial_distance(chi_source)

    PK = camb.get_matter_power_interpolator(
        params,
        nonlinear=non_linear,
        hubble_units=False,
        k_hunit=False,
        kmax=kmax,
        k_per_logint=k_per_logint,
        var1=model.Transfer_Weyl,
        var2=model.Transfer_Weyl,
        zmax=z_source,
    )
    return get_field_rotation_power_from_PK(params, PK, chi_source, lmax, acc, lsamp, flat, definition)


def _lens_pair_integrals(results, PK, chi_source, lmax, acc=1, radial=False):
    """
    Limber integrals over the distances of two lenses with multipoles l (far) and l' < lmax (near)

        Q(l, l') = int dchi / chi^2 P(l, chi) int_0^chi dchi' / chi'^2 P(l', chi') w,

    with w = [W(chi, chi_source) W(chi', chi)]^2, and if radial also for w = W(chi, chi_source) W(chi', chi) / chi^2 and
    w = 1 / chi^4. Here W(chi, chi_s) = 1/chi - 1/chi_s and P is the power spectrum of the Weyl potential at
    k = (l + 1/2)/chi. In non-flat models 1/chi^2 and k use the comoving angular diameter distance S(chi), and
    1/chi in W is S'(chi)/S(chi).

    :return: maximum l with any power (at most lmax), and list of splines of (l + 1/2)^4 (l' + 1/2)^4 Q as a function of
             log(l), log(l')
    """
    nchi = int(100 * acc)
    dchi = chi_source / nchi
    chis = (np.arange(nchi) + 0.5) * dchi
    zs = results.redshift_at_comoving_radial_distance(chis)
    curvature = -results.Params.omk * (results.Params.H0 / 299792.458) ** 2
    root = np.sqrt(abs(curvature))
    if root * chi_source < 1e-4:
        distance, inv_source = chis, 1 / chi_source
        inv_chi = 1 / chis
    else:
        sin, tan = (np.sin, np.tan) if curvature > 0 else (np.sinh, np.tanh)
        distance, inv_source = sin(root * chis) / root, root / tan(root * chi_source)
        inv_chi = root / tan(root * chis)
    # no larger l than has power, as splines are not accurate across the cut
    lmax = min(lmax, int(PK.kmax * np.max(distance)))
    if lmax < 30:
        raise ValueError("matter power kmax or source distance too small to calculate field rotation")
    ls = np.geomspace(1, lmax, int(160 * acc))
    k = (ls[:, np.newaxis] + 0.5) / distance
    in_range = (k >= 1e-4) & (k < PK.kmax)
    P = np.zeros(k.shape)
    P[in_range] = PK.P(np.broadcast_to(zs, k.shape)[in_range], k[in_range], grid=False)
    P *= dchi * distance**2  # P / (k^4 chi^2), times (l + 1/2)^4
    W_far = inv_chi - inv_source
    W_near = np.maximum(inv_chi[:, np.newaxis] - inv_chi, 0)
    weights = [(W_far**2, W_near**2)]
    if radial:
        in_front = np.triu(np.ones((nchi, nchi)), 1) + np.eye(nchi) / 2
        weights += [(W_far / distance**2, W_near), (1 / distance**4, in_front)]
    log_ls = np.log(ls)
    return lmax, [RectBivariateSpline(log_ls, log_ls, np.dot(P * far, np.dot(P, near).T)) for far, near in weights]


def get_field_rotation_power_from_PK(
    params, PK, chi_source, lmax=20000, acc=1, lsamp=None, flat=False, definition="curl"
):
    if definition not in ("curl", "magnification"):
        raise ValueError('definition must be "curl" or "magnification"')
    results = camb.get_background(params)
    if lmax < 3000:
        raise ValueError("field rotation assumed lmax >= 3000")

    curl = definition == "curl" and not flat
    lmax, Q_splines = _lens_pair_integrals(results, PK, chi_source, lmax, acc, radial=curl)

    # L sampling for output
    if lsamp is None:
        lsamp = np.hstack(
            (
                np.arange(2, 20, 2),
                np.arange(25, 200, max(1, int(10 // acc))),
                np.arange(220, 1200, max(1, int(30 // acc))),
                np.arange(1300, min(lmax // 2, 2600), max(1, int(150 // acc))),
                np.arange(3000, lmax // 2 + 1, max(1, int(1000 // acc))),
            )
        )
        lsamp = lsamp[lsamp <= lmax // 2]
    lsamp = np.asarray(lsamp)
    if np.any(lsamp < 0):
        raise ValueError("lsamp must not be negative")
    Ls = np.unique(np.hstack((np.floor(lsamp), np.ceil(lsamp))).astype(int))

    lmin = 2 if flat else 1
    ls = np.arange(lmax + 1, dtype=np.float64)
    log_ls = np.log(np.maximum(ls, 1))
    log_grid = np.linspace(0, log_ls[-1], int(160 * acc))

    @cache
    def Q_far(lp):
        # spline of (l + 1/2)^4 Q in log(l) of the more distant lens, for multipole lp of the nearer one
        Qs = np.hstack([spline(log_grid, log_ls[lp]) for spline in Q_splines])
        return CubicSpline(log_grid, np.maximum(Qs, 0) / (lp + 0.5) ** 4)

    def full_sky_sum(L, lp):
        # sum over l of the more distant lens, with l + lp + L odd
        l_low = max(abs(L - lp), 1)
        first = l_low + (l_low + lp + L + 1) % 2
        far = slice(first, min(L + lp, lmax) + 1, 2)
        a, ap = ls[far] * (ls[far] + 1), lp * (lp + 1.0)
        if not a.size:
            return 0.0
        D = (a + ap - L * (L + 1.0)) / 2
        w3j = threej(L, lp, 0, 1)[first - l_low :: 2][: a.size]
        Q = Q_far(lp)(log_ls[far]).T / (ls[far] + 0.5) ** 4
        if curl:
            A2 = D**2 * Q[0] + 2 * D * Q[1] + Q[2]
        else:
            A2 = (D - 1) ** 2 * Q[0]
        return (2 * lp + 1) * ap / np.pi * np.dot((2 * ls[far] + 1) * a, w3j**2 * A2)

    def flat_sky_integral(L, lp):
        # integral over the angle phi between L and l', where l = L - l' for the more distant lens
        nphi = int(max(200, 2 * min(L, lp) if abs(L - lp) <= 300 else 0) * acc)
        phi = (np.arange(nphi) + 0.5) * np.pi / nphi
        cosphi = np.cos(phi)
        l2 = L**2 + lp**2 - 2.0 * L * lp * cosphi
        in_range = (l2 >= lmin**2) & (l2 <= lmax**2)
        far = np.sqrt(np.clip(l2, lmin**2, lmax**2))
        Q = Q_far(lp)(np.log(far))[:, 0] / (far + 0.5) ** 4 * in_range
        cross, dot = L * lp * np.sin(phi), lp * (L * cosphi - lp)
        # (l'(l'+1))^2 rather than l'^4 for the nearer lens, as in the usual Limber approximation for C_l^kappa
        return 2 / np.pi / nphi * lp * (1 + 1 / lp) ** 2 * np.dot((cross * dot) ** 2, Q)

    # Interpolate these to all lp: they are smooth on scales of more than about 30 at lp ~ L, except that for nearby
    # sources there is a narrow dip at lp = L
    far_sum = flat_sky_integral if flat else full_sky_sum
    l_all = np.arange(lmin, lmax + 1)
    base = np.hstack((np.arange(lmin, 30), np.geomspace(30, lmax, int(100 * acc)).astype(int)))
    offsets = np.hstack((np.arange(10), np.arange(10, 300, max(1, int(10 / acc)))))
    clcurl = np.zeros(len(Ls))
    for i, L in enumerate(Ls.tolist()):
        lcalc = np.unique(np.hstack((base, L - offsets, L + offsets)))
        lcalc = lcalc[(lcalc >= lmin) & (lcalc <= lmax)]
        sums = np.array([far_sum(L, lp) for lp in lcalc.tolist()])
        clcurl[i] = np.sum(InterpolatedUnivariateSpline(lcalc, sums)(l_all))

    return lsamp, np.interp(lsamp, Ls, clcurl)


def get_field_rotation_BB(
    params, lmax=None, acc=1, CMB_unit="muK", raw_cl=False, spline=True, flat=False, definition="curl"
):
    r"""
    Get the B-mode power spectrum from field post-born field rotation, based on perturbative and Limber approximations.
    See `arXiv:1605.05662 <https://arxiv.org/abs/1605.05662>`_.

    :param params: :class:`.model.CAMBparams` instance with cosmological parameters etc.
    :param lmax: maximum :math:`\ell`
    :param acc: accuracy
    :param CMB_unit: units for CMB output relative to dimensionless
    :param raw_cl: return :math:`C_\ell` rather than :math:`\ell(\ell+1)C_\ell/2\pi`
    :param spline: return InterpolatedUnivariateSpline, otherwise return tuple of lists of :math:`\ell`
                   and :math:`C_\ell`
    :param flat: use the flat-sky approximation for the rotation power (see :func:`get_field_rotation_power`). The B modes
                 generated by the rotation are always calculated on the flat sky.
    :param definition: definition of the rotation (see :func:`get_field_rotation_power`), which has little effect here
    :return: InterpolatedUnivariateSpline (or arrays of sampled :math:`\ell` and) :math:`\ell(\ell+1) C_\ell^{BB}/(2 \pi)`
             (unless raw_cl, in which case just :math:`C_\ell^{BB}`)
    """

    par_CMB = params.copy()
    lmax_out = lmax or 10000
    # B modes at all L are generated from the peak of the E-mode power, even if the output lmax is small
    lmax = max(lmax_out * 2, 3000)
    par_CMB.DoLensing = False  # only need the unlensed E modes
    par_CMB.set_for_lmax(lmax, lens_potential_accuracy=0)
    par_CMB.WantScalars = True
    par_CMB.WantCls = True
    results = camb.get_results(par_CMB)
    CE = results.get_unlensed_scalar_cls(lmax, CMB_unit=CMB_unit, raw_cl=True)[:, 1]
    CEsp = InterpolatedUnivariateSpline(np.arange(CE.shape[0]), CE)
    # get_field_rotation_power returns lsamp up to lmax // 2, so request 2 * lmax to avoid extrapolating CurlSp
    lsamp, clcurl = get_field_rotation_power(
        params, lmax=max(lmax * 2, 20000), acc=acc, flat=flat, definition=definition
    )
    lsamp_out = np.append(lsamp[lsamp < lmax_out], lmax_out)
    lsamp, BB = get_field_rotation_BB_integral(lsamp, clcurl, CEsp, lmax, lsamp_out, acc=acc, raw_cl=raw_cl)
    if spline:
        return InterpolatedUnivariateSpline(lsamp, BB)
    else:
        return lsamp, BB


def get_field_rotation_BB_integral(lsamp, clcurl, cl_E_unlensed_sp, lmax=None, lsamp_out=None, acc=1, raw_cl=False):
    CurlSp = InterpolatedUnivariateSpline(lsamp, clcurl)
    lmax = lmax or lsamp[-1]
    lmax_curl = min(lmax, lsamp[-1])
    if lsamp_out is None:
        lsamp_out = np.array([L for L in lsamp if L <= lmax // 2])
    Bcurl = np.zeros(lsamp_out.shape)
    lsall = np.arange(10, lmax)
    cl_E = cl_E_unlensed_sp(lsall) * lsall
    # The angular integral is smooth in L' away from L'~L and the cut at lmax, so interpolate it there (unlike the
    # E spectrum) unless lmax is low
    lstep = int(max(1, 20 // max(1, acc))) if lmax > 3000 else 1

    for i, ll in enumerate(lsamp_out):
        ell = np.float64(ll)
        dense = (lsall < 200) | (np.abs(lsall - ll) <= 220)
        lcalc = lsall[dense | (lsall % lstep == 0) | (lsall == lsall[-1])]
        angular = np.zeros(lcalc.shape)
        for ix, llp in enumerate(lcalc):
            lp = np.float64(llp)
            if abs(ll - llp) > 200 and lp > 200:
                nphi = 2 * int(min(lp / 10 * acc, 200)) + 1
            elif ll > 2000:
                nphi = max(5, 2 * int(lp / 10 * acc) + 1)
            else:
                nphi = 2 * int(lp) + 1
            dphi = 2 * np.pi / nphi
            phi = np.arange(1, (nphi - 1) // 2 + 1) * dphi
            cosphi = np.cos(phi)
            sinphi = np.sin(phi)
            lpp2 = lp**2 + ell**2 - 2 * cosphi * ell * lp
            lpp = np.sqrt(lpp2)
            w = np.where((lpp < 2) | (lpp > lmax_curl), 0, 2 * dphi)
            # sin(phi)*sin(2*phi) = 2*sin(phi)**2*cos(phi)
            angular[ix] = np.dot(w, CurlSp(lpp) * (2 * sinphi**2 * cosphi * ell * lp / lpp2) ** 2)
        Bcurl[i] = np.dot(InterpolatedUnivariateSpline(lcalc, angular)(lsall), cl_E)

    Bcurl *= 4 / (2 * np.pi) ** 2
    if not raw_cl:
        Bcurl *= lsamp_out * (lsamp_out + 1) / (2 * np.pi)
    return lsamp_out, Bcurl
