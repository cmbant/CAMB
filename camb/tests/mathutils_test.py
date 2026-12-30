import contextlib
import io
import math
import os
import sys
import unittest
from fractions import Fraction

import numpy as np
from scipy.optimize import brentq
from scipy.special import airy, eval_jacobi, eval_legendre, spherical_jn

try:
    import camb
except ImportError:
    sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
    import camb  # noqa: F401

from camb.mathutils import (
    airy_ai_fast,
    airy_fast,
    chi_squared,
    gauss_legendre,
    legendre_polynomials,
    pcl_coupling_matrix,
    phi_derivative,
    phi_first_peak_amplitude,
    phi_first_peak_chi,
    phi_olver,
    phi_recurs,
    scalar_coupling_matrix,
    threej,
    threej_coupling,
    threej_pt,
)


def hyperspherical_turning_point(ell, curvature, nu):
    turn_arg = np.sqrt(ell * (ell + 1)) / nu
    if curvature == -1:
        return np.arcsinh(turn_arg)
    if curvature == 1:
        return np.arcsin(min(turn_arg, 1))
    return turn_arg


def hyperspherical_derivative(ell, curvature, nu, chi):
    if curvature == -1:
        cot_k = 1 / np.tanh(chi)
        root_l = np.sqrt(nu**2 + ell**2)
    elif curvature == 1:
        cot_k = 1 / np.tan(chi)
        root_l = np.sqrt(nu**2 - ell**2)
    else:
        cot_k = 1 / chi
        root_l = nu
    return root_l * phi_recurs(ell - 1, curvature, nu, chi) - (ell + 1) * cot_k * phi_recurs(ell, curvature, nu, chi)


def first_peak_after_turn(ell, curvature, nu):
    turn = hyperspherical_turning_point(ell, curvature, nu)
    upper = np.pi / 2 if curvature == 1 else np.inf
    turn = min(max(turn, 1e-8), upper)
    if hyperspherical_derivative(ell, curvature, nu, turn) <= 0:
        return turn  # no rise after the turn (e.g. open models with nu << 1)

    if curvature == -1:
        cot_t = 1 / np.tanh(turn)
    elif curvature == 1:
        cot_t = 1 / np.tan(turn)
    else:
        cot_t = 1 / turn
    # Near the turn k^2 ~ 2 nu^2 cot_K(turn) (chi - turn), so the first peak is
    # close to the first maximum of Ai(-x) at x = 1.0188
    delta = 1.0188 / max(2 * nu**2 * cot_t, 1e-30) ** (1 / 3)
    hi = min(turn + 2 * delta, upper)
    while hyperspherical_derivative(ell, curvature, nu, hi) > 0:
        if hi >= upper:
            return upper  # search boundary reached before bracketing a stationary peak
        hi = min(turn + 2 * (hi - turn), upper)
    return brentq(lambda chi: hyperspherical_derivative(ell, curvature, nu, chi), turn, hi, xtol=1e-7)


def open_alpha_cut(ell):
    ell_float = float(ell)
    if ell_float < 500:
        alpha_cut = 0.12 * (500 / ell_float) ** 0.70
    else:
        alpha_cut = 0.12 * (500 / ell_float) ** 0.14
    return max(0.095, alpha_cut)


def open_smallnu_gate(ell):
    # K_{i nu} branch, used for ell >= 100 below the open Airy fallback at nu = 7.
    return 0.02 * float(ell)


class MathutilsTest(unittest.TestCase):
    def assert_hyperspherical_peak_relative(self, ell, curvature, nu, chi_grid, max_peak_error=2e-4):
        recurs_grid = phi_recurs(ell, curvature, nu, chi_grid)
        olver_grid = phi_olver(ell, curvature, nu, chi_grid)
        peak_norm = phi_first_peak_amplitude(ell, curvature, nu)
        self.assertGreater(peak_norm, 0)
        np.testing.assert_allclose(
            (olver_grid - recurs_grid) / peak_norm,
            0,
            atol=max_peak_error,
            err_msg=f"peak-relative hyperspherical Bessel error for L={ell}, K={curvature}, nu={nu:g}",
        )

    def test_olver_open_airy_turning_point(self):
        # Probe both sides of the local Airy coefficient switch and the turn.
        for ell in (100, 3000):
            nu = 7.0
            beta = nu / (ell + 0.5)
            kappa = -1 / beta**2
            y = np.array([-0.051, -0.05, -0.049, -1e-8, 0.0, 1e-8, 0.049, 0.05, 0.051]) / abs(kappa)
            chi = np.arcsinh(np.sqrt((1 - y) / (1 - kappa * y)) / beta)
            self.assert_hyperspherical_peak_relative(ell, -1, nu, chi)

    def test_olver_closed_endpoint(self):
        # Sectoral modes and the boundary of the short recurrence, including odd parity.
        ell = 500
        for degree in (0, 1, 111, 112):
            with self.subTest(degree=degree):
                nu = float(ell + degree + 1)
                turn = hyperspherical_turning_point(ell, 1, nu)
                self.assert_hyperspherical_peak_relative(ell, 1, nu, np.array([turn, np.pi / 2, np.pi - turn]))
        # Above l=500 the band widens (to nu-l < 176.7 at l=3000), where leading Olver's
        # endpoint error would otherwise exceed 1e-4.
        ell = 3000
        for degree in (111, 112, 175, 176):
            with self.subTest(ell=ell, degree=degree):
                nu = float(ell + degree + 1)
                turn = hyperspherical_turning_point(ell, 1, nu)
                chi = np.linspace(turn, np.pi / 2, 64)
                self.assert_hyperspherical_peak_relative(ell, 1, nu, chi, max_peak_error=1e-4)

    def test_olver_open_low_frequency(self):
        # Independent Mehler--Dirichlet integral values at appreciable amplitudes.
        cases = [
            (21, 0.002775, 4.33147, 2.16801652908675084e-2),
            (32, 0.0001979, 3.24647, 4.68404857833203386e-3),
            (1000, 0.0, 6.0, 1.91190191127807087e-5),
            (10000, 0.0, 12.0, 2.73360386187274689e-5),
            (1000, 6.9, 5.67, 7.72643215530129058e-4),
        ]
        for ell, nu, chi, expected in cases:
            with self.subTest(ell=ell, nu=nu, chi=chi):
                np.testing.assert_allclose(phi_olver(ell, -1, nu, chi), expected, rtol=1e-4)

    def test_hyperspherical_closed_seed_consistency(self):
        # Independent Gegenbauer values at closely spaced Numerov seed points.
        # The first pair straddles the former closed radial gate.
        cases = [
            (37, 74.0, [0.51795, 0.51805], [0.021196508214292316, 0.021245835109033648]),
            (9, 102.0, [0.6736099624448318, 0.6737099624448318], [-0.015632649048542707, -0.015606419143115245]),
            (4, 104.0, [0.8516154936103623, 0.8517154936103623], [0.008118773675604747, 0.008220239792309979]),
            (57, 142.0, [0.41675201065870965, 0.41685201065870964], [0.019351142875682795, 0.019411950813875214]),
        ]
        for ell, nu, chi, expected in cases:
            with self.subTest(ell=ell, nu=nu):
                sin_chi = np.sin(chi)
                actual = phi_olver(ell, 1, nu, chi)
                np.testing.assert_allclose(np.diff(actual * sin_chi), np.diff(expected * sin_chi), rtol=1e-4)

    def test_mathutils(self):
        airy_x = np.array([-20.0, -6.5, -4.4, -2.09, -1.0, 0.0, 2.09, 2.98, 6.5, 20.0, 30.0])
        ai_expected, aip_expected, _, _ = airy(airy_x)
        ai, aip = airy_fast(airy_x)
        np.testing.assert_allclose(ai, ai_expected, atol=8e-8, rtol=0)
        np.testing.assert_allclose(aip, aip_expected, atol=8e-8, rtol=0)
        np.testing.assert_allclose(airy_ai_fast(airy_x), ai, atol=0, rtol=1e-15)

        ai_scalar, aip_scalar = airy_fast(0.0)
        np.testing.assert_allclose(ai_scalar, airy(0.0)[0], atol=8e-8, rtol=0)
        np.testing.assert_allclose(aip_scalar, airy(0.0)[1], atol=8e-8, rtol=0)
        self.assertAlmostEqual(airy_ai_fast(0.0), ai_scalar)

        # out-of-range m must not reach the Fortran routine (which stops the process)
        self.assertEqual(threej_pt(3, 2, 3, 0, 3, -3), 0)
        with self.assertRaises(ValueError):
            threej(2, 3, 3, -3)

        # mask power spectra computed beyond 2*lmax are truncated
        mask_power = 1 / (1 + np.arange(100.0)) ** 2
        np.testing.assert_allclose(
            scalar_coupling_matrix(mask_power, 10), scalar_coupling_matrix(mask_power[:21], 10), rtol=1e-14
        )
        for long, short in zip(
            pcl_coupling_matrix(mask_power, 10, pol=True), pcl_coupling_matrix(mask_power[:21], 10, pol=True)
        ):
            np.testing.assert_allclose(long, short, rtol=1e-14)

        for function in (phi_recurs, phi_olver):
            with self.assertRaisesRegex(ValueError, "chi must be non-negative"):
                function(60, -1, 100.0, -0.1)
            with self.assertRaisesRegex(ValueError, "chi must be non-negative"):
                function(60, -1, 100.0, np.array([0.1, -0.1]))

        self.assertEqual(phi_recurs(2, 0, 0.0, 1.0), 0.0)
        open_zero_chi = 1.3
        open_zero_phi0 = open_zero_chi / np.sinh(open_zero_chi)
        open_zero_phi1 = (open_zero_chi / np.tanh(open_zero_chi) - 1) / np.sinh(open_zero_chi)
        open_zero_phi2 = (3 / np.tanh(open_zero_chi) * open_zero_phi1 - open_zero_phi0) / 2
        np.testing.assert_allclose(phi_recurs(0, -1, 0.0, open_zero_chi), open_zero_phi0, rtol=1e-12)
        np.testing.assert_allclose(phi_recurs(1, -1, 0.0, open_zero_chi), open_zero_phi1, rtol=1e-12)
        np.testing.assert_allclose(phi_recurs(2, -1, 0.0, open_zero_chi), open_zero_phi2, rtol=1e-12)
        self.assertEqual(phi_recurs(10, -1, 30.0, 1e-300), 0.0)
        self.assertEqual(phi_recurs(10, 0, 30.0, 1e-300), 0.0)
        self.assertEqual(phi_recurs(10, 1, 30.0, 1e-300), 0.0)
        np.testing.assert_allclose(
            phi_recurs(1, -1, 30.0, 1e-300),
            1e-300 * np.sqrt(30.0**2 + 1) / 3,
            rtol=1e-12,
            atol=0,
        )
        chis = np.array([0.0, 0.1, 1.0, 10.0])
        np.testing.assert_allclose(phi_recurs(25, 0, 3.5, chis), spherical_jn(25, 3.5 * chis), rtol=1e-12)
        np.testing.assert_allclose(phi_olver(25, 0, 3.5, chis), spherical_jn(25, 3.5 * chis), rtol=1e-12, atol=1e-24)
        for ell in (100, 1000):
            np.testing.assert_allclose(phi_recurs(ell, 0, 1.0, ell), spherical_jn(ell, ell), rtol=1e-12)
            np.testing.assert_allclose(phi_olver(ell, 0, 1.0, ell), spherical_jn(ell, ell), rtol=1e-9)
        for arg in (0.999e-4, 1.0e-4, 1.001e-4, 1e-3):
            expected = arg * (1 / 3 - arg**2 / 30 + arg**4 / 840)
            np.testing.assert_allclose(phi_recurs(1, 0, 2.0, arg / 2.0), expected, rtol=1e-13)

        small_chi = 5e-5
        for curvature in (-1, 1):
            nu = 200000.0
            sin_K = np.sinh(small_chi) if curvature == -1 else np.sin(small_chi)
            cot_K = 1 / np.tanh(small_chi) if curvature == -1 else 1 / np.tan(small_chi)
            root1 = np.sqrt(nu**2 - curvature)
            arg = nu * small_chi
            phi0 = np.sin(arg) / (nu * sin_K)
            phi1 = (np.sin(arg) * cot_K / (nu * sin_K) - np.cos(arg) / sin_K) / root1
            np.testing.assert_allclose(phi_recurs(0, curvature, nu, small_chi), phi0, rtol=1e-12)
            np.testing.assert_allclose(phi_recurs(1, curvature, nu, small_chi), phi1, rtol=1e-12)
        for curvature in (-1, 1):
            for arg in (0.999e-4, 1.0e-4, 1.001e-4):
                nu = 3.0 if curvature == 1 else 2.0
                small_chi = arg / nu
                root1 = np.sqrt(nu**2 - curvature)
                if abs(arg) < 1e-4:
                    chi2 = small_chi**2
                    phi1 = small_chi * root1 / 3 * (1 - (3 * nu**2 - 7 * curvature) * chi2 / 30)
                else:
                    chi2 = small_chi**2
                    arg2 = arg**2
                    arg4 = arg2**2
                    sinc = np.sin(arg) / arg
                    sinc_minus_cos = arg2 / 3 - arg4 / 30 + arg4 * arg2 / 840
                    chi_over_sin = 1 + curvature * chi2 / 6 + 7 * chi2**2 / 360
                    chi_cot_m1 = -curvature * chi2 / 3 - chi2**2 / 45
                    phi1 = (sinc_minus_cos + sinc * chi_cot_m1) * chi_over_sin / (root1 * small_chi)
                np.testing.assert_allclose(phi_recurs(1, curvature, nu, small_chi), phi1, rtol=1e-10)

        open_turning_chi = np.arctanh(2.0 / np.sqrt(2.0**2 + (2e-6) ** 2)) * (1 - 1e-4)
        self.assertAlmostEqual(phi_recurs(2, -1, 2e-6, open_turning_chi), 1.3026626711804369e-05)
        for args, expected in [
            ((1000, -1, 1500.0, 1.0), -5.798121096319023e-04),
            ((1000, 1, 1100.0, 1.2), -1.501736026757476e-03),
            ((1000, 1, 10000.0, 0.1), 1.427031695544760e-03),
            ((500, 1, 600.0, 1.0), 5.235950059980328e-03),
        ]:
            self.assertAlmostEqual(phi_recurs(*args), expected)
        for args, expected in [
            ((10, -1, 2.0, np.pi / 2), 1.241277248560563e-02),
            ((80, -1, 120.0, 0.55), 2.6546410483499028e-04),
            ((80, 1, 90.0, 1.0), 1.1532376890679929e-03),
        ]:
            np.testing.assert_allclose(phi_recurs(*args), expected, rtol=1e-11, atol=0)
        for args, expected in [
            ((4, -1, 0.008, 1.2191174089684585e-4), 5.610238786031219e-18),
            ((460, -1, 0.92, 6.82954817444722), 1.1752384591191022e-03),
            ((8000, -1, 16.0, 6.01704300224), 3.4785032603148615e-12),
            ((8000, -1, 16.0, np.arcsinh(0.999 * 8000 / 16)), 1.1060344911733589e-04),
            ((8000, -1, 16.0, 7.0), 1.496457080852643e-04),
            ((10000, -1, 20.0, 6.04202992999), 1.1204823640065975e-13),
            ((10000, -1, 100000.0, np.arcsinh(0.995 / 10)), 5.319664845847832e-06),
        ]:
            np.testing.assert_allclose(phi_recurs(*args), expected, rtol=1e-8, atol=0)

        for ell, curvature, nu in [
            (80, -1, 120.0),
            (500, -1, 25.0),
            (80, 1, 90.0),
            (500, 1, 700.0),
            (2000, 1, 2500.0),
        ]:
            peak_chi = first_peak_after_turn(ell, curvature, nu)
            fortran_peak_chi, no_peak_found = phi_first_peak_chi(ell, curvature, nu, return_status=True)
            self.assertFalse(no_peak_found)
            np.testing.assert_allclose(fortran_peak_chi, peak_chi, rtol=5e-7, atol=5e-8)
            np.testing.assert_allclose(
                phi_first_peak_amplitude(ell, curvature, nu),
                abs(phi_recurs(ell, curvature, nu, peak_chi)),
                rtol=5e-7,
                atol=0,
            )
            np.testing.assert_allclose(phi_derivative(ell, curvature, nu, fortran_peak_chi), 0, atol=1e-7)

        boundary_chi, no_peak_found = phi_first_peak_chi(80, 1, 81.0, return_status=True)
        self.assertTrue(no_peak_found)
        np.testing.assert_allclose(boundary_chi, np.pi / 2, rtol=0, atol=1e-12)

        for ell, curvature, nu, chi in [
            (80, -1, 120.0, 0.7),
            (500, -1, 25.0, 6.0),
            (80, 1, 90.0, 1.0),
            (500, 1, 700.0, 0.2),
        ]:
            np.testing.assert_allclose(
                phi_derivative(ell, curvature, nu, chi),
                hyperspherical_derivative(ell, curvature, nu, chi),
                rtol=1e-10,
                atol=1e-14,
            )

        for function in (phi_recurs, phi_olver):
            ell, curvature, nu, chi = 60, 1, 180.0, 0.4
            inu = round(nu)
            base = function(ell, curvature, nu, chi)
            for shifted_chi, sign in [
                (np.pi - chi, (-1) ** (inu - ell - 1)),
                (2 * np.pi - chi, (-1) ** ell),
                (np.pi + chi, (-1) ** (inu - 1)),
            ]:
                np.testing.assert_allclose(function(ell, curvature, nu, shifted_chi), sign * base, rtol=1e-12)

        nonflat_chis = np.geomspace(1e-5, np.pi, 192)
        for ell, curvature, nu in [
            (80, -1, 260.0),
            (80, 1, 260.0),
        ]:
            recurs_grid = phi_recurs(ell, curvature, nu, nonflat_chis)
            olver_grid = phi_olver(ell, curvature, nu, nonflat_chis)

            peak_norm = np.max(np.abs(recurs_grid))
            self.assertGreater(peak_norm, 0)
            np.testing.assert_allclose((olver_grid - recurs_grid) / peak_norm, 0, atol=1e-4)

        for args in [
            (80, -1, 20.0, 6.0),
            (100, -1, 130.0, 1.0),
            (500, -1, 700.0, 1.0),
            (100, 1, 500.0, 0.5),
            (500, 1, 700.0, 0.7),
        ]:
            np.testing.assert_allclose(phi_olver(*args), phi_recurs(*args), rtol=1e-4, atol=0)

        # Exercise both sides of the pointwise Olver, small-chi, Airy, and
        # small-nu fallback gates on log-spaced chi grids.
        for ell in (80, 500, 3000):
            for scale in (0.99, 1.01):
                nu = scale * open_alpha_cut(ell) * ell
                chi_grid = np.geomspace(1e-5, max(12, np.arcsinh(ell / nu) + 4), 48)
                self.assert_hyperspherical_peak_relative(ell, -1, nu, chi_grid)

        for ell in (80, 500, 3000):
            nu = 0.75 * open_alpha_cut(ell) * ell
            open_metric_chi = 2 * nu * 3e-3
            chi_grid = open_metric_chi * np.geomspace(0.1, 10, 48)
            self.assert_hyperspherical_peak_relative(ell, -1, nu, chi_grid)

        for ell in (100, 300):
            for scale in (0.99, 1.01):
                nu = scale * open_smallnu_gate(ell)
                chi_grid = np.geomspace(1e-6, max(12, np.arcsinh(ell / nu) + 4), 48)
                self.assert_hyperspherical_peak_relative(ell, -1, nu, chi_grid)
        for ell, nu in ((100, 0.05), (100, 0.5), (3000, 0.5), (3000, 6.9)):
            chi_grid = np.geomspace(1e-6, max(12, np.arcsinh(ell / nu) + 4), 48)
            self.assert_hyperspherical_peak_relative(ell, -1, nu, chi_grid)

        for ell in (80, 500, 3000):
            nu = 3.0 * ell
            smallchi_edge = (5e-2 * nu / ell**2) ** (1 / 7)
            chi_grid = smallchi_edge * np.geomspace(0.1, 10, 48)
            for curvature in (-1, 1):
                self.assert_hyperspherical_peak_relative(ell, curvature, nu, chi_grid)

        for ell in (100, 500):
            for nu in (6.9, 7.1):
                chi_grid = np.geomspace(1e-4, max(10, np.arcsinh(ell / nu) + 4), 48)
                self.assert_hyperspherical_peak_relative(ell, -1, nu, chi_grid)

        W = np.zeros(100)
        W[0] = 1
        lmax = len(W)
        Xi = threej_coupling(W, lmax)
        np.testing.assert_allclose(np.diag(Xi) * (2 * np.arange(lmax + 1) + 1), np.ones(lmax + 1))
        Xis = threej_coupling(W, lmax, pol=True)
        np.testing.assert_allclose(np.diag(Xis[0]) * (2 * np.arange(lmax + 1) + 1), np.ones(lmax + 1))
        P = W * 4 * np.pi
        # mathutils prints a Python warning when the mask power lmax is < 2*lmax, which is expected here
        with contextlib.redirect_stdout(io.StringIO()):
            M = scalar_coupling_matrix(P, lmax)
            np.testing.assert_allclose(M, np.eye(lmax + 1))
            M = pcl_coupling_matrix(P, lmax)
            np.testing.assert_allclose(M, np.eye(lmax + 1))

    def test_chi_squared(self):
        cinv = np.linalg.inv(np.array([[1.2, 3], [3, 18.2]]))
        vec = np.array([0.5, 5.0])
        self.assertAlmostEqual(chi_squared(cinv, vec), cinv.dot(vec).dot(vec))
        self.assertAlmostEqual(chi_squared(np.asfortranarray(cinv), list(vec)), cinv.dot(vec).dot(vec))

        # with and without incomplete blocks of columns, up to large enough to use multiple threads
        rng = np.random.default_rng(1)
        for n in (0, 1, 7, 8, 9, 16, 31, 600, 603):
            cinv = rng.normal(size=(n, n))
            cinv = cinv + cinv.T + 4 * np.sqrt(n) * np.eye(n)
            vec = rng.normal(size=n)
            for matrix in (cinv, np.asfortranarray(cinv)):
                np.testing.assert_allclose(chi_squared(matrix, vec), cinv.dot(vec).dot(vec), rtol=1e-12)

        # Squaring x first can underflow or overflow even when both matrix products are finite.
        for value in (1e-200, 1e200):
            np.testing.assert_allclose(chi_squared([[1 / value]], [value]), value, rtol=1e-15)
        with self.assertRaises(ValueError):
            chi_squared(np.eye(2), np.ones((2, 2)))

    def test_gauss_legendre(self):
        def nodes(n):
            x, w = np.empty(n), np.empty(n)
            gauss_legendre(x, w, n)
            return x, w

        # both sides of the switch from Newton iteration to the expansion, and odd and even n
        for n in (*range(1, 34), 100, 1001):
            x, w = nodes(n)
            self.assertTrue(np.all(np.diff(x) > 0))
            np.testing.assert_array_equal(x, -x[::-1])
            np.testing.assert_array_equal(w, w[::-1])
            for power in range(0, 2 * n, max(2, 2 * (n // 7))):
                np.testing.assert_allclose(np.dot(w, x**power), 2 / (power + 1), rtol=1e-12)
        # high-precision values for nodes k from the end, including both sides of the last tabulated Bessel zero
        for n, k, x_expected, w_expected in [
            (30, 1, 0.9968934840746495, 0.007968192496166605),
            (31, 1, 0.997087481819477, 0.0074708315792487755),
            (32, 1, 0.9972638618494816, 0.007018610009470096),
            (32, 10, 0.5877157572407623, 0.07819389578707031),
            (32, 11, 0.5068999089322294, 0.08331192422694675),
            (101, 1, 0.9997193395297703, 0.0007202317064018636),
            (101, 10, 0.9547977872711914, 0.009199305940921434),
            (101, 11, 0.9451426364046485, 0.010109454179512086),
            (4096, 1, 0.9999998276897039, 4.4220385139094866e-07),
            (4096, 10, 0.9999720381004413, 5.734221491077195e-06),
            (4096, 11, 0.9999660098225419, 6.3223337322650285e-06),
            (4096, 2048, 0.00038344837705391125, 0.0007668967165215304),
        ]:
            x, w = nodes(n)
            np.testing.assert_allclose(x[-k], x_expected, rtol=0, atol=1e-15)
            np.testing.assert_allclose(w[-k], w_expected, rtol=1e-14 if n < 32 else 2e-15)

    def test_gauss_legendre_outputs(self):
        x, w = np.empty(4), np.empty(4)
        for nodes, weights, n in [(x, w, 0), (x[:2], w, 4), (x, w[:2], 4), (x, x, 4)]:
            with self.assertRaises(ValueError):
                gauss_legendre(nodes, weights, n)
        x.flags.writeable = False
        with self.assertRaises(ValueError):
            gauss_legendre(x, w, 4)

    def test_legendre_polynomials(self):
        x = np.array([-0.9999, -0.3, 0.0, 0.2, 0.77, 0.95, 0.999, 0.9999, 0.5])
        ls = np.arange(301)
        P, dP = legendre_polynomials(x, 300)
        expected = eval_legendre(ls, x[:, np.newaxis])
        np.testing.assert_allclose(P, expected, atol=1e-13)
        # Use Jacobi polynomials to avoid cancellation in the reference derivative near |x| = 1.
        expected_dp = (ls[1:] + 1) / 2 * eval_jacobi(ls[1:] - 1, 1, 1, x[:, np.newaxis])
        np.testing.assert_array_equal(dP[:, 0], 0)
        np.testing.assert_allclose(dP[:, 1:], expected_dp, atol=1e-9)
        for lmax in (0, 1, 2):
            np.testing.assert_allclose(
                legendre_polynomials(0.2, lmax), (P[3, : lmax + 1], dP[3, : lmax + 1]), rtol=1e-14
            )

    def test_legendre_endpoints(self):
        ls = np.arange(4097)
        for sign in (-1, 1):
            P, dP = legendre_polynomials(sign, ls[-1])
            np.testing.assert_array_equal(P, sign**ls)
            np.testing.assert_array_equal(dP, sign ** (ls + 1) * ls * (ls + 1) / 2)
            x = np.nextafter(float(sign), 0.0)
            P, dP = legendre_polynomials(x, 3)
            np.testing.assert_allclose(P[3], (5 * x**3 - 3 * x) / 2, rtol=1e-15)
            np.testing.assert_allclose(dP[3], (15 * x**2 - 3) / 2, rtol=1e-15)

    def test_threej_zero_m(self):
        for l2, l3 in [(0, 0), (3, 0), (0, 4), (1, 1), (1, 2), (7, 7), (12, 5), (60, 83)]:
            result = threej(l2, l3, 0, 0)
            for l1, value in enumerate(result, start=abs(l2 - l3)):
                J = l1 + l2 + l3
                if J % 2:
                    self.assertEqual(value, 0)
                    continue
                g = J // 2
                square = Fraction(
                    math.factorial(J - 2 * l1) * math.factorial(J - 2 * l2) * math.factorial(J - 2 * l3),
                    math.factorial(J + 1),
                )
                square *= (
                    Fraction(
                        math.factorial(g), math.factorial(g - l1) * math.factorial(g - l2) * math.factorial(g - l3)
                    )
                    ** 2
                )
                np.testing.assert_allclose(value, (-1) ** g * math.sqrt(square), rtol=1e-13)

    def test_coupling_matrices(self):
        # compare the recursion between matrix elements with sums over 3j symbols
        def direct_sum(weights, l1, l2):
            # TT, TE, EE, EB, and the same without cancellation (for EE + EB) giving the scale of rounding errors
            ls = slice(abs(l1 - l2), l1 + l2 + 1)
            TT, TE, PP = (np.pad(weight, (0, 2 * lmax + 1))[ls] for weight in weights)
            zero = threej(l1, l2, 0, 0)
            two = threej(l1, l2, -2, 2) if min(l1, l2) >= 2 else np.zeros(zero.size)
            TT, TE, PP = TT * zero**2, TE * zero * two, PP * two**2
            values = [TT.sum(), TE.sum(), PP[::2].sum(), PP[1::2].sum()]
            return values, [np.abs(terms).sum() for terms in (TT, TE, PP, PP)]

        rng = np.random.default_rng(1)
        for lmax in (0, 1, 2, 3, 5, 24, 40, 400, 4000):
            ls = np.arange(2 * lmax + 1)
            steep = (2 * ls + 1) * rng.chisquare(3, (3, ls.size)) / (1.0 + ls) ** 3
            weight_sets = [steep, rng.normal(size=(3, ls.size)), steep[:, : lmax // 4 + 1], (ls > 1.5 * lmax) * steep]
            if lmax <= 40:
                pairs = [(l1, l2) for l1 in range(lmax + 1) for l2 in range(lmax + 1)]
            else:
                pairs = [(int(l1), int(l2)) for l1, l2 in rng.integers(0, lmax + 1, (300, 2))]
                # Include both sides of every spin-2 restart.
                restarts = []
                column = lmax // 8
                while column > 2:
                    restarts.extend((column - 1, column, column + 1))
                    column //= 8
                pairs += [(lmax, l2) for l2 in (0, 1, 2, 3, *restarts, lmax - 1, lmax)]
            large = lmax > 400  # check less, for speed
            if large:
                weight_sets = weight_sets[:1]
            sample = np.s_[::7, ::7] if large else np.s_[:, :]
            index = tuple(np.array(pairs).T)
            for weights in weight_sets:
                weights = list(weights)
                expected, scale = np.array([direct_sum(weights, *pair) for pair in pairs]).transpose(1, 2, 0)
                if large:
                    # Release the scalar matrix before allocating the four polarization outputs.
                    scalar_sample = threej_coupling(weights[0], lmax)[sample].copy()
                result = threej_coupling(weights, lmax, pol=True)
                for matrix, expect, error_scale in zip(result, expected, scale):
                    np.testing.assert_array_equal(matrix[sample], matrix.T[sample])
                    self.assertTrue(np.all(np.abs(matrix[index] - expect) <= 5e-12 * error_scale))
                if large:
                    np.testing.assert_allclose(scalar_sample, result[0][sample], rtol=1e-14)
                    continue
                masks = threej_coupling(weights, lmax)
                np.testing.assert_allclose(masks[0], result[0], rtol=1e-14)
                for matrix, weight in zip(masks, weights):
                    np.testing.assert_allclose(threej_coupling(weight, lmax), matrix, rtol=1e-14)
