"""Tests of Rayleigh scattering of the CMB (arXiv:1307.8148)."""

import copy
import os
import pickle
import tempfile
import unittest
from fractions import Fraction
from math import factorial

import numpy as np
from scipy.integrate import cumulative_trapezoid, trapezoid
from scipy.interpolate import CubicSpline
from scipy.special import zeta

import camb
from camb import constants, correlations, sources, symbolic
from camb.baseconfig import CAMBError, CAMBValueError
from camb.tests import batched_evolution_test

_pars = {"H0": 67.4, "ombh2": 0.0224, "omch2": 0.12, "mnu": 0.06, "tau": 0.055, "As": 2.1e-9, "ns": 0.965}
_nu_eff = 3.1017e6  # GHz
_nu_ref = 545.0
_helium_ratio = 0.1


def cross_section_coefficients(n_terms=5):
    """
    Coefficients c_p of the hydrogen Rayleigh cross-section, sigma/sigma_T = sum_p c_p (nu/nu_eff)^p for p=4,6,..,
    from the dynamic polarizability of the ground state expanded in frequency, using a Sturmian basis u_n = r^{n+1}e^-r
    of the radial p-waves, in exact arithmetic
    """
    size = 9

    def integral(m):  # int r^m e^{-2r} dr
        return Fraction(factorial(m), 2 ** (m + 1))

    def solve(matrix, vector):
        rows = [row + [value] for row, value in zip(matrix, vector)]
        for i in range(size):
            pivot = next(j for j in range(i, size) if rows[j][i])
            rows[i], rows[pivot] = rows[pivot], rows[i]
            for j in range(size):
                if j != i and rows[j][i]:
                    factor = rows[j][i] / rows[i][i]
                    rows[j] = [a - factor * b for a, b in zip(rows[j], rows[i])]
        return [rows[i][size] / rows[i][i] for i in range(size)]

    powers = range(2, size + 2)
    hamiltonian = [
        [integral(q + p - 2) * (1 - Fraction(p * (p - 1), 2)) + integral(q + p - 1) * (p - 1) for p in powers]
        for q in powers
    ]
    overlap = [[integral(q + p) for p in powers] for q in powers]
    dipole = [2 * integral(p + 2) for p in powers]
    vector = solve(hamiltonian, dipole)
    moments = []
    for j in range(2 * n_terms - 1):
        if j % 2 == 0:
            moments.append(Fraction(2, 3) * sum(a * b for a, b in zip(dipole, vector)))
        vector = solve(hamiltonian, [sum(s * v for s, v in zip(row, vector)) for row in overlap])
    # frequency in units of nu_eff, nu_eff^2 = 2/9 in atomic units
    polarizability = [moment * Fraction(2, 9) ** i / moments[0] for i, moment in enumerate(moments)]
    return [sum(polarizability[i] * polarizability[n - i] for i in range(n + 1)) for n in range(n_terms)]


def rayleigh_rates(data, taus, max_power):
    """
    Opacity of each power of frequency (in units of nu_ref), calculated from the ionization history
    """
    z = data.redshift_at_conformal_time(taus)
    a = 1 / (1 + z)
    xe = data.get_background_time_evolution(taus, vars=["x_e"])["x_e"]
    neutral_hydrogen = 1 - np.minimum(xe, 1)
    neutral_helium = 1 - np.clip((xe - 1) / data.fHe, 0, 1)
    base = data.akthom / a**2 * (neutral_hydrogen + _helium_ratio * data.fHe * neutral_helium)
    base[z < 30] = 0  # neglected after reionization starts
    coefficients = cross_section_coefficients()
    return np.array(
        [float(coefficients[p // 2 - 2]) * (_nu_ref / _nu_eff / a) ** p * base for p in range(4, max_power + 1, 2)]
    ).T


class RayleighTest(unittest.TestCase):
    def setUp(self):
        self.batched = camb.config.batched_k_evolution

    def tearDown(self):
        camb.config.batched_k_evolution = self.batched

    @staticmethod
    def _params(max_power=8, lmax=1000, coupling=True, test_frequency=0.0, lensing=True, **kwargs):
        pars = camb.set_params(lmax=lmax, DoLensing=lensing, **(_pars | kwargs))
        pars.set_rayleigh(max_power, baryon_coupling=coupling)
        pars.Rayleigh.test_frequency = test_frequency
        return pars

    def test_thermodynamics(self):
        coefficients = cross_section_coefficients()
        self.assertEqual(coefficients[:2], [1, Fraction(638, 243)])
        self.assertEqual(coefficients[2], Fraction(1299667, 236196))

        data = camb.get_background(self._params(max_power=12))
        taus = data.conformal_time(np.array([1500.0, 1300, 1100, 900, 600, 300, 100]))
        kappa, depth, moments = data._rayleigh_thermo(taus)
        np.testing.assert_allclose(kappa, rayleigh_rates(data, taus, 12), rtol=2e-3)

        grid = np.geomspace(taus[0], data.conformal_time(30), 4000)
        rates = rayleigh_rates(data, grid, 12)
        integrals = cumulative_trapezoid(rates[::-1], -grid[::-1], axis=0, initial=0)[::-1]
        np.testing.assert_allclose(depth, CubicSpline(grid, integrals)(taus), rtol=2e-3)

        x_ref = constants.k_B * data.Params.TCMB / (constants.h_p * _nu_ref * 1e9)
        powers = np.arange(4, 14, 2)
        expected = [x_ref**p * factorial(p + 4) * zeta(p + 4) / (24 * zeta(4)) for p in powers]
        np.testing.assert_allclose(moments, expected, rtol=1e-6)

    def test_drag_epoch(self):
        coupled, uncoupled = (camb.get_background(self._params(coupling=c)) for c in (True, False))
        z_drag = uncoupled.get_derived_params()["zdrag"]
        thomson = camb.get_background(camb.set_params(lmax=1000, **_pars))
        self.assertEqual(z_drag, thomson.get_derived_params()["zdrag"])
        # first order change, from the Rayleigh part of the drag optical depth averaged over the photons
        z = np.linspace(30, z_drag, 3000)
        taus = coupled.conformal_time(z)
        _, _, moments = coupled._rayleigh_thermo(taus[-1:])
        momentum_ratio = 3 * coupled.get_Omega("baryon") / (4 * coupled.get_Omega("photon")) / (1 + z)
        dtau_dz = constants.c / 1000 / coupled.hubble_parameter(z)
        rayleigh = trapezoid(rayleigh_rates(coupled, taus, 8) @ moments / momentum_ratio * dtau_dz, z)
        thomson_rate = coupled.get_background_time_evolution(taus[-1:], vars=["opacity"])["opacity"][0]
        shift = -rayleigh / (thomson_rate / momentum_ratio[-1] * dtau_dz[-1])
        self.assertLess(shift, -0.1)
        self.assertAlmostEqual((coupled.get_derived_params()["zdrag"] - z_drag) / shift, 1, delta=0.03)

    def test_momentum_conservation(self):
        data = camb.get_background(self._params(max_power=12))
        for q in (0.001, 0.02, 0.2):
            for tau in (250, 320, 600):
                # relative to the baryon collision term, which has some cancellation
                self.assertLess(data._rayleigh_momentum_residual(q, tau), 1e-10, f"q={q}, tau={tau}")

    def test_hierarchy(self):
        # Template transfer functions against an independent python integration of the template hierarchies,
        # driven by the primary perturbations (which only enter before reionization)
        max_power = 8
        data = camb.get_results(self._params(max_power=max_power, lensing=False))
        transfer = data.get_cmb_transfer_data()
        templates = data._rayleigh_transfers()
        tau0 = data.conformal_time(0)
        eta = np.geomspace(150, tau0, 5000)
        opacity = CubicSpline(
            eta, np.log(data.get_background_time_evolution(eta, vars=["opacity"])["opacity"])
        )  # Thomson
        kappa = CubicSpline(eta, rayleigh_rates(data, eta, max_power))
        n = max_power // 2 - 1
        for k_target in (0.005, 0.02):
            iq = np.argmin(abs(transfer.q - k_target))
            k = transfer.q[iq]
            evolution = data.get_time_evolution(
                k, eta, ["v_photon", "v_baryon_cdm", "v_newtonian_cdm", "H", "pi_photon", "E_2"]
            )
            sigma = -evolution[:, 2] * evolution[:, 3] / k
            primary = CubicSpline(eta, np.array([evolution[:, 0], evolution[:, 1], sigma]).T)
            temperature, polarization = self._hierarchy(
                k, tau0, n, opacity, kappa, primary, CubicSpline(eta, evolution[:, 4:6])(225.0)
            )
            use = (transfer.L >= 8) & (transfer.L < 0.9 * k * tau0)
            ls = transfer.L[use]
            for i in range(1, n + 1):
                for expected, actual, tolerance in (
                    (temperature[i, ls] / 4, templates[iq, use, 2 * i - 2], 0.01),
                    (polarization[i, ls] / (4 * ls * (ls - 1.0)), templates[iq, use, 2 * i - 1], 0.04),
                ):
                    error = np.linalg.norm(actual - expected) / np.linalg.norm(expected)
                    self.assertLess(error, tolerance, f"k={k}, template {i}")

    @staticmethod
    def _hierarchy(k, tau0, n, opacity, kappa, primary, initial):
        # Photon multipoles today of the primary (index 0) and templates, using a simple RK4 integration
        lmax = int(1.1 * k * tau0) + 60
        ell = np.arange(lmax + 1.0)
        absorb = k * np.clip((ell - lmax + 25) / 25, 0, 1)  # damp near the truncation
        low, mid = ell[1:-1], ell[3:-1]

        def derivs(tau, y):
            f, e = y
            thomson = np.exp(opacity(tau))
            rates = kappa(tau)
            q_g, v_b, sigma = primary(tau)
            f = f.copy()
            f[0, 1] = q_g
            df, de = np.zeros_like(f), np.zeros_like(e)
            df[:, 0] = -k * f[:, 1]
            df[:, 1:-1] = k / (2 * low + 1) * (low * f[:, :-2] - (low + 1) * f[:, 2:])
            de[:, 2] = -k / 3 * e[:, 3]
            de[:, 3:-1] = k / (2 * mid + 1) * (mid * e[:, 2:-2] - (mid + 3) * (mid - 1) / (mid + 1) * e[:, 4:])
            # collision terms C[X]
            c_f, c_e = f.copy(), e.copy()
            c_f[:, 0] = 0
            c_f[0, 1] = q_g - 4 / 3 * v_b
            polter = f[:, 2] / 10 + 9 / 15 * e[:, 2]
            c_f[:, 2] -= polter
            c_e[:, 2] -= polter
            df -= thomson * c_f
            de -= thomson * c_e
            df[0, 2] += 8 / 15 * k * sigma
            for i in range(1, n + 1):
                for j in range(i):
                    if j == 0 or j < i - 1:
                        rate = rates[i - 1] if j == 0 else rates[i - j - 2]
                        df[i] -= rate * c_f[j]
                        de[i] -= rate * c_e[j]
            df -= absorb * f
            de -= absorb * e
            df[0, :2] = 0
            return np.array([df, de])

        y = np.zeros((2, n + 1, lmax + 1))
        y[:, 0, 2] = initial
        tau = 225.0
        while tau < tau0 - 1e-6:
            h = min(1.5 / (np.exp(opacity(tau)) + 1.2 * k + 0.005), 3 if tau < 450 else 6 if tau < 1500 else 25)
            h = min(h, 0.2 / k, tau0 - tau)
            k1 = derivs(tau, y)
            k2 = derivs(tau + h / 2, y + h / 2 * k1)
            k3 = derivs(tau + h / 2, y + h / 2 * k2)
            k4 = derivs(tau + h, y + h * k3)
            y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            tau += h
        return y

    def test_single_frequency_reference(self):
        # If all photons had the same frequency (which only changes the moments used for the baryons and metric), the
        # templates must give the same result as adding the Rayleigh opacity at that frequency to the Thomson opacity
        lmax = 2000
        thomson = camb.get_results(camb.set_params(lmax=lmax, DoLensing=False, **_pars))
        low = thomson.get_unlensed_scalar_cls(lmax)[2:]
        for max_power, nu, tolerance in ((8, 353, 1e-4), (8, 545, 5e-4), (10, 857, 2e-3)):
            reference = camb.get_results(self._params(0, lmax, test_frequency=nu, lensing=False))
            expected = reference.get_unlensed_scalar_cls(lmax)[2:]
            data = camb.get_results(self._params(max_power, lmax, test_frequency=nu, lensing=False))
            actual = data.get_rayleigh_cls(nu, lensed=False, lmax=lmax)[0, 0, 2:]
            np.testing.assert_allclose(actual[:, 0], expected[:, 0], rtol=tolerance)
            np.testing.assert_allclose(actual[:, 1], expected[:, 1], rtol=tolerance)
            scale = np.sqrt(expected[:, 0] * expected[:, 1])
            self.assertLess(np.max(np.abs(actual[:, 3] - expected[:, 3]) / scale), tolerance)
            # the effect being tested is much larger than the tolerance
            self.assertGreater(np.max(np.abs(expected[:, 0] / low[:, 0] - 1)), 20 * tolerance)

    def test_spectra(self):
        data = camb.get_results(self._params(lmax=2000))
        primary = data.get_unlensed_scalar_cls(CMB_unit="muK")
        frequencies = [0, 30, 60, 217, 353, 545]
        cls = data.get_rayleigh_cls(frequencies, lensed=False, CMB_unit="muK")
        self.assertEqual(cls.shape, (6, 6) + primary.shape)
        np.testing.assert_array_equal(cls[0, 0], primary)
        np.testing.assert_allclose(cls[..., 0], cls[..., 0].swapaxes(0, 1), rtol=1e-12)
        np.testing.assert_allclose(cls[..., 1], cls[..., 1].swapaxes(0, 1), rtol=1e-12)
        np.testing.assert_array_equal(cls[..., 2], 0)
        self.assertFalse(np.allclose(cls[0, 4, 2:, 3], cls[4, 0, 2:, 3]))

        # leading nu^4 scaling of the Rayleigh signal at low frequency
        difference = data.get_rayleigh_cls(frequencies, lensed=False, CMB_unit="muK", difference=True)
        np.testing.assert_array_equal(difference[0, 0], primary)
        for (i, j), factor in (((0, 2), 16), ((2, 2), 256)):
            low, high = difference[i // 2, 1, 100:1000, :2], difference[i, j, 100:1000, :2]
            error = np.linalg.norm(high - factor * low, axis=0) / np.linalg.norm(high, axis=0)
            self.assertLess(error.max(), 0.01)
        np.testing.assert_allclose(difference[0, 4, 2:], cls[0, 4, 2:] - cls[0, 0, 2:], atol=1e-9)

        # size of the effect: E power increased on large scales and suppressed in the damping tail (as in the paper)
        fraction = cls[5, 5, :, :2] / np.where(primary[:, :2] > 0, primary[:, :2], 1) - 1
        self.assertTrue(np.all(fraction[30:100, 1] > 0.02))
        self.assertTrue(np.all(fraction[1500:2000, :] < -0.01))
        self.assertTrue(np.all(fraction[1500:2000, :] > -0.1))

        # covariance of T and E at all frequencies is positive semi-definite
        n = len(frequencies)
        for ell in range(2, 2000, 37):
            covariance = np.block([[cls[:, :, ell, 0], cls[:, :, ell, 3]], [cls[:, :, ell, 3].T, cls[:, :, ell, 1]]])
            norm = np.sqrt(np.diag(covariance))
            self.assertEqual(covariance.shape, (2 * n, 2 * n))
            self.assertGreater(np.linalg.eigvalsh(covariance / np.outer(norm, norm)).min(), -1e-10)

        templates = data.get_rayleigh_template_cls(CMB_unit="muK")
        self.assertEqual(templates.shape, (4, 4) + primary.shape)
        np.testing.assert_array_equal(templates[0, 0], primary)
        raw = data.get_rayleigh_cls(353, lensed=False, raw_cl=True, lmax=100)
        self.assertEqual(raw.shape, (1, 1, 101, 4))
        ell = np.arange(2, 101)
        np.testing.assert_allclose(
            raw[0, 0, 2:, 0] * ell * (ell + 1) / (2 * np.pi), data.get_rayleigh_cls(353, lensed=False)[0, 0, 2:101, 0]
        )

        # bandpass
        narrow = (np.array([352.99, 353.01]), np.ones(2))
        np.testing.assert_allclose(
            data.get_rayleigh_cls([narrow], lensed=False), data.get_rayleigh_cls([353], lensed=False), rtol=1e-6
        )
        nu = np.linspace(300, 400, 2001)
        weights = data._rayleigh_weights([(nu, np.ones_like(nu))], 4)
        np.testing.assert_allclose(weights[0, 1], (400**5 - 300**5) / 500 / _nu_ref**4, rtol=1e-6)

    def test_existing_outputs(self):
        lmax = 1000
        window = sources.GaussianSourceWindow(redshift=1, source_type="counts", sigma=0.1)

        def params(max_power, coupling=True):
            pars = self._params(max_power, lmax, coupling=coupling)
            pars.SourceWindows = [window]
            pars.set_custom_scalar_sources([symbolic.Delta_c], source_names=["cdm"])
            return pars

        results = [camb.get_results(params(*args)) for args in ((0,), (8, False), (8, True))]
        arrays = [
            data.get_cmb_power_spectra()
            | data.get_cmb_unlensed_scalar_array_dict()
            | {"transfer": data.get_cmb_transfer_data().delta_p_l_k}
            for data in results
        ]
        for key, value in arrays[0].items():
            self.assertEqual(value.shape, arrays[1][key].shape, key)
            self.assertEqual(value.shape, arrays[2][key].shape, key)
            # without the baryon coupling the usual outputs do not change
            np.testing.assert_allclose(arrays[1][key], value, rtol=1e-4, atol=1e-30, err_msg=key)
        # with coupling, the primary changes by a small amount
        change = arrays[2]["unlensed_scalar"][500:, 0] / arrays[0]["unlensed_scalar"][500:, 0] - 1
        self.assertLess(np.abs(change).max(), 1e-3)
        self.assertGreater(np.abs(change).max(), 5e-5)
        # windows and custom sources do not affect the Rayleigh signal
        plain = camb.get_results(self._params(8, lmax))
        frequency = [353]
        np.testing.assert_allclose(
            results[2].get_rayleigh_cls(frequency, lensed=False)[0, 0, 2:, :2],
            plain.get_rayleigh_cls(frequency, lensed=False)[0, 0, 2:, :2],
            rtol=1e-3,
        )

        # change of initial power using the stored transfer functions
        pars = self._params(8, lmax, As=2.5e-9, ns=0.95)
        data = plain.copy()
        data.power_spectra_from_transfer(pars.InitPower)
        np.testing.assert_allclose(
            data.get_rayleigh_cls(frequency, lensed=False),
            camb.get_results(pars).get_rayleigh_cls(frequency, lensed=False),
            rtol=1e-10,
        )
        # turned off again for the same results object
        data.calc_power_spectra(camb.set_params(lmax=lmax, **_pars))
        with self.assertRaises(CAMBError):
            data.get_rayleigh_cls(frequency, lensed=False)

        for other in (pars.copy(), copy.deepcopy(pars), pickle.loads(pickle.dumps(pars))):
            self.assertEqual(other.Rayleigh.max_power, 8)
            self.assertTrue(other.Rayleigh.baryon_coupling)
        self.assertEqual(camb.set_params(**_pars, **{"Rayleigh.max_power": 6}).Rayleigh.max_power, 6)

    def test_batched(self):
        pars = self._params(max_power=10, lmax=2000)
        data = camb.get_background(pars)
        width = batched_evolution_test._batch_width()
        taus = np.concatenate([np.geomspace(1, 300, 60), np.linspace(310, 13000, 20)])
        for q0, spread in ((0.003, 0.01), (0.05, 0.08), (0.3, 0.08), (0.5, 0.01)):
            q = q0 * (1 + spread * np.arange(width))
            batchable, err_derivs, err_sources, _ = batched_evolution_test.BatchedEvolutionTest._kernel_errors(
                data, q, taus
            )
            if batchable:
                self.assertLess(err_derivs.max(), 1e-13, f"q={q0}")
                self.assertLess(err_sources.max(), 1e-9, f"q={q0}")

        cls = []
        for batched in (False, True):
            camb.config.batched_k_evolution = batched
            results = camb.get_results(pars)
            cls.append(results.get_rayleigh_cls([0, 545], lensed=False, difference=True)[0, :, 2:, :2])
        np.testing.assert_allclose(cls[1], cls[0], rtol=2e-4, atol=2e-4 * np.abs(cls[0]).max() * 1e-2)

    def test_lensed(self):
        lmax = 2000
        frequencies = [0, 353, 545]
        data = camb.get_results(self._params(lmax=lmax))
        lensed = data.get_rayleigh_cls(frequencies, lmax=lmax)
        unlensed = data.get_rayleigh_cls(frequencies, lensed=False, lmax=lmax)
        primary = data.get_lensed_scalar_cls(lmax)
        np.testing.assert_array_equal(lensed[0, 0], primary)
        np.testing.assert_allclose(lensed[..., :3], lensed[..., :3].swapaxes(0, 1), rtol=1e-12)

        # lensed spectra of a run with all photons at one frequency
        for i, nu, tolerance in ((1, 353, 1e-4), (2, 545, 5e-4)):
            pars = self._params(lmax=lmax, test_frequency=nu)
            templates = camb.get_results(pars).get_rayleigh_cls(nu, lmax=lmax)[0, 0, 2:]
            pars.set_rayleigh(0)
            expected = camb.get_results(pars).get_lensed_scalar_cls(lmax)[2:]
            np.testing.assert_allclose(templates[:, :3], expected[:, :3], rtol=tolerance)
            scale = np.sqrt(expected[:, 0] * expected[:, 1])
            self.assertLess(np.max(np.abs(templates[:, 3] - expected[:, 3]) / scale), tolerance)
            # BB is all from lensing, and changes by much more than the tolerance
            self.assertGreater(np.max(np.abs(templates[:, 2] / primary[2:, 2] - 1)), 20 * tolerance)

        # the Rayleigh signal in the cross spectra between frequencies, against the python lensing code
        # (which does not extend the spectra above max_l, so compare at l where that does not matter for BB)
        clpp = data.get_lens_potential_cls(data.Params.max_l)[:, 0]
        unlensed_full = data.get_rayleigh_cls(frequencies, lensed=False)

        def python_lensed(cls):
            return correlations.lensed_cls(cls, clpp, lmax_lensed=1000, low_l_ee_taper=True)[2:]

        python_primary = python_lensed(unlensed_full[0, 0])
        scale = np.sqrt(primary[2:1001, 0] * primary[2:1001, 1])
        for i, j in ((1, 2), (2, 1)):
            signal = lensed[i, j, 2:1001] - primary[2:1001]
            error = signal - (python_lensed(unlensed_full[i, j]) - python_primary)
            for k, norm in enumerate((primary[2:1001, 0], primary[2:1001, 1], primary[2:1001, 2], scale)):
                self.assertLess(np.abs(error[:, k] / norm).max(), 0.05 * np.abs(signal[:, k] / norm).max())
            np.testing.assert_array_equal(unlensed[i, j, :, 2], 0)

        # recalculated with the other spectra
        data.power_spectra_from_transfer(self._params(lmax=lmax, As=2.5e-9).InitPower)
        ratio = data.get_rayleigh_cls(545, lmax=lmax)[0, 0, 100:, 1] / lensed[2, 2, 100:, 1]
        self.assertAlmostEqual(np.median(ratio), 2.5 / 2.1, delta=0.02)
        np.testing.assert_array_equal(data.get_rayleigh_cls(0, lmax=lmax)[0, 0], data.get_lensed_scalar_cls(lmax))

        unlensed_only = camb.get_results(self._params(lmax=500, lensing=False))
        with self.assertRaisesRegex(CAMBError, "lensing"):
            unlensed_only.get_rayleigh_cls([353])

    def test_tensors(self):
        kwargs = {"WantTensors": True, "r": 0.1, "lmax": 600, "max_l_tensor": 600, "AccuracyBoost": 2}
        frequencies = [0, 217, 353, 545]
        data = camb.get_results(self._params(**kwargs))
        cls = data.get_rayleigh_tensor_cls(frequencies)
        primary = data.get_tensor_cls()
        self.assertEqual(cls.shape, (4, 4) + primary.shape)
        np.testing.assert_array_equal(cls[0, 0], primary)
        np.testing.assert_allclose(cls[..., :3], cls[..., :3].swapaxes(0, 1), rtol=1e-12)
        difference = data.get_rayleigh_tensor_cls(frequencies, difference=True)
        ratio = np.linalg.norm(difference[0, 2, 2:, :3], axis=0) / np.linalg.norm(difference[0, 1, 2:, :3], axis=0)
        np.testing.assert_allclose(ratio, (353 / 217) ** 4, rtol=0.03)

        # all photons at one frequency
        pars = self._params(test_frequency=545, **kwargs)
        templates = camb.get_results(pars).get_rayleigh_tensor_cls(545)[0, 0, 2:]
        pars.set_rayleigh(0)
        expected = camb.get_results(pars).get_tensor_cls()[2:]
        np.testing.assert_allclose(templates[:, :3], expected[:, :3], rtol=1e-3)
        scale = np.sqrt(expected[:, 0] * expected[:, 1])
        self.assertLess(np.max(np.abs(templates[:, 3] - expected[:, 3]) / scale), 1e-3)
        self.assertGreater(np.max(np.abs(expected[:, 0] / primary[2:, 0] - 1)), 0.02)

        # the usual tensor outputs do not change
        without = camb.get_results(camb.set_params(**_pars, **kwargs))
        np.testing.assert_array_equal(without.get_tensor_cls(), primary)
        with self.assertRaisesRegex(CAMBError, "WantTensors"):
            camb.get_results(self._params(lmax=500)).get_rayleigh_tensor_cls([353])

    def test_ini(self):
        pars = self._params()
        pars.set_rayleigh(10, baryon_coupling=False, helium_ratio=0.2)
        with tempfile.TemporaryDirectory() as folder:
            ini = os.path.join(folder, "rayleigh.ini")
            camb.write_ini(pars, ini)
            read = camb.read_ini(ini).Rayleigh
            self.assertEqual((read.max_power, read.baryon_coupling, read.helium_ratio), (10, False, 0.2))
            pars.set_rayleigh(0)
            camb.write_ini(pars, ini)
            self.assertEqual(camb.read_ini(ini).Rayleigh.max_power, 0)
            pars.Rayleigh.test_frequency = 353
            with self.assertRaisesRegex(CAMBValueError, "test_frequency"):
                camb.write_ini(pars, ini)

    def test_errors(self):
        for kwargs in ({"omk": 0.01}, {"WantVectors": True, "mnu": 0}):
            with self.assertRaisesRegex(CAMBError, "Rayleigh"):
                camb.get_results(self._params(**kwargs))
        with self.assertRaises(CAMBValueError):
            camb.CAMBparams().set_rayleigh(5)
        pars = self._params()
        pars.Rayleigh.max_power = 14
        with self.assertRaisesRegex(CAMBError, "max_power"):
            camb.get_results(pars)
        pars = self._params()
        pars.Do21cm = True
        pars.SourceWindows = [sources.GaussianSourceWindow(redshift=20, source_type="21cm", sigma=1)]
        pars.SourceTerms.line_reionization = True
        with self.assertRaisesRegex(CAMBError, "line_reionization"):
            camb.get_results(pars)

        background = camb.get_background(camb.set_params(lmax=500, **_pars))
        background.Params.Rayleigh.max_power = 8
        with self.assertRaisesRegex(CAMBError, "max_power changed"):
            background.get_time_evolution(0.02, [300.0], ["delta_photon"])

        data = camb.get_results(self._params(lmax=500))
        for frequency in (-1, 1700):
            with self.assertRaises(CAMBValueError):
                data.get_rayleigh_cls([frequency], lensed=False)
        with self.assertLogs("camb.results", "WARNING"):
            data.get_rayleigh_cls([857], lensed=False)
        with self.assertRaisesRegex(CAMBError, "not been calculated"):
            camb.get_results(camb.set_params(lmax=500, **_pars)).get_rayleigh_cls([353], lensed=False)


if __name__ == "__main__":
    unittest.main()
