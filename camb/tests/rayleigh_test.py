"""Tests of Rayleigh scattering of the CMB (arXiv:1307.8148)."""

import copy
import os
import pickle
import tempfile
import unittest
from contextlib import contextmanager
from fractions import Fraction
from math import factorial

import numpy as np
from scipy.integrate import cumulative_trapezoid, trapezoid
from scipy.interpolate import CubicSpline

import camb
from camb import constants, correlations, sources, symbolic
from camb.baseconfig import CAMBError, CAMBValueError
from camb.tests import batched_evolution_test

_pars = {"H0": 67.4, "ombh2": 0.0224, "omch2": 0.12, "mnu": 0.06, "tau": 0.055, "As": 2.1e-9, "ns": 0.965}
_nu_eff = 3.1017e6  # GHz
_nodes = {2: [400, 800], 3: [300, 650, 800], 4: [300, 600, 800, 1000]}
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


def hydrogen_cross_section(nu):
    """
    Cross-section relative to Thomson from the exact series, adding the higher terms (which are dominated by
    the Lyman-alpha resonance) as a geometric series. Accurate for the frequencies tested here.
    """
    coefficients = [float(c) for c in cross_section_coefficients()]
    y = (np.asarray(nu) / _nu_eff) ** 2
    ratio = coefficients[-1] / coefficients[-2] * y
    terms = [c * y ** (n + 2) for n, c in enumerate(coefficients)]
    return sum(terms) + terms[-1] * ratio / (1 - ratio)


def rayleigh_rates(data, taus, num_nodes):
    """
    Opacity at each node frequency, calculated from the ionization history
    """
    z = data.redshift_at_conformal_time(taus)
    a = 1 / (1 + z)
    xe = data.get_background_time_evolution(taus, vars=["x_e"])["x_e"]
    neutral_hydrogen = 1 - np.minimum(xe, 1)
    neutral_helium = 1 - np.clip((xe - 1) / data.fHe, 0, 1)
    base = data.akthom / a**2 * (neutral_hydrogen + _helium_ratio * data.fHe * neutral_helium)
    base[z < 30] = 0  # neglected after reionization starts
    return np.array([hydrogen_cross_section(nu / a) * base for nu in _nodes[num_nodes]]).T


class RayleighTest(unittest.TestCase):
    def setUp(self):
        self.batched = camb.config.batched_k_evolution

    def tearDown(self):
        camb.config.batched_k_evolution = self.batched

    @staticmethod
    def _params(num_nodes=3, lmax=1000, coupling=True, lensing=True, **kwargs):
        pars = camb.set_params(lmax=lmax, DoLensing=lensing, **(_pars | kwargs))
        pars.set_rayleigh(num_nodes, baryon_coupling=coupling)
        return pars

    @contextmanager
    def _single_frequency(self, nu):
        """
        Calculate results as if all photons had frequency nu: only for the baryons and metric with Rayleigh scattering
        on, or with num_nodes=0 by adding the Rayleigh opacity at nu to the Thomson opacity
        """
        camb.config._rayleigh_test_frequency = nu
        try:
            yield
        finally:
            camb.config._rayleigh_test_frequency = 0

    def test_thermodynamics(self):
        coefficients = cross_section_coefficients()
        self.assertEqual(coefficients[:2], [1, Fraction(638, 243)])
        self.assertEqual(coefficients[2], Fraction(1299667, 236196))

        data = camb.get_background(self._params(num_nodes=4))
        taus = data.conformal_time(np.array([1300.0, 1100, 900, 600, 300, 100]))
        kappa, dkappa, depth, weights = data._rayleigh_thermo(taus)
        np.testing.assert_allclose(kappa, rayleigh_rates(data, taus, 4), rtol=3e-3)

        grid = np.geomspace(taus[0], data.conformal_time(30), 4000)
        rates = rayleigh_rates(data, grid, 4)
        integrals = cumulative_trapezoid(rates[::-1], -grid[::-1], axis=0, initial=0)[::-1]
        np.testing.assert_allclose(depth, CubicSpline(grid, integrals)(taus), rtol=3e-3)
        expected = CubicSpline(grid, rates)(taus, 1)
        np.testing.assert_allclose(dkappa, expected, rtol=3e-3, atol=3e-3 * np.abs(expected[:, -1]).max())

        # averages over the CMB spectrum of the cross-section at different redshifts, and (to lower accuracy) of its
        # square, which is what matters for photons that have scattered twice
        x = np.arange(0.1, 35, 0.1)
        spectrum = x**4 * np.exp(-x) / (1 - np.exp(-x)) ** 2
        nu = x * constants.k_B * data.Params.TCMB / constants.h_p / 1e9
        use = nu < 1500
        for num_nodes, tolerance, square_tolerance in ((2, 1e-3, 0.05), (3, 3e-4, 0.1), (4, 1e-4, 0.02)):
            weights = camb.get_background(self._params(num_nodes))._rayleigh_thermo(taus[:1])[-1]
            for z in (900, 1050, 1200):
                for power, accuracy in ((1, tolerance), (2, square_tolerance)):
                    sigma = hydrogen_cross_section(nu[use] * (1 + z)) ** power
                    average = np.sum(sigma * spectrum[use]) / np.sum(spectrum)
                    nodes = np.dot(weights, hydrogen_cross_section(np.array(_nodes[num_nodes]) * (1 + z)) ** power)
                    self.assertAlmostEqual(nodes / average, 1, delta=accuracy, msg=f"{num_nodes}, {z}, {power}")

    def test_drag_epoch(self):
        coupled, uncoupled = (camb.get_background(self._params(coupling=c)) for c in (True, False))
        z_drag = uncoupled.get_derived_params()["zdrag"]
        thomson = camb.get_background(camb.set_params(lmax=1000, **_pars))
        self.assertEqual(z_drag, thomson.get_derived_params()["zdrag"])
        # first order change, from the Rayleigh part of the drag optical depth averaged over the photons
        z = np.linspace(30, z_drag, 3000)
        taus = coupled.conformal_time(z)
        weights = coupled._rayleigh_thermo(taus[-1:])[-1]
        momentum_ratio = 3 * coupled.get_Omega("baryon") / (4 * coupled.get_Omega("photon")) / (1 + z)
        dtau_dz = constants.c / 1000 / coupled.hubble_parameter(z)
        rayleigh = trapezoid(rayleigh_rates(coupled, taus, 3) @ weights / momentum_ratio * dtau_dz, z)
        thomson_rate = coupled.get_background_time_evolution(taus[-1:], vars=["opacity"])["opacity"][0]
        shift = -rayleigh / (thomson_rate / momentum_ratio[-1] * dtau_dz[-1])
        self.assertLess(shift, -0.1)
        self.assertAlmostEqual((coupled.get_derived_params()["zdrag"] - z_drag) / shift, 1, delta=0.03)

    def test_hierarchy(self):
        # Transfer functions of the change at each node frequency, against an independent python integration of the
        # change of the photon hierarchies, driven by the primary perturbations (which only enter before reionization)
        n = 3
        data = camb.get_results(self._params(num_nodes=n, lensing=False))
        transfer = data.get_cmb_transfer_data()
        changes = data._rayleigh_transfers()
        tau0 = data.conformal_time(0)
        eta = np.geomspace(150, tau0, 5000)
        opacity = CubicSpline(
            eta, np.log(data.get_background_time_evolution(eta, vars=["opacity"])["opacity"])
        )  # Thomson
        kappa = CubicSpline(eta, rayleigh_rates(data, eta, n))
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
                    (temperature[i, ls] / 4, changes[iq, use, 2 * i - 2], 0.01),
                    (polarization[i, ls] / (4 * ls * (ls - 1.0)), changes[iq, use, 2 * i - 1], 0.04),
                ):
                    error = np.linalg.norm(actual - expected) / np.linalg.norm(expected)
                    self.assertLess(error, tolerance, f"k={k}, node {i}")

    @staticmethod
    def _hierarchy(k, tau0, n, opacity, kappa, primary, initial):
        # Photon multipoles today of the primary (index 0) and the change at each node, using a simple RK4 integration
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
                df[i] -= rates[i - 1] * (c_f[0] + c_f[i])
                de[i] -= rates[i - 1] * (c_e[0] + c_e[i])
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
        # If all photons had the same frequency (which only changes the average for the baryons and metric), the
        # spectra must be the same as adding the Rayleigh opacity at that frequency to the Thomson opacity
        # (with dense l sampling, as interpolating changes in the spectra has different errors to interpolating the total)
        lmax = 2000
        thomson = camb.get_results(camb.set_params(lmax=lmax, DoLensing=False, **_pars))
        low = thomson.get_unlensed_scalar_cls(lmax)[2:]
        # (including frequencies away from the nodes)
        for num_nodes, nu, tolerance in (
            (2, 217, 5e-5),
            (3, 353, 5e-5),
            (3, 545, 2.5e-4),
            (3, 750, 2e-4),
            (4, 900, 5e-4),
        ):
            with self._single_frequency(nu):
                reference = camb.get_results(self._params(0, lmax, lensing=False, lSampleBoost=3))
                data = camb.get_results(self._params(num_nodes, lmax, lensing=False, lSampleBoost=3))
            expected = reference.get_unlensed_scalar_cls(lmax)[2:]
            actual = data.get_rayleigh_cls(nu, lensed=False, lmax=lmax)[0, 0, 2:]
            np.testing.assert_allclose(actual[:, 0], expected[:, 0], rtol=tolerance)
            np.testing.assert_allclose(actual[:, 1], expected[:, 1], rtol=tolerance)
            scale = np.sqrt(expected[:, 0] * expected[:, 1])
            self.assertLess(np.max(np.abs(actual[:, 3] - expected[:, 3]) / scale), tolerance)
            # the effect being tested is much larger than the tolerance
            self.assertGreater(np.max(np.abs(expected[:, 0] / low[:, 0] - 1)), 4 * tolerance)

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

        raw = data.get_rayleigh_cls(353, lensed=False, raw_cl=True, lmax=100)
        self.assertEqual(raw.shape, (1, 1, 101, 4))
        ell = np.arange(2, 101)
        np.testing.assert_allclose(
            raw[0, 0, 2:, 0] * ell * (ell + 1) / (2 * np.pi), data.get_rayleigh_cls(353, lensed=False)[0, 0, 2:101, 0]
        )

        for frequency in (np.array(353.0), [np.array(353.0)]):
            np.testing.assert_array_equal(
                data.get_rayleigh_cls(frequency, lensed=False), data.get_rayleigh_cls([353], lensed=False)
            )

        # bandpass
        narrow = (np.array([352.99, 353.01]), np.ones(2))
        np.testing.assert_allclose(
            data.get_rayleigh_cls([narrow], lensed=False), data.get_rayleigh_cls([353], lensed=False), rtol=1e-6
        )
        nu = np.linspace(300, 400, 201)
        band = data._rayleigh_weights([(nu, np.ones_like(nu))], 3)[0]
        average = trapezoid(data._rayleigh_weights(nu, 3), nu, axis=0) / 100
        np.testing.assert_allclose(band, average, rtol=1e-10)
        # weights are 1 for a node itself
        np.testing.assert_allclose(data._rayleigh_weights([0] + _nodes[3], 3)[:, 1:], np.eye(4)[:, 1:], atol=1e-12)

    def test_existing_outputs(self):
        lmax = 1000
        window = sources.GaussianSourceWindow(redshift=1, source_type="counts", sigma=0.1)

        def params(num_nodes, coupling=True):
            pars = self._params(num_nodes, lmax, coupling=coupling)
            pars.SourceWindows = [window]
            pars.set_custom_scalar_sources([symbolic.Delta_c], source_names=["cdm"])
            return pars

        results = [camb.get_results(params(*args)) for args in ((0,), (3, False), (3, True))]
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
        plain = camb.get_results(self._params(3, lmax))
        frequency = [353]
        np.testing.assert_allclose(
            results[2].get_rayleigh_cls(frequency, lensed=False)[0, 0, 2:, :2],
            plain.get_rayleigh_cls(frequency, lensed=False)[0, 0, 2:, :2],
            rtol=1e-3,
        )

        # change of initial power using the stored transfer functions
        pars = self._params(3, lmax, As=2.5e-9, ns=0.95)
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
            self.assertEqual(other.Rayleigh.num_nodes, 3)
            self.assertTrue(other.Rayleigh.baryon_coupling)
        self.assertEqual(camb.set_params(**_pars, **{"Rayleigh.num_nodes": 2}).Rayleigh.num_nodes, 2)

    def test_batched(self):
        pars = self._params(num_nodes=4, lmax=2000)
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
        for i, nu, tolerance in ((1, 353, 2e-4), (2, 545, 1e-3)):
            with self._single_frequency(nu):
                actual = camb.get_results(self._params(lmax=lmax)).get_rayleigh_cls(nu, lmax=lmax)[0, 0, 2:]
                expected = camb.get_results(self._params(0, lmax)).get_lensed_scalar_cls(lmax)[2:]
            np.testing.assert_allclose(actual[:, :3], expected[:, :3], rtol=tolerance)
            scale = np.sqrt(expected[:, 0] * expected[:, 1])
            self.assertLess(np.max(np.abs(actual[:, 3] - expected[:, 3]) / scale), tolerance)
            # BB is all from lensing, and changes by much more than the tolerance
            self.assertGreater(np.max(np.abs(actual[:, 2] / primary[2:, 2] - 1)), 20 * tolerance)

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

        low = camb.get_results(self._params(lmax=20)).get_rayleigh_cls(frequencies)
        self.assertTrue(np.all(np.isfinite(low)))

        # normalized with the other spectra
        pars = self._params(lmax=500, lensing=False)
        plain = camb.get_results(pars)
        pars.OutputNormalization = 200
        np.testing.assert_allclose(
            camb.get_results(pars).get_rayleigh_cls([0, 353], lensed=False),
            plain.get_rayleigh_cls([0, 353], lensed=False) / plain.get_unlensed_scalar_cls()[200, 0],
            rtol=1e-10,
        )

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
        with self._single_frequency(545):
            actual = camb.get_results(self._params(**kwargs)).get_rayleigh_tensor_cls(545)[0, 0, 2:]
            expected = camb.get_results(self._params(0, **kwargs)).get_tensor_cls()[2:]
        for i, tolerance in ((0, 2.5e-4), (1, 1e-3), (2, 1.5e-5)):
            np.testing.assert_allclose(actual[:, i], expected[:, i], rtol=tolerance)
        scale = np.sqrt(expected[:, 0] * expected[:, 1])
        self.assertLess(np.max(np.abs(actual[:, 3] - expected[:, 3]) / scale), 5e-4)
        self.assertGreater(np.max(np.abs(expected[:, 0] / primary[2:, 0] - 1)), 0.02)

        # the usual tensor outputs only change by the small effect on the metric
        without = camb.get_results(camb.set_params(**_pars, **kwargs)).get_tensor_cls()
        np.testing.assert_allclose(without[2:, :3], primary[2:, :3], rtol=2e-4)
        uncoupled = camb.get_results(self._params(coupling=False, **kwargs)).get_tensor_cls()
        np.testing.assert_allclose(uncoupled[2:, :3], without[2:, :3], rtol=2e-5)
        with self.assertRaisesRegex(CAMBError, "WantTensors"):
            camb.get_results(self._params(lmax=500)).get_rayleigh_tensor_cls([353])

    def test_ini(self):
        pars = self._params()
        pars.set_rayleigh(4, baryon_coupling=False, helium_ratio=0.2)
        with tempfile.TemporaryDirectory() as folder:
            ini = os.path.join(folder, "rayleigh.ini")
            camb.write_ini(pars, ini)
            read = camb.read_ini(ini).Rayleigh
            self.assertEqual((read.num_nodes, read.baryon_coupling, read.helium_ratio), (4, False, 0.2))
            pars.set_rayleigh(0)
            camb.write_ini(pars, ini)
            self.assertEqual(camb.read_ini(ini).Rayleigh.num_nodes, 0)

    def test_errors(self):
        for kwargs, message in (({"omk": 0.01}, "same thetastar"), ({"WantVectors": True, "mnu": 0}, "vector modes")):
            with self.assertRaisesRegex(CAMBError, message):
                camb.get_results(self._params(**kwargs))
        with self.assertRaises(CAMBValueError):
            camb.CAMBparams().set_rayleigh(5)
        with self.assertRaises(CAMBValueError):
            camb.CAMBparams().set_rayleigh(helium_ratio=-1)
        with self._single_frequency(-5), self.assertRaisesRegex(CAMBError, "test_frequency"):
            camb.get_results(self._params())
        pars = self._params()
        pars.Rayleigh.num_nodes = 7
        with self.assertRaisesRegex(CAMBError, "num_nodes"):
            camb.get_results(pars)
        pars = self._params()
        pars.Do21cm = True
        pars.SourceWindows = [sources.GaussianSourceWindow(redshift=20, source_type="21cm", sigma=1)]
        pars.SourceTerms.line_reionization = True
        with self.assertRaisesRegex(CAMBError, "line_reionization"):
            camb.get_results(pars)

        background = camb.get_background(camb.set_params(lmax=500, **_pars))
        background.Params.Rayleigh.num_nodes = 3
        with self.assertRaisesRegex(CAMBError, "num_nodes changed"):
            background.get_time_evolution(0.02, [300.0], ["delta_photon"])

        data = camb.get_results(self._params(lmax=500))
        for frequency in (-1, 1300):
            with self.assertRaises(CAMBValueError):
                data.get_rayleigh_cls([frequency], lensed=False)
        with self.assertRaisesRegex(CAMBValueError, "bandpass"):
            data.get_rayleigh_cls((np.linspace(300, 400, 11), np.ones(11)), lensed=False)
        # results do not depend on later parameter changes
        for lensed in (False, True):
            before = data.get_rayleigh_cls([353], lensed=lensed, lmax=400)
            data.Params.max_l, max_l = 3000, data.Params.max_l
            np.testing.assert_array_equal(data.get_rayleigh_cls([353], lensed=lensed, lmax=400), before)
            data.Params.max_l = max_l
        with self.assertLogs("camb.results", "WARNING"):
            data.get_rayleigh_cls([950], lensed=False)
        with self.assertRaisesRegex(CAMBError, "not been calculated"):
            camb.get_results(camb.set_params(lmax=500, **_pars)).get_rayleigh_cls([353], lensed=False)


if __name__ == "__main__":
    unittest.main()
