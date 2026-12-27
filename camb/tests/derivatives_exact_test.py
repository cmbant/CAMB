import unittest

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import spherical_jn

import camb
import camb.derivatives
from camb import CAMBValueError

params = {"H0": 67.5, "ombh2": 0.022, "omch2": 0.12, "tau": 0.055, "As": 2e-9, "ns": 0.965, "lmax": 400}
linear_lensing = params | {"lens_potential_accuracy": 0}


def substitute_evolution(source_scale=0.0, transfer_scale=0.0, dtau0=0.0, saved=None):
    # Stand-in for the evolution of the perturbation derivatives: dS = source_scale*S, dT = transfer_scale*T
    def evolve(base, plus, minus, steps):
        sources, k, tau = camb.derivatives._time_sources(base)
        if base.Params.WantTransfer or base.Params.NonLinear in ("NonLinear_lens", "NonLinear_both"):
            want_transfer = base.Params.WantTransfer
            base.Params.WantTransfer = True  # they are also calculated for non-linear lensing
            transfers = np.array(base.get_matter_transfer_data().transfer_data, dtype=np.float64)
            base.Params.WantTransfer = want_transfer
            transfers[0] = 0  # k/h
        else:
            transfers = np.zeros((1, 1, 1))
        if saved is not None:
            saved.update(sources=sources, k=k, tau=tau)
        return (
            np.stack([source_scale * sources] * len(steps), -1),
            np.stack([transfer_scale * transfers] * len(steps), -1),
            np.full(len(steps), dtau0),
            np.zeros(len(steps)),
        )

    return evolve


class ExactDerivativesTest(unittest.TestCase):
    def setUp(self):
        self.evolution = camb.derivatives._evolution

    def tearDown(self):
        camb.derivatives._evolution = self.evolution

    def test_source_and_transfer_response_is_linear(self):
        camb.derivatives._evolution = substitute_evolution(source_scale=1, transfer_scale=50)
        # the interpolation in L uses a template shifted to the peaks of each neighbouring model, which the substitute
        # derivatives do not move, so turn it off
        args = linear_lensing | {"WantTransfer": True, "kmax": 0.5, "use_cl_spline_template": False}
        derivs = camb.get_derivatives("ombh2", method="exact", **args)
        self.assertEqual(derivs.methods, {"ombh2": "exact"})
        spectra = ["unlensed_scalar", "lens_potential"]
        base = derivs.results.get_cmb_power_spectra(spectra=spectra, raw_cl=True)
        dcls = derivs.get_cmb_power_spectra(spectra=spectra, raw_cl=True)["ombh2"]
        # (the transfer functions are single precision, so use a larger derivative for them than 2)
        # lensing potential uses both line of sight integration (L < 100) and Limber transfer functions
        for spectrum in spectra:
            scale = np.sqrt(np.abs(base[spectrum][2:, :1] * base[spectrum][2:, :]))
            np.testing.assert_allclose(dcls[spectrum][2:], 2 * base[spectrum][2:], atol=1e-8 * scale.max())
        np.testing.assert_allclose(dcls["lens_potential"][2:, 0], 2 * base["lens_potential"][2:, 0], rtol=1e-7)

        def matter_power(results):
            return results.get_linear_matter_power_spectrum()[2]

        np.testing.assert_allclose(derivs.diff(matter_power, "ombh2"), 100 * matter_power(derivs.results), rtol=1e-5)
        np.testing.assert_allclose(
            derivs.diff(lambda r: r.get_sigma8(), "ombh2"), 50 * derivs.results.get_sigma8(), rtol=1e-5
        )

    def test_fixed_chi(self):
        # With unchanged sources at fixed time, but tau0 changing, the derivative of the transfer functions
        # is d tau0 times the integral of S k j_l'(k chi)
        saved = {}
        camb.derivatives._evolution = substitute_evolution(dtau0=1, saved=saved)
        derivs = camb.get_derivatives("ombh2", method="exact", **linear_lensing)
        (plus_weight, plus), (minus_weight, minus) = derivs._neighbours["ombh2"]
        base = derivs.results.get_cmb_transfer_data()
        response = (
            plus_weight * plus.get_cmb_transfer_data().delta_p_l_k
            + minus_weight * minus.get_cmb_transfer_data().delta_p_l_k
        )
        tau0, tau_maxvis = derivs.results.tau0, derivs.results.tau_maxvis
        sources, k, tau = saved["sources"], saved["k"], saved["tau"]

        def integral(source, ell, q):
            power = (0, 2, 1)[source]  # the sources have factors 1/chi**power
            times = tau[:-1] if source != 2 else tau[:-1][tau[:-1] > tau_maxvis]
            values = CubicSpline(k, sources[:, source, : len(tau)], bc_type="natural")(q)[np.searchsorted(tau, times)]
            values = values * (tau0 - times) ** power
            if source == 2:
                times, values = np.r_[tau_maxvis, times], np.r_[0, values]
            # the last two time steps are not used by the line of sight integration
            end = (tau[-3] + tau[-2]) / 2
            t = np.linspace(times[0], end, 100000)
            fine = CubicSpline(times, values, bc_type="natural")(t) / (tau0 - t) ** power
            x = q * (tau0 - t)
            integrand = fine * spherical_jn(ell, x, derivative=True) * q
            return np.trapezoid(integrand, t) + fine[-1] * spherical_jn(ell, x[-1])

        for ell in (4, 10, 30, 100):
            index = int(np.argmin(np.abs(base.L - ell)))
            multipole = int(base.L[index])
            for source in range(3):
                for target in (multipole, 2 * multipole + 20, 4 * multipole + 40):
                    iq = int(np.argmin(np.abs(base.q - target / 14000)))
                    scale = np.abs(response[source, index]).max()
                    self.assertAlmostEqual(
                        response[source, index, iq],
                        integral(source, multipole, base.q[iq]),
                        delta=0.005 * scale,
                        msg=f"source {source}, L={multipole}, q={base.q[iq]}",
                    )

    def test_source_derivatives_smooth_around_helium_reionization(self):
        # Second helium reionization switches on with a small step at redshift 5.5, which if not removed from the
        # neighbouring models gives a spike in the source derivatives for small parameter steps
        evolve, saved = self.evolution, {}

        def record(base, plus, minus, steps):
            result = evolve(base, plus, minus, steps)
            _, k, tau = camb.derivatives._time_sources(base)
            saved.update(dS=result[0], k=k, tau=tau, z=[base.redshift_at_conformal_time(t) for t in tau])
            return result

        camb.derivatives._evolution = record
        camb.get_derivatives("omch2", method="exact", steps={"omch2": 4e-4}, **linear_lensing)
        z = np.array(saved["z"])
        times = np.flatnonzero((z > 4.8) & (z < 6.5))
        source = saved["dS"][np.argmin(np.abs(saved["k"] - 5e-4)), 0, : len(z), 0]
        second_difference = source[times] - (source[times - 1] + source[times + 1]) / 2
        self.assertLess(np.abs(second_difference).max(), 0.2 * np.abs(source[times]).max())

    def _check_against_differences(self, names, args, tolerance, low_l_tolerance=0.02):
        args = args | {"lmax": 1200, "mnu": 0.06}
        exact = camb.get_derivatives(names, method="exact", **args)
        difference = camb.get_derivatives(names, **args)
        self.assertEqual(exact.methods, dict.fromkeys(names, "exact"))

        def log_cls(results):
            cls = results.get_cmb_power_spectra(spectra=["unlensed_scalar", "total", "lens_potential"], raw_cl=True)
            spectra = [cls[name][2:1001, i] for name in ("unlensed_scalar", "total") for i in (0, 1)]
            return np.log(np.stack(spectra + [cls["lens_potential"][2:1001, 0]]))

        for name in names:
            derivative, reference = exact.diff(log_cls, name), difference.diff(log_cls, name)
            for start, stop, tol in ((28, None, tolerance), (0, 28, low_l_tolerance)):
                error = np.linalg.norm((derivative - reference)[:, start:stop], axis=1)
                error /= np.linalg.norm(reference[:, start:stop], axis=1)
                # very small derivatives (of the lensing potential with respect to ombh2) are less accurate
                self.assertLess(error.max(), tol, f"{name}, L from {start + 2}: {error}")

    def test_accuracy_fixed_H0(self):
        # The acoustic peaks move with these parameters, so errors are large if derivatives of the transfer functions
        # are not taken at fixed angle
        self._check_against_differences(["omch2", "H0"], params, 0.005, 0.01)

    def test_accuracy_fixed_theta(self):
        fixed_theta = {key: value for key, value in params.items() if key != "H0"} | {"thetastar": 0.010411}
        self._check_against_differences(["omch2", "ombh2"], fixed_theta, 0.006)

    def test_unsupported_evolution_falls_back(self):
        # w cannot be varied with the equations of a cosmological constant
        derivs = camb.get_derivatives(["w", "omch2"], method="auto", **linear_lensing)
        self.assertEqual(derivs.methods, {"w": "difference", "omch2": "exact"})
        self.assertEqual(derivs.steps["w"], 0.02)  # the finite difference step, not the smaller exact one
        with self.assertRaisesRegex(CAMBValueError, "cosmological constant"):
            camb.get_derivatives("w", method="exact", **linear_lensing)

    def test_primordial_and_nonlinear_parameters(self):
        # No evolution is needed, including for the derivative of non-linear lensing
        names = ["As", "ns"]
        spectra = ["total", "lens_potential"]
        args = params | {"lens_potential_accuracy": 1}
        for extra in ({}, {"WantTransfer": True, "kmax": 1.0, "redshifts": [0.5, 0], "silent": True}):
            derivs = camb.get_derivatives(names, method="exact", **args | extra)
            difference = camb.get_derivatives(names, **args | extra)
            self.assertEqual(derivs.methods, dict.fromkeys(names, "exact"))
            self.assertEqual(difference.methods, dict.fromkeys(names, "difference"))
            for name in names:
                exact_cls = derivs.get_cmb_power_spectra(spectra=spectra)[name]
                full_cls = difference.get_cmb_power_spectra(spectra=spectra)[name]
                for spectrum, value in exact_cls.items():
                    for i in (0, 1):
                        scale = np.abs(full_cls[spectrum][2:, i]).max()
                        np.testing.assert_allclose(value[2:, i], full_cls[spectrum][2:, i], atol=2e-3 * scale)
                if extra:
                    exact_power = derivs.get_matter_power_spectrum()[2][name]
                    np.testing.assert_allclose(exact_power, difference.get_matter_power_spectrum()[2][name])

    def test_method_selection(self):
        derivs = camb.get_derivatives(["ns", "ombh2"], method="auto", **linear_lensing)
        self.assertEqual(derivs.methods, {"ns": "exact", "ombh2": "exact"})
        steps = camb.get_derivatives(["ombh2", "tau"], method="exact", **linear_lensing).steps
        self.assertAlmostEqual(steps["ombh2"], 0.00022)
        self.assertAlmostEqual(steps["tau"], 0.005 / 3)
        derivs = camb.get_derivatives("tau", method="exact", steps={"tau": 0.004}, **linear_lensing)
        self.assertEqual(derivs.steps["tau"], 0.004)
        for names, extra in (
            (["ns"], {"omk": 0.01}),
            (["r"], {"r": 0.05}),
            (["mnu"], {"mnu": 0}),
        ):
            with self.assertRaisesRegex(CAMBValueError, "Method exact is not supported"):
                camb.get_derivatives(names, method="exact", **linear_lensing | extra)
        with self.assertRaisesRegex(CAMBValueError, "method must be"):
            camb.get_derivatives("ns", method="other", **linear_lensing)


if __name__ == "__main__":
    unittest.main()
