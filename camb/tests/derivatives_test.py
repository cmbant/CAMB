import contextlib
import io
import unittest
from unittest import mock

import numpy as np

import camb
import camb.derivatives
from camb import CAMBUnknownArgumentError, CAMBValueError

params = {
    "H0": 67.5,
    "ombh2": 0.022,
    "omch2": 0.12,
    "tau": 0.055,
    "As": 2e-9,
    "ns": 0.965,
    "lmax": 400,
    "lens_potential_accuracy": 1,
}


class DerivativesTest(unittest.TestCase):
    def test_primordial_parameters(self):
        args = params | {
            "WantTransfer": True,
            "kmax": 1.0,
            "halofit_version": "mead2020_feedback",
            "HMCode_logT_AGN": 7.8,
        }
        names = ["As", "ns", "HMCode_logT_AGN"]
        derivs = camb.get_derivatives(names, **args)

        cls = derivs.results.get_cmb_power_spectra(spectra=["unlensed_scalar"])["unlensed_scalar"]
        dcls = derivs.get_cmb_power_spectra(spectra=["unlensed_scalar"])["As"]["unlensed_scalar"]
        np.testing.assert_allclose(dcls[2:, :2], cls[2:, :2] / args["As"], rtol=1e-7)

        k = np.array([0.001, 0.01, 0.1, 0.5])
        pk = derivs.results.get_matter_power_interpolator(nonlinear=False, hubble_units=False, k_hunit=False).P(0, k)
        dpk = derivs.get_matter_power(0, k, nonlinear=False, hubble_units=False, k_hunit=False)["ns"]
        np.testing.assert_allclose(dpk, pk * np.log(k / 0.05), rtol=1e-3, atol=1e-4 * pk.max())

        # re-using the transfer functions gives the same results as full calculations
        def outputs(results):
            cl = results.get_cmb_power_spectra(spectra=["total", "lens_potential"])
            _, _, matter_power = results.get_matter_power_spectrum(maxkh=0.8, npoints=20, have_power_spectra=True)
            return cl | {"pk": matter_power}

        base = outputs(camb.get_results(camb.set_params(**args)))
        for key, value in outputs(derivs.results).items():
            np.testing.assert_allclose(value, base[key], rtol=1e-8)
        for name in names:
            step = derivs.steps[name]
            plus, minus = (
                outputs(camb.get_results(camb.set_params(**args | {name: args[name] + sign * step})))
                for sign in (1, -1)
            )
            for key, value in derivs.diff(outputs, name).items():
                full = (plus[key] - minus[key]) / (2 * step)
                np.testing.assert_allclose(value, full, rtol=1e-6, atol=1e-8 * np.abs(base[key]).max() / step)
        kh, z, dpk_h = derivs.get_matter_power_spectrum(maxkh=0.8, npoints=20)
        self.assertEqual(dpk_h["As"].shape, (len(z), len(kh)))

    def test_fixed_theta(self):
        args = {key: value for key, value in params.items() if key != "H0"} | {"thetastar": 0.01041}
        derivs = camb.get_derivatives(["ombh2", "thetastar"], **args)
        derived = derivs.get_derived_params()
        self.assertAlmostEqual(derivs.results.get_derived_params()["thetastar"], 1.041, 6)
        self.assertAlmostEqual(derived["ombh2"]["thetastar"], 0, delta=1e-4)
        self.assertAlmostEqual(derived["thetastar"]["thetastar"], 100, delta=1e-3)

        # derivatives at fixed theta from those at fixed H0
        H0 = derivs.results.Params.H0
        steps = {"H0": 0.005 * H0, "ombh2": derivs.steps["ombh2"]}
        fixed_H0 = camb.get_derivatives(["H0", "ombh2"], steps=steps, **params | {"H0": H0})
        derived_H0 = fixed_H0.get_derived_params()
        dH0 = -derived_H0["ombh2"]["thetastar"] / derived_H0["H0"]["thetastar"]
        for name in ("rdrag", "DAstar", "age"):
            combined = derived_H0["ombh2"][name] + dH0 * derived_H0["H0"][name]
            self.assertAlmostEqual(derived["ombh2"][name] / combined, 1, delta=1e-3)

        def get_cls(results):
            return results.get_cmb_power_spectra(spectra=["total"], CMB_unit="muK")["total"][2:, 0]

        combined = fixed_H0.diff(get_cls, "ombh2") + dH0 * fixed_H0.diff(get_cls, "H0")
        direct = derivs.diff(get_cls, "ombh2")
        np.testing.assert_allclose(direct, combined, atol=0.01 * np.abs(direct).max())

    def test_H0_at_fixed_theta(self):
        def get_cls(results):
            return results.get_cmb_power_spectra(spectra=["total"], CMB_unit="muK")["total"][2:, 0]

        derivs = camb.get_derivatives(["H0", "w"], w=-1, **params)
        self.assertEqual(derivs.results.Params.H0, params["H0"])
        fixed_theta = {key: value for key, value in params.items() if key != "H0"}
        theta = derivs.results.get_derived_params()["thetastar"] / 100
        at_theta = camb.get_derivatives(["thetastar", "w"], thetastar=theta, w=-1, **fixed_theta)
        # the difference at fixed theta is recovered from the derivatives at fixed H0, so the large parts that cancel
        # along the degeneracy are consistent
        dH0 = at_theta.diff(lambda results: results.Params.H0, "w")
        direct = at_theta.diff(get_cls, "w")
        combined = derivs.diff(get_cls, "w") + dH0 * derivs.diff(get_cls, "H0")
        np.testing.assert_allclose(combined, direct, atol=2e-3 * np.abs(direct).max())

        # plain differences if H0 cannot be solved for
        plain = camb.get_derivatives(["H0"], w=-1, **params).diff(get_cls, "H0")
        with mock.patch.object(camb.derivatives, "_solve_H0", side_effect=camb.CAMBError("no solution")):
            fallback = camb.get_derivatives(["H0", "w"], w=-1, **params)
        np.testing.assert_array_equal(fallback.diff(get_cls, "H0"), plain)
        self.assertGreater(np.abs(fallback.diff(get_cls, "w") - derivs.diff(get_cls, "w")).max(), 0)

    def test_boundaries_and_template(self):
        pars = camb.CAMBparams()
        pars.set_accuracy(AccuracyBoost=1.1)
        args = params | {"r": 0, "mnu": 0}
        derivs = camb.get_derivatives(["r", "mnu"], params=pars, **args)
        self.assertEqual(pars.ombh2, 0)
        self.assertFalse(pars.WantTensors)
        self.assertEqual(derivs.results.Params.Accuracy.AccuracyBoost, 1.1)
        for name in derivs.names:
            for _, results in derivs._neighbours[name]:
                self.assertGreaterEqual(results.Params.InitPower.r, 0)
                self.assertGreaterEqual(results.Params.omnuh2, 0)

        with_tensors = camb.set_params(pars.copy(), **args | {"r": 0.01})
        tensors = camb.get_results(with_tensors).get_tensor_cls(300)
        dcls = derivs.get_cmb_power_spectra(lmax=300, spectra=["total", "tensor"])["r"]
        np.testing.assert_allclose(dcls["tensor"][2:, 2], tensors[2:, 2] / 0.01, rtol=0.01)
        low_l = slice(2, 50)
        np.testing.assert_allclose(dcls["total"][low_l, 2], dcls["tensor"][low_l, 2], rtol=1e-3)

    def test_covariance(self):
        def inputs(results):
            pars = results.Params
            dark_energy, power = pars.DarkEnergy, pars.InitPower
            return {"H0": pars.H0, "ombh2": pars.ombh2, "w": dark_energy.w, "As": power.As, "ns": power.ns}

        def get_cls(results):
            return results.get_cmb_power_spectra(spectra=["total"])["total"][2:, 0]

        args = params | {"w": -0.95, "mnu": 0}
        names = ["mnu", *inputs(camb.CAMBdata())]
        sigmas = np.array([0.1, 10, 2e-4, 0.3, 3e-11, 0.004])
        correlation = np.identity(6)
        correlation[1, 3] = correlation[3, 1] = -0.999
        correlation[2, 5] = correlation[5, 2] = 0.6
        covariance = correlation * np.outer(sigmas, sigmas)
        derivs = camb.get_derivatives(names, covariance=covariance, **args)

        # derivatives are still with respect to the separate parameters
        for name, derivative in derivs.diff(inputs).items():
            for key, value in derivative.items():
                self.assertAlmostEqual(value * derivs.steps[name] / derivs.steps[key], float(name == key), 7)
        separate = camb.get_derivatives(names, **args)
        for name, derivative in derivs.diff(get_cls).items():
            expected = separate.diff(get_cls, name)
            np.testing.assert_allclose(derivative, expected, atol=0.02 * np.abs(expected).max())

        # H0 and w are changed together, by up to one step, and mnu is not decreased from zero
        changes = []
        for _, results in derivs._neighbours["w"]:
            values = inputs(results)
            self.assertEqual(results.Params.omnuh2, 0)
            changes.append([(values[name] - args[name]) / derivs.steps[name] for name in names[1:]])
        self.assertLess(np.abs(changes).max(), 1 + 1e-7)
        self.assertTrue(any(min(abs(change[0]), abs(change[2])) > 0.1 for change in changes))

        # functions are only evaluated once for each model
        calls = []
        derivs.diff(lambda results: calls.append(results) or 0.0)
        self.assertEqual(len(calls), len({id(results) for results in calls}))
        self.assertEqual(len(calls), 1 + 2 * len(names))

        # combinations of primordial parameters, changed by one standard deviation if that is less than the steps
        small = np.outer([2e-12, 0.001], [2e-12, 0.001]) * [[1, 0.9], [0.9, 1]]
        power = camb.get_derivatives(["As", "ns"], covariance=small, **params)
        for _, results in power._neighbours["As"]:
            change = np.array([inputs(results)[name] - params[name] for name in ("As", "ns")])
            self.assertAlmostEqual(change @ np.linalg.solve(small, change), 1, 5)
        cls = power.results.get_cmb_power_spectra(spectra=["unlensed_scalar"])["unlensed_scalar"]
        dcls = power.get_cmb_power_spectra(spectra=["unlensed_scalar"])["As"]["unlensed_scalar"]
        np.testing.assert_allclose(dcls[2:, 0], cls[2:, 0] / params["As"], rtol=1e-4)

        fixed_theta = {key: value for key, value in params.items() if key != "H0"} | {"thetastar": 0.01041, "w": -0.95}
        derivs = camb.get_derivatives(["thetastar", "w"], covariance=[[1e-10, 5e-7], [5e-7, 1e-2]], **fixed_theta)

        def get_theta(results):  # as solved for, without the numerical noise of the derived parameter
            zstar = results.f_get_zstar()
            return results.sound_horizon(zstar) / (results.angular_diameter_distance(zstar) * (1 + zstar))

        self.assertAlmostEqual(derivs.diff(get_theta, "w"), 0, 8)
        self.assertAlmostEqual(derivs.diff(get_theta, "thetastar"), 1, 6)

        for bad in (np.identity(3), np.array([[1, 0.5], [0, 1]]), np.diag([1, 0]), np.array([[1, 2], [2, 1]])):
            with self.assertRaisesRegex(CAMBValueError, "covariance must be"):
                camb.get_derivatives(["As", "ns"], covariance=bad, **params)

    def test_neutrino_hierarchies(self):
        def neighbours(derivs):
            return [results.Params for _, results in derivs._neighbours["mnu"]]

        def get_cls(results):
            return np.log(results.get_lens_potential_cls(lmax=400)[2:, 0])

        args = {key: value for key, value in params.items() if key != "H0"} | {"thetastar": 0.01041}
        covariance = np.diag([0.05, 2e-4]) ** 2
        # above the change in the number of eigenstates, just below it (at about the minimum mass), and well below it
        for hierarchy, mnu, eigenstates, runs in (
            ("normal", 0.07, 2, 2),
            ("normal", 0.061, 2, 3),
            ("normal", 0.06, 2, 3),
            ("normal", 0.045, 1, 2),
            ("inverted", 0.1, 2, 3),
            ("inverted", 0.11, 2, 2),
            ("degenerate", 0.1, 1, 2),
        ):
            with self.subTest(hierarchy=hierarchy, mnu=mnu):
                model = args | {"mnu": mnu, "neutrino_hierarchy": hierarchy}
                derivs = camb.get_derivatives(["mnu", "ombh2"], **model)
                self.assertEqual([pars.nu_mass_eigenstates for pars in neighbours(derivs)], [eigenstates] * runs)
                self.assertLessEqual(derivs.steps["mnu"], 0.02)
                omnuh2 = derivs.diff(lambda results: results.Params.omnuh2, "mnu")
                self.assertAlmostEqual(omnuh2 * 93.14, 1, delta=0.05)  # (the lightest are not quite non-relativistic)
                # the same with a covariance
                combined = camb.get_derivatives(["mnu", "ombh2"], covariance=covariance, **model)
                self.assertEqual({pars.nu_mass_eigenstates for pars in neighbours(combined)}, {eigenstates})
                expected = derivs.diff(get_cls, "mnu")
                np.testing.assert_allclose(combined.diff(get_cls, "mnu"), expected, atol=0.02 * np.abs(expected).max())

        # derivatives do not jump between just below and just above the change in the number of eigenstates
        below, above = (
            camb.get_derivatives("mnu", mnu=mnu, neutrino_hierarchy="normal", **args).diff(get_cls, "mnu")
            for mnu in (0.0600, 0.0602)
        )
        np.testing.assert_allclose(below, above, atol=0.03 * np.abs(above).max())

        # steps that are too large are reduced
        derivs = camb.get_derivatives("mnu", steps={"mnu": 0.05}, mnu=0.08, neutrino_hierarchy="normal", **args)
        self.assertEqual({pars.nu_mass_eigenstates for pars in neighbours(derivs)}, {2})
        self.assertLess(derivs.steps["mnu"], 0.025)
        derivs = camb.get_derivatives("mnu", steps={"mnu": 0.04}, mnu=0, neutrino_hierarchy="normal", **args)
        self.assertEqual([pars.nu_mass_eigenstates for pars in neighbours(derivs)], [0, 1, 1])

        # with a covariance, only the models that are used have to be valid, not changes by a full step
        derivs = camb.get_derivatives(
            ["nnu", "ns"], covariance=np.diag([0.005, 0.003]) ** 2, nnu=3.06, meffsterile=0.1, **params
        )
        self.assertEqual(derivs.results.Params.nu_mass_eigenstates, 2)

    def test_neutrino_momenta(self):
        # the number of momenta changes between the two sides, so use the larger number for both
        derivs = camb.get_derivatives(["mnu", "ombh2"], mnu=0.72, **params)
        (_, plus), (_, minus) = derivs._neighbours["mnu"][:2]
        self.assertGreater(minus.Params.Accuracy.neutrino_q_boost, 2)
        self.assertEqual(plus.Params.Accuracy.neutrino_q_boost, 1)
        for results in [derivs.results, *(results for _, results in derivs._neighbours["ombh2"][:2])]:
            self.assertEqual(results.Params.Accuracy.neutrino_q_boost, 1)

        def get_cls(results):
            return np.log(results.get_cmb_power_spectra(spectra=["total"])["total"][30:, 0])

        same = camb.CAMBparams()
        same.Accuracy.neutrino_q_boost = 2.5
        expected = camb.get_derivatives("mnu", params=same, mnu=0.72, **params).diff(get_cls, "mnu")
        np.testing.assert_allclose(derivs.diff(get_cls, "mnu"), expected, atol=0.02 * np.abs(expected).max())

        # a one-sided difference including the base model, which is not itself changed
        args = params | {"meffsterile": 0.005, "nnu": 3.064}
        # (with H0, the reference also has more momenta for the H0 differences used to convert from fixed theta)
        for names, tol in ((["meffsterile"], 1e-3), (["H0", "meffsterile"], 0.01)):
            derivs = camb.get_derivatives(names, **args)
            self.assertEqual(derivs.results.Params.Accuracy.neutrino_q_boost, 1)
            self.assertGreater(derivs._neighbours["meffsterile"][0][1].Params.Accuracy.neutrino_q_boost, 2)
            expected = camb.get_derivatives(names, params=same, **args).diff(get_cls, "meffsterile")
            np.testing.assert_allclose(derivs.diff(get_cls, "meffsterile"), expected, atol=tol * np.abs(expected).max())

    def test_transfers_only(self):
        args = {
            "H0": 67.5,
            "ombh2": 0.022,
            "omch2": 0.12,
            "ns": 0.965,
            "WantCls": False,
            "WantTransfer": True,
            "kmax": 0.5,
        }
        derivs = camb.get_derivatives(["ns", "w"], **args)
        dpk = derivs.get_matter_power(0, [0.01, 0.1], nonlinear=False, hubble_units=False, k_hunit=False)
        pk = derivs.results.get_matter_power_interpolator(nonlinear=False, hubble_units=False, k_hunit=False)
        np.testing.assert_allclose(dpk["ns"], pk.P(0, [0.01, 0.1]) * np.log(np.array([0.01, 0.1]) / 0.05), rtol=1e-4)
        self.assertTrue(np.all(dpk["w"] < 0))
        with self.assertRaisesRegex(CAMBValueError, "k must be between"):
            derivs.get_matter_power(0, 10.0)

    def test_messages_only_for_base_model(self):
        args = {"H0": 67.5, "ombh2": 0.022, "omch2": 0.12, "ns": 0.965, "WantCls": False}
        with contextlib.redirect_stdout(io.StringIO()) as output:
            camb.get_derivatives(["ns", "w"], redshifts=[0, 1], kmax=0.5, **args)
        self.assertEqual(output.getvalue().count("re-sorted"), 1)

    def test_template_values(self):
        args = {"H0": 70.0, "ombh2": 0.0224, "omch2": 0.118, "mnu": 0.1, "As": 2.1e-9, "ns": 0.97, "lmax": 300}
        template = camb.set_params(**args)

        def check(names, reset, template=template, **kwargs):
            with self.assertRaisesRegex(CAMBValueError, f"give {reset} as keyword arguments"):
                camb.get_derivatives(names, params=template, **kwargs)

        check(["ns"], "As", ns=0.97)
        check(["H0"], "mnu, ombh2, omch2", H0=70.0)
        check(["H0"], "mnu", H0=70.0, ombh2=0.0224, omch2=0.118)
        massless = camb.set_params(**args | {"mnu": 0})
        check(["H0"], "mnu", massless, H0=70.0, ombh2=0.0224, omch2=0.118)
        normal = camb.set_params(**args, neutrino_hierarchy="normal")
        check(["ns"], "neutrino_hierarchy", normal, **{key: args[key] for key in args if key != "lmax"})
        dark_energy = camb.set_params(**args, w=-0.9, wa=0.1)
        check(["w"], "wa", dark_energy, w=-0.9)

        # nothing is replaced if the arguments that are not given have their values in the template
        derivs = camb.get_derivatives(["ns"], params=template, ns=0.97, As=2.1e-9)
        self.assertEqual(derivs.results.Params.ombh2, args["ombh2"])
        # the values being changed can differ from the template's, also with theta rather than H0
        changed = args | {"H0": 68.0, "ombh2": 0.022, "ns": 0.96}
        camb.get_derivatives(["H0"], params=template, **changed)
        fixed_theta = {key: value for key, value in changed.items() if key != "H0"}
        camb.get_derivatives(["ns"], params=template, thetastar=0.01041, **fixed_theta)

    def test_errors(self):
        with self.assertRaisesRegex(CAMBValueError, "No numerical value of H0"):
            camb.get_derivatives(["H0"], thetastar=0.0104, ombh2=0.022, omch2=0.12)
        with self.assertRaisesRegex(CAMBValueError, "No numerical value of ombh2"):
            camb.get_derivatives(["ombh2"], params=camb.set_params(**params), H0=67.5)
        with self.assertRaisesRegex(CAMBValueError, "No default step"):
            camb.get_derivatives(["TCMB"], **params)
        with self.assertRaisesRegex(CAMBValueError, "not in names"):
            camb.get_derivatives(["ns"], steps={"As": 1e-11}, **params)
        with self.assertRaises(CAMBUnknownArgumentError):
            camb.get_derivatives(["not_a_parameter"], steps={"not_a_parameter": 1}, not_a_parameter=1, **params)


if __name__ == "__main__":
    unittest.main()
