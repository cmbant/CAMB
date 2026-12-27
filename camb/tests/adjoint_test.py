"""
Tests of the transposes of the line of sight integration, C_l and lensing calculations (fortran/cmb_adjoint.f90),
and of the gradients of functions of the C_l (camb/gradient.py).
"""

import ctypes
import os
import sys
import unittest

import numpy as np

try:
    import camb
except ImportError:
    sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
    import camb
from camb.derivatives import _NeighbourModels
from camb.gradient import _Adjoint, _assemble_gradient, _call


def int_arg(value):
    return ctypes.byref(ctypes.c_int(int(value)))


def call(module, name, results, *args):
    """Call a Fortran module subroutine whose first argument is CAMBdata"""
    _call(module, name, ctypes.byref(results), *args)


class Adjoint(_Adjoint):
    """The transposes, with routines for changing the calculation in the tests"""

    def set_sources(self, S):
        """Set the time sources and recalculate the transfer functions and C_l from them"""
        S = np.asfortranarray(S)
        call("cmb_adjoint", "setscalartimesources", self.results, S)
        self.results.power_spectra_from_transfer()

    def set_template_scales(self, cl_scale, lens_scale):
        args = [ctypes.byref(ctypes.c_double(value)) for value in (cl_scale, lens_scale)]
        call("cmb_adjoint", "recalculatewithtemplatescales", self.results, *args)

    def transfers(self):
        data = self.results.get_cmb_transfer_data()
        return np.array(data.delta_p_l_k), np.array(data.q)

    def lensed_cls(self, Cl):
        """Lensed TT, EE, BB, TE for the unlensed spectra and lensing potential in the columns of Cl"""
        self.set_scalar_cls(Cl)
        L = np.arange(self.lmin, self.lmax + 1, dtype=float)
        clpp = np.zeros(self.lmax + 1)
        clpp[self.lmin :] = Cl[:, 3] * (L + 1) ** 2 / L**2 / (2 * np.pi)
        lensed = np.zeros((self.lmax + 1, 4))
        lmax_lensed = ctypes.c_int()
        call("lensing", "lensclswithspectrum", self.results, clpp, lensed, ctypes.byref(lmax_lensed))
        return lensed[self.lmin : self.lmax_lensed + 1]


model_args = {
    "H0": 67.5,
    "ombh2": 0.022,
    "omch2": 0.12,
    "tau": 0.055,
    "As": 2e-9,
    "ns": 0.965,
    "mnu": 0.06,
    "lmax": 500,
}


def get_results(nonlinear="NonLinear_none", pars=None, **kwargs):
    pars = pars or camb.set_params(**model_args, NonLinear=nonlinear, **kwargs)
    results = camb.get_transfer_functions(pars, only_time_sources=True)
    results.power_spectra_from_transfer()
    return results


class AdjointTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.results = get_results("NonLinear_lens")
        cls.adjoint = Adjoint(cls.results)
        cls.sources = cls.adjoint.time_sources()

    def setUp(self):
        self.rng = np.random.default_rng(1)

    def weights(self, values):
        """Random weights giving contributions of similar size for each multipole and spectrum"""
        size = np.maximum(np.abs(values), 1e-2 * np.abs(values).max(axis=0))
        return self.rng.standard_normal(values.shape) / np.where(size > 0, size, 1)

    def test_line_of_sight(self):
        # the transfer functions are linear in the time sources, with non-linear lensing as a fixed ratio
        a = self.adjoint
        transfers = a.transfers()[0]
        change = 1e-3 * self.sources * self.rng.standard_normal(self.sources.shape)
        a.set_sources(self.sources + change)
        difference = a.transfers()[0] - transfers
        a.set_sources(self.sources)
        Delta_bar = self.rng.standard_normal(difference.shape)
        S_bar = a.source_adjoint(Delta_bar)
        self.assertAlmostEqual(np.sum(difference * Delta_bar) / np.sum(change * S_bar), 1, delta=1e-9)

    def test_scalar_cls(self):
        a = self.adjoint
        Cl = a.scalar_cls()
        weights = self.weights(Cl)
        Delta_bar, P_bar, _ = a.cl_adjoint(weights)
        # C_l are linear in the primordial power
        power = self.results.Params.scalar_power(a.transfers()[1])
        self.assertAlmostEqual(np.sum(P_bar * power) / np.sum(weights * Cl), 1, delta=1e-10)

        S_bar = a.source_adjoint(Delta_bar)
        k = np.linspace(0, 1, a.nk)[:, None, None]
        direction = self.sources * (1 + 0.5 * np.cos(9 * k))
        direction[:, 1] *= -0.7
        eps = 1e-4
        values = []
        for sign in (-1, 1):
            a.set_sources(self.sources + sign * eps * direction)
            values.append(np.sum(weights * a.scalar_cls()))
        a.set_sources(self.sources)
        self.assertAlmostEqual((values[1] - values[0]) / (2 * eps) / np.sum(S_bar * direction), 1, delta=1e-7)

    def test_lensing(self):
        a = self.adjoint
        Cl = a.scalar_cls()
        lensed = a.lensed_cls(Cl)
        x = np.linspace(0, 1, len(Cl))
        for column in range(4):
            weights = self.weights(lensed)
            a.set_scalar_cls(Cl)
            Cl_bar = a.lensing_adjoint(weights)[0]
            direction = np.zeros_like(Cl)
            direction[:, column] = Cl[:, column] * (1 + 0.5 * np.cos(11 * x) - 0.8 * x)
            derivative = np.sum(Cl_bar[:, column] * direction[:, column])
            # non-linear in the lensing potential (column 3): extrapolate the central differences (small steps are
            # dominated by rounding in the forward calculation)
            differences = []
            for eps in (2e-2, 1e-2):
                values = [np.sum(weights * a.lensed_cls(Cl + sign * eps * direction)) for sign in (-1, 1)]
                differences.append((values[1] - values[0]) / (2 * eps))
            numerical = (4 * differences[1] - differences[0]) / 3
            scale = np.sum(np.abs(Cl_bar[:, column] * direction[:, column]))
            self.assertLess(abs(numerical - derivative), 1e-6 * scale, f"column {column}")
        a.set_scalar_cls(Cl)

    def test_template_shift(self):
        # the l shift of the C_l template, in the interpolation in l and in the lensing
        a = self.adjoint
        scale = self.results.lensing_template_l_scale()
        Cl = a.scalar_cls()
        lensed = self.results.get_lensed_scalar_cls()[2 : a.lmax_lensed + 1]
        a.set_template_scales(scale, scale)
        np.testing.assert_array_equal(Cl, a.scalar_cls())
        weights = self.weights(Cl)
        lensed_weights = self.weights(lensed)
        step = 1e-4
        values = []
        for sign in (-1, 1):
            a.set_template_scales(scale + sign * step, scale)
            values.append(np.sum(weights * a.scalar_cls()))
        a.set_template_scales(scale, scale)
        self.assertAlmostEqual((values[1] - values[0]) / (2 * step) / a.cl_adjoint(weights)[2], 1, delta=5e-3)
        values = []
        for sign in (-1, 1):
            a.set_template_scales(scale, scale + sign * 10 * step)
            values.append(np.sum(lensed_weights * self.results.get_lensed_scalar_cls()[2 : a.lmax_lensed + 1]))
        a.set_template_scales(scale, scale)
        derivative = a.lensing_adjoint(lensed_weights)[1]
        self.assertAlmostEqual((values[1] - values[0]) / (20 * step) / derivative, 1, delta=5e-3)

    def test_unsupported(self):
        results = get_results(omk=0.01)
        with self.assertRaisesRegex(camb.CAMBError, "flat"):
            Adjoint(results)


class GradientTest(unittest.TestCase):
    def test_primordial_gradient(self):
        # primordial parameters need no evolution, so compare with finite differences of the whole calculation,
        # including non-linear lensing
        names = ["As", "ns"]
        derivs = camb.get_derivatives(names, NonLinear="NonLinear_lens", **model_args)
        cls = derivs.results.get_cmb_power_spectra(lmax=500, CMB_unit="muK")
        rng = np.random.default_rng(1)
        keys = ["total", "unlensed_scalar", "lens_potential"]
        weights = {}
        for key in keys:
            size = np.maximum(np.abs(cls[key]), 1e-2 * np.abs(cls[key]).max(axis=0))
            weights[key] = rng.standard_normal(cls[key].shape) / np.where(size > 0, size, 1) / 30
            weights[key][:2] = 0

        def function(spectra):
            return sum(np.sum(weights[key] * spectra[key]) for key in keys), weights

        result = camb.get_gradient(names, function, CMB_unit="muK", NonLinear="NonLinear_lens", **model_args)
        self.assertAlmostEqual(result.value / function(cls)[0], 1, delta=1e-8)
        derivatives = derivs.get_cmb_power_spectra(lmax=500, CMB_unit="muK")
        for name in names:
            expected = sum(np.sum(weights[key] * derivatives[name][key]) for key in keys)
            self.assertAlmostEqual(result.gradient[name] / expected, 1, delta=1e-4, msg=name)

    @staticmethod
    def spectra_size(adjoint):
        return np.abs(adjoint.scalar_cls()[:, :4]).max(axis=0)

    def test_background_assembly(self):
        # The assembly of the gradient for parameters that change the background, with synthetic sources that are
        # simple functions of the wavenumber, time and a few background quantities in place of the evolution
        names = ["ombh2", "thetastar"]
        args = {key: value for key, value in model_args.items() if key != "H0"} | {"thetastar": 0.010411}
        models = _NeighbourModels(names, None, None, args | {"NonLinear": "NonLinear_none"})
        amplitude = np.ones(3)

        def background(data, tau):
            tau_vis = np.minimum(tau, data.tau0 * 0.9999)
            visibility = data.get_background_time_evolution(tau_vis, ["visibility"], format="array")[:, 0]
            one = np.ones_like(tau)
            sound_speed = 1 / np.sqrt(3 * (1 + 4 * data.Params.ombh2 / (data.Params.ombh2 + data.Params.omch2)))
            return np.array([visibility, one * sound_speed, one * data.tau0, one * data.tau_maxvis])

        def sources(k, tau, B):
            visibility, sound_speed, tau0, tau_vis = B
            k = k[:, None]
            chi = np.maximum(tau0 - tau, 1)
            chi_star = tau0 - tau_vis
            phase = k * sound_speed * 400 * np.tanh(tau / 400)
            envelope = visibility * np.exp(-((k / 0.12) ** 2))
            S = np.zeros((len(k), 3, len(tau)))
            S[:, 0] = envelope * np.cos(phase)
            S[:, 1] = envelope * np.sin(phase) * (chi_star / chi) ** 2
            S[:, 2] = np.where(tau > tau_vis, (tau - tau_vis) / (chi * chi_star), 0) / (1 + (k / 0.02) ** 2) ** 2
            S[:, :, -1] = 0
            return S * amplitude[:, None]

        def synthetic(pars):
            results = get_results(pars=pars)
            adjoint = Adjoint(results)
            k, tau = adjoint.source_grids()
            adjoint.set_sources(sources(k, tau, background(results, tau)))
            return Adjoint(results)

        # scale the synthetic sources to give spectra of realistic size, for which the C_l templates are a sensible fit
        columns = [0, 1, 3]
        real = np.abs(self.spectra_size(Adjoint(get_results(pars=models.base_params)))[columns])
        amplitude[:] = np.sqrt(real / self.spectra_size(synthetic(models.base_params))[columns])
        a = synthetic(models.base_params)
        lensed = a.results.get_lensed_scalar_cls()[2 : a.lmax_lensed + 1]
        rng = np.random.default_rng(1)
        x = np.linspace(0, 1, a.lmax - 1)[:, None]
        unlensed = a.scalar_cls()[:, :4]
        weights = []
        for values in (unlensed, lensed):
            size = np.maximum(np.abs(values), 1e-2 * np.abs(values).max(axis=0))
            shape = np.cos(np.pi * rng.uniform(1, 3, 4) * x[: len(values)] + rng.uniform(0, 6, 4))
            weights.append(shape / size / np.sqrt(np.arange(2, len(values) + 2))[:, None])

        def function(adjoint):
            values = adjoint.scalar_cls()[:, :4], adjoint.results.get_lensed_scalar_cls()[2 : adjoint.lmax_lensed + 1]
            return sum(np.sum(w[: len(v)] * v[: len(w)]) for w, v in zip(weights, values))

        Cl_bar, lens_scale_bar = a.lensing_adjoint(weights[1])
        unlensed_bar = np.zeros((a.lmax - 1, a.ncl))
        unlensed_bar[:, :4] = weights[0] + Cl_bar
        Delta_bar, P_bar, scale_bar = a.cl_adjoint(unlensed_bar)
        S_bar = a.source_adjoint(Delta_bar)
        k, tau = a.source_grids()
        B = background(a.results, tau)
        k_bar = np.sum(S_bar * (sources(k * (1 + 1e-6), tau, B) - sources(k * (1 - 1e-6), tau, B)), axis=(1, 2))
        k_bar /= 2e-6 * k
        B_bar = np.zeros_like(B)
        for i in range(len(B)):
            step = np.zeros_like(B)
            step[i] = 1e-6 * np.abs(B[i]) + 1e-12
            change = sources(k, tau, B + step) - sources(k, tau, B - step)
            B_bar[i] = np.sum(S_bar * change, axis=(0, 1)) / (2 * step[i])
        stencils = {}
        expected = dict.fromkeys(names, 0.0)
        for name in names:
            stencils[name] = []
            for (weight, _), pars in zip(models.stencils[name], models.params[name]):
                stencils[name].append((weight, pars, camb.get_background(pars)))
                expected[name] += weight * function(synthetic(pars))
        q = np.ascontiguousarray(a.results.get_cmb_transfer_data().q)
        evolution = S_bar, k_bar, lambda data: np.sum(B_bar * background(data, tau))
        gradient = _assemble_gradient(a, stencils, P_bar, scale_bar + lens_scale_bar, q, evolution)
        for name in names:
            # limited by the differences between the grids of the neighbouring models
            self.assertAlmostEqual(gradient[name] / expected[name], 1, delta=1e-2, msg=name)

    def test_evolution_gradient(self):
        # Background and reionization parameters, which use the adjoint of the perturbation evolution, compared as
        # derivatives along one direction in all of them, each needing two ordinary calculations. Without non-linear
        # lensing, as its dependence on these parameters is not included. Two massive neutrino eigenstates.
        args = model_args | {"mnu": 0.1, "neutrino_hierarchy": "normal", "NonLinear": "NonLinear_none", "YHe": 0.245}
        steps = {"H0": 0.3, "ombh2": 2e-4, "omch2": 1e-3, "mnu": 8e-3, "YHe": 5e-3, "tau": 3e-3}

        for reionization in ("tau", "zrei"):
            if reionization == "zrei":
                del args["tau"], steps["tau"]
                args["zrei"], steps["zrei"] = 8.0, 0.3
            cls = camb.get_results(camb.set_params(**args)).get_cmb_power_spectra(lmax=500, raw_cl=True)
            x = np.linspace(0, 1, 501)
            weights = {key: np.zeros((501, cls[key].shape[1])) for key in ("total", "lens_potential")}
            for key, column, shape in (("total", 0, np.cos(3 * x)), ("total", 1, np.sin(2 + 5 * x))):
                weights[key][2:400, column] = shape[2:400] / cls[key][2:400, column]
            weights["lens_potential"][2:400, 0] = np.cos(1 + 4 * x[2:400]) / cls["lens_potential"][2:400, 0]
            direction = {name: step * sign for (name, step), sign in zip(steps.items(), (1, -1, 1, 1, -1, 1))}

            def value(sign, args=args, direction=direction, weights=weights):
                changed = {name: args[name] + sign * change for name, change in direction.items()}
                results = camb.get_results(camb.set_params(**(args | changed)))
                spectra = results.get_cmb_power_spectra(lmax=500, raw_cl=True)
                return sum(np.sum(weight * spectra[key][:501]) for key, weight in weights.items())

            result = camb.get_gradient(list(steps), weights, raw_cl=True, **args)
            # the spectra are those of an ordinary calculation
            ordinary = camb.get_results(result.results.Params).get_cmb_power_spectra(lmax=500, raw_cl=True)
            forward = result.results.get_cmb_power_spectra(lmax=500, raw_cl=True)
            np.testing.assert_array_equal(forward["total"], ordinary["total"])
            terms = np.array([result.gradient[name] * change for name, change in direction.items()])
            error = abs(np.sum(terms) - (value(1) - value(-1)) / 2) / np.sqrt(np.sum(terms**2))
            # (in units of the typical size of the terms, limited by the accuracy of both calculations)
            self.assertLess(error, 0.02, msg=reionization)

    def test_default_steps(self):
        # The default steps of the neighbouring models are small enough: halving them hardly changes the gradient of
        # low multipoles, which are the most sensitive (get_derivatives' step for mnu gives a 16% error here)
        args = model_args | {"NonLinear": "NonLinear_none", "lens_potential_accuracy": 1}
        cls = camb.get_results(camb.set_params(**args)).get_cmb_power_spectra(lmax=500, raw_cl=True)
        half = {"mnu": 0.0025, "omch2": 0.00015, "nnu": 0.00625}
        for key, lmin, lmax, tolerance in (("lens_potential", 2, 30, 0.02), ("total", 30, 100, 1.5e-3)):
            weight = np.zeros_like(cls[key])
            weight[lmin:lmax, 0] = 1 / cls[key][lmin:lmax, 0]
            default, halved = (
                camb.get_gradient(list(half), {key: weight}, raw_cl=True, steps=steps, **args).gradient
                for steps in (None, half)
            )
            for name in half:
                self.assertAlmostEqual(default[name] / halved[name], 1, delta=tolerance, msg=f"{name} {key}")

    def test_small_neutrino_mass(self):
        # the derivative is proportional to mnu near zero, which numerical noise in the non-linear correction ratio must
        # not hide when the finite difference steps are small
        args = model_args | {"lmax": 500}
        cls = camb.get_results(camb.set_params(**(args | {"mnu": 0.06}))).get_cmb_power_spectra(lmax=500, raw_cl=True)
        weight = np.zeros_like(cls["lens_potential"])
        weight[8:400, 0] = 1 / cls["lens_potential"][8:400, 0] / 392
        small, larger = (
            camb.get_gradient(["mnu"], {"lens_potential": weight}, raw_cl=True, **(args | {"mnu": mnu})).gradient["mnu"]
            for mnu in (1e-4, 1e-3)
        )
        self.assertLess(abs(small - larger / 10), abs(larger) / 10)

    def test_dark_energy(self):
        # w at a cosmological constant (where there are no dark energy perturbations), and w and wa with another
        # background parameter in an evolving model, including the large scales where the perturbations matter
        for extra, steps in (
            ({"dark_energy_model": "fluid", "w": -1}, {"w": 0.04}),
            ({"dark_energy_model": "ppf", "w": -0.9, "wa": 0.1}, {"wa": 0.1, "H0": 0.8}),
        ):
            args = model_args | extra | {"lmax": 500, "NonLinear": "NonLinear_none"}
            cls = camb.get_results(camb.set_params(**args)).get_cmb_power_spectra(lmax=500, raw_cl=True)["total"]
            weight = np.zeros_like(cls)
            weight[2:30, 0] = 1 / cls[2:30, 0] / 28
            weight[30:500, 1] = 1 / cls[30:500, 1] / 470
            gradient = camb.get_gradient(list(steps), {"total": weight}, raw_cl=True, **args).gradient
            for name, step in steps.items():
                plus, minus = (
                    camb.get_results(camb.set_params(**(args | {name: args[name] + d}))).get_cmb_power_spectra(
                        lmax=500, raw_cl=True
                    )["total"]
                    for d in (step, -step)
                )
                difference = np.sum(weight * (plus - minus)) / 2 / step
                self.assertAlmostEqual(gradient[name] / difference, 1, delta=0.02, msg=f"{extra} {name}")

    def test_nonlinear_ratio_derivatives(self):
        # the dependence of non-linear lensing on a background parameter
        args = model_args | {"lmax": 1000, "NonLinear": "NonLinear_lens"}
        lensing = camb.get_results(camb.set_params(**args)).get_lens_potential_cls(1000, raw_cl=True)[:, 0]
        weight = np.zeros((1001, 3))
        weight[100:, 0] = 1 / lensing[100:] / 900
        step = 2e-3
        difference = [
            camb.get_results(camb.set_params(**(args | {"omch2": args["omch2"] + d}))).get_lens_potential_cls(
                1000, raw_cl=True
            )[:, 0]
            for d in (step, -step)
        ]
        expected = np.sum(weight[:, 0] * (difference[0] - difference[1])) / 2 / step
        weights = {"lens_potential": weight}
        gradient = [
            camb.get_gradient("omch2", weights, raw_cl=True, nonlinear_ratio_derivatives=full, **args).gradient["omch2"]
            for full in (True, False)
        ]
        self.assertAlmostEqual(gradient[0] / expected, 1, delta=0.01)
        self.assertGreater(abs(gradient[1] / expected - 1), 0.03)

    def test_sharp_reionization(self):
        # Low multipoles with sharp transitions in the ionization history, which need a finer grid for the background
        # quantities than the rest of the evolution, and smaller steps for tau
        args = {"H0": 67.4, "ombh2": 0.02237, "omch2": 0.12, "tau": 0.055, "mnu": 0.06, "As": 2.1e-9, "ns": 0.965}
        args |= {"lmax": 400, "NonLinear": "NonLinear_none"}
        tanh = camb.CAMBparams()
        tanh.Reion.delta_redshift = 0.1
        exponential = camb.CAMBparams()
        exponential.Reion = camb.reionization.ExpReionization()
        steps = {"omch2": 6e-4, "tau": 1e-3}

        def spectra(params, **changes):
            pars = camb.set_params(params.copy(), **(args | changes))
            return camb.get_results(pars).get_cmb_power_spectra(raw_cl=True, spectra=["total"])["total"]

        for params in (tanh, exponential):
            cls = spectra(params)
            derivatives = {
                name: (spectra(params, **{name: args[name] + h}) - spectra(params, **{name: args[name] - h})) / (2 * h)
                for name, h in steps.items()
            }
            for column in (0, 1):
                weight = np.zeros_like(cls)
                weight[2:30, column] = 1 / cls[2:30, column] / 28
                gradient = camb.get_gradient(list(steps), {"total": weight}, params=params, raw_cl=True, **args)
                for name in steps:
                    self.assertAlmostEqual(
                        gradient.gradient[name] / np.sum(weight * derivatives[name]), 1, delta=0.12, msg=name
                    )
        tanh.Reion.delta_redshift = 0.02
        with self.assertRaisesRegex(camb.CAMBError, "sharply"):
            camb.get_gradient("tau", {"total": np.ones((10, 4))}, params=tanh, raw_cl=True, **args)

    def test_neutrino_hierarchy(self):
        # Near the smallest mass of the normal hierarchy the number of eigenstates changes within the usual step, so
        # the difference is taken on the side of the base model
        args = model_args | {"mnu": 0.06, "neutrino_hierarchy": "normal", "NonLinear": "NonLinear_none"}
        cls = camb.get_results(camb.set_params(**args)).get_cmb_power_spectra(lmax=500, raw_cl=True)
        weight = np.zeros_like(cls["lens_potential"])
        weight[30:400, 0] = 1 / cls["lens_potential"][30:400, 0] / 370
        gradient = camb.get_gradient("mnu", {"lens_potential": weight}, raw_cl=True, **args).gradient["mnu"]
        derivatives = camb.get_derivatives("mnu", **args).get_cmb_power_spectra(lmax=500, raw_cl=True)
        self.assertAlmostEqual(gradient / np.sum(weight * derivatives["mnu"]["lens_potential"]), 1, delta=0.02)

    def test_unsupported_parameters(self):
        weights = {"total": np.ones((10, 4))}
        for names in (["Alens"], ["As", "Alens"]):
            with self.assertRaisesRegex(camb.CAMBError, "does not yet support"):
                camb.get_gradient(names, weights, Alens=1, **model_args)
        with self.assertRaisesRegex(camb.CAMBError, "tensor"):
            camb.get_gradient(["r"], weights, r=0.1, **model_args)
        with self.assertRaisesRegex(camb.CAMBError, "flat"):
            camb.get_gradient(["ombh2"], weights, omk=0.01, **model_args)
        with self.assertRaisesRegex(camb.CAMBError, "massive neutrinos"):
            camb.get_gradient(["mnu"], weights, **(model_args | {"mnu": 0}))
        with self.assertRaisesRegex(camb.CAMBError, "dark energy"):
            axion = camb.set_params(
                **model_args, dark_energy_model="AxionEffectiveFluid", fde_zc=0.05, zc=3000, w_n=1 / 2, theta_i=2
            )
            camb.get_gradient(["ombh2"], weights, params=axion, **model_args)
        sparse = camb.set_params(**model_args)
        sparse.Accuracy.AccurateReionization = sparse.Accuracy.AccuratePolarization = False
        with self.assertRaisesRegex(camb.CAMBError, "AccuratePolarization"):
            camb.get_gradient(["ombh2"], weights, params=sparse, **model_args)


if __name__ == "__main__":
    unittest.main()
