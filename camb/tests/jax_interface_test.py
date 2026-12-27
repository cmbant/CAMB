import importlib.util
import unittest
from concurrent.futures import ThreadPoolExecutor
from unittest import mock

import numpy as np

import camb
import camb.jax_interface
from camb import CAMBValueError

fiducial = {"thetastar": 0.01041, "ombh2": 0.022, "As": 2.1e-9}
fixed = {"omch2": 0.12, "tau": 0.055, "ns": 0.965, "lmax": 300, "lens_potential_accuracy": 0}


@unittest.skipUnless(importlib.util.find_spec("jax"), "jax is not installed")
class JaxInterfaceTest(unittest.TestCase):
    def test_likelihood_gradient(self):
        import jax
        import jax.numpy as jnp

        self.addCleanup(jax.config.update, "jax_enable_x64", jax.config.jax_enable_x64)
        jax.config.update("jax_enable_x64", True)
        names = list(fiducial)
        theory = camb.jax_interface.get_jax_function(names, **fiducial, **fixed)
        x = np.array(list(fiducial.values()))
        data = 1.01 * np.asarray(theory(x))[2:, 0]

        def chi2(values):
            return jnp.sum((theory(values)[2:, 0] / data - 1) ** 2)

        derivs = camb.get_derivatives(names, **fiducial, **fixed)

        def total(results):
            return results.get_cmb_power_spectra(lmax=300, spectra=["total"], CMB_unit="muK")["total"]

        ratio = total(derivs.results)[2:, 0] / data
        expected = [np.sum(2 * (ratio - 1) * derivs.diff(total, name)[2:, 0] / data) for name in names]

        counted = [
            mock.patch.object(camb.jax_interface, name, wraps=getattr(camb.jax_interface, name))
            for name in ("get_derivatives", "get_results")
        ]
        with counted[0] as derivative_calls, counted[1] as runs:
            value, gradient = jax.jit(jax.value_and_grad(chi2))(x)
            jax.block_until_ready(gradient)
            self.assertEqual((derivative_calls.call_count, runs.call_count), (1, 0))
            self.assertAlmostEqual(float(value), np.sum((ratio - 1) ** 2), delta=1e-10)
            np.testing.assert_allclose(gradient, expected, rtol=1e-8)
            np.testing.assert_allclose(theory(x), total(derivs.results), rtol=1e-10)
            self.assertEqual((derivative_calls.call_count, runs.call_count), (1, 1))

        # vary the parameters in combination
        covariance = np.outer(x, x) * [[1e-8, 0, 0], [0, 1e-4, 5e-5], [0, 5e-5, 1e-4]]
        combined = camb.jax_interface.get_jax_function(names, covariance=covariance, **fiducial, **fixed)
        derivs = camb.get_derivatives(names, covariance=covariance, **fiducial, **fixed)
        np.testing.assert_allclose(jax.jacrev(combined)(x)[..., 1], derivs.diff(total, "ombh2"), rtol=1e-8, atol=1e-6)

        with self.assertRaisesRegex(Exception, "CAMB failed for"):
            jax.block_until_ready(theory(x * [2, 1, 1]))

        with mock.patch.object(camb.jax_interface, "get_derivatives", wraps=camb.get_derivatives) as calls:
            fast = camb.jax_interface.get_jax_function(names, fast=True, **fiducial, **fixed)
            np.testing.assert_allclose(jax.jacrev(fast)(x)[2:, 0, 2], derivs.diff(total, "As")[2:, 0], rtol=0.01)
            self.assertTrue(calls.call_args.kwargs["fast"])

        jax.config.update("jax_enable_x64", False)
        with self.assertRaisesRegex(CAMBValueError, "double precision"):
            theory(x)

    def test_reverse_mode(self):
        import jax
        import jax.numpy as jnp

        self.addCleanup(jax.config.update, "jax_enable_x64", jax.config.jax_enable_x64)
        jax.config.update("jax_enable_x64", True)
        names = list(fiducial)
        keys = ["total", "lens_potential"]
        # linear lensing, so that the two modes use no different approximations
        args = fiducial | fixed | {"NonLinear": "NonLinear_none"}
        x = np.array(list(fiducial.values()))
        theory = camb.jax_interface.get_jax_function(names, mode="reverse", spectra=keys, **args)
        forward_theory = camb.jax_interface.get_jax_function(names, spectra=keys, **args)
        data = {key: 1.01 * np.asarray(value) for key, value in theory(x).items()}

        def log_like(cls):
            # lensed TT, TE, EE and the lensing potential, Gaussian and diagonal
            total = cls["total"][2:301]
            tt, ee, _, te = data["total"][2:301].T
            ell = np.arange(2, 301)
            variance = np.stack([2 * tt**2, 2 * ee**2, tt * ee + te**2], axis=1) / (2 * ell + 1)[:, None]
            chi2 = jnp.sum((total[:, np.array([0, 1, 3])] - data["total"][2:301][:, [0, 1, 3]]) ** 2 / variance)
            ratio = cls["lens_potential"][2:301, 0] / data["lens_potential"][2:301, 0]
            return -(chi2 + jnp.sum((ratio - 1) ** 2 * (2 * ell + 1) / 2)) / 2

        def like(values):
            return log_like(theory(values))

        def direct(cls):
            value, cotangents = jax.value_and_grad(log_like)({key: jnp.asarray(cls[key]) for key in keys})
            return float(value), {key: np.asarray(cotangent) for key, cotangent in cotangents.items()}

        expected = camb.get_gradient(names, direct, CMB_unit="muK", **args)
        expected_gradient = np.array([expected.gradient[name] for name in names])

        counted = [
            mock.patch.object(camb.jax_interface, name, wraps=getattr(camb.jax_interface, name))
            for name in ("get_gradient", "get_derivatives", "get_results")
        ]
        value_and_grad = jax.jit(jax.value_and_grad(like))
        with counted[0] as gradient_calls, counted[1] as derivative_calls, counted[2] as runs:
            value, gradient = value_and_grad(x)
            jax.block_until_ready(gradient)
            # one run for the value and one gradient calculation, whatever the number of parameters
            self.assertEqual((gradient_calls.call_count, derivative_calls.call_count, runs.call_count), (1, 0, 1))
        self.assertAlmostEqual(float(value) / expected.value, 1, delta=1e-8)
        np.testing.assert_allclose(gradient, expected_gradient, rtol=1e-8)

        forward_gradient = jax.jit(jax.grad(lambda values: log_like(forward_theory(values))))(x)
        np.testing.assert_allclose(gradient, forward_gradient, rtol=1e-2)

        # callbacks from several threads at once, and vmap
        points = [x, x * [1.001, 1, 1]]
        with ThreadPoolExecutor(2) as executor:
            threaded = list(executor.map(lambda point: np.asarray(value_and_grad(point)[1]), points))
        np.testing.assert_allclose(threaded[0], gradient, rtol=1e-8)
        mapped = jax.vmap(jax.grad(like))(jnp.array(points))
        np.testing.assert_allclose(mapped, threaded, rtol=1e-8)

        with self.assertRaisesRegex(Exception, "CAMB failed for"):
            jax.block_until_ready(like(x * [2, 1, 1]))
        with self.assertRaisesRegex(TypeError, "jvp"):
            jax.jacfwd(like)(x)
        # things that are not supported are reported when the function is made
        with self.assertRaisesRegex(camb.CAMBError, "does not yet support"):
            camb.jax_interface.get_jax_function([*names, "omk"], mode="reverse", omk=0.01, **args)
        with self.assertRaisesRegex(CAMBValueError, "not available"):
            camb.jax_interface.get_jax_function(names, mode="reverse", spectra="tensor", **args)
        with self.assertRaisesRegex(CAMBValueError, "covariance is only used"):
            camb.jax_interface.get_jax_function(names, mode="reverse", covariance=np.identity(3), **args)
        with self.assertRaisesRegex(CAMBValueError, "forward"):
            camb.jax_interface.get_jax_function(names, mode="reverse", fast=True, **args)
        with self.assertRaisesRegex(CAMBValueError, "nonlinear_ratio_derivatives"):
            camb.jax_interface.get_jax_function(names, nonlinear_ratio_derivatives=False, **args)
        with mock.patch.object(camb.jax_interface, "get_gradient", wraps=camb.jax_interface.get_gradient) as called:
            camb.jax_interface.get_jax_function(names, mode="reverse", nonlinear_ratio_derivatives=False, **args)
            self.assertFalse(called.call_args.kwargs["nonlinear_ratio_derivatives"])
        with self.assertRaisesRegex(CAMBValueError, "func cannot be used"):
            camb.jax_interface.get_jax_function(names, lambda results: 0.0, mode="reverse", **args)


if __name__ == "__main__":
    unittest.main()
