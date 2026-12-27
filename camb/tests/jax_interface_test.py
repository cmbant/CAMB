import importlib.util
import unittest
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

        keyed = camb.jax_interface.get_jax_function(names, spectra=["total"], **fiducial, **fixed)
        np.testing.assert_allclose(keyed(x)["total"], total(derivs.results), rtol=1e-10)
        with self.assertRaisesRegex(CAMBValueError, "func cannot be used"):
            camb.jax_interface.get_jax_function(names, lambda results: 0.0, spectra="total", **fiducial, **fixed)

        jax.config.update("jax_enable_x64", False)
        with self.assertRaisesRegex(CAMBValueError, "double precision"):
            theory(x)


if __name__ == "__main__":
    unittest.main()
