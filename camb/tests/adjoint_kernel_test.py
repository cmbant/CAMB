"""Tests of the transposed scalar equations (equations_adjoint.f90, generated from equations/scalar.eqs)."""

import unittest
from ctypes import POINTER, byref, c_double, c_int

import numpy as np

import camb
from camb.baseconfig import CAMBError, camblib
from camb.tests.batched_evolution_test import REGIMES, _batch_width, _pars

_test_adjoint = camblib.__handles_MOD_cambdata_testscalaradjoint
_test_adjoint.restype = c_int

INPUTS = ["k", "k2", "denlk", "denlk2", "polfack", "Kf"]


def adjoint_errors(data, q, taus, nrepeat=0):
    """Errors of the transposed equations (see TestScalarAdjoint in equations_adjoint_helpers.f90), and timings"""
    pointer = POINTER(c_double)
    n = len(taus)
    err_dot = np.zeros((n, 2))
    err_inputs = np.zeros((n, len(INPUTS)))
    err_background = np.zeros(n)
    times = np.zeros(3)
    regimes = np.zeros((n, len(REGIMES)), dtype=np.int32)
    batchable = c_int(0)
    error = _test_adjoint(
        byref(data),
        q.ctypes.data_as(pointer),
        taus.ctypes.data_as(pointer),
        byref(c_int(n)),
        byref(c_int(nrepeat)),
        err_dot.ctypes.data_as(pointer),
        err_inputs.ctypes.data_as(pointer),
        err_background.ctypes.data_as(pointer),
        regimes.ctypes.data_as(POINTER(c_int)),
        times.ctypes.data_as(pointer),
        byref(batchable),
    )
    if error:
        camb.config.check_global_error("TestScalarAdjoint")
    return bool(batchable.value), err_dot, err_inputs, err_background, regimes, times


def massive_models():
    """Flat models without and with massive neutrinos (momentum integration and fluid approximation)"""
    for mnu, mass_fractions in ((0.0, []), (0.06, []), (0.3, []), (0.2, [0.005, 0.25, 0.745])):
        pars = camb.set_params(mnu=mnu, num_massive_neutrinos=len(mass_fractions) or 1, lmax=2500, **_pars)
        if mass_fractions:
            pars.nu_mass_eigenstates = len(mass_fractions)
            pars.nu_mass_numbers = [1] * len(mass_fractions)
            pars.nu_mass_degeneracies = [pars.nu_mass_degeneracies[0] / len(mass_fractions)] * len(mass_fractions)
            pars.nu_mass_fractions = mass_fractions
        yield f"mnu={mnu}", pars


def other_models():
    """Non-flat models and evolved baryon temperature"""
    for omk in (0.05, -0.05):
        yield f"omk={omk}", camb.set_params(mnu=0.06, lmax=2500, omk=omk, **_pars)
    for extra in ({}, {"mnu": 0}, {"omk": -0.02}):
        pars = camb.set_params(lmax=2500, **({"mnu": 0.06} | _pars | extra))
        pars.Evolve_baryon_cs = True
        yield f"baryon temperature {extra}", pars


class AdjointKernelTest(unittest.TestCase):
    def _check(self, models, batches, taus, dark_energy=False):
        width = _batch_width()
        seen = np.zeros(len(REGIMES), dtype=bool)
        tested = 0
        worst = {"dot": 0.0, "inputs": 0.0, "background": 0.0}
        for name, pars in models:
            data = camb.get_background(pars)
            for q0, spread in batches:
                q = q0 * (1 + spread * np.arange(width))
                batchable, err_dot, err_inputs, err_background, regimes, _ = adjoint_errors(data, q, taus)
                if not batchable:
                    continue
                tested += 1
                msg = f"{name}, q={q0}, spread={spread}"
                self.assertLess(err_dot.max(), 1e-12, msg)
                if dark_energy:
                    # (no cotangent of Kf, which is one in the flat models that the gradients support)
                    err_inputs = err_inputs[:, [name != "Kf" for name in INPUTS]]
                self.assertLess(err_inputs.max(), 1e-6, f"{msg} {err_inputs.max(axis=0)}")
                if not dark_energy:
                    self.assertLess(err_background.max(), 1e-6, msg)
                for key, error in zip(worst, (err_dot, err_inputs, err_background)):
                    worst[key] = max(worst[key], error.max())
                seen |= regimes.max(axis=0).astype(bool)
        return seen, tested

    def test_flat(self):
        taus = np.concatenate([np.geomspace(1, 300, 25), np.linspace(310, 13000, 12)])
        batches = [(q0, 0.01) for q0 in (0.0005, 0.003, 0.03, 0.1, 0.5, 1, 3)] + [(q0, 0.08) for q0 in (0.05, 0.3)]
        seen, tested = self._check(massive_models(), batches, taus)
        self.assertGreater(tested, 15)
        self.assertTrue(np.all(seen), [r for r, s in zip(REGIMES, seen) if not s])

    def test_other_models(self):
        taus = np.concatenate([np.geomspace(1, 300, 12), np.linspace(310, 13000, 12)])
        batches = [(q0, 0.01) for q0 in (0.001, 0.003, 0.03, 0.1, 0.5)] + [(0.05, 0.08)]
        _, tested = self._check(other_models(), batches, taus)
        self.assertGreater(tested, 18)

    def test_dark_energy(self):
        # (the transposes of the dark energy routines do not give derivatives with respect to the background, which
        # are found by evaluating the routines for neighbouring models)
        taus = np.concatenate([np.geomspace(1, 300, 12), np.linspace(310, 13000, 12)])
        batches = [(q0, 0.01) for q0 in (0.001, 0.003, 0.03, 0.1, 0.5)] + [(0.05, 0.08)]
        models = [
            (name, camb.set_params(mnu=0.06, lmax=2500, dark_energy_model=name, w=-0.9, wa=0.05, **_pars))
            for name in ("fluid", "ppf")
        ]
        _, tested = self._check(models, batches, taus, dark_energy=True)
        self.assertGreater(tested, 8)

    def test_unsupported(self):
        pars = camb.set_params(
            lmax=2500, dark_energy_model="AxionEffectiveFluid", fde_zc=0.05, zc=3000, w_n=1 / 2, theta_i=2, **_pars
        )
        data = camb.get_background(pars)
        with self.assertRaisesRegex(CAMBError, "dark energy"):
            adjoint_errors(data, 0.1 * (1 + 0.01 * np.arange(_batch_width())), np.array([100.0]))


if __name__ == "__main__":
    unittest.main()
