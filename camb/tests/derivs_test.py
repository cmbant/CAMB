"""Tests of the parameter derivatives of sources and transfer functions evolved with displaced models."""

import unittest

import numpy as np

import camb
from camb import _derivs, model
from camb.baseconfig import CAMBError

_base = {
    "H0": 67.5,
    "ombh2": 0.022,
    "omch2": 0.12,
    "tau": 0.055,
    "As": 2e-9,
    "ns": 0.965,
    "mnu": 0.06,
    "nnu": 3.046,
    "YHe": 0.245,
}
# Steps of the neighbouring models
_steps = {
    "H0": 0.3,
    "ombh2": 1e-4,
    "omch2": 6e-4,
    "tau": 0.002,
    "nnu": 0.02,
    "YHe": 0.002,
    "mnu": 0.003,
    "w": 0.01,
    "wa": 0.02,
}
_sources = ["T_source", "E_source", "lens_potential_source"]
_transfers = {"delta_cdm": model.Transfer_cdm, "delta_baryon": model.Transfer_b, "delta_tot": model.Transfer_tot}


def _params(extra, **changes):
    return camb.set_params(**(_base | extra | changes), lmax=500, WantTransfer=True, kmax=0.3, redshifts=[1.0, 0.0])


def _models(extra, names):
    base = camb.get_transfer_functions(_params(extra), only_time_sources=True)
    values = _base | extra
    plus, minus = (
        [camb.get_background(_params(extra, **{name: values[name] + sign * _steps[name]})) for name in names]
        for sign in (1, -1)
    )
    return base, plus, minus, [_steps[name] for name in names]


class DerivsTest(unittest.TestCase):
    def _check_base(self, base, result):
        for i in range(result.S.shape[1]):
            scale = np.abs(result.base_sources[:, i]).max()
            self.assertLess(np.abs(result.S[:, i] - result.base_sources[:, i]).max(), 1e-9 * scale)
        if base.Params.WantTransfer:
            # the ordinary transfer outputs are in single precision
            data = base.get_matter_transfer_data().transfer_data
            np.testing.assert_allclose(result.T[1:7], data[1:7], rtol=1e-6)

    def _check_derivatives(self, extra, names, source_tol, transfer_tol):
        # Compare with central differences of the time evolution of the neighbouring models
        base, plus, minus, steps = _models(extra, names)
        result = _derivs.scalar_derivatives(base, plus, minus, steps)
        self._check_base(base, result)
        iq = [int(np.argmin(abs(result.q - q))) for q in (0.001, 0.01, 0.04, 0.1)]
        # times away from today, where differences of the 1/(tau0-tau) factors are non-linear in the step
        times = np.flatnonzero((result.tau > 200) & (result.tau < result.tau[-1] - 3000))
        times = times[:: len(times) // 30]
        iq_trans = [int(np.argmin(abs(result.q_trans - q))) for q in (0.001, 0.01, 0.04, 0.1)]
        k = result.q_trans[iq_trans]
        iz = int(np.argmin(abs(np.array(base.transfer_redshifts)[: result.T.shape[2]] - 1)))

        distance = base.tau0 - base.tau_maxvis
        for ip, name in enumerate(names):
            values = _base | extra
            sources, transfers, distances = [], [], []
            for sign in (1, -1):
                params = _params(extra, **{name: values[name] + sign * _steps[name]})
                params.Accuracy.IntTolBoost = 3
                data = camb.get_background(params)
                # derivatives are at fixed k' = k*D(model)/D(base)
                distances.append(data.tau0 - data.tau_maxvis)
                scale = distance / distances[-1]
                sources.append(
                    data.get_time_evolution(result.q[iq] * scale, result.tau[times], _sources, lAccuracyBoost=1)
                )
                transfer = data.get_time_evolution(
                    k * scale, [data.conformal_time(1)], list(_transfers), lAccuracyBoost=1
                )[:, 0, :]
                transfers.append(transfer / (k * scale)[:, None] ** 2)
            dlnD = (distances[0] - distances[1]) / (2 * _steps[name] * distance)
            np.testing.assert_allclose(result.dlnD[ip], dlnD, rtol=1e-8, atol=1e-12)
            d_sources = (sources[0] - sources[1]) / (2 * _steps[name])
            d_transfers = (transfers[0] - transfers[1]) / (2 * _steps[name])
            for i, source in enumerate(_sources):
                derivative = result.dS[:, i, :, ip][np.ix_(iq, times)]
                nonzero = result.S[:, i][np.ix_(iq, times)] != 0
                error = np.linalg.norm((derivative - d_sources[:, :, i])[nonzero])
                error /= np.linalg.norm(d_sources[:, :, i][nonzero])
                self.assertLess(error, source_tol[i], f"{name} {source}")
            if transfer_tol.get(name, transfer_tol.get("default")) is not None:
                derivative = np.array([result.dT[ix - 1, iq_trans, iz, ip] for ix in _transfers.values()]).T
                error = np.linalg.norm(derivative - d_transfers) / np.linalg.norm(d_transfers)
                self.assertLess(error, transfer_tol.get(name, transfer_tol["default"]), f"{name} transfer")

    def test_lcdm_derivatives(self):
        # The reference is noisier for the temperature source, and for the small effect of YHe on transfer functions.
        # The effect of tau on transfer functions is too small to compare.
        self._check_derivatives(
            {}, ["H0", "ombh2", "omch2", "nnu", "YHe", "mnu"], (0.02, 0.002, 0.005), {"default": 0.05}
        )
        self._check_derivatives({}, ["tau"], (0.02, 0.002, 0.002), {"default": None})

    def test_dark_energy_derivatives(self):
        for extra, names in (
            ({"w": -0.9, "wa": 0.1, "dark_energy_model": "fluid"}, ["w", "wa"]),
            ({"w": -1.05, "wa": -0.2, "dark_energy_model": "ppf"}, ["w", "wa"]),
        ):
            self._check_derivatives(extra, names, (0.02, 0.002, 0.002), {"default": 0.002})

    def test_degenerate_neutrino_derivatives(self):
        # Differences of separate evolutions are noisy for heavy neutrinos, as their switch times depend on the mass
        self._check_derivatives({"mnu": 0.3, "num_massive_neutrinos": 3}, ["mnu"], (0.05, 0.05, 0.15), {"default": 0.2})

    def test_fixed_angle(self):
        # The same as the derivative at fixed k less dlnD/dp * dS/dlnk, with dS/dlnk from the model's own evolution
        base, plus, minus, steps = _models({}, ["H0"])
        result = _derivs.scalar_derivatives(base, plus, minus, steps)
        iq = [int(np.argmin(abs(result.q - q))) for q in (0.002, 0.01, 0.03)]
        times = np.flatnonzero((result.tau > 200) & (result.tau < result.tau[-1] - 3000))[::20]
        k = result.q[iq]
        dlnk = 0.002

        def sources(data, wavenumbers):
            return data.get_time_evolution(wavenumbers, result.tau[times], _sources, lAccuracyBoost=1)

        def accurate(**changes):
            params = _params({}, **changes)
            params.Accuracy.IntTolBoost = 3
            return camb.get_background(params)

        h = steps[0]
        fixed_k = (sources(accurate(H0=_base["H0"] + h), k) - sources(accurate(H0=_base["H0"] - h), k)) / (2 * h)
        data = accurate()
        slope = (sources(data, k * (1 + dlnk)) - sources(data, k * (1 - dlnk))) / (2 * dlnk)
        expected = fixed_k - result.dlnD[0] * slope
        for i, tol in enumerate((0.02, 0.005, 0.005)):
            derivative = result.dS[:, i, :, 0][np.ix_(iq, times)]
            error = np.linalg.norm(derivative - expected[:, :, i]) / np.linalg.norm(expected[:, :, i])
            self.assertLess(error, tol, _sources[i])
            # the change of wavenumber matters
            self.assertGreater(np.linalg.norm(derivative - fixed_k[:, :, i]) / np.linalg.norm(derivative), 5 * error)

    def test_non_linear_lensing_transfers(self):
        # Transfer functions calculated only for non-linear lensing are also differentiated
        params = camb.set_params(**_base, lmax=500, lens_potential_accuracy=1)
        self.assertFalse(params.WantTransfer)
        base = camb.get_transfer_functions(params, only_time_sources=True)
        plus, minus = (camb.get_background(camb.set_params(**(_base | {"H0": h}), lmax=500)) for h in (67.8, 67.2))
        result = _derivs.scalar_derivatives(base, [plus], [minus], [0.3])
        self.assertTrue(result.T.size)
        self.assertTrue(np.abs(result.dT).max() > 0)
        self._check_base(base, result)

    def test_unsupported(self):
        for extra, name, message in (
            ({"omk": 0.01}, "H0", "flat"),
            ({"dark_energy_model": "fluid", "w": -1.0}, "w", "cosmological constant"),
            ({"mnu": 0.0}, "mnu", "massive neutrinos"),
        ):
            values = _base | extra
            steps = _steps[name]
            base = camb.get_transfer_functions(_params(extra), only_time_sources=True)
            plus, minus = (camb.get_background(_params(extra, **{name: values[name] + s * steps})) for s in (1, -1))
            with self.assertRaisesRegex(CAMBError, message):
                _derivs.scalar_derivatives(base, [plus], [minus], [steps])


if __name__ == "__main__":
    unittest.main()
