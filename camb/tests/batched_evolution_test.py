"""Tests of batched (vectorized over k modes) scalar evolution against single-mode evolution."""

import unittest
from ctypes import POINTER, byref, c_double, c_int

import numpy as np

import camb
from camb import reionization, sources, symbolic
from camb.baseconfig import CAMBError, camblib

_test_derivs = camblib.__handles_MOD_cambdata_testbatchedderivs
_test_derivs.restype = c_int
_batch_width = camblib.__handles_MOD_camb_batchwidth
_batch_width.restype = c_int

# Columns of the regimes array returned by TestBatchedDerivs (see equations_batch.f90)
REGIMES = [
    "uniform",
    "tight coupling",
    "mixed tight coupling",
    "high_ktau",
    "no_nu_multpoles",
    "no_phot_multpoles",
    "nu_fluid",
    "mixed nu_fluid",
    "has_nu_relativistic",
    "all nonrelativistic",
]

_pars = {"H0": 67.5, "ombh2": 0.022, "omch2": 0.122, "tau": 0.055, "As": 2e-9, "ns": 0.965}

_ede = {
    "dark_energy_model": "EarlyQuintessence",
    "m": 8e-53,
    "f": 0.05,
    "n": 3,
    "theta_i": 3.1,
    "use_zc": True,
    "zc": 3500,
    "fde_zc": 0.1,
}

# Dark energy and curvature models evolved in batches (with the dark energy perturbations of each mode evolved by the
# dark energy class, and k-dependent curvature factors in the hierarchies)
_models = {
    "ppf w0wa": {"dark_energy_model": "ppf", "w": -0.9, "wa": 0.1},
    "fluid cs2=0.1": {"dark_energy_model": "fluid", "w": -0.9, "wa": 0.05, "cs2": 0.1},
    "EDE": _ede,
    "omk=0.05": {"omk": 0.05},
    "omk=-0.01": {"omk": -0.01},
    "omk=-0.05": {"omk": -0.05},
}

# Further models only checked with the kernel test
_kernel_models = _models | {
    # w(a) = w + wa (1 - a) crosses -1 at a = 2/3
    "ppf crossing -1": {"dark_energy_model": "ppf", "w": -0.8, "wa": -0.6},
    "axion fluid": {"dark_energy_model": "AxionEffectiveFluid", "w_n": 0.5, "fde_zc": 0.05, "zc": 4000},
    "ppf omk=-0.05": {"dark_energy_model": "ppf", "w": -0.8, "wa": -0.6, "omk": -0.05},
    "fluid omk=-0.05": {"dark_energy_model": "fluid", "w": -0.9, "wa": 0.05, "cs2": 0.1, "omk": -0.05},
    "EDE omk=0.05": _ede | {"omk": 0.05},
    "Rayleigh": {"rayleigh": True},
    "Rayleigh without baryon effect": {"rayleigh": False},
    "Rayleigh omk=0.05": {"rayleigh": True, "omk": 0.05},
    "Rayleigh omk=-0.05": {"rayleigh": True, "omk": -0.05},
}


class BatchedEvolutionTest(unittest.TestCase):
    def setUp(self):
        self.batched = camb.config.batched_k_evolution

    def tearDown(self):
        camb.config.batched_k_evolution = self.batched

    @staticmethod
    def _kernel_errors(data, q, taus):
        # Returns (batchable, err_derivs, err_sources, regimes); raises CAMBError for invalid input or failed evolution
        P = POINTER(c_double)
        n = len(taus)
        err_derivs, err_sources = np.zeros(n), np.zeros(n)
        regimes = np.zeros((n, len(REGIMES)), dtype=np.int32)
        batchable = c_int(0)
        error = _test_derivs(
            byref(data),
            q.ctypes.data_as(P),
            taus.ctypes.data_as(P),
            byref(c_int(n)),
            err_derivs.ctypes.data_as(P),
            err_sources.ctypes.data_as(P),
            regimes.ctypes.data_as(POINTER(c_int)),
            byref(batchable),
        )
        if error:
            camb.config.check_global_error("TestBatchedDerivs")
        return bool(batchable.value), err_derivs, err_sources, regimes

    def test_kernel(self):
        # The scalar equations (equations_scalar.f90) are compiled for W = batch_width modes (derivs_batch) and
        # for W = 1 (derivs). Evolve batches of nearby modes and check the two give the same derivatives and sources
        # for each mode at many times, covering all approximation regimes
        width = _batch_width()
        taus = np.concatenate([np.geomspace(1, 300, 100), np.linspace(310, 13000, 30)])
        seen = np.zeros(len(REGIMES), dtype=bool)
        non_uniform = False
        tested = 0
        for mnu, mass_fractions in ((0.0, []), (0.06, []), (0.3, []), (0.2, [0.005, 0.25, 0.745])):
            pars = camb.set_params(mnu=mnu, num_massive_neutrinos=len(mass_fractions) or 1, lmax=2500, **_pars)
            if mass_fractions:
                # eigenstates with different masses, the lightest still relativistic at late times
                pars.nu_mass_eigenstates = len(mass_fractions)
                pars.nu_mass_numbers = [1] * len(mass_fractions)
                pars.nu_mass_degeneracies = [pars.nu_mass_degeneracies[0] / len(mass_fractions)] * len(mass_fractions)
                pars.nu_mass_fractions = mass_fractions
            data = camb.get_background(pars)
            # the more widely spaced modes change approximation at more different times, so are not always uniform
            batches = [(q0, 0.01) for q0 in (0.0005, 0.003, 0.03, 0.1, 0.5, 1, 3)] + [(q0, 0.08) for q0 in (0.05, 0.3)]
            for q0, spread in batches:
                q = q0 * (1 + spread * np.arange(width))
                batchable, err_derivs, err_sources, regimes = self._kernel_errors(data, q, taus)
                if not batchable:
                    continue  # modes that would not be evolved together
                tested += 1
                msg = f"mnu={mnu}, q={q0}, spread={spread}"
                self.assertLess(err_derivs.max(), 1e-13, msg)
                self.assertLess(err_sources.max(), 1e-9, msg)
                seen |= regimes.max(axis=0).astype(bool)
                non_uniform |= bool(np.any(regimes[:, 0] == 0))
        self.assertGreater(tested, 15)
        self.assertTrue(np.all(seen), [r for r, s in zip(REGIMES, seen) if not s])
        self.assertTrue(non_uniform)

    def test_kernel_models(self):
        # As test_kernel, for dark energy and non-flat models. The single-mode derivatives use the dark energy
        # class's PerturbedStressEnergy and PerturbationEvolve, the batched ones PerturbedStressEnergyModes and
        # PerturbationEvolveModes, so this also checks the overrides of those (e.g. for quintessence)
        width = _batch_width()
        taus = np.concatenate([np.geomspace(1, 300, 12), np.linspace(310, 13000, 12)])
        for name, extra in _kernel_models.items():
            baryon_effect = extra.get("rayleigh")
            extra = {key: value for key, value in extra.items() if key != "rayleigh"}
            pars = camb.set_params(mnu=0.06, lmax=2500, **_pars, **extra)
            if baryon_effect is not None:
                pars.set_rayleigh([143, 545], baryon_effect=baryon_effect)
            data = camb.get_background(pars)
            tested = 0
            uniform = False
            if pars.omk < 0:
                # closed: q R = nu is an integer; for nu = 3 the hierarchies stop at l=2 and the modes are not batched
                q = np.sqrt(data.curv) * (3 + np.arange(width))
                self.assertFalse(self._kernel_errors(data, q, taus)[0], name)
            spreads = [0.01]
            if "EDE" in name:
                # also modes as far apart as allowed in a batch, so that they can use different approximations for
                # the field perturbations at the same time
                spreads.append((1.25 ** (1 / (width - 1))) - 1)
            for q0 in (0.0005, 0.003, 0.03, 0.1, 0.5, 2):
                for spread in spreads:
                    q = q0 * (1 + spread) ** np.arange(width)
                    if pars.omk < 0:
                        # consecutive allowed values of nu (not batchable if the hierarchy lengths differ)
                        q = np.sqrt(data.curv) * (max(4, round(q0 / np.sqrt(data.curv))) + np.arange(width))
                    batchable, err_derivs, err_sources, regimes = self._kernel_errors(data, q, taus)
                    if not batchable:
                        continue
                    tested += 1
                    msg = f"{name}, q={q0}, spread={spread}"
                    self.assertLess(err_derivs.max(), 1e-13, msg)
                    self.assertLess(err_sources.max(), 1e-9, msg)
                    uniform |= bool(np.any(regimes[:, 0] == 1))
            self.assertGreaterEqual(tested, 4, name)
            # derivs_batch (rather than the mode by mode fallback) was tested
            self.assertTrue(uniform, name)
            if pars.omk >= 0:
                # modes spanning the largest batch k range, at times through the end of tight coupling, so that
                # some modes have ended tight coupling and others not (mixed)
                q = 0.3 * 1.25 ** (np.arange(width) / (width - 1))
                batchable, err_derivs, err_sources, regimes = self._kernel_errors(data, q, np.geomspace(1, 400, 80))
                self.assertTrue(batchable, name)
                self.assertLess(err_derivs.max(), 1e-13, name)
                self.assertLess(err_sources.max(), 1e-9, name)
                self.assertTrue(np.any(regimes[:, REGIMES.index("mixed tight coupling")]), name)

    def test_kernel_errors(self):
        # invalid input to the kernel test is an error, not an incompatible group of modes
        width = _batch_width()
        q = 0.1 * (1 + 0.01 * np.arange(width))
        taus = np.geomspace(1, 300, 5)
        data = camb.get_background(camb.set_params(lmax=2500, **_pars))
        self.assertTrue(self._kernel_errors(data, q, taus)[0])
        nan = np.array([np.nan])
        for bad_q, bad_taus in [
            (q, taus[::-1]),
            (q, taus[:0]),
            (q, taus * 1000),
            (-q[::-1], taus),
            (q[::-1], taus),
            (q, np.array([0.0005])),  # before the start of the evolution
            (q, nan),
            (q * nan, taus),
            (q, np.append(taus[:1], np.inf)),
        ]:
            with self.assertRaises(CAMBError):
                self._kernel_errors(data, bad_q.copy(), bad_taus.copy())
        # closed models: q R = nu must be >= 3
        data = camb.get_background(camb.set_params(lmax=2500, omk=-0.05, **_pars))
        for nu in ([2, 3, 4, 5], [0.5, 0.6, 0.7, 0.8]):
            with self.assertRaises(CAMBError):
                self._kernel_errors(data, np.sqrt(data.curv) * np.array(nu, dtype=float), taus)
        # batched evolution turned off
        data = camb.get_background(camb.set_params(lmax=2500, **_pars))
        camb.config.batched_k_evolution = False
        with self.assertRaises(CAMBError):
            self._kernel_errors(data, q, taus)

    def _results(self, batched, pars):
        camb.config.batched_k_evolution = batched
        return camb.get_results(pars)

    def _compare_cmb(self, res, lmax, rtol=1e-4):
        cls = [r.get_lensed_scalar_cls(CMB_unit="muK")[2:lmax] for r in res]
        for i, name in enumerate(["TT", "EE"]):
            np.testing.assert_allclose(cls[1][:, i], cls[0][:, i], rtol=rtol, err_msg=name)
        te_err = np.abs(cls[1][:, 3] - cls[0][:, 3]) / np.sqrt(cls[0][:, 0] * cls[0][:, 1])
        self.assertLess(te_err.max(), rtol)
        pp = [r.get_lens_potential_cls()[2:lmax, 0] for r in res]
        np.testing.assert_allclose(pp[1], pp[0], rtol=rtol)

    def test_results(self):
        # CMB only, default accuracy
        pars = camb.set_params(mnu=0.06, lmax=2500, **_pars)
        self._compare_cmb([self._results(b, pars) for b in (False, True)], 2500)
        # CMB and matter power
        pars.set_matter_power(redshifts=[0, 1], kmax=5)
        res = [self._results(b, pars) for b in (False, True)]
        self._compare_cmb(res, 2500)
        pk = [r.get_matter_power_spectrum(minkh=1e-4, maxkh=4, npoints=100)[2] for r in res]
        np.testing.assert_allclose(pk[1], pk[0], rtol=1e-4)
        self.assertFalse(np.array_equal(pk[1], pk[0]), "batched_k_evolution has no effect")

    def test_transfer_no_late_rad_truncation(self):
        # Photon and massless neutrino hierarchies evolved to the end: all transfer functions at low k (where
        # none crosses zero) should agree to well within the accuracy of the calculation (for the photon
        # density, which is not important today, the integration tolerance)
        pars = camb.set_params(mnu=0.06, lmax=2000, **_pars)
        pars.DoLateRadTruncation = False
        pars.set_matter_power(redshifts=[0, 2], kmax=5)
        trans = [self._results(b, pars).get_matter_transfer_data() for b in (False, True)]
        low_k = trans[0].q < 0.01
        for i, name in enumerate(camb.model.transfer_names):
            single, batched = (t.transfer_data[i, low_k] for t in trans)
            # v_b - v_c is a small difference of nearly equal velocities on large scales
            # and delta_photon can be close to crossing zero
            atol = {"v_baryon_cdm": 1e-5, "delta_photon": 1e-9}.get(name, 0) * np.max(np.abs(single))
            rtol = 5e-4 if name == "delta_photon" else 3e-5
            np.testing.assert_allclose(batched, single, rtol=rtol, atol=atol, err_msg=name)

    def test_low_accuracy(self):
        # Very low accuracy settings must still give sensible results with and without batching (the photon
        # hierarchy must not be dropped before tight coupling and recombination have ended)
        for accuracy in ({"AccuracyBoost": 0.3}, {"TimeSwitchBoost": 0.2}):
            pars = camb.set_params(mnu=0.06, lmax=1500, **_pars)
            for name, value in accuracy.items():
                setattr(pars.Accuracy, name, value)
            cls = [self._results(b, pars).get_unlensed_scalar_cls(CMB_unit="muK")[2:1500, 0] for b in (False, True)]
            for cl in cls:
                self.assertTrue(np.all(np.isfinite(cl)) and np.all(cl > 0), accuracy)
            np.testing.assert_allclose(cls[1], cls[0], rtol=2e-3, err_msg=str(accuracy))

    def test_switch_times(self):
        # Each mode makes its switches at its own times: stopping for a switch of another mode of the batch must not
        # move them (previously 1e-3 errors in single modes with switch times close together). Massless neutrinos, as
        # the modes of a batch change to the massive neutrino fluid at the same time at high k
        pars = camb.set_params(mnu=0, WantCls=False, redshifts=[0], kmax=2, **dict(_pars, ombh2=0.05, omch2=0.1))
        pars.Accuracy.TimeSwitchBoost = 0.05
        trans = [self._results(b, pars).get_matter_transfer_data().transfer_data[6, :, 0] for b in (False, True)]
        np.testing.assert_allclose(trans[1], trans[0], rtol=1e-5)
        # below that k each mode also changes to the fluid at its own time
        pars.set_cosmology(H0=67.5, ombh2=0.05, omch2=0.1, mnu=0.06)
        pars.Transfer.kmax = 0.15
        trans = [self._results(b, pars).get_matter_transfer_data().transfer_data[6, :, 0] for b in (False, True)]
        np.testing.assert_allclose(trans[1], trans[0], rtol=1e-5)
        # The photon hierarchy is kept until each mode's own tight coupling ends, also for modes given the variables
        # without tight coupling because another mode of the batch has ended it (reionization starting early)
        pars = camb.set_params(lmax=1500, DoLensing=False, **dict(_pars, ombh2=0.05, omch2=0.1))
        pars.Reion = reionization.TanhReionization(use_optical_depth=False, redshift=10.0, delta_redshift=155.0)
        pars.Accuracy.TimeSwitchBoost = 0.05
        data = camb.get_background(pars)
        regimes = self._kernel_errors(data, 0.07 * (1 + 0.04 * np.arange(_batch_width())), np.linspace(150, 400, 60))[3]
        tight, no_phot = REGIMES.index("tight coupling"), REGIMES.index("no_phot_multpoles")
        self.assertFalse(np.any(regimes[:, tight] & regimes[:, no_phot]))

    def test_results_models(self):
        # Batched and single-mode results for dark energy and non-flat models
        for name, extra in _models.items():
            pars = camb.set_params(mnu=0.06, lmax=2000, **_pars, **extra)
            # CMB only, default accuracy: differences up to ~1e-4 (fluid TT, TE). Early quintessence EE at
            # l ~ 30-70 changes by ~1.5e-3, within the ~5e-3 integration error of the single-mode result there (also
            # changed by 7e-4 by IntTolBoost = 1.02 without batching)
            res = [self._results(b, pars) for b in (False, True)]
            self._compare_cmb(res, 2000, rtol=5e-3 if name == "EDE" else 3e-4)
            # With matter power, which makes the integration tolerance 10 times smaller on large scales
            pars.set_matter_power(redshifts=[0, 1], kmax=2)
            res = [self._results(b, pars) for b in (False, True)]
            # early quintessence results are sensitive at ~5e-5 to the integration steps (also without batching)
            # (others agree to about the integration tolerance)
            self._compare_cmb(res, 2000, rtol=1e-4 if name == "EDE" else 3e-5)
            pk = [r.get_matter_power_spectrum(minkh=1e-4, maxkh=1.5, npoints=50)[2] for r in res]
            np.testing.assert_allclose(pk[1], pk[0], rtol=1e-4 if name == "EDE" else 3e-5, err_msg=name)

    @staticmethod
    def _evolved_recombination_pars(spin_temperature=False, line_reionization=False, **kwargs):
        # Perturbations of x_e and the matter temperature evolved, with a 21cm window
        pars = camb.set_params(**({"mnu": 0.06, "DoLensing": False} | _pars | kwargs))
        pars.Evolve_delta_xe = True
        pars.Evolve_delta_Ts = spin_temperature
        pars.SourceWindows = [sources.GaussianSourceWindow(redshift=50, source_type="21cm", sigma=0.03)]
        pars.SourceTerms.line_reionization = line_reionization
        return pars

    def test_kernel_recombination(self):
        # Evolved recombination and 21cm perturbations
        width = _batch_width()
        for options in ({}, {"line_reionization": True}, {"spin_temperature": True}):
            data = camb.get_background(self._evolved_recombination_pars(lmax=600, **options))
            if "spin_temperature" in options:
                # stiff, so only just into the evolution of the matter and spin temperatures (from z=900)
                taus = np.linspace(200, data.conformal_time(880), 10)
            else:
                taus = np.concatenate([np.geomspace(1, 300, 15), np.linspace(310, 13000, 15)])
            for q0 in (0.003, 0.03, 0.2):
                q = q0 * (1 + 0.001 * np.arange(width))
                batchable, err_derivs, err_sources, regimes = self._kernel_errors(data, q, taus)
                msg = f"{options}, q={q0}"
                self.assertTrue(batchable, msg)
                self.assertTrue(np.any(regimes[:, 0]), msg)
                self.assertLess(err_derivs.max(), 1e-13, msg)
                self.assertLess(err_sources.max(), 1e-9, msg)

    def test_results_recombination(self):
        pars = camb.set_params(mnu=0.06, lmax=2000, **_pars)
        pars.Evolve_delta_xe = True
        self._compare_cmb([self._results(b, pars) for b in (False, True)], 2000)
        pars.set_matter_power(redshifts=[0, 30], kmax=2)
        res = [self._results(b, pars) for b in (False, True)]
        self._compare_cmb(res, 2000, rtol=3e-5)
        pk = [r.get_matter_power_spectrum(minkh=1e-4, maxkh=1.5, npoints=50)[2] for r in res]
        np.testing.assert_allclose(pk[1], pk[0], rtol=3e-5)

        # 21cm, including the source from the photon quadrupole, and scattering at reionization. Transfer outputs
        # include a time before the matter temperature is evolved
        for line_reionization in (False, True):
            pars = self._evolved_recombination_pars(lmax=60, max_eta_k=1000, line_reionization=line_reionization)
            pars.SourceTerms.limber_windows = False
            pars.SourceTerms.line_phot_quadrupole = True
            pars.set_matter_power(redshifts=[0, 50, 1000], kmax=0.5)
            res = [self._results(b, pars) for b in (False, True)]
            cls = [r.get_cmb_unlensed_scalar_array_dict(lmax=60) for r in res]
            for key in ("TxT", "ExE", "W1xW1"):
                atol = 2e-5 * cls[0][key].max()  # steeply falling tail of 21cm polarization
                np.testing.assert_allclose(cls[1][key][2:], cls[0][key][2:], rtol=1e-4, atol=atol, err_msg=key)
            transfers = [r.get_matter_transfer_data().transfer_data for r in res]
            self.assertTrue(np.all(np.isfinite(transfers)))
            scale = np.abs(transfers[0]).max(axis=1, keepdims=True)
            self.assertLess(np.max(np.abs(transfers[1] - transfers[0]) / np.where(scale > 0, scale, 1)), 1e-4)

    def test_results_custom_sources(self):
        pars = camb.set_params(mnu=0.06, lmax=600, DoLensing=False, **_pars)
        pars.SourceWindows = [sources.GaussianSourceWindow(redshift=1, source_type="counts", sigma=0.1)]
        pars.set_custom_scalar_sources(
            [sum(symbolic.get_scalar_temperature_sources()), symbolic.Delta_c],
            source_names=["T2", "cdm"],
            source_ell_scales={"T2": 0},
        )
        cls = [self._results(b, pars).get_cmb_unlensed_scalar_array_dict(lmax=600) for b in (False, True)]
        for key in ("TxT", "T2xT2", "cdmxcdm", "W1xW1"):
            np.testing.assert_allclose(cls[1][key][2:], cls[0][key][2:], rtol=2e-4, err_msg=key)
        np.testing.assert_allclose(cls[1]["T2xT2"][2:], cls[1]["TxT"][2:], rtol=5e-3)

    def test_results_rayleigh(self):
        for omk in (0, -0.02):
            pars = camb.set_params(mnu=0.06, lmax=1500, omk=omk, **_pars)
            pars.set_rayleigh([217, 545])
            cls = [self._results(b, pars).get_cmb_unlensed_scalar_array_dict(lmax=1500) for b in (False, True)]
            for key in ("TxT", "ExE", "R1TxR1T", "R1ExR1E", "R2TxR2T", "R2ExR2E"):
                np.testing.assert_allclose(cls[1][key][2:], cls[0][key][2:], rtol=3e-4, err_msg=f"{omk} {key}")
            for key, X, Y in (
                ("TxR2T", "TxT", "R2TxR2T"),
                ("ExR2E", "ExE", "R2ExR2E"),
                ("R1TxR2E", "R1TxR1T", "R2ExR2E"),
            ):
                scale = np.sqrt(cls[0][X] * cls[0][Y])[2:]
                self.assertLess(np.max(np.abs(cls[1][key] - cls[0][key])[2:] / scale), 3e-4, f"{omk} {key}")


if __name__ == "__main__":
    unittest.main()
