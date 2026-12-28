import os
import platform
import subprocess
import sys
import tempfile
import textwrap
import unittest

import numpy as np
from scipy.interpolate import CubicSpline

try:
    import camb
    from camb import bispectrum, check_accuracy, recombination, sources
except ImportError:
    sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
    import camb
    from camb import bispectrum, check_accuracy, recombination, sources


def _planck_recfast_set_params(**kwargs):
    kwargs.setdefault("recfast_approx_model", recombination.recfast_planck)
    return camb.set_params(**kwargs)


def _accuracy_failure_message(comparison):
    rows = check_accuracy.comparison_rows(comparison)
    failures = [row for row in rows if not row.passed]
    if not failures:
        return "accuracy comparison passed"
    return "\n".join(
        f"{row.quantity} {row.range_label}: max={row.max_abs:.4g}, tolerance={row.tolerance:.4g}, L={row.location}"
        for row in failures
    )


def _standard_model(omk=0, lmax=None, lens_potential_accuracy=None, matter_power=False):
    params = _planck_recfast_set_params(
        H0=67.5,
        ombh2=0.022,
        omch2=0.122,
        omk=omk,
        mnu=0.06,
        tau=0.054,
        As=2.1e-9,
        ns=0.965,
    )
    params.set_dark_energy(w=-0.95, wa=0.15, dark_energy_model="ppf")
    if matter_power:
        params.set_matter_power(redshifts=[0.0, 0.5, 1.0], kmax=2.0, silent=True)
    if lmax is not None:
        lens_accuracy = 0 if lens_potential_accuracy is None else lens_potential_accuracy
        params.set_for_lmax(lmax, lens_potential_accuracy=lens_accuracy)
    return params


def _early_quintessence_zc_model(lmax):
    params = _planck_recfast_set_params(
        ombh2=0.022,
        omch2=0.122,
        thetastar=0.01044341764253,
        tau=0.054,
        As=2.1e-9,
        ns=0.965,
        dark_energy_model="EarlyQuintessence",
        m=8e-53,
        f=0.05,
        n=3,
        theta_i=3.1,
        use_zc=True,
        zc=1e4,
        fde_zc=0.1,
    )
    params.set_for_lmax(lmax, lens_potential_accuracy=2)
    return params


class CambSlowTest(unittest.TestCase):
    def test_high_l_lensing_accuracy_and_near_flat_continuity(self):
        lmax = 4000
        lens_potential_accuracy = 8

        accuracy_result = check_accuracy.compare_params_accuracy(
            _standard_model(matter_power=True),
            lmax=lmax,
            set_for_lmax=lmax,
            lens_potential_accuracy=lens_potential_accuracy,
        )
        self.assertTrue(
            accuracy_result.comparison.passed,
            _accuracy_failure_message(accuracy_result.comparison),
        )

        flat_cls = camb.get_results(
            _standard_model(lmax=lmax, lens_potential_accuracy=lens_potential_accuracy)
        ).get_total_cls(
            lmax,
        )
        ell = np.arange(lmax + 1)
        min_ell = 2
        spectra_slice = slice(min_ell, lmax + 1)
        high_tt_slice = slice(20, lmax + 1)

        for omk in (-1e-6, 1e-6):
            near_flat_cls = camb.get_results(
                _standard_model(omk=omk, lmax=lmax, lens_potential_accuracy=lens_potential_accuracy)
            ).get_total_cls(lmax)

            with np.errstate(divide="ignore", invalid="ignore"):
                low_tt_delta = (near_flat_cls[min_ell:20, 0] - flat_cls[min_ell:20, 0]) / flat_cls[min_ell:20, 0]
            np.testing.assert_allclose(low_tt_delta, 0, atol=1.1e-3)
            np.testing.assert_allclose(
                near_flat_cls[high_tt_slice, 0],
                flat_cls[high_tt_slice, 0],
                rtol=1e-3,
            )
            np.testing.assert_allclose(
                near_flat_cls[spectra_slice, 1],
                flat_cls[spectra_slice, 1],
                rtol=1e-3,
            )
            np.testing.assert_allclose(
                near_flat_cls[spectra_slice, 2],
                flat_cls[spectra_slice, 2],
                rtol=1e-3,
            )
            te_delta = check_accuracy.normalized_te_delta(near_flat_cls, flat_cls)
            np.testing.assert_allclose(te_delta[ell >= min_ell], 0, atol=1e-3)

    def test_high_lmax_with_windows(self):
        # CMB spectra should not depend on whether there are source windows
        spectra = []
        for windows in ([], [sources.GaussianSourceWindow(redshift=1, source_type="counts", sigma=0.2)]):
            pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.12, As=2e-9, ns=0.965, tau=0.055, lmax=5500)
            pars.set_for_lmax(5500, lens_potential_accuracy=1)
            pars.SourceWindows = windows
            spectra.append(camb.get_results(pars).get_unlensed_scalar_cls(5500)[2:, :2])
        np.testing.assert_allclose(spectra[1], spectra[0], rtol=2e-3)

    def test_custom_source_with_nearby_window(self):
        # Magnification of a nearby window needs very high k, which must not be used for everything else
        from camb import symbolic

        pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.12, As=2e-9, ns=0.965, tau=0.055, lmax=1000)
        pars.set_for_lmax(1000, lens_potential_accuracy=0)
        pars.SourceWindows = [
            sources.GaussianSourceWindow(redshift=0.05, source_type="counts", sigma=0.02, dlog10Ndm=0.2)
        ]
        ref = camb.get_results(pars).get_source_cls_dict()
        pars.set_custom_scalar_sources([symbolic.Delta_c], source_names=["dc"])
        cls = camb.get_results(pars).get_source_cls_dict()
        np.testing.assert_allclose(cls["W1xW1"][2:], ref["W1xW1"][2:], rtol=1e-3)

    def test_custom_source_without_cmb(self):
        # Not using the CMB spectra should not change the range of the integrals for custom sources
        from camb import symbolic

        outputs = []
        for want_cmb in (True, False):
            pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.12, lmax=5500, DoLensing=False, Want_CMB=want_cmb)
            pars.SourceWindows = [sources.GaussianSourceWindow(redshift=1.0, sigma=0.1, source_type="counts")]
            pars.set_custom_scalar_sources([symbolic.Delta_c], source_names=["dc"])
            cls = camb.get_results(pars).get_cmb_unlensed_scalar_array_dict(lmax=5500)["dcxdc"]
            outputs.append(cls[[1000, 3000, 5000, 5500]])
        np.testing.assert_allclose(outputs[1], outputs[0], rtol=3e-3)

    def test_cl_interpolation_high_damping(self):
        # Damping much larger than the template used to interpolate C_L (see testClInterpolation), so that a linear fit to
        # its amplitude becomes negative
        spectra = []
        for l_sample_boost in (1, 50):
            pars = camb.set_params(
                H0=67, ombh2=0.008, omch2=0.12, As=2.1e-9, ns=0.96, tau=0.06, lmax=5500, DoLensing=False
            )
            pars.Accuracy.lSampleBoost = l_sample_boost
            spectra.append(camb.get_results(pars).get_unlensed_scalar_cls(5500)[4000:, :2])
        rms = np.sqrt(np.mean((spectra[0] / spectra[1] - 1) ** 2, axis=0))
        self.assertLess(rms[0], 2e-3)
        self.assertLess(rms[1], 1e-3)

    def test_early_quintessence_zc(self):
        lmax = 3000
        ells = np.array([2, 30, 200, 800, 1500, 2200, 3000])

        params = _early_quintessence_zc_model(lmax)
        initial_f = params.DarkEnergy.f
        initial_m = params.DarkEnergy.m
        check_accuracy.apply_accuracy_settings(
            params,
            check_accuracy.DEFAULT_ACCURACY_SETTINGS,
            boost_from_raw=True,
        )

        results = camb.get_results(params)
        cls = results.get_total_cls(lmax, CMB_unit="muK")[ells]

        expected_cls = np.array(
            [
                [1105.0016510526261, 0.03111976839510446, 1.753251980666123e-06, 2.521256075517178],
                [1076.1765224859876, 0.0224910163509704, 0.0002762988063781705, 1.8907461741319163],
                [5777.3642922583995, 0.7151774936331627, 0.013665208075925766, -13.43147679394134],
                [2495.9189657599286, 15.806236831434676, 0.0877862975850047, -90.24625061373143],
                [643.0192680320667, 12.440904262088619, 0.07388699839938363, 0.1525384514202076],
                [130.49397589760747, 5.664225842850738, 0.038251877289560934, -3.490554114746401],
                [25.104836376373342, 0.852338059454618, 0.01772098893657304, -1.486892042738704],
            ]
        )
        np.testing.assert_allclose(cls[:, :3], expected_cls[:, :3], rtol=5e-4, atol=5e-8)
        te_delta = check_accuracy.normalized_te_delta(cls, expected_cls)
        np.testing.assert_allclose(te_delta, 0, atol=5e-4)

        dark_energy = results.Params.DarkEnergy
        self.assertGreater(abs(np.log(dark_energy.f / initial_f)), 0.1)
        self.assertGreater(abs(np.log(dark_energy.m / initial_m)), 1.0)
        expected_dark_energy = {
            "f": 0.07349221972666477,
            "m": 2.1483953997035872e-54,
        }
        for name, expected_value in expected_dark_energy.items():
            self.assertAlmostEqual(getattr(dark_energy, name), expected_value, delta=5e-5 * abs(expected_value))
        # zc and fde_zc are inputs; the background table should peak there (zc to the table resolution)
        fde = np.array(dark_energy.fde)
        self.assertAlmostEqual(fde.max(), 0.1, delta=1e-5)
        self.assertAlmostEqual(1 / dark_energy.sampled_a[np.argmax(fde)] - 1, 1e4, delta=50)

        derived = results.get_derived_params()
        expected_derived = {
            "DAstar": 13.5847529925169,
            "age": 13.254696944583115,
            "rstar": 141.87138736227615,
            "thetastar": 1.0443427822384799,
            "zstar": 1090.734575366141,
        }
        for name, expected_value in expected_derived.items():
            self.assertAlmostEqual(derived[name], expected_value, delta=5e-5 * abs(expected_value))

    def test_memory(self):
        # Memory in use must not grow over repeated calls (mainly to detect compiler bugs). This uses a new process, as otherwise leaks can go into
        # memory freed by earlier tests, with glibc set to return freed memory immediately (peak memory is no use, as
        # it can include use before the loop).
        if platform.system() != "Windows":
            code = textwrap.dedent("""
                import gc, os, resource, subprocess
                import camb

                def memory():
                    # Current resident memory in MB
                    if os.path.exists("/proc/self/statm"):
                        with open("/proc/self/statm") as f:
                            return int(f.read().split()[1]) * resource.getpagesize() / 1024**2
                    return int(subprocess.check_output(["ps", "-o", "rss=", "-p", str(os.getpid())])) / 1024

                for i in range(25):
                    if i == 5:
                        start = memory()
                    pars = camb.CAMBparams()
                    pars.set_cosmology(H0=70, ombh2=0.022, omch2=0.12, mnu=0.06, omk=0, tau=0.17)
                    results = camb.get_results(pars)
                    del pars, results
                    gc.collect()
                print(memory() - start)
            """)
            env = os.environ | {
                "MALLOC_TRIM_THRESHOLD_": "0",
                "MALLOC_TOP_PAD_": "0",
                "MALLOC_MMAP_THRESHOLD_": "65536",
            }
            package_dir = os.path.dirname(os.path.dirname(os.path.abspath(camb.__file__)))
            output = subprocess.check_output([sys.executable, "-c", code], env=env, cwd=package_dir, text=True)
            self.assertLess(float(output.split()[-1]), 1, "Apparent memory leak (MB increase over 20 calls)")

        camb.free_global_memory()

    def testSymbolic(self):
        import sympy

        import camb.symbolic as s

        monopole_source, ISW, doppler, quadrupole_source = s.get_scalar_temperature_sources()
        temp_source = monopole_source + ISW + doppler + quadrupole_source

        pars = _planck_recfast_set_params(H0=67.5, ombh2=0.022, omch2=0.122, As=2e-9, ns=0.95, omk=0.1)
        data = camb.get_background(pars)
        tau = np.linspace(1, 1200, 300)
        ks = [0.001, 0.05, 1]
        monopole2 = s.make_frame_invariant(s.newtonian_gauge(monopole_source), "Newtonian")
        Delta_c_N = s.make_frame_invariant(s.Delta_c, "Newtonian")
        Delta_c_N2 = s.make_frame_invariant(s.synchronous_gauge(Delta_c_N), "CDM")
        ev = data.get_time_evolution(
            ks,
            tau,
            ["delta_photon", s.Delta_g, Delta_c_N, Delta_c_N2, monopole_source, monopole2, temp_source, "T_source"],
        )
        self.assertTrue(np.allclose(ev[:, :, 0], ev[:, :, 1]))
        self.assertTrue(np.allclose(ev[:, :, 2], ev[:, :, 3]))
        self.assertTrue(np.allclose(ev[:, :, 4], ev[:, :, 5]))
        self.assertTrue(np.allclose(ev[:, :, 6], ev[:, :, 7]))
        ev = data.get_time_evolution(ks, tau, ["Psi_N", "Phi_N", s.k**2 * s.Psi_N, s.k**2 * s.Phi_N])
        self.assertTrue(np.allclose(ev[:, :, 0], ev[:, :, 2]))
        self.assertTrue(np.allclose(ev[:, :, 1], ev[:, :, 3]))

        pars = _planck_recfast_set_params(H0=67.5, ombh2=0.022, omch2=0.122, As=2e-9, ns=0.95)
        pars.set_accuracy(lSampleBoost=2)
        try:
            pars.set_custom_scalar_sources(
                [monopole_source + ISW + doppler + quadrupole_source, s.scalar_E_source],
                source_names=["T2", "E2"],
                source_ell_scales={"E2": 2},
            )
            data = camb.get_results(pars)
            dic = data.get_cmb_unlensed_scalar_array_dict(CMB_unit="muK")
            self.assertTrue(np.all(np.abs(dic["T2xT2"][2:2000] / dic["TxT"][2:2000] - 1) < 1e-3))
            self.assertTrue(np.all(np.abs(dic["TxT2"][2:2000] / dic["TxT"][2:2000] - 1) < 1e-3))
            # default interpolation errors much worse for E
            self.assertTrue(np.all(np.abs(dic["E2xE2"][10:2000] / dic["ExE"][10:2000] - 1) < 2e-3))
            self.assertTrue(np.all(np.abs(dic["E2xE"][10:2000] / dic["ExE"][10:2000] - 1) < 2e-3))
            dic1 = data.get_cmb_power_spectra(CMB_unit="muK")
            self.assertTrue(np.allclose(dic1["unlensed_scalar"][2:2000, 1], dic["ExE"][2:2000]))
        finally:
            pars.set_accuracy(lSampleBoost=1)

        # Piecewise conditions on time and curvature (K must not be confused with the wavenumber k in Fortran)
        pars = _planck_recfast_set_params(H0=67.5, ombh2=0.022, omch2=0.122, omk=0.05)
        data = camb.get_background(pars)
        conditions = [s.K < 0, s.K > 0, s.K_fac > 1, s.a < sympy.Rational(1, 31), 1 / s.a - 1 <= 30]
        sources = [sympy.Piecewise((s.Delta_g, condition), (0, True)) for condition in conditions]
        ev = data.get_time_evolution(0.05, [300, 5000], [s.Delta_g, *sources])
        for i, expected in enumerate([[1, 1], [0, 0], [1, 1], [1, 0], [0, 1]]):
            np.testing.assert_allclose(ev[:, i + 1], ev[:, 0] * expected, rtol=1e-6, err_msg=str(conditions[i]))

        s.internal_consistency_checks()

    def test_extra_EmissionAnglePostBorn(self):
        from camb import emission_angle, postborn

        pars = _planck_recfast_set_params(H0=67.5, ombh2=0.022, omch2=0.122, As=2e-9, ns=0.95, tau=0.055)
        BB = emission_angle.get_emission_delay_BB(pars, lmax=1000)
        self.assertAlmostEqual(BB(80) * 2 * np.pi / 80 / 81.0, 1.1218e-10, delta=1e-13)  # type: ignore

        Bom = postborn.get_field_rotation_BB(pars, lmax=1000)
        self.assertAlmostEqual(Bom(100) * 2 * np.pi / 100 / 101.0, 1.6717e-11, delta=2e-14)  # type: ignore

    def test_emission_and_rotation_options(self):
        from camb import emission_angle, postborn

        # rotation B modes do not depend on the output range
        pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, tau=0.055)
        BB = [postborn.get_field_rotation_BB(pars, lmax=lmax)(85) for lmax in (100, 1000)]
        self.assertAlmostEqual(BB[0] / BB[1], 1, delta=1e-3)
        # output range not on the default L sampling
        BB = [postborn.get_field_rotation_BB(pars, lmax=lmax)(2900) for lmax in (2900, 5000)]
        self.assertAlmostEqual(BB[0] / BB[1], 1, delta=5e-3)
        # no reionization
        pars.set_cosmology(H0=67.5, ombh2=0.022, omch2=0.122, tau=0)
        BB = emission_angle.get_emission_delay_BB(pars, kmax=2, lmax=300, non_linear=False, lsamp=[10, 30, 80, 120])
        self.assertAlmostEqual(BB(80) / 1.2123e-7, 1, delta=1e-3)

    def test_extra_field_rotation_power(self):
        from camb import postborn

        pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, As=2.1e-9, ns=0.965, tau=0.055, mnu=0.06)
        Ls = np.array([2, 10, 100, 1000])
        lsamp, full = postborn.get_field_rotation_power(pars, lsamp=Ls, lmax=5000)
        self.assertTrue(np.array_equal(lsamp, Ls))
        # full-sky values from direct sums over all pairs of lenses, with fine sampling in distance. The coupling
        # for the curl of the deflection was checked with ray tracing.
        np.testing.assert_allclose(full, [4.642e-14, 6.291e-13, 8.100e-12, 5.001e-12], rtol=3e-3)
        magnification = postborn.get_field_rotation_power(pars, lsamp=Ls, lmax=5000, definition="magnification")[1]
        np.testing.assert_allclose(magnification, [4.496e-14, 6.238e-13, 8.097e-12, 5.001e-12], rtol=3e-3)
        # flat-sky values from the angular integrals used up to v2.0.5, with acc=3
        flat = postborn.get_field_rotation_power(pars, lsamp=Ls, flat=True)[1]
        np.testing.assert_allclose(flat, [2.828e-14, 5.462e-13, 7.912e-12, 4.980e-12], rtol=3e-3)
        # matter power cut below lmax; very nearby source, against direct sums
        low_k = postborn.get_field_rotation_power(pars, lsamp=Ls, kmax=1)[1]
        np.testing.assert_allclose(low_k[:3], full[:3], rtol=0.02)
        near = postborn.get_field_rotation_power(pars, lsamp=Ls[2:], lmax=5000, z_source=0.01)[1]
        np.testing.assert_allclose(near, [3.213e-23, 3.953e-25], rtol=3e-3)
        for definition, expected in [("curl", 2.6663e-21), ("magnification", 1.0971e-22)]:
            power = postborn.get_field_rotation_power(pars, lsamp=[2], lmax=5000, z_source=0.01, definition=definition)
            np.testing.assert_allclose(power[1], expected, rtol=3e-3)
        # no power (rather than negative) if there is none at l > L / 2
        near = postborn.get_field_rotation_power(pars, lsamp=Ls[2:], z_source=0.001)[1]
        self.assertTrue(near[0] > 0 and near[1] == 0)
        with self.assertRaises(ValueError):
            postborn.get_field_rotation_power(pars, lsamp=[-1])
        with self.assertRaises(ValueError):
            postborn.get_field_rotation_power(pars, lsamp=Ls, definition="other")
        # any order and non-integer L
        mixed = postborn.get_field_rotation_power(pars, lsamp=np.array([100.5, 101, 100]))[1]
        np.testing.assert_allclose(mixed[0], (mixed[1] + mixed[2]) / 2)
        # non-flat models, from direct integrals over the comoving angular diameter distance
        for omk, expected in [(-0.05, [6.250e-14, 1.0982e-11]), (0.05, [3.512e-14, 6.087e-12])]:
            pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, As=2.1e-9, ns=0.965, tau=0.055, mnu=0.06, omk=omk)
            np.testing.assert_allclose(postborn.get_field_rotation_power(pars, lsamp=[2, 100])[1], expected, rtol=3e-3)

    def test_bispectrum_options(self):
        pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, tau=0.06, ns=0.965, As=2e-9, lmax=300)

        def get(params=pars, **options):
            return bispectrum.get_bispectrum(params, options, output_root=None)

        with self.assertRaises(camb.CAMBError):
            get(Slice_Base_L=352, deltas=[0])  # less than max_l, but larger than the maximum of the lensed spectra

        with self.assertRaises(camb.CAMBValueError):
            get(DoFisher=True, FisherNoise=np.inf)

        # Invalid options in .ini files give errors rather than ending the process
        with tempfile.TemporaryDirectory() as tmp:
            ini_file = os.path.join(tmp, "test.ini")
            pars.write_ini(ini_file)
            with open(ini_file, encoding="utf-8") as f:
                ini = f.read()
            slice_ini = "do_lensing_bispectrum = T\nbispectrum_nfields = 2\nbispectrum_ndelta = 1\n"
            for options, message in {
                "bispectrum_slice_base_L = 10\nbispectrum_delta(1) = 1": "even parity",
                "bispectrum_slice_base_L = 10\nbispectrum_delta(1) = -2": "negative",
                "bispectrum_do_fisher = T\nbispectrum_fisher_noise = -1": "negative",
            }.items():
                with open(ini_file, "w", encoding="utf-8") as f:
                    f.write(f"{ini}\noutput_root = {os.path.join(tmp, 'test')}\n{slice_ini}{options}\n")
                with self.assertRaisesRegex(camb.CAMBError, message):
                    camb.run_ini(ini_file, no_validate=True)

        with self.assertRaises(camb.CAMBValueError):
            _ = get(Slice_Base_L=10, deltas=[0]).sigma  # no Fisher results without DoFisher

        # For odd l1 + l2 + l3 the 3j symbol is antisymmetric, so these change sign if two (l, field) are exchanged
        odd = get(Slice_Base_L=5, deltas=[0], do_parity_odd=True).slices["lensing"][0, 100]
        self.assertGreater(np.max(np.abs(odd)), 0)
        np.testing.assert_allclose(odd, -np.swapaxes(odd, 1, 2), atol=1e-10 * np.max(np.abs(odd)))

        # Fisher matrices should not depend on whether or which slices are calculated, nor slices on Fisher matrices
        fisher = {"DoFisher": True, "FisherNoise": 1e-3, "FisherNoisePol": 1e-3, "FisherNoiseFwhmArcmin": 1000}
        no_slice = get(**fisher)
        self.assertTrue(np.isfinite(no_slice.fisher[0, 0]))
        for base in (171, 300, 324):
            result = get(Slice_Base_L=base, deltas=[base % 2], **fisher)
            np.testing.assert_allclose(result.fisher, no_slice.fisher, rtol=1e-8)
            np.testing.assert_allclose(result.LensingFisherWithVariance, no_slice.LensingFisherWithVariance, rtol=1e-8)
            only_slice = get(Slice_Base_L=base, deltas=[base % 2]).slices["lensing"]
            np.testing.assert_allclose(result.slices["lensing"], only_slice, rtol=1e-8)
            self.assertEqual(bool(np.any(only_slice)), base <= 300)
        # Reference values are from an exact sum over l1, l2 and l3 in Python, with noise also in the lensing variance
        noisy = get(DoFisher=True, FisherNoise=1e-4, FisherNoisePol=3e-4, params=pars.copy().set_for_lmax(600))
        self.assertEqual(noisy.lmax, 650)
        np.testing.assert_allclose([noisy.fisher[0, 0], noisy.optimal_fisher[0, 0]], [5.09380, 4.68226], rtol=1e-3)

        pars.min_l = 1
        np.testing.assert_allclose(get(**fisher).fisher, no_slice.fisher, rtol=1e-3)
        pars.min_l = 2

        # Sampling of the full output files is good enough to interpolate, including near the cut at l=300
        with tempfile.TemporaryDirectory() as tmp:
            options = {"full_output_file": "full", "SparseFullOutput": True}
            bispectrum.get_bispectrum(pars, options, output_root=os.path.join(tmp, ""))
            full = np.loadtxt(os.path.join(tmp, "full_lensing.dat"))
        exact = get(Slice_Base_L=100, deltas=[0, 24, 60]).slices["lensing"]
        full = full[full[:, 0] == 100]
        L2 = np.unique(full[:, 1])
        np.testing.assert_array_equal(L2[:5], [100, 110, 120, 130, 140])
        for i, delta in enumerate([0, 24, 60]):
            sampled = [L for L in L2 if L + delta <= 280]
            rows = [full[full[:, 1] == L] for L in sampled]
            at_delta = [CubicSpline(row[:, 2] - L, row[:, 3])(delta) for L, row in zip(sampled, rows)]
            L = np.arange(100, sampled[-1] + 1).astype(int)
            expected = exact[i, L, 0, 0, 0]
            np.testing.assert_allclose(
                CubicSpline(sampled, at_delta)(L), expected, atol=2e-3 * np.max(np.abs(expected)), rtol=0
            )

        # Not sensitive to integrating over a wider range of wavenumbers
        options = {"do_lensing_bispectrum": False, "do_primordial_bispectrum": True}
        wide_pars = pars.copy()
        wide_pars.Accuracy.BessIntBoost = 3
        b, b_wide = (get(p, Slice_Base_L=2, deltas=[0], **options).slices["fnl"][0, 2:20] for p in (pars, wide_pars))
        np.testing.assert_allclose(b_wide[:, 0, 0, 0], b[:, 0, 0, 0], rtol=1e-2)

        # High enough wavenumbers are used even if not needed for the power spectra, and units are for the model's T_CMB
        cosmo = {"H0": 67.5, "ombh2": 0.022, "omch2": 0.122, "tau": 0.06, "ns": 0.965, "As": 2e-9, "lmax": 300}
        b, b_low_k, b_hot = (
            get(camb.set_params(**cosmo, **args), Slice_Base_L=2, deltas=[0], **options).slices["fnl"][
                0, [2, 90], 0, 0, 0
            ]
            for args in ({}, {"lens_potential_accuracy": 0}, {"TCMB": 2.7255 * 1.001})
        )
        np.testing.assert_allclose(b_low_k, b, rtol=1e-3)
        np.testing.assert_allclose(b_hot / b, 1.001**3, atol=1.5e-3)

        # Calculating primordial shapes together makes no difference; correlations are from AccuracyBoost=2
        shapes = {"fnl": "do_primordial_bispectrum", "fnl_equil": "do_equilateral_bispectrum"}
        shapes["fnl_ortho"] = "do_orthogonal_bispectrum"
        shape_options = {"do_lensing_bispectrum": False, "Slice_Base_L": 20, "deltas": [0, 100], "DoFisher": True}
        together = get(**shape_options, **dict.fromkeys(shapes.values(), True))
        self.assertEqual(list(together.slices), list(shapes))
        for i, (name, option) in enumerate(shapes.items()):
            alone = get(**shape_options, **{option: True})
            scale = np.max(np.abs(alone.slices[name]), axis=(0, 1))
            self.assertLess(np.max(np.abs(together.slices[name] - alone.slices[name]) / scale), 1e-6)
            np.testing.assert_allclose(alone.fisher[0, 0], together.fisher[i, i], rtol=1e-4)
        self.assertEqual(together.names, list(shapes))
        correlation = together.optimal_correlation
        np.testing.assert_allclose(correlation[[0, 0, 1], [1, 2, 2]], [0.4513, -0.6282, -0.0327], atol=1e-3)
        covariance = np.linalg.inv(together.optimal_fisher)
        np.testing.assert_allclose(together.optimal_sigma_marginalized, np.diag(covariance) ** 0.5, rtol=1e-6)

        zero_lensing = get(camb.set_params(**cosmo, Alens=0), DoFisher=True, do_primordial_bispectrum=True)
        np.testing.assert_allclose(zero_lensing.optimal_sigma_marginalized, [zero_lensing.sigma[0], np.inf])

        # At very low L the integral has to include r well beyond the big bang. Values are from a
        # separate direct integration. Terms of about the size of the local bispectrum nearly cancel, so
        # the tolerance is relative to that.
        low_options = {**shape_options, **dict.fromkeys(shapes.values(), True), "Slice_Base_L": 2, "DoFisher": False}
        low = get(**low_options).slices
        for name, ref in {"fnl": -2.6923, "fnl_equil": -1.3774, "fnl_ortho": -0.5258}.items():
            self.assertAlmostEqual(low[name][0, 2, 0, 0, 0], ref, delta=0.05)

        # Tabulated power spectra can be slightly negative where the spline follows a step
        table_pars = camb.set_params(**cosmo, NonLinear="NonLinear_none")
        k = np.geomspace(1e-6, 20, 1000)
        power = np.where(k < 2e-4, 0, 2e-9 * (k / 0.05) ** -0.035)
        table_pars.set_initial_power_table(k, power, effective_ns_for_nonlinear=0.965)
        table_result = get(table_pars, DoFisher=True, **dict.fromkeys(shapes.values(), True))
        self.assertTrue(np.all(np.isfinite(table_result.optimal_sigma)))
        np.testing.assert_allclose(table_result.sigma[:3], together.sigma, rtol=0.1)

        # All fields in the full output are consistent with slices
        with tempfile.TemporaryDirectory() as tmp:
            full_options = {**shape_options, "DoFisher": False, "full_output_file": "full", "SparseFullOutput": True}
            result = bispectrum.get_bispectrum(
                pars, {**full_options, "do_orthogonal_bispectrum": True}, output_root=os.path.join(tmp, "")
            )
            full = np.loadtxt(os.path.join(tmp, "full_fnl_ortho.dat"))
        rows = full[(full[:, 0] == 20) & (full[:, 2] == full[:, 1])]
        self.assertGreater(len(rows), 10)
        expected = result.slices["fnl_ortho"][0][rows[:, 1].astype(int)].reshape(-1, 8)
        np.testing.assert_allclose(rows[:, 3:], expected, rtol=1e-4)

        # Noise only affects the Fisher matrix, and source windows (which add samples in l) are not used
        options.update(Slice_Base_L=10, deltas=[2], DoFisher=True)
        result = get(**options)
        pars.SourceWindows = [sources.GaussianSourceWindow(redshift=1, source_type="counts", bias=1.2, sigma=0.05)]
        result2 = get(**options, FisherNoise=1e-3)
        np.testing.assert_allclose(result2.slices["fnl"], result.slices["fnl"], rtol=1e-6)
        self.assertLess(result2.fisher[0, 0], result.fisher[0, 0])
        self.assertEqual(len(pars.SourceWindows), 1)

        with self.assertRaises(camb.CAMBValueError):
            get(camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, omk=0.01, lmax=300), **options)
