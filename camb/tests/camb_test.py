import itertools
import os
import pickle
import platform
import subprocess
import sys
import tempfile
import unittest

import numpy as np
from scipy.special import iv, jv

try:
    import camb
except ImportError:
    sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
    import camb
from camb import bbn, constants, correlations, dark_energy, inifile, initialpower, model, recombination, sources
from camb.baseconfig import CAMBError, CAMBParamRangeError, CAMBValueError


def new_def_params(**kwargs):
    pars = camb.CAMBparams(**kwargs)
    pars.Recomb.set_params(recfast_approx_model=recombination.recfast_planck)
    return pars


def def_set_params(**kwargs):
    kwargs.setdefault("recfast_approx_model", recombination.recfast_planck)
    return camb.set_params(**kwargs)


class CambTest(unittest.TestCase):
    def testAssigments(self):
        ini = os.path.join(os.path.dirname(__file__), "..", "inifiles", "planck_2018.ini")
        if os.path.exists(ini):
            pars = camb.read_ini(ini)
            self.assertTrue(np.abs(camb.get_background(pars).cosmomc_theta() * 100 / 1.040909 - 1) < 2e-5)
        pars = new_def_params()
        pars.set_cosmology(H0=68.5, ombh2=0.022, mnu=0, omch2=0.1)
        self.assertAlmostEqual(pars.omegam, (0.022 + 0.1) / 0.685**2)
        with self.assertRaises(AttributeError):
            # noinspection PyPropertyAccess
            pars.omegam = 1
        pars.InitPower.set_params(ns=0.01)
        data = camb.CAMBdata()
        data.Params = pars
        self.assertEqual(data.Params.InitPower.ns, pars.InitPower.ns)
        d = dark_energy.DarkEnergyFluid(w=-0.95)
        pars.DarkEnergy = d
        self.assertEqual(pars.DarkEnergy.w, -0.95)
        pars.DarkEnergy = dark_energy.AxionEffectiveFluid(w_n=0.4)
        data.Params = pars
        self.assertEqual(pars.DarkEnergy.w_n, 0.4)
        pars.z_outputs = [0.1, 0.4]
        self.assertEqual(pars.z_outputs[1], 0.4)
        pars.z_outputs[0] = 0.3
        self.assertEqual(pars.z_outputs[0], 0.3)
        pars.z_outputs = pars.z_outputs
        pars.z_outputs = []
        pars.z_outputs = None
        # noinspection PyTypeChecker
        self.assertFalse(len(pars.z_outputs))
        with self.assertRaises(TypeError):
            pars.DarkEnergy = initialpower.InitialPowerLaw()
        pars.NonLinear = model.NonLinear_both
        printstr = str(pars)
        self.assertTrue("Want_CMB_lensing = True" in printstr and "NonLinear = NonLinear_both" in printstr)
        pars.NonLinear = model.NonLinear_lens
        self.assertTrue(pars.NonLinear == model.NonLinear_lens)
        with self.assertRaises(ValueError):
            pars.NonLinear = 4
        pars.nu_mass_degeneracies = np.zeros(3)
        self.assertTrue(len(pars.nu_mass_degeneracies) == 3)
        pars.nu_mass_degeneracies = [1, 2, 3]
        self.assertTrue(pars.nu_mass_degeneracies[1] == 2)
        pars.nu_mass_degeneracies[1] = 5
        self.assertTrue(pars.nu_mass_degeneracies[1] == 5)
        with self.assertRaises(CAMBParamRangeError):
            pars.nu_mass_degeneracies = np.zeros(7)
        pars.nu_mass_eigenstates = 0
        self.assertFalse(len(pars.nu_mass_degeneracies[:1]))
        pars = def_set_params(**{"InitPower.ns": 1.2, "WantTransfer": True})
        self.assertEqual(pars.InitPower.ns, 1.2)
        self.assertTrue(pars.WantTransfer)
        pars.DarkEnergy = None
        pars = def_set_params(**{"H0": 67, "ombh2": 0.002, "r": 0.1, "Accuracy.AccurateBB": True})
        self.assertEqual(pars.Accuracy.AccurateBB, True)

        pars = new_def_params()
        pars.set_for_lmax(2500)
        self.assertEqual(pars.max_eta_k, 72000)
        self.assertEqual(pars.NonLinear, model.NonLinear_lens)
        pars = new_def_params()
        pars.set_for_lmax(2500, lens_potential_accuracy=0)
        self.assertEqual(pars.max_eta_k, (2500 + 200) * 2.5)
        self.assertEqual(pars.NonLinear, model.NonLinear_none)
        pars = def_set_params(lmax=4000)
        self.assertEqual(pars.max_eta_k, 90000)
        pars = def_set_params(lmax=4000, lens_potential_accuracy=0)
        self.assertEqual(pars.max_eta_k, (4000 + 200) * 2.5)
        cosmomc_params = {
            "H0": 67,
            "omegabh2": 0.022,
            "omegach2": 0.12,
            "tau": 0.054,
            "ns": 0.965,
            "A": 2.1,
        }
        pars = camb.set_params_cosmomc(cosmomc_params)
        self.assertEqual(pars.max_eta_k, 18000)
        pars = camb.set_params_cosmomc(cosmomc_params, lens_potential_accuracy=None)
        self.assertEqual(pars.max_eta_k, 72000)

        from camb import check_accuracy

        class FakeAccuracyParams:
            DoLensing = True
            max_l = 1000
            lens_output_margin = 200
            max_eta_k = 2500.0
            NonLinear = model.NonLinear_none

            def __init__(self):
                self.set_for_lmax_calls = []

            def set_for_lmax(self, lmax, **kwargs):
                self.set_for_lmax_calls.append((lmax, kwargs))
                self.lens_output_margin = kwargs.get("lens_output_margin", 200)
                self.max_l = lmax + self.lens_output_margin
                self.max_eta_k = kwargs.get("max_eta_k") or self.max_l * kwargs.get("k_eta_fac", 2.5)

        fake = FakeAccuracyParams()
        check_accuracy.apply_lensing_settings(fake, set_for_lmax=4000)
        self.assertEqual(fake.set_for_lmax_calls[0][1]["lens_potential_accuracy"], 0.0)
        self.assertFalse(fake.set_for_lmax_calls[0][1]["nonlinear"])
        fake = FakeAccuracyParams()
        check_accuracy.apply_lensing_settings(fake, lens_output_margin=300)
        self.assertEqual(fake.set_for_lmax_calls[0][0], 800)
        self.assertEqual(fake.max_l - fake.lens_output_margin, 800)
        self.assertEqual(fake.set_for_lmax_calls[0][1]["lens_potential_accuracy"], 0.0)
        self.assertEqual(fake.set_for_lmax_calls[0][1]["max_eta_k"], 2500.0)
        fake = FakeAccuracyParams()
        check_accuracy.apply_lensing_settings(fake, lens_potential_accuracy=8)
        self.assertEqual(fake.set_for_lmax_calls[0][0], 800)
        self.assertEqual(fake.set_for_lmax_calls[0][1]["lens_output_margin"], 200)

        from camb.sources import GaussianSourceWindow

        pars = new_def_params()
        pars.SourceWindows = [GaussianSourceWindow(), GaussianSourceWindow(redshift=1)]
        self.assertEqual(pars.SourceWindows[1].redshift, 1)
        pars.SourceWindows[0].redshift = 2
        self.assertEqual(pars.SourceWindows[0].redshift, 2)
        self.assertTrue(len(pars.SourceWindows) == 2)
        pars.SourceWindows[0] = GaussianSourceWindow(redshift=3)
        self.assertEqual(pars.SourceWindows[0].redshift, 3)
        self.assertTrue("redshift = 3.0" in str(pars))
        pars.SourceWindows = pars.SourceWindows[0:1]
        self.assertTrue(len(pars.SourceWindows) == 1)
        pars.SourceWindows = []
        self.assertTrue(len(pars.SourceWindows) == 0)
        params = camb.get_valid_numerical_params()
        self.assertEqual(
            params,
            {
                "ombh2",
                "deltazrei",
                "omnuh2",
                "tau",
                "omk",
                "zrei",
                "thetastar",
                "nrunrun",
                "meffsterile",
                "nnu",
                "ntrun",
                "HMCode_A_baryon",
                "HMCode_eta_baryon",
                "HMCode_logT_AGN",
                "HMCode_wiggle_max_fnu",
                "cosmomc_theta",
                "YHe",
                "wa",
                "cs2",
                "H0",
                "mnu",
                "omnuh2_active",
                "Alens",
                "TCMB",
                "ns",
                "nrun",
                "As",
                "nt",
                "r",
                "w",
                "omch2",
                "max_zrei",
                "wde_a_array",
                "wde_w_array",
            },
        )
        params2 = camb.get_valid_numerical_params(dark_energy_model="AxionEffectiveFluid")
        self.assertEqual(params2.difference(params), {"fde_zc", "w_n", "zc", "theta_i"})
        pars = def_set_params(
            H0=67,
            ombh2=0.022,
            omch2=0.12,
            dark_energy_model="AxionEffectiveFluid",
            w_n=0.4,
            fde_zc=0.05,
            zc=4000,
        )
        self.assertIsInstance(pars.DarkEnergy, dark_energy.AxionEffectiveFluid)
        self.assertEqual(pars.DarkEnergy.w_n, 0.4)
        self.assertEqual(pars.DarkEnergy.fde_zc, 0.05)
        self.assertEqual(pars.DarkEnergy.zc, 4000)

    def testWriteIniRoundTrip(self):
        script = os.path.abspath(
            os.path.join(os.path.dirname(__file__), "..", "..", "fortran", "tests", "CAMB_test_files.py")
        )
        script_dir = os.path.dirname(script)
        repo_root = os.path.abspath(os.path.join(script_dir, "..", ".."))
        fortran_dir = os.path.join(repo_root, "fortran")
        base_settings = os.path.join(repo_root, "inifiles", "params.ini")

        with tempfile.TemporaryDirectory() as ini_dir:
            subprocess.run(
                [
                    sys.executable,
                    script,
                    ini_dir,
                    "--make_ini",
                    "--no_run_test",
                    "--base_settings",
                    base_settings,
                ],
                check=True,
                cwd=fortran_dir,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
            )
            ini_files = sorted(
                os.path.join(ini_dir, filename)
                for filename in os.listdir(ini_dir)
                if filename.endswith(".ini") and filename.startswith("params_")
            )
            self.assertTrue(ini_files)

            cwd = os.getcwd()
            os.chdir(fortran_dir)
            # Several test ini files (accurate_BB, share_delta_neff with nu_mass_degeneracies, ...)
            # intentionally trigger Fortran warnings on read; silence them to keep the test output clean.
            prior_print_fortran_warnings = camb.config.print_fortran_warnings
            camb.config.print_fortran_warnings = False
            try:
                for ini_file in ini_files:
                    with self.subTest(ini=os.path.basename(ini_file)):
                        pars = camb.read_ini(ini_file)
                        written_ini = os.path.join(ini_dir, "written_" + os.path.basename(ini_file))
                        camb.write_ini(pars, written_ini)
                        self.assertTrue(os.path.exists(written_ini))
            finally:
                camb.config.print_fortran_warnings = prior_print_fortran_warnings
                os.chdir(cwd)

    def testWriteIniFromPythonParams(self):
        pars = new_def_params()
        pars.set_cosmology(H0=67, ombh2=0.0224, omch2=0.119, tau=0.054, mnu=0.06)
        pars.set_dark_energy(w=-0.95, wa=0.15, dark_energy_model="ppf")
        pars.InitPower.set_params(As=2.1e-9, ns=0.965, nrun=0.01, r=0.03, nt=0.0)
        pars.set_matter_power(
            redshifts=[0.0, 0.5, 1.0], kmax=2.0, accurate_massive_neutrino_transfers=True, silent=True
        )
        pars.set_for_lmax(2200, lens_potential_accuracy=1)
        pars.WantTensors = True
        pars.NonLinearModel.set_params(
            halofit_version="mead2020_feedback", HMCode_logT_AGN=7.7, HMCode_wiggle_max_fnu=0.02
        )
        self.assertAlmostEqual(pars.NonLinearModel.HMCode_wiggle_max_fnu, 0.02)
        pars.Alens = 0.95
        pars.Accuracy.TimeStepBoost = 1.5
        pars.Accuracy.LensingBoost = 1.2

        with tempfile.TemporaryDirectory() as temp_dir:
            ini_file = os.path.join(temp_dir, "python_params.ini")
            pars.write_ini(ini_file)
            self.assertTrue(os.path.exists(ini_file))
            lensing_method = camb.config.lensing_method
            round_tripped = camb.read_ini(ini_file)
            # an ini file without lensing_method must not change the global setting
            self.assertEqual(camb.config.lensing_method, lensing_method)
            self.assertAlmostEqual(round_tripped.NonLinearModel.HMCode_wiggle_max_fnu, 0.02)
            self.assertAlmostEqual(round_tripped.Accuracy.TimeStepBoost, 1.5)
            self.assertAlmostEqual(round_tripped.Accuracy.LensingBoost, 1.2)
            vector_pars = pars.copy()
            vector_pars.WantScalars = vector_pars.WantTensors = False
            vector_pars.WantVectors = True
            vector_ini = os.path.join(temp_dir, "vector_params.ini")
            vector_pars.write_ini(vector_ini)
            # vector_mode is not stored on CAMBparams (only as Fortran module state), so write_ini can only
            # report the regular/magnetic mode last used in this process; check it reflects the default here
            round_tripped_vector = camb.read_ini(vector_ini)
            self.assertTrue(round_tripped_vector.WantVectors)

            reion_pars = pars.copy()
            reion_pars.Reion.set_extra_params(max_zrei=60)
            reion_ini = os.path.join(temp_dir, "reion_params.ini")
            reion_pars.write_ini(reion_ini)
            round_tripped_reion = camb.read_ini(reion_ini)
            self.assertEqual(round_tripped_reion.Reion.max_redshift, 60)
            reion_pars.Reion.Reionization = False
            reion_pars.write_ini(reion_ini)
            round_tripped_reion = camb.read_ini(reion_ini)
            self.assertFalse(round_tripped_reion.Reion.Reionization)

            # original_filename should be the top-level file, not the last INCLUDEd one
            os.mkdir(os.path.join(temp_dir, "sub"))
            with open(os.path.join(temp_dir, "sub", "base.ini"), "w") as f:
                f.write("a = 1\n")
            main_ini = os.path.join(temp_dir, "main.ini")
            with open(main_ini, "w") as f:
                f.write("INCLUDE(sub/base.ini)\nb = 2\n")
            ini = inifile.IniFile(main_ini)
            self.assertEqual(ini.original_filename, main_ini)
            self.assertEqual(ini.int("a"), 1)

    def testIniThetaInput(self):
        base_ini = os.path.join(os.path.dirname(__file__), "..", "..", "inifiles", "planck_2018.ini")
        base = camb.read_ini(base_ini)
        theta = camb.get_background(base).get_derived_params()["thetastar"] / 100

        py_pars = camb.read_ini(base_ini)
        py_pars.set_H0_for_theta(theta)

        with open(base_ini, encoding="utf-8") as handle:
            text = handle.read()

        theta_text = text.replace("hubble         = 67.32117", f"thetastar= {theta:.12f}")

        with tempfile.TemporaryDirectory() as temp_dir:
            theta_ini = os.path.join(temp_dir, "theta.ini")
            with open(theta_ini, "w", encoding="utf-8") as handle:
                handle.write(theta_text)

            ini_pars = camb.read_ini(theta_ini)
            ini_theta = camb.get_background(ini_pars).get_derived_params()["thetastar"] / 100
            py_theta = camb.get_background(py_pars).get_derived_params()["thetastar"] / 100
            self.assertAlmostEqual(ini_pars.H0, base.H0, places=4)
            self.assertAlmostEqual(ini_pars.H0, py_pars.H0, delta=1e-3)
            self.assertAlmostEqual(ini_theta, theta, places=7)
            self.assertAlmostEqual(ini_theta, py_theta, places=7)

            both_ini = os.path.join(temp_dir, "theta_and_hubble.ini")
            with open(both_ini, "w", encoding="utf-8") as handle:
                handle.write(theta_text + f"\nhubble         = {base.H0:.5f}\n")

            with self.assertRaises(CAMBValueError):
                camb.read_ini(both_ini)

    def testBackground(self):
        pars = new_def_params()
        pars.set_cosmology(H0=68.5, ombh2=0.022, omch2=0.122, YHe=0.2453, mnu=0.07, omk=0)
        zre = camb.get_zre_from_tau(pars, 0.06)
        age = camb.get_age(pars)
        self.assertAlmostEqual(zre, 8.39, 2)
        # tau small enough to switch off reionization should not return an unrelated stored redshift
        self.assertEqual(camb.get_zre_from_tau(pars, 0.0), 0)
        self.assertLess(camb.get_zre_from_tau(pars, 0.0005), camb.get_zre_from_tau(pars, 0.005))
        self.assertAlmostEqual(age, 13.65, 2)

        data = camb.CAMBdata()
        bao = data.get_BAO([0.57, 0.27], pars)

        data = camb.CAMBdata()
        data.calc_background(pars)

        DA = data.angular_diameter_distance(0.57)
        H = data.hubble_parameter(0.27)
        self.assertAlmostEqual(DA, bao[0][2], 3)
        self.assertAlmostEqual(H, bao[1][1], 3)
        np.testing.assert_allclose(data.get_BAO([0.57, 0.27]), bao)

        # plain lists and integer inputs are accepted like float arrays
        np.testing.assert_allclose(
            data.comoving_radial_distance([0.57, 0.27]), data.comoving_radial_distance(np.array([0.57, 0.27]))
        )
        self.assertAlmostEqual(data.get_background_densities(1)["tot"][0], data.get_background_densities(1.0)["tot"][0])
        np.testing.assert_allclose(data.get_dark_energy_rho_w(np.array([1, 1]))[0], [1, 1])
        self.assertEqual(data.get_background_redshift_evolution(10.0, "x_e", format="array").shape, (1, 1))
        with self.assertRaises(camb.baseconfig.CAMBUnknownArgumentError):
            camb.set_params(H0=67, **{"NotAField.AccuracyBoost": 1})
        with self.assertRaises(ValueError):
            pars.NonLinear = "not_a_mode"

        # settings that previously stopped the whole process in Fortran now raise Python exceptions
        with self.assertRaises(CAMBError):
            camb.get_background(pars, no_thermo=True).get_background_redshift_evolution([10.0])
        with self.assertRaises(CAMBValueError):
            pars.copy().set_matter_power(redshifts=[-0.5, 0])
        for settings in (
            {"min_l": 0},
            {"WantVectors": True},  # with massive neutrinos
            {"WantVectors": True, "omk": -0.05},
            {"SourceWindows": [sources.GaussianSourceWindow(redshift=0.5, source_type="counts", sigma=0.0)]},
            {"omk": -0.05, "SourceWindows": [sources.GaussianSourceWindow(redshift=0.5, source_type="counts")]},
        ):
            bad = pars.copy()
            for name, value in settings.items():
                setattr(bad, name, value)
            with self.assertRaises(CAMBError):
                camb.get_results(bad)
        with self.assertRaises(CAMBValueError):
            pars.copy().set_initial_power_table([1e-1, 1e-4, 1e-2], [2e-9, 2e-9, 2e-9])
        with self.assertRaises(CAMBValueError):
            initialpower.SplinedInitialPower().set_scalar_log_regular(10, 1e-4, [2e-9] * 10)
        with self.assertRaises(ValueError):
            pars.copy().set_dark_energy_w_a(np.array([0.5, 0.1, 1.0]), np.array([-0.9, -0.9, -0.9]))
        with self.assertRaises(CAMBError):
            camb.get_background(pars, no_thermo=True).get_time_evolution(0.1, [100.0])
        # spectra that were not calculated give errors rather than crashes
        background = camb.get_background(pars)
        for getter in (
            background.calc_power_spectra,
            background.get_unlensed_scalar_cls,
            background.get_lens_potential_cls,
            lambda: background.get_lensed_cls_with_spectrum(np.zeros(pars.max_l + 1)),
        ):
            with self.assertRaises(CAMBError):
                getter()
        with self.assertRaises(CAMBError):
            data.get_time_evolution(-0.1, [100.0])
        with self.assertRaises(CAMBError):
            data.get_time_evolution(0.1, [data.tau0 * 2])
        with self.assertRaises(TypeError):
            pars.WantCls = "F"
        np.testing.assert_allclose(data.get_Omega("cdm", [0, 1.0]), data.get_Omega("cdm", np.array([0, 1.0])))
        chis = [1000.0, 2000.0]
        np.testing.assert_allclose(
            data.comoving_radial_distance(data.redshift_at_comoving_radial_distance(chis)), chis, rtol=1e-4
        )

        age2 = data.physical_time(0)
        self.assertAlmostEqual(age, age2, 4)

        data.comoving_radial_distance(0.48)
        t0 = data.conformal_time(0)
        self.assertAlmostEqual(t0, data.tau0)
        t1 = data.conformal_time(11.5)
        t2 = data.comoving_radial_distance(11.5)
        self.assertAlmostEqual(t2, t0 - t1, 2)
        self.assertAlmostEqual(t1, 4200.809, 2)
        chistar = data.conformal_time(0) - data.tau_maxvis
        chis = np.linspace(0, chistar, 197)
        zs = data.redshift_at_comoving_radial_distance(chis)
        chitest = data.comoving_radial_distance(zs)
        self.assertTrue(np.sum((chitest - chis) ** 2) < 1e-3)

        theta = data.cosmomc_theta()
        self.assertAlmostEqual(theta, 0.0104759965, 5)

        derived = data.get_derived_params()
        self.assertAlmostEqual(derived["age"], age, 2)
        self.assertAlmostEqual(derived["rdrag"], 146.986, 2)
        self.assertAlmostEqual(derived["rstar"], data.sound_horizon(derived["zstar"]), 2)

        # Test BBN consistency, base_plikHM_TT_lowTEB best fit model
        pars.set_cosmology(H0=67.31, ombh2=0.022242, omch2=0.11977, mnu=0.06, omk=0)
        self.assertAlmostEqual(pars.YHe, 0.24560055, 5)
        data.calc_background(pars)
        self.assertAlmostEqual(data.cosmomc_theta(), 0.0104090733, 7)
        self.assertAlmostEqual(data.get_derived_params()["kd"], 0.14055499, 4)

        pars.set_cosmology(
            H0=67.31, ombh2=0.022242, omch2=0.11977, mnu=0.06, omk=0, bbn_predictor=bbn.BBN_table_interpolator()
        )
        self.assertAlmostEqual(pars.YHe, 0.24560055, 5)
        self.assertAlmostEqual(pars.get_Y_p(), bbn.BBN_table_interpolator().Y_p(0.022242, 0), 5)

        # test massive sterile models as in Planck papers
        pars.set_cosmology(H0=68.0, ombh2=0.022305, omch2=0.11873, mnu=0.06, nnu=3.073, omk=0, meffsterile=0.013)
        self.assertAlmostEqual(pars.omnuh2, 0.00078, 5)
        self.assertAlmostEqual(pars.YHe, 0.24601443, 5)
        self.assertAlmostEqual(pars.N_eff, 3.073, 4)

        data.calc_background(pars)
        self.assertAlmostEqual(data.get_derived_params()["age"], 13.773, 2)
        self.assertAlmostEqual(data.cosmomc_theta(), 0.0104102759, 6)

        # test dark energy
        pars.set_cosmology(H0=68.26, ombh2=0.022271, omch2=0.11914, mnu=0.06, omk=0)
        pars.set_dark_energy(w=-1.0226, dark_energy_model="fluid")

        data.calc_background(pars)
        self.assertAlmostEqual(data.get_derived_params()["age"], 13.789, 2)
        scal = data.luminosity_distance(1.4)
        vec = data.luminosity_distance([1.2, 1.4, 0.1, 1.9])
        self.assertAlmostEqual(scal, vec[1], 5)

        pars.set_dark_energy()  # re-set defaults

        # test theta
        pars.set_cosmology(cosmomc_theta=0.0104085, ombh2=0.022271, omch2=0.11914, mnu=0.06, omk=0)
        self.assertAlmostEqual(pars.H0, 67.537, 2)
        with self.assertRaises(CAMBParamRangeError):
            pars.set_cosmology(cosmomc_theta=0.0204085, ombh2=0.022271, omch2=0.11914, mnu=0.06, omk=0)
        pars = def_set_params(cosmomc_theta=0.0104077, ombh2=0.022, omch2=0.122, w=-0.95)
        self.assertAlmostEqual(camb.get_background(pars, no_thermo=True).cosmomc_theta(), 0.0104077, 7)

        pars = def_set_params(thetastar=0.010311, ombh2=0.022, omch2=0.122)
        self.assertAlmostEqual(camb.get_background(pars).get_derived_params()["thetastar"] / 100, 0.010311, 7)
        pars = def_set_params(thetastar=0.010311, ombh2=0.022, omch2=0.122, omk=-0.05)
        self.assertAlmostEqual(camb.get_background(pars).get_derived_params()["thetastar"] / 100, 0.010311, 7)
        self.assertAlmostEqual(pars.H0, 49.70523, places=3)

        pars = def_set_params(cosmomc_theta=0.0104077, ombh2=0.022, omch2=0.122, w=-0.95, wa=0, dark_energy_model="ppf")
        self.assertAlmostEqual(camb.get_background(pars, no_thermo=True).cosmomc_theta(), 0.0104077, 7)

        pars = def_set_params(
            cosmomc_theta=0.0104077,
            ombh2=0.022,
            omch2=0.122,
            w=-0.95,
            dark_energy_model="DarkEnergyFluid",
            initial_power_model="InitialPowerLaw",
        )
        self.assertAlmostEqual(camb.get_background(pars, no_thermo=True).cosmomc_theta(), 0.0104077, 7)

        with self.assertRaises(CAMBValueError):
            def_set_params(dark_energy_model="InitialPowerLaw")
        data.calc_background(pars)
        h2 = (data.Params.H0 / 100) ** 2
        self.assertAlmostEqual(data.get_Omega("baryon"), data.Params.ombh2 / h2, 7)
        self.assertAlmostEqual(data.get_Omega("nu"), data.Params.omnuh2 / h2, 7)
        self.assertAlmostEqual(
            data.get_Omega("photon")
            + data.get_Omega("neutrino")
            + data.get_Omega("de")
            + (pars.ombh2 + pars.omch2 + pars.omnuh2) / h2
            + pars.omk,
            1,
            8,
        )
        pars.set_cosmology(H0=67, mnu=1, neutrino_hierarchy="normal")
        data.calc_background(pars)
        h2 = (pars.H0 / 100) ** 2
        self.assertAlmostEqual(
            data.get_Omega("photon")
            + data.get_Omega("neutrino")
            + data.get_Omega("de")
            + (pars.ombh2 + pars.omch2 + pars.omnuh2) / h2
            + pars.omk,
            1,
            8,
        )
        redshifts = np.array([0.005, 0.01, 0.3, 0.9342, 4, 27, 321.5, 932, 1049, 1092, 2580, 1e4, 2.1e7])
        np.testing.assert_allclose(
            data.redshift_at_conformal_time(data.conformal_time(redshifts)), redshifts, rtol=1e-7
        )
        pars.set_dark_energy(w=-1.8)
        data.calc_background(pars)
        np.testing.assert_allclose(
            data.redshift_at_conformal_time(data.conformal_time(redshifts)), redshifts, rtol=1e-7
        )
        pars.set_cosmology(cosmomc_theta=0.0104085)
        data.calc_background(pars)
        self.assertAlmostEqual(data.cosmomc_theta(), 0.0104085)
        derived = data.get_derived_params()
        pars.Accuracy.BackgroundTimeStepBoost = 2
        data.calc_background(pars)
        derived2 = data.get_derived_params()
        self.assertAlmostEqual(derived["thetastar"], derived2["thetastar"], places=5)
        pars.set_cosmology(H0=67.5, ombh2=0.022, omch2=0.122, mnu=0.11, neutrino_hierarchy="inverted")
        self.assertEqual(pars.num_nu_massive, 3)
        self.assertEqual(pars.nu_mass_numbers[1], 1)
        self.assertEqual(pars.nu_mass_eigenstates, 2)
        self.assertAlmostEqual(pars.nu_mass_fractions[0], 0.915040, places=4)

        pars = new_def_params()
        pars.set_cosmology(H0=68.5, ombh2=0.022, omch2=0.122, YHe=0.2453, mnu=0.07, omk=0, zrei=zre)
        results = camb.get_background(pars)
        self.assertEqual(results.Params.Reion.redshift, zre)

        pars = new_def_params()
        pars.set_cosmology(H0=68.5, ombh2=0.022, omch2=0.122, YHe=0.2453, mnu=0.07, omk=-0.05)
        data = camb.get_background(pars)
        delta2 = (
            data.curvature_radius
            / (1 + 0.25)
            * (
                np.sin(
                    (data.comoving_radial_distance(0.25) - data.comoving_radial_distance(0.05)) / data.curvature_radius
                )
            )
        )
        np.testing.assert_allclose(delta2, data.angular_diameter_distance2(0.05, 0.25))
        dists = data.angular_diameter_distance2([0.3, 0.05, 0.25], [1, 0.25, 0.05])
        self.assertAlmostEqual(delta2, dists[1])
        self.assertEqual(0, dists[2])

        self.assertEqual(data.physical_time(0.4), data.physical_time([0.2, 0.4])[1])
        d = data.conformal_time_a1_a2(0, 0.5) + data.conformal_time_a1_a2(0.5, 1)
        self.assertAlmostEqual(d, data.conformal_time_a1_a2(0, 1))
        self.assertAlmostEqual(d, sum(data.conformal_time_a1_a2([0, 0.5], [0.5, 1])))

        # conformal time and age against direct integration in log a (radiation domination before the start)
        from scipy.integrate import quad

        def dtau_dlna(log_a):
            return 1 / (np.exp(log_a) * data.h_of_z(np.exp(-log_a) - 1))

        def dt_dlna(log_a):
            return 1 / data.h_of_z(np.exp(-log_a) - 1)

        edges = np.linspace(np.log(1e-10), 0, 201)
        sections = list(itertools.pairwise(edges))
        tau = dtau_dlna(edges[0]) + sum(quad(dtau_dlna, *section, epsabs=0, epsrel=1e-11)[0] for section in sections)
        np.testing.assert_allclose(data.conformal_time_a1_a2(0, 1), tau, rtol=5e-11)
        np.testing.assert_allclose(data.conformal_time(0), tau, rtol=5e-11)
        age = dt_dlna(edges[0]) / 2 + sum(quad(dt_dlna, *section, epsabs=0, epsrel=1e-11)[0] for section in sections)
        np.testing.assert_allclose(data.physical_time(0), age * constants.Mpc / constants.c / constants.Gyr, rtol=1e-8)

    def testNuMassRoundTrip(self):
        def physical_mass_sum(pars, data, eigenstates=None):
            total = 0
            for i in range(eigenstates if eigenstates is not None else pars.nu_mass_eigenstates):
                temperature = (
                    constants.k_B
                    / constants.eV
                    * (8 * data.grhor / data.grhog / 7) ** 0.25
                    * pars.TCMB
                    * (pars.nu_mass_degeneracies[i] / pars.nu_mass_numbers[i]) ** 0.25
                )
                total += pars.nu_mass_numbers[i] * temperature * data.nu_masses[i]
            return total

        # (hierarchy, num_massive_neutrinos, mnu, nnu, standard_neutrino_neff); the low mnu values
        # exercise the low-mass series, direct-solve and perturbative branches of find_nu_mass_for_rho
        cases = [
            ("degenerate", 1, 0.01, constants.default_nnu, constants.default_nnu),
            ("degenerate", 2, 0.01, constants.default_nnu, constants.default_nnu),
            ("degenerate", 1, 1e-4, constants.default_nnu, constants.default_nnu),
            ("degenerate", 2, 1e-4, constants.default_nnu, constants.default_nnu),
            ("degenerate", 3, 1e-4, constants.default_nnu, constants.default_nnu),
            ("degenerate", 3, 1e-3, constants.default_nnu, constants.default_nnu),
            ("degenerate", 3, 3e-3, constants.default_nnu, constants.default_nnu),
            ("degenerate", 3, 0.01, constants.default_nnu, constants.default_nnu),
            ("degenerate", 3, 0.12, constants.default_nnu, constants.default_nnu),
            ("degenerate", 3, 5.0, constants.default_nnu, constants.default_nnu),
            ("degenerate", 1, 0.06, 2.0, constants.default_nnu),
            ("normal", 3, 0.061, constants.default_nnu, constants.default_nnu),
            ("normal", 3, 0.12, constants.default_nnu, constants.default_nnu),
            ("normal", 3, 0.1, 3.0, constants.default_nnu),
            ("inverted", 3, 0.101, constants.default_nnu, constants.default_nnu),
            ("inverted", 3, 0.12, constants.default_nnu, constants.default_nnu),
            ("degenerate", 1, 0.06, 3.046, 3.046),
            ("normal", 3, 0.1, 3.2, 3.1),
        ]
        for hierarchy, num_massive, mnu, nnu, standard_neff in cases:
            with self.subTest(hierarchy=hierarchy, num_massive=num_massive, mnu=mnu, nnu=nnu):
                settings = {
                    "H0": 67.5,
                    "ombh2": 0.022,
                    "omch2": 0.122,
                    "neutrino_hierarchy": hierarchy,
                    "num_massive_neutrinos": num_massive,
                    "nnu": nnu,
                    "standard_neutrino_neff": standard_neff,
                }
                pars = camb.set_params(mnu=mnu, **settings)
                data = camb.get_background(pars, no_thermo=True)
                # find_nu_mass_for_rho is least accurate at low mass, but absolute mass errors this
                # far below 0.001 eV have no cosmological impact
                self.assertAlmostEqual(physical_mass_sum(pars, data), mnu, delta=1e-5)
                self.assertAlmostEqual(data.get_Omega("nu") * pars.h**2, pars.omnuh2, places=5)

                # the massive eigenstates share the heating of num_nu_massive standard neutrinos
                massive_neff = min(nnu, pars.num_nu_massive * standard_neff / 3)
                self.assertAlmostEqual(sum(pars.nu_mass_degeneracies[: pars.nu_mass_eigenstates]), massive_neff)
                self.assertAlmostEqual(pars.N_eff, nnu)

                # setting the resulting omnuh2 directly must give the same heating, and for degenerate
                # masses the same model. For normal/inverted it splits the hierarchy using the
                # non-relativistic proxy, which near the minimum mass shifts the lightest eigenstate.
                pars2 = camb.set_params(mnu=None, omnuh2_active=pars.omnuh2, **settings)
                data2 = camb.get_background(pars2, no_thermo=True)
                self.assertAlmostEqual(sum(pars2.nu_mass_degeneracies[: pars2.nu_mass_eigenstates]), massive_neff)
                if hierarchy == "degenerate":
                    np.testing.assert_allclose(
                        data2.nu_masses[: pars2.nu_mass_eigenstates],
                        data.nu_masses[: pars.nu_mass_eigenstates],
                        rtol=1e-10,
                    )

        pars.set_cosmology(H0=67.5, mnu=0.06, nnu=3.2, meffsterile=0.1, neutrino_hierarchy="normal")
        data = camb.get_background(pars, no_thermo=True)
        self.assertAlmostEqual(physical_mass_sum(pars, data, pars.nu_mass_eigenstates - 1), 0.06, places=6)

        pars.set_cosmology(H0=75, ombh2=0.021, omch2=0.09, mnu=None, omnuh2_active=0.0006)
        data = camb.get_background(pars, no_thermo=True)
        self.assertAlmostEqual(data.get_Omega("nu") * pars.h**2, 0.0006, places=5)

    def testInvertedNuMassThreshold(self):
        inverted_min = np.sqrt(2.46e-3) + np.sqrt(2.46e-3 + 7.54e-5)
        for mnu in [inverted_min + 1.01e-4, 0.1001, 0.1002]:
            pars = camb.set_params(H0=67.5, mnu=mnu, neutrino_hierarchy="inverted")
            self.assertEqual(pars.num_nu_massive, 3)
            self.assertEqual(pars.nu_mass_eigenstates, 2)
            self.assertGreater(pars.nu_mass_fractions[1], 0)
            self.assertAlmostEqual(sum(pars.nu_mass_fractions[:2]), 1)

    def testRecfastConvergence(self):
        # Recombination era only; below z~30 reionization also responds to IntTolBoost.
        redshifts = np.geomspace(30.0, 3001.0, 400) - 1.0

        def make_pars(nz=None, tol_boost=1):
            pars = new_def_params()
            pars.set_cosmology(H0=67.4, ombh2=0.02237, omch2=0.12, mnu=0.06, tau=0.054, YHe=0.2453)
            pars.InitPower.set_params(As=2.1e-9, ns=0.965)
            if nz is not None:
                pars.Recomb.Nz = nz
            pars.Accuracy.IntTolBoost = tol_boost
            return pars

        base = camb.get_background(make_pars())
        fine = camb.get_background(make_pars(nz=16384, tol_boost=4))
        base_hist = base.get_background_redshift_evolution(redshifts, vars=["x_e", "T_b"], format="array")
        fine_hist = fine.get_background_redshift_evolution(redshifts, vars=["x_e", "T_b"], format="array")
        # Measured about 2e-6 in both x_e and T_b
        np.testing.assert_allclose(base_hist[:, 0], fine_hist[:, 0], rtol=2e-5)
        np.testing.assert_allclose(base_hist[:, 1], fine_hist[:, 1], rtol=1e-5)
        for name in ["thetastar", "zstar"]:
            self.assertAlmostEqual(base.get_derived_params()[name] / fine.get_derived_params()[name], 1, delta=1e-7)
        # Very coarse grid: the hydrogen release row starts where the full rate is stiff; must not run away
        coarse = camb.get_background(make_pars(nz=32))
        self.assertAlmostEqual(coarse.get_derived_params()["zstar"] / fine.get_derived_params()["zstar"], 1, delta=0.01)

        # Obsolete Rosenbrock settings (CAMB 2.0.0-2.0.5) warn and are ignored
        legacy = make_pars()
        for name, value in [("use_rosenbrock", True), ("rosenbrock_handoff_xH", 0.5), ("rosenbrock_tol", 1e-5)]:
            with self.assertWarns(DeprecationWarning):
                setattr(legacy.Recomb, name, value)
        legacy_hist = camb.get_background(legacy).get_background_redshift_evolution(
            redshifts, vars=["x_e", "T_b"], format="array"
        )
        np.testing.assert_array_equal(legacy_hist, base_hist)

        with tempfile.TemporaryDirectory() as temp_dir:
            ini_path = os.path.join(temp_dir, "recfast.ini")
            make_pars(2048).write_ini(ini_path)
            roundtrip = camb.read_ini(ini_path)
            self.assertEqual(roundtrip.Recomb.Nz, 2048)
            self.assertAlmostEqual(roundtrip.Recomb.RECFAST_fudge, 1.125)

            with open(ini_path) as ini_file:
                ini_lines = ini_file.readlines()
            self.assertTrue(any(line.startswith("RECFAST_H_fudge") for line in ini_lines))
            self.assertFalse(any(line.startswith("RECFAST_fudge =") for line in ini_lines))
            self.assertFalse(any("rosenbrock" in line for line in ini_lines))

            legacy_ini_path = os.path.join(temp_dir, "legacy_recfast_fudge.ini")
            with open(legacy_ini_path, "w") as legacy_ini:
                for line in ini_lines:
                    if line.startswith("RECFAST_H_fudge"):
                        legacy_ini.write("RECFAST_fudge = 1.14\n")
                    else:
                        legacy_ini.write(line)
                legacy_ini.write("\nRECFAST_use_rosenbrock = T\nRECFAST_rosenbrock_tol = 1e-5\n")
            legacy_roundtrip = camb.read_ini(legacy_ini_path)
            self.assertAlmostEqual(legacy_roundtrip.Recomb.RECFAST_fudge, 1.125)

    def testRecfastSahaRegimes(self):
        # The HeIII tail must not be truncated at z=5000, and the HeI Saha-to-ODE
        # handoff must not create a temperature overshoot.
        pars = def_set_params(H0=67.4, ombh2=0.02237, omch2=0.12, mnu=0.06, tau=0.054, YHe=0.2453)
        res = camb.get_background(pars)
        xe = res.get_background_redshift_evolution([5100.0, 4900.0, 4000.0], vars=["x_e"], format="array")[:, 0]
        self.assertGreater(xe[0], xe[1])
        self.assertGreater(xe[1] - xe[2], 1e-5)
        z_temperature = np.linspace(2700.0, 3000.0, 60001)
        tb = res.get_background_redshift_evolution(z_temperature, vars=["T_b"], format="array")[:, 0]
        self.assertTrue(np.all(np.isfinite(tb)))
        self.assertGreater(np.min(tb), 0)
        self.assertLess(np.max(tb / (res.Params.TCMB * (1 + z_temperature)) - 1.0), 0.0)

        # Helium-free and helium-rich backgrounds (YHe=0 failed before)
        z_check = np.array([3000.0, 1500.0, 1100.0, 800.0, 200.0])
        for yhe in [0.0, 0.45]:
            with self.subTest(YHe=yhe):
                pars = def_set_params(H0=67.4, ombh2=0.02237, omch2=0.12, mnu=0.06, tau=0.054, YHe=yhe)
                res = camb.get_background(pars)
                hist = res.get_background_redshift_evolution(z_check, vars=["x_e", "T_b"], format="array")
                self.assertTrue(np.all(np.isfinite(hist)))
                self.assertTrue(np.all(np.diff(hist[:, 0]) < 0))
                self.assertTrue(np.all(hist[:, 1] < res.Params.TCMB * (1 + z_check)))

    def testTCMBRecombinationConsistency(self):
        default_tcmb = constants.COBE_CMBTemp
        low_tcmb = 1.7
        density_scale = (low_tcmb / default_tcmb) ** 3
        default_redshifts = np.geomspace(801.0, 3001.0, 80) - 1.0
        low_tcmb_redshifts = default_tcmb / low_tcmb * (1.0 + default_redshifts) - 1.0

        def make_pars(TCMB, scale, recfast_approx_model):
            pars = new_def_params()
            pars.Recomb.set_params(recfast_approx_model=recfast_approx_model)
            pars.set_cosmology(
                H0=67.4,
                ombh2=0.02237 * scale,
                omch2=0.12 * scale,
                mnu=0,
                YHe=0.2453,
                TCMB=TCMB,
            )
            pars.InitPower.set_params(As=2.1e-9, ns=0.965)
            return pars

        for recfast_approx_model in [recombination.recfast_planck, recombination.recfast_cosmorec]:
            with self.subTest(recfast_approx_model=recfast_approx_model):
                default = camb.get_background(make_pars(default_tcmb, 1.0, recfast_approx_model))
                low_tcmb_model = camb.get_background(make_pars(low_tcmb, density_scale, recfast_approx_model))
                default_xe = default.get_background_redshift_evolution(default_redshifts, vars=["x_e"], format="array")[
                    :, 0
                ]
                low_tcmb_xe = low_tcmb_model.get_background_redshift_evolution(
                    low_tcmb_redshifts, vars=["x_e"], format="array"
                )[:, 0]

                np.testing.assert_allclose(low_tcmb_xe, default_xe, rtol=5e-5, atol=0)

    def testRecfastApproxModels(self):
        self.assertEqual(recombination.recfast_default, recombination.recfast_cosmorec)
        default_rec = recombination.Recfast()
        default_expected = recombination.recfast_approx_model_params[recombination.recfast_cosmorec]
        for name, value in default_expected.items():
            self.assertAlmostEqual(getattr(default_rec, name), value)

        rec = recombination.Recfast()
        rec.set_params(recfast_approx_model=recombination.recfast_cosmorec)
        expected = recombination.recfast_approx_model_params[recombination.recfast_cosmorec]
        for name, value in expected.items():
            self.assertAlmostEqual(getattr(rec, name), value)

        rec.set_params(recfast_approx_model=recombination.recfast_hyrec)
        rec.RECFAST_fudge_He = 0.85
        rec.Nz = 4096
        self.assertAlmostEqual(rec.RECFAST_fudge_He, 0.85)
        self.assertAlmostEqual(
            rec.AGauss1, recombination.recfast_approx_model_params[recombination.recfast_hyrec]["AGauss1"]
        )
        self.assertEqual(rec.Nz, 4096)

        pars = def_set_params(recfast_approx_model=recombination.recfast_planck)
        self.assertIsInstance(pars.Recomb, recombination.Recfast)
        pars.Recomb.RECFAST_fudge_He = 0.851
        self.assertAlmostEqual(pars.Recomb.RECFAST_fudge_He, 0.851)
        self.assertAlmostEqual(
            pars.Recomb.AGauss2, recombination.recfast_approx_model_params[recombination.recfast_planck]["AGauss2"]
        )

        with self.assertRaises(CAMBValueError):
            recombination.Recfast().set_params(recfast_approx_model="not_a_fit")

    def testErrors(self):
        redshifts = np.logspace(-1, np.log10(1089))
        pars = def_set_params(
            H0=67.5, ombh2=0.022, omch2=0.122, As=2e-9, ns=0.95, redshifts=redshifts, kmax=0.1, silent=True
        )

        results = camb.get_background(pars)
        with self.assertRaises(CAMBError):
            results.get_matter_power_interpolator()

    def testEvolution(self):
        redshifts = [0.4, 31.5]
        pars = def_set_params(
            H0=67.5, ombh2=0.022, omch2=0.122, As=2e-9, ns=0.95, redshifts=redshifts, kmax=0.1, silent=True
        )
        pars.WantCls = False

        # check transfer function routines and evolution code agree
        # Note transfer function redshifts are re-sorted in outputs
        data = camb.get_transfer_functions(pars)
        mtrans = data.get_matter_transfer_data()
        transfer_k = mtrans.transfer_z("delta_cdm", z_index=1)
        transfer_k2 = mtrans.transfer_z("delta_baryon", z_index=0)

        kh = mtrans.transfer_z("k/h", z_index=1)
        ev = data.get_redshift_evolution(
            mtrans.q, redshifts, ["delta_baryon", "delta_cdm", "delta_photon"], lAccuracyBoost=1
        )
        self.assertTrue(np.all(np.abs(transfer_k * kh**2 * (pars.H0 / 100) ** 2 / ev[:, 0, 1] - 1) < 1e-3))
        ix = 1
        self.assertAlmostEqual(transfer_k2[ix] * kh[ix] ** 2 * (pars.H0 / 100) ** 2, ev[ix, 1, 0], 4)

    def testNewtonianPotentials(self):
        pars = def_set_params(
            H0=67.5, ombh2=0.022, omch2=0.122, As=2e-9, ns=0.95, redshifts=[0, 1], kmax=1, silent=True
        )
        # super-horizon radiation era: phi = (1 + 2 R_nu / 5) psi from neutrino anisotropic stress
        ev = camb.get_background(pars).get_time_evolution([1e-3], [1.0], ["Psi_N", "Phi_N"])
        rho_nu = 7 / 8 * (4 / 11) ** (4 / 3) * pars.N_eff
        self.assertAlmostEqual(ev[0, 0, 1] / ev[0, 0, 0], 1 + 2 / 5 * rho_nu / (1 + rho_nu), places=4)
        pars.WantCls = False
        transfer = camb.get_transfer_functions(pars).get_matter_transfer_data().transfer_data
        weyl = transfer[model.Transfer_Weyl - 1]
        psi = transfer[model.Transfer_Psi_N - 1]
        phi = transfer[model.Transfer_Phi_N - 1]
        # the Weyl potential is the mean of the two Newtonian-gauge potentials
        np.testing.assert_allclose((psi + phi) / 2, weyl, rtol=1e-5, atol=1e-6 * np.max(np.abs(weyl)))

    def testEvolutionRunSettings(self):
        # time evolution is of scalar modes, whatever modes the stored run wanted
        pars = def_set_params(H0=67.5, ombh2=0.022, omch2=0.122, As=2e-9, ns=0.965, silent=True)
        ks, times = [0.01, 0.1], [100.0, 1000.0, 10000.0]
        ref = camb.get_background(pars).get_time_evolution(ks, times, ["delta_cdm", "delta_photon"])
        pars_t = pars.copy()
        pars_t.WantTensors = True
        ev = camb.get_background(pars_t).get_time_evolution(ks, times, ["delta_cdm", "delta_photon"])
        np.testing.assert_array_equal(ev, ref)

        pars_k = pars.copy()
        pars_k.WantCls = False
        pars_k.set_matter_power(redshifts=[0.0], kmax=0.5)
        ref = camb.get_results(pars_k).get_time_evolution(ks, times, ["delta_cdm"])
        pars_k.WantScalars = False
        results = camb.get_results(pars_k)
        np.testing.assert_allclose(results.get_time_evolution(ks, times, ["delta_cdm"]), ref, rtol=1e-6)
        self.assertFalse(results.Params.WantScalars)

        # first output time before the thermal history table re-initialises it, also with source windows
        pars_w = pars.copy()
        pars_w.SourceWindows = [sources.GaussianSourceWindow(redshift=0.5, source_type="counts", sigma=0.1)]
        times = [1e-6, 200.0, 1000.0]
        ref = camb.get_background(pars).get_time_evolution([10.0], times, ["delta_cdm"])
        np.testing.assert_array_equal(camb.get_background(pars_w).get_time_evolution([10.0], times, ["delta_cdm"]), ref)

    def testTransferOnlyEdgeCases(self):
        pars = def_set_params(H0=67.5, ombh2=0.022, omch2=0.122, As=2e-9, ns=0.965, silent=True)
        pars.WantCls = False
        # kmax below the internal low-k node spacing
        pars.set_matter_power(redshifts=[0.0], kmax=0.01)
        _, _, pk = camb.get_results(pars).get_linear_matter_power_spectrum()
        self.assertTrue(np.all(np.isfinite(pk)) and np.all(pk > 0))

        # source windows are ignored (not used uninitialised) when no C_l are wanted
        pars.set_matter_power(redshifts=[0.0], kmax=0.5)
        ref = camb.get_results(pars).get_matter_transfer_data().transfer_data
        zstar = camb.get_background(pars).get_derived_params()["zstar"]
        pars.SourceWindows = [sources.GaussianSourceWindow(redshift=0.5, source_type="counts", sigma=0.1)]
        np.testing.assert_array_equal(camb.get_results(pars).get_matter_transfer_data().transfer_data, ref)
        self.assertEqual(camb.get_background(pars).get_derived_params()["zstar"], zstar)

        # sigma8 from transfer-only results (not calculated until the power spectra are)
        pars.SourceWindows = []
        results = camb.get_results(pars)
        transfers = camb.get_transfer_functions(pars)
        self.assertEqual(transfers.get_sigma8()[0], results.get_sigma8()[0])
        self.assertEqual(camb.get_transfer_functions(pars).get_fsigma8()[0], results.get_fsigma8()[0])
        self.assertIsNone(camb.get_transfer_functions(pars).get_matter_transfer_data().sigma_8)
        with self.assertRaises(CAMBError):
            camb.get_background(pars).get_sigmaR(8)

    def testCalcPowerSpectraOwnParams(self):
        # results.Params is a view of the Fortran parameters, which are reset between the tensor and scalar passes
        pars = def_set_params(H0=67.5, ombh2=0.022, omch2=0.122, As=2e-9, ns=0.965, r=0.1, lmax=600, silent=True)
        results = camb.get_results(pars)
        ref = results.get_cmb_power_spectra(CMB_unit="muK")["total"]
        results.calc_power_spectra(results.Params)
        np.testing.assert_allclose(results.get_cmb_power_spectra(CMB_unit="muK")["total"], ref, rtol=1e-10)
        self.assertTrue(results.Params.WantScalars and results.Params.WantTensors)

    def testInstances(self):
        pars = def_set_params(H0=69.1, ombh2=0.032, omch2=0.122, As=3e-9, ns=0.91, omk=0.013, redshifts=[0.0], kmax=0.5)
        data = camb.get_background(pars)
        res1 = data.angular_diameter_distance(0.7)
        drag1 = data.get_derived_params()["rdrag"]
        pars2 = def_set_params(H0=65, ombh2=0.022, omch2=0.122, As=3e-9, ns=0.91)
        data2 = camb.get_background(pars2)
        res2 = data2.angular_diameter_distance(1.7)
        drag2 = data2.get_derived_params()["rdrag"]
        self.assertAlmostEqual(res1, data.angular_diameter_distance(0.7))
        self.assertAlmostEqual(res2, data2.angular_diameter_distance(1.7))
        self.assertAlmostEqual(drag1, data.get_derived_params()["rdrag"])
        self.assertEqual(pars2.InitPower.ns, data2.Params.InitPower.ns)
        data2.calc_background(pars)
        self.assertEqual(pars.InitPower.ns, data2.Params.InitPower.ns)
        self.assertAlmostEqual(res1, data2.angular_diameter_distance(0.7))
        data3 = camb.get_results(pars2)
        cl3 = data3.get_lensed_scalar_cls(1000)
        self.assertAlmostEqual(res2, data3.angular_diameter_distance(1.7))
        self.assertAlmostEqual(drag2, data3.get_derived_params()["rdrag"], places=3)
        self.assertAlmostEqual(drag1, data.get_derived_params()["rdrag"], places=3)
        pars.set_for_lmax(3000, lens_potential_accuracy=1)
        camb.get_results(pars)
        del data3
        data4 = camb.get_results(pars2)
        cl4 = data4.get_lensed_scalar_cls(1000)
        np.testing.assert_allclose(cl4, cl3, atol=1e-20, rtol=1e-5)

    def testSubObjectViews(self):
        import gc

        # assigning a view of an existing allocatable (or a list including one) must copy it before Fortran
        # frees the old value
        pars = camb.CAMBparams()
        pars.Recomb.set_params(recfast_approx_model=recombination.recfast_planck)
        state = pars.Recomb.__getstate__()
        pars.Recomb = pars.Recomb
        self.assertEqual(pars.Recomb.__getstate__(), state)  # the allocator typically overwrites the first fields
        pars.SourceWindows = [sources.GaussianSourceWindow(redshift=0.5, source_type="counts", bias=1.3, sigma=0.04)]
        pars.SourceWindows = list(pars.SourceWindows) + [sources.GaussianSourceWindow(redshift=1, sigma=0.1)]
        self.assertEqual([w.redshift for w in pars.SourceWindows], [0.5, 1])
        self.assertEqual(pars.SourceWindows[0].bias, 1.3)
        # views of sub-objects keep their owner alive
        pars = camb.CAMBparams()
        pars.InitPower.set_params(As=2.1e-9, ns=0.97)
        pars.z_outputs = [0.1, 0.2]
        init_power, z_outputs = pars.InitPower, pars.z_outputs
        del pars
        gc.collect()
        _ = [camb.set_params(As=1e-9, ns=0.9, H0=70, z_outputs=[5, 6]) for _ in range(5)]
        self.assertEqual((init_power.As, init_power.ns), (2.1e-9, 0.97))
        self.assertEqual(list(z_outputs), [0.1, 0.2])

    def testPowers(self):
        pars = new_def_params()
        pars.set_cosmology(H0=67.5, ombh2=0.022, omch2=0.122, mnu=0.07, omk=0)
        pars.set_dark_energy()  # re-set defaults
        pars.InitPower.set_params(ns=0.965, As=2e-9)
        pars.NonLinearModel.set_params(halofit_version="takahashi")

        self.assertAlmostEqual(pars.scalar_power(1), 1.801e-9, 4)
        self.assertAlmostEqual(pars.scalar_power([1, 1.5])[0], 1.801e-9, 4)

        pars.set_matter_power(nonlinear=True, silent=True)
        self.assertEqual(pars.NonLinear, model.NonLinear_pk)
        pars.set_matter_power(redshifts=[0.0, 0.17, 3.1], silent=True, nonlinear=False)
        data = camb.get_results(pars)

        kh, z, pk = data.get_matter_power_spectrum(1e-4, 1, 20)

        _kh2, _z2, pk2 = data.get_linear_matter_power_spectrum()

        s8 = data.get_sigma8()
        self.assertAlmostEqual(s8[0], 0.24686, 3)
        self.assertAlmostEqual(s8[2], 0.80044, 3)
        fs8 = data.get_fsigma8()
        self.assertAlmostEqual(fs8[0], 0.2431, 3)
        self.assertAlmostEqual(fs8[2], 0.424712, 3)

        pars.NonLinear = model.NonLinear_both

        data.calc_power_spectra(pars)
        _kh3, _z3, pk3 = data.get_matter_power_spectrum(1e-4, 1, 20)
        self.assertAlmostEqual(pk[-1][-3], 51.924, 2)
        self.assertAlmostEqual(pk3[-1][-3], 57.734, 2)
        self.assertAlmostEqual(pk2[-2][-4], 56.454, 2)
        camb.set_feedback_level(0)

        PKnonlin = camb.get_matter_power_interpolator(pars, nonlinear=True)
        # the CMB is not calculated, whether or not the parameters ask for it
        pars_cls = pars.copy()
        pars_cls.WantCls = not pars.WantCls
        kh_test = np.logspace(-4.9, 1, 30)
        np.testing.assert_allclose(
            camb.get_matter_power_interpolator(pars_cls, nonlinear=True).P([0, 1], kh_test),
            PKnonlin.P([0, 1], kh_test),
            rtol=1e-10,
        )
        pars.set_matter_power(
            redshifts=[0, 0.09, 0.15, 0.42, 0.76, 1.5, 2.3, 5.5, 8.9], silent=True, kmax=10, k_per_logint=5
        )
        pars.NonLinear = model.NonLinear_both
        results = camb.get_results(pars)
        kh, z, pk = results.get_nonlinear_matter_power_spectrum()
        pk_interp = PKnonlin.P(z, kh)
        self.assertTrue(np.sum((pk / pk_interp - 1) ** 2) < 0.005)
        # the largest scales, which the transfer-only wavenumber sampling has to include
        self.assertLess(kh[0], 1.1e-5)
        np.testing.assert_allclose(pk_interp[:, kh < 2e-4], pk[:, kh < 2e-4], rtol=1e-3)
        # a small kmax still has to give the non-linear correction enough range
        PK_smallk = camb.get_matter_power_interpolator(pars, kmax=0.05, zs=[0, 1], nonlinear=True)
        PK_bigk = camb.get_matter_power_interpolator(pars, kmax=1, zs=[0, 1], nonlinear=True)
        np.testing.assert_allclose(
            PK_smallk.P([0, 1], kh_test[kh_test < 0.05]), PK_bigk.P([0, 1], kh_test[kh_test < 0.05]), rtol=1e-6
        )
        # closed models, where only integer nu exist: compare with the sampling used when the CMB is calculated
        pars_closed = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.12, As=2e-9, ns=0.965, omk=-0.02)
        pars_closed.set_matter_power(redshifts=[0, 1], kmax=0.5, silent=True)
        PK_cmb, _, kh_cmb = camb.get_results(pars_closed).get_matter_power_interpolator(
            nonlinear=False, return_z_k=True
        )
        PK_closed = camb.get_matter_power_interpolator(pars_closed, zs=[0, 1], kmax=0.5, nonlinear=False)
        self.assertAlmostEqual(PK_closed.kmin, kh_cmb[0], delta=1e-8)
        kh_test = np.logspace(np.log10(kh_cmb[0] * 1.001), -1, 200)
        np.testing.assert_allclose(PK_closed.P([0, 1], kh_test), PK_cmb.P([0, 1], kh_test), rtol=2e-3)
        PKnonlin2 = results.get_matter_power_interpolator(nonlinear=True, extrap_kmax=500)
        pk_interp2 = PKnonlin2.P(z, kh)
        self.assertTrue(np.sum((pk_interp / pk_interp2 - 1) ** 2) < 0.005)

        # The nonlinear matter grid can move when CMB source sampling changes; compare at a fixed physical k/h.
        def pk_at_fixed_kh(halofit_version, kh_value=0.44223076105117803):
            pars.NonLinearModel.set_params(halofit_version=halofit_version)
            kh, _, pk = results.get_nonlinear_matter_power_spectrum(params=pars)
            return np.exp(np.interp(np.log(kh_value), np.log(kh), np.log(pk[0])))

        self.assertAlmostEqual(pk_at_fixed_kh("mead"), 814.9, delta=0.5)

        self.assertAlmostEqual(pk_at_fixed_kh("mead2016"), 814.9, delta=0.5)

        self.assertAlmostEqual(pk_at_fixed_kh("mead2015"), 791.3, delta=0.5)

        self.assertAlmostEqual(pk_at_fixed_kh("mead2020"), 815.8, delta=0.5)

        self.assertAlmostEqual(pk_at_fixed_kh("mead2020_feedback"), 799.0, delta=0.5)

        lmax = 4000
        pars.set_for_lmax(lmax, lens_potential_accuracy=0)
        cls = data.get_cmb_power_spectra(pars)
        data.get_total_cls(2000)
        cls_unlensed = data.get_unlensed_scalar_cls(2500)
        data.get_tensor_cls(2000)
        cls_lensed = data.get_lensed_scalar_cls(3000)
        data.get_lens_potential_cls(2000)

        cls_lensed2 = data.get_lensed_cls_with_spectrum(data.get_lens_potential_cls()[:, 0], lmax=3000)
        np.testing.assert_allclose(cls_lensed2[2:, :], cls_lensed[2:, :], rtol=1e-4, atol=1e-18)
        cls_lensed2 = data.get_partially_lensed_cls(1, lmax=3000)
        np.testing.assert_allclose(cls_lensed2[2:, :], cls_lensed[2:, :], rtol=1e-4, atol=1e-18)
        cls_lensed2 = data.get_partially_lensed_cls(0, lmax=2500)
        np.testing.assert_allclose(cls_lensed2[2:, :], cls_unlensed[2:, :], rtol=1e-4, atol=1e-18)

        full_method = camb.lensing_method_curv_corr_full

        # Check lensed CL against python, including the same high-L template extension
        # used by the full Fortran curved-sky path.
        unlensed_scalar = data.get_unlensed_scalar_cls(data.Params.max_l)
        clpp = data.get_lens_potential_cls(data.Params.max_l)[:, 0]
        lens_lmax = data.Params.max_l - data.Params.lens_output_margin + 50 + 750
        if camb.config.AccuracyTarget > 0:
            boost = data.Params.Accuracy.AccuracyBoost * data.Params.Accuracy.LensingBoost
            lens_lmax = (
                data.Params.max_l
                - data.Params.lens_output_margin
                + 50
                + max(750, int(np.ceil((0.45 * (data.Params.max_l - data.Params.lens_output_margin) + 400) * boost)))
            )
        lens_lmax = min(8000, lens_lmax)
        cls_lensed2 = correlations.lensed_cls(
            unlensed_scalar,
            clpp,
            lmax=lens_lmax,
            lmax_lensed=3000,
            delta_cls=False,
            use_lensing_template=True,
            low_l_ee_taper=True,  # the Fortran short-range (AccurateBB=F) path tapers the kernel
            template_l_scale=data.lensing_template_l_scale(),
        )
        cls_lensed_full = data.get_lensed_cls_with_spectrum(clpp, lmax=3000, lensing_method=full_method)
        np.testing.assert_allclose(cls_lensed2[2:3000, 2], cls_lensed_full[2:3000, 2], rtol=1e-6, atol=1e-18)
        np.testing.assert_allclose(cls_lensed2[2:3000, 1], cls_lensed_full[2:3000, 1], rtol=1e-6, atol=1e-18)
        np.testing.assert_allclose(cls_lensed2[2:3000, 0], cls_lensed_full[2:3000, 0], rtol=1e-6, atol=1e-18)
        self.assertTrue(
            np.all(
                np.abs(
                    (cls_lensed2[2:3000, 3] - cls_lensed_full[2:3000, 3])
                    / np.sqrt(cls_lensed2[2:3000, 0] * cls_lensed2[2:3000, 1])
                )
                < 1e-8
            )
        )

        optimized_method = camb.lensing_method_optimized
        pars = new_def_params()
        pars.set_cosmology(H0=67)
        pars.set_for_lmax(2500, lens_potential_accuracy=1)
        pars.Accuracy.AccurateBB = True
        data = camb.get_results(pars)
        clpp = data.get_lens_potential_cls()[:, 0]
        cls_lensed_full = data.get_lensed_cls_with_spectrum(clpp, lmax=2500, lensing_method=full_method)
        cls_lensed_optimized = data.get_lensed_cls_with_spectrum(clpp, lmax=2500, lensing_method=optimized_method)
        np.testing.assert_allclose(cls_lensed_optimized[2:, :], cls_lensed_full[2:, :], rtol=1e-12)
        cls_lensed_fused = data.get_lensed_cls_with_spectrum(
            clpp, lmax=2500, lensing_method=camb.lensing_method_curv_corr_full_fused
        )
        fused_peak_error = np.max(np.abs(cls_lensed_fused - cls_lensed_full), axis=0) / np.max(
            np.abs(cls_lensed_full), axis=0
        )
        self.assertTrue(np.all(fused_peak_error < 5e-7), fused_peak_error)

        pars = new_def_params()
        pars.set_cosmology(H0=67)
        pars.set_for_lmax(2500, lens_potential_accuracy=1)
        pars.Accuracy.AccurateBB = False
        data = camb.get_results(pars)
        clpp = data.get_lens_potential_cls()[:, 0]
        original_method = camb.config.lensing_method
        cls_lensed_curv = data.get_lensed_cls_with_spectrum(
            clpp, lmax=2500, lensing_method=camb.lensing_method_curv_corr
        )
        cls_lensed_optimized = data.get_lensed_cls_with_spectrum(clpp, lmax=2500, lensing_method=optimized_method)
        np.testing.assert_allclose(cls_lensed_optimized[2:, :], cls_lensed_curv[2:, :], rtol=1e-7)
        self.assertEqual(camb.config.lensing_method, original_method)

        corr, xvals, weights = correlations.gauss_legendre_correlation(cls["lensed_scalar"])
        clout = correlations.corr2cl(corr, xvals, weights, 2500)
        self.assertTrue(np.all(np.abs(clout[2:2300, 2] / cls["lensed_scalar"][2:2300, 2] - 1) < 1e-3))

        pars = new_def_params()
        pars.set_cosmology(H0=78, YHe=0.22)
        pars.set_for_lmax(2000, lens_potential_accuracy=1)
        pars.WantTensors = True
        results = camb.get_transfer_functions(pars)
        from camb import initialpower

        cls = []
        for r in [0, 0.2, 0.4]:
            inflation_params = initialpower.InitialPowerLaw()
            inflation_params.set_params(ns=0.96, r=r, nt=0)
            results.power_spectra_from_transfer(inflation_params, silent=True)
            cls += [results.get_total_cls(CMB_unit="muK")]
        np.testing.assert_allclose((cls[1] - cls[0])[2:300, 2] * 2, (cls[2] - cls[0])[2:300, 2], rtol=1e-3)

        # Check generating tensors and scalars together
        pars = new_def_params()
        pars.set_cosmology(H0=67)
        lmax = 2000
        pars.set_for_lmax(lmax, lens_potential_accuracy=1)
        pars.InitPower.set_params(ns=0.96, r=0)
        pars.WantTensors = False
        results = camb.get_results(pars)
        cl1 = results.get_total_cls(lmax, CMB_unit="muK")
        pars.InitPower.set_params(ns=0.96, r=0.1, nt=0)
        pars.WantTensors = True
        results = camb.get_results(pars)
        cl2 = results.get_lensed_scalar_cls(lmax, CMB_unit="muK")
        ctensor2 = results.get_tensor_cls(lmax, CMB_unit="muK")
        results = camb.get_transfer_functions(pars)
        results.Params.InitPower.set_params(ns=1.1, r=1)
        inflation_params = initialpower.InitialPowerLaw()
        inflation_params.set_params(ns=0.96, r=0.05, nt=0)
        results.power_spectra_from_transfer(inflation_params, silent=True)
        cl3 = results.get_lensed_scalar_cls(lmax, CMB_unit="muK")
        ctensor3 = results.get_tensor_cls(lmax, CMB_unit="muK")
        np.testing.assert_allclose(ctensor2, ctensor3 * 2, rtol=1e-4)
        np.testing.assert_allclose(cl1, cl2, rtol=1e-4)
        # These are identical because all scalar spectra were identical (non-linear corrections change it  otherwise)
        np.testing.assert_allclose(cl1, cl3, rtol=1e-4)

        pars = new_def_params()
        pars.set_cosmology(H0=67.5, ombh2=0.022, omch2=0.122, mnu=0.07, omk=0)
        pars.set_for_lmax(2500, lens_potential_accuracy=0)
        pars.min_l = 2
        res = camb.get_results(pars)
        cls = res.get_lensed_scalar_cls(2000)
        pars.min_l = 1
        res = camb.get_results(pars)
        cls2 = res.get_lensed_scalar_cls(2000)
        np.testing.assert_allclose(cls[2:, 0:2], cls2[2:, 0:2], rtol=1e-4)
        np.testing.assert_allclose(cls2[1, 0], 1.303942e-10, rtol=3e-3)
        self.assertAlmostEqual(cls[1, 0], 0)

    def testLensingCorrelationsLmax(self):
        clpp = np.zeros(301)
        clpp[1:201] = 1e-7
        x = np.array([0.95, 0.99])
        np.testing.assert_allclose(
            correlations.lensing_correlations(clpp, x, lmax=200), correlations.lensing_correlations(clpp[:201], x)
        )
        self.assertAlmostEqual(correlations.lensing_R(clpp, lmax=200) / correlations.lensing_R(clpp), 1, places=14)

    def testLensingTemplateTailPhase(self):
        # Low omch2 moves the acoustic peaks by ~5% relative to the Planck 2018 high-L template. Unless the template
        # is shifted by the peak-scale ratio, the TE tail above max_l jumps and the short-range lensing correlation
        # rings into the top output L; the full-range result is insensitive to that step.
        pars = def_set_params(H0=67, ombh2=0.0226, omch2=0.08, As=2.1e-9, ns=0.96, lmax=2800, lens_potential_accuracy=1)
        data = camb.get_results(pars)
        self.assertAlmostEqual(data.scale, 1.0528, places=3)
        clpp = data.get_lens_potential_cls()[:, 0]
        fast = data.get_lensed_cls_with_spectrum(clpp, lmax=2800, lensing_method=camb.lensing_method_curv_corr)
        full = data.get_lensed_cls_with_spectrum(clpp, lmax=2800, lensing_method=camb.lensing_method_curv_corr_full)
        ell = np.arange(2000, 2801)
        te_diff = np.abs(fast[ell, 3] - full[ell, 3]) / np.sqrt(full[ell, 0] * full[ell, 1])
        self.assertLess(np.max(te_diff), 5e-4)
        np.testing.assert_allclose(fast[ell, 1], full[ell, 1], rtol=3e-4)

    def testLensingTemplateTailFit(self):
        # High ombh2 changes the shape of the damping tail relative to the template, so a template tail matched only
        # at the cut multipole biases the top few hundred lensed L by a few 1e-3; the fitted tail should not
        pars = def_set_params(H0=67, ombh2=0.03, omch2=0.12, As=2.1e-9, ns=0.96, lmax=4000)
        data = camb.get_results(pars)
        unlensed = data.get_unlensed_scalar_cls(4000)
        clpp = data.get_lens_potential_cls(4000)[:, 0]
        truth = correlations.lensed_cls(unlensed, clpp, lmax=4000, lmax_lensed=2500)
        lcut = 2700
        tailed = correlations.lensed_cls(
            unlensed[: lcut + 1],
            clpp,
            lmax=4000,
            lmax_lensed=2500,
            use_lensing_template=True,
            template_l_scale=data.lensing_template_l_scale(),
        )
        ell = np.arange(2000, 2501)
        self.assertLess(np.max(np.abs(tailed[ell, 0] / truth[ell, 0] - 1)), 1.2e-3)
        self.assertLess(np.max(np.abs(tailed[ell, 1] / truth[ell, 1] - 1)), 4e-4)
        te_err = np.abs(tailed[ell, 3] - truth[ell, 3]) / np.sqrt(truth[ell, 0] * truth[ell, 1])
        self.assertLess(np.max(te_err), 5e-4)
        # Lensing potential tail fitted above lcut too: BB at high L depends on it (~9e-4 with point matching)
        tailed_pp = correlations.lensed_cls(
            unlensed[: lcut + 1],
            clpp[: lcut + 1],
            lmax=4000,
            lmax_lensed=2500,
            use_lensing_template=True,
            template_l_scale=data.lensing_template_l_scale(),
        )
        self.assertLess(np.max(np.abs(tailed_pp[ell, 2] / truth[ell, 2] - 1)), 3e-4)
        # The template EE is slightly negative at L ~ 7000-7300; tails reaching there must stay finite
        for scale in (0.98, data.lensing_template_l_scale()):
            tail = correlations._fit_template_tail(unlensed, lcut, 7999, scale, correlations._lensing_template())
            self.assertTrue(np.all(np.isfinite(tail)))

    def testLensingPotentialTailAboveTemplate(self):
        # Lensed C_L at L ~ 5000-6500 depend on the lensing potential well above L = 8000 (where the template data
        # ends; truncating it there gives errors of a few percent), so the template is continued above that
        pars = def_set_params(H0=67, ombh2=0.022, omch2=0.12, As=2.1e-9, ns=0.96, lmax=10000, lens_potential_accuracy=4)
        data = camb.get_results(pars)
        unlensed = data.get_unlensed_scalar_cls(10000)
        clpp = data.get_lens_potential_cls(10000)[:, 0]
        truth = correlations.lensed_cls(unlensed, clpp, lmax=10000, lmax_lensed=6500)
        tailed = correlations.lensed_cls(
            unlensed,
            clpp[:7001],
            lmax=10000,
            lmax_lensed=6500,
            use_lensing_template=True,
            template_l_scale=data.lensing_template_l_scale(),
        )
        ell = np.arange(5000, 6501)
        for i in range(3):
            self.assertLess(np.max(np.abs(tailed[ell, i] / truth[ell, i] - 1)), 1.5e-3)

        # Fortran: lensed spectra near lmax = 7000 need the lensing range well above 8000 (errors ~1e-1 if capped there)
        def lensed(lmax):
            pars = def_set_params(
                H0=67, ombh2=0.022, omch2=0.12, As=2.1e-9, ns=0.96, lmax=lmax, lens_potential_accuracy=8
            )
            pars.max_eta_k = 144000
            return camb.get_results(pars).get_lensed_scalar_cls(CMB_unit="muK")

        reference, cls = lensed(10000), lensed(7000)
        ell = np.arange(5500, 7001)
        for i in range(3):
            self.assertLess(np.max(np.abs(cls[ell, i] / reference[ell, i] - 1)), 3e-3)
        template = correlations._lensing_template()
        self.assertEqual(template.shape[0], 20001)
        self.assertTrue(np.all(template[8000:, [0, 4]] > 0))
        self.assertTrue(np.all(np.diff(template[8000:, 4]) < 0))

    def testMatterPowerExtrapolation(self):
        # With fewer than two output points inside the computed k range there is no pair of output values to
        # extrapolate from, so the tail must follow the last two computed k values
        pars = def_set_params(
            H0=67.5, ombh2=0.022, omch2=0.122, As=2e-9, ns=0.965, redshifts=[0.0, 1.0], kmax=1.0, silent=True
        )
        pars.WantCls = False
        results = camb.get_results(pars)
        kh_calc, _, pk_calc = results.get_linear_matter_power_spectrum()
        kh_max = kh_calc[-1]
        # The primordial spectrum is a power law, so linear extrapolation in the log is a power law in P(k)
        slope = np.log(pk_calc[:, -1] / pk_calc[:, -2]) / np.log(kh_max / kh_calc[-2])

        def from_last_computed(kh):
            return pk_calc[:, -1:] * (kh / kh_max) ** slope[:, np.newaxis]

        with self.assertLogs("camb.results", level="WARNING"):
            # No output points inside the computed range
            kh, _, pk = results.get_matter_power_spectrum(2 * kh_max, 20 * kh_max, 5, have_power_spectra=True)
            np.testing.assert_allclose(pk, from_last_computed(kh), rtol=1e-6)
            # Only the first output point inside the computed range
            kh, _, pk = results.get_matter_power_spectrum(0.9 * kh_max, 20 * kh_max, 4, have_power_spectra=True)
            np.testing.assert_allclose(pk[:, 1:], from_last_computed(kh[1:]), rtol=1e-6)
            self.assertTrue(np.all(pk[:, 0] > pk[:, 1]))
            # One point below the computed range, one inside and one above
            kh, _, pk = results.get_matter_power_spectrum(kh_calc[0] / 100, 100 * kh_max, 3, have_power_spectra=True)
            np.testing.assert_allclose(pk[:, 2], from_last_computed(kh[2:])[:, 0], rtol=1e-6)
            # Two output points inside: continues the line through them, as before
            kh, _, pk = results.get_matter_power_spectrum(0.4 * kh_max, 6.4 * kh_max, 5, have_power_spectra=True)
            np.testing.assert_allclose(pk[:, 2:], pk[:, 1:-1] ** 2 / pk[:, :-2], rtol=1e-6)

    def testGeneralizedLensingKernel(self):
        """Check the local/common N=0 regressions and global first-response unlensed limit."""
        lmax = 48
        ell = np.arange(lmax + 1, dtype=np.float64)
        envelope = np.exp(-((ell / 35) ** 2))
        cls = np.zeros((lmax + 1, 4))
        cls[:, 0] = envelope / (1 + ell / 20)
        cls[:, 1] = 0.4 * envelope
        cls[:, 2] = 0.03 * envelope
        cls[:, 3] = 0.15 * envelope
        cls[:2] = 0
        clpp = np.zeros(lmax + 1)
        clpp[2:] = 2e-5 * np.exp(-ell[2:] / 20)

        xvals, weights = correlations._cached_gauss_legendre(73, cache=False)
        _, expected = correlations.lensed_correlations(cls, clpp, xvals, weights, lmax=lmax)
        transform_args = {
            "clpp": clpp,
            "xvals": xvals,
            "weights": weights,
            "lmax": lmax,
            "deriv_x": (0, 0),
            "deriv_y": (0, 0),
        }
        tt = correlations.local_lensed_derivative_spectrum(cls[:, 0], 0, 0, **transform_args)
        pol_plus = correlations.local_lensed_derivative_spectrum(cls[:, 1] + cls[:, 2], 2, 2, **transform_args)
        pol_minus = correlations.local_lensed_derivative_spectrum(cls[:, 1] - cls[:, 2], 2, -2, **transform_args)
        te = correlations.local_lensed_derivative_spectrum(cls[:, 3], 2, 0, **transform_args)
        actual = np.column_stack((tt, (pol_plus + pol_minus) / 2, (pol_plus - pol_minus) / 2, te))

        np.testing.assert_allclose(actual[2:], expected[2:], rtol=1e-10, atol=1e-12)

        common_tt = correlations.lensed_spin_response_cls(
            cls[:, 0],
            0,
            0,
            clpp,
            xvals,
            weights,
            lmax=lmax,
            include_n0=True,
        )["N0"]
        # The scalar common-damping table is exactly CAMB's legacy TT kernel. The legacy spin kernels
        # also high-l approximate several subleading prefactors, so their finite-l TE
        # and polarization outputs are deliberately covered by the local regression above instead.
        np.testing.assert_allclose(common_tt[2:], expected[2:, 0], rtol=1e-8, atol=2e-12)

        expected_gradient_cls = np.column_stack(
            (cls[:, 0], cls[:, 1], cls[:, 2], np.zeros(lmax + 1), cls[:, 3], np.zeros(lmax + 1))
        )
        for backend in ("global", "local"):
            gradient_cls = correlations.lensed_gradient_cls(
                cls, np.zeros_like(clpp), lmax=lmax, cache=False, response_backend=backend
            )
            np.testing.assert_allclose(gradient_cls[3:], expected_gradient_cls[3:], rtol=1e-10, atol=1e-12)
            np.testing.assert_array_equal(gradient_cls[2, 1:], 0)
            self.assertTrue(np.all(np.isfinite(gradient_cls)))

        # Keep the established local response as the default until the spherical response has independent
        # nonzero-lensing polarization and finite-difference coverage.
        default_grad = correlations.lensed_gradient_cls(cls, clpp, lmax=lmax, cache=False)
        np.testing.assert_array_equal(
            default_grad,
            correlations.lensed_gradient_cls(cls, clpp, lmax=lmax, cache=False, response_backend="local"),
        )

        # The fused Fortran transform is algebraically the same full-sky source backend. This comparison
        # exercises non-zero BB, both derivative helicities, and the transverse parity combinations.
        fortran_grad = correlations.lensed_gradient_cls(
            cls,
            clpp,
            lmax=lmax,
            sampling_factor=1.5,
            implementation="fortran",
        )
        python_grad = correlations.lensed_gradient_cls(
            cls,
            clpp,
            lmax=lmax,
            sampling_factor=1.5,
            cache=False,
        )
        np.testing.assert_allclose(fortran_grad[:, :3], python_grad[:, :3], rtol=2e-11, atol=2e-13)
        np.testing.assert_allclose(fortran_grad[:, 3:], python_grad[:, 3:], rtol=2e-9, atol=2e-13)
        fortran_lc1 = correlations.lensed_gradient_cls(
            cls,
            clpp,
            lmax=lmax,
            sampling_factor=1.5,
            implementation="fortran",
            remapping_backend="bessel_1index",
        )
        python_lc1 = correlations.lensed_gradient_cls(
            cls,
            clpp,
            lmax=lmax,
            sampling_factor=1.5,
            cache=False,
            remapping_backend="bessel_1index",
        )
        np.testing.assert_allclose(fortran_lc1, python_lc1, rtol=5e-10, atol=2e-13)
        fortran_lc2 = correlations.lensed_gradient_cls(
            cls,
            clpp,
            lmax=lmax,
            sampling_factor=1.5,
            implementation="fortran",
            remapping_backend="bessel_2index",
        )
        python_lc2 = correlations.lensed_gradient_cls(
            cls,
            clpp,
            lmax=lmax,
            sampling_factor=1.5,
            cache=False,
            remapping_backend="bessel_2index",
        )
        np.testing.assert_allclose(fortran_lc2, python_lc2, rtol=5e-10, atol=2e-13)
        with self.assertRaisesRegex(ValueError, "requires response_backend"):
            correlations.lensed_gradient_cls(cls, clpp, implementation="fortran", response_backend="common_hermite")

        # The fused scalar N=2 path shares one recurrence pool across H0, H2, G0, and G2.
        # Check every compiled remapping level against four independent generic-spin transforms.
        for remapping_backend in ("quadratic_common", "bessel_1index", "bessel_2index"):
            python_second = correlations.lensed_scalar_second_derivative_cls(
                cls[:, 0],
                clpp,
                lmax=lmax,
                sampling_factor=1.5,
                cache=False,
                remapping_backend=remapping_backend,
            )
            fortran_second = correlations.lensed_scalar_second_derivative_cls(
                cls[:, 0],
                clpp,
                lmax=lmax,
                sampling_factor=1.5,
                remapping_backend=remapping_backend,
                implementation="fortran",
            )
            np.testing.assert_allclose(fortran_second, python_second, rtol=5e-10, atol=2e-13)
        with self.assertRaisesRegex(ValueError, "supports"):
            correlations.lensed_scalar_second_derivative_cls(
                cls[:, 0], clpp, implementation="fortran", remapping_backend="exact_rotation"
            )

        # C_gl(x) is free once sigma^2(x) is known, and C_gl(1) = 2R.
        sigma2, Cg2, Cgl = correlations.lensing_correlations(clpp, xvals, lmax, return_cgl=True)
        np.testing.assert_array_equal(correlations.lensing_correlations(clpp, xvals, lmax), (sigma2, Cg2))
        np.testing.assert_allclose(Cgl + sigma2, Cgl[0] + sigma2[0], rtol=1e-13)
        self.assertAlmostEqual(Cgl[0] + sigma2[0], 2 * correlations.lensing_R(clpp, lmax), places=15)

        # Symmetrized derivative weights: N=1 must be the kappa factors and lambda^{2,0} = -(l(l+1)-s^2).
        ell_weights = np.arange(lmax + 1, dtype=np.float64)
        for spin in (-2, -1, 0, 1, 2):
            np.testing.assert_allclose(
                correlations._symmetrized_derivative_weight(lmax, spin, 1, 1),
                correlations._kappa_plus(ell_weights, spin),
                atol=1e-13,
            )
            np.testing.assert_allclose(
                correlations._symmetrized_derivative_weight(lmax, spin, 1, -1),
                correlations._kappa_minus(ell_weights, spin),
                atol=1e-13,
            )
            mask = ell_weights >= abs(spin)
            np.testing.assert_allclose(
                correlations._symmetrized_derivative_weight(lmax, spin, 2, 0)[mask],
                -(ell_weights * (ell_weights + 1) - spin**2)[mask],
                atol=2e-12,
            )

    def testFullSkyResponseMath(self):
        """Regression tests for common-damping response algebra and low-index Wigner recurrence."""
        ell = 11.0
        lam = ell * (ell + 1)
        S = 2e-5
        known_blocks = {
            (0, 0): 1.0,
            (2, 0): np.sqrt(lam * (lam - 2)) / 4,
            (2, 2): 1.0,
            (2, 1): -np.sqrt(lam - 2) / 2,
            (3, 2): -np.sqrt(lam - 6) / 2,
            (4, 2): np.sqrt((lam - 6) * (lam - 12)) / 4,
        }
        for (m, n), prefactor in known_blocks.items():
            common = prefactor * np.exp(-lam * S / 4)
            self.assertAlmostEqual(correlations._response_block(ell, S, m, n), common, places=13)
            common_derivative = -lam / 4 * common
            self.assertAlmostEqual(correlations._response_block(ell, S, m, n, 1), common_derivative, places=12)

        # The scalar tables are generated from the two signed covariance paths at each retained
        # Wick order, rather than copied from the compact equations below. Check their inventories
        # and the exact-kappa STF contraction that differs from the legacy high-l specialization.
        generated_counts = {
            "N0": 6,
            "R1_parallel": 12,
            "R1_perp": 12,
            "H0": 6,
            "H2": 12,
            "G0": 12,
            "G2": 9,
        }
        for channel, expected_count in generated_counts.items():
            terms = correlations._generate_scalar_cd_response_terms(channel)
            self.assertEqual(len(terms), expected_count)
            self.assertEqual(correlations._response_terms(0, 0, channel), terms)
        h2_d11 = tuple(
            term
            for term in correlations._generate_scalar_cd_response_terms("H2")
            if term.c_power == 1 and term.wigner_pair == (1, 1)
        )
        self.assertEqual(
            h2_d11,
            (
                correlations._ResponseTerm(
                    -1,
                    1,
                    correlations._ResponseBlock(2, 0, 1),
                    correlations._ResponseBlock(0, 0),
                    (1, 1),
                ),
            ),
        )

        # The independently printed compact equations reproduce every generated N=0, N=1, and N=2 table.
        scalar_lmax = 12
        source_ell = 9
        scalar_xvals = np.array([np.cos(0.4)])
        scalar_S = np.array([2e-5])
        scalar_c = np.array([1.3e-5])
        scalar_source = np.zeros(scalar_lmax + 1)
        scalar_source[source_ell] = 1
        scalar_pairs = (
            (0, 0),
            (1, -1),
            (2, -2),
            (1, 0),
            (2, -1),
            (3, -2),
            (2, 0),
            (1, 1),
            (3, -1),
            (4, -2),
            (3, -3),
        )
        scalar_wigner = correlations._wigner_d_low_index(scalar_lmax, scalar_xvals, scalar_pairs)

        def scalar_block(k, deriv=0):
            return correlations._response_block(source_ell, scalar_S, k, 0, deriv)

        B0, B1, B2, B3 = (scalar_block(k) for k in range(4))
        dB0, dB1 = scalar_block(0, 1), scalar_block(1, 1)
        compact_n0 = (
            (B0**2 + scalar_c**2 * dB0**2) * scalar_wigner[0, 0][source_ell]
            + 2 * scalar_c * B1**2 * scalar_wigner[1, -1][source_ell]
            + scalar_c**2 * B2**2 * scalar_wigner[2, -2][source_ell]
        )
        compact_r1 = (
            2 * (B0 * B1 + scalar_c * dB0 * B1 + scalar_c**2 * dB0 * dB1) * scalar_wigner[1, 0][source_ell]
            + scalar_c * B2 * (2 * B1 + scalar_c * dB1) * scalar_wigner[2, -1][source_ell]
            + scalar_c**2 * B2 * B3 * scalar_wigner[3, -2][source_ell]
        )
        response_exp = np.exp(-source_ell * (source_ell + 1) * scalar_S / 2)
        eta = [(-1) ** k * abs(scalar_block(k) / np.sqrt(response_exp)) for k in range(5)]
        source_lam = source_ell * (source_ell + 1)
        compact = {
            "N0": compact_n0,
            "R1_parallel": compact_r1,
            "H0": -source_lam / 2 * compact_n0,
            "H2": response_exp
            * (
                eta[2] * (2 + 3 * scalar_c**2 * source_lam**2 / 16) * scalar_wigner[2, 0][source_ell]
                + 2 * scalar_c * eta[1] ** 2 * eta[2] * scalar_wigner[1, 1][source_ell]
                + 2 * scalar_c * eta[1] * eta[3] * scalar_wigner[3, -1][source_ell]
                + scalar_c**2 * eta[2] * eta[4] * scalar_wigner[4, -2][source_ell]
            ),
            "G0": response_exp
            * (
                2 * eta[1] ** 2 * (1 + scalar_c**2 * source_lam**2 / 16) * scalar_wigner[1, 1][source_ell]
                + scalar_c * source_lam * eta[2] * scalar_wigner[2, 0][source_ell]
                + scalar_c**2 * source_lam / 2 * eta[1] * eta[3] * scalar_wigner[3, -1][source_ell]
            ),
            "G2": response_exp
            * (
                -(eta[1] ** 2) * (2 + 3 * scalar_c**2 * source_lam**2 / 16) * scalar_wigner[1, -1][source_ell]
                - scalar_c * source_lam**2 / 8 * scalar_wigner[0, 0][source_ell]
                - 2 * scalar_c * eta[2] ** 2 * scalar_wigner[2, -2][source_ell]
                - scalar_c**2 * eta[3] ** 2 * scalar_wigner[3, -3][source_ell]
            ),
        }
        scalar_actual = correlations._eval_response_term_tables(
            scalar_lmax,
            scalar_xvals,
            scalar_S,
            scalar_c,
            scalar_source,
            {channel: correlations._response_terms(0, 0, channel) for channel in compact},
        )
        scalar_prefactor = (2 * source_ell + 1) / (4 * np.pi)
        for channel, expected_channel in compact.items():
            np.testing.assert_allclose(
                scalar_actual[channel], scalar_prefactor * expected_channel, rtol=2e-14, atol=1e-12
            )
        with self.assertRaisesRegex(ValueError, "only for scalar"):
            correlations._response_terms(2, 2, "H0")

        # The v22 common-mode identities independently fix the relative signs and normalizations of
        # all four scalar N=2 channels. They remain valid mode by mode after multiplying by an
        # arbitrary common damping E_l(S), provided the beta derivative does not act on that damping.
        identity_beta = np.array([0.08, 0.4, 1.2, 2.4])
        identity_x = np.cos(identity_beta)
        identity_pairs = ((0, 0), (1, 0), (1, 1), (1, -1), (2, 0))
        identity_wigner = correlations._wigner_d_low_index(scalar_lmax, identity_x, identity_pairs)
        for identity_ell in range(2, scalar_lmax + 1):
            identity_lam = identity_ell * (identity_ell + 1)
            identity_mu = np.sqrt(identity_lam * (identity_lam - 2))
            d00 = identity_wigner[0, 0][identity_ell]
            d10 = identity_wigner[1, 0][identity_ell]
            d11 = identity_wigner[1, 1][identity_ell]
            d1m1 = identity_wigner[1, -1][identity_ell]
            d20 = identity_wigner[2, 0][identity_ell]
            d00_prime = np.sqrt(identity_lam) * d10
            np.testing.assert_allclose(
                identity_lam * (d11 - d00),
                -np.tan(identity_beta / 2) * d00_prime,
                rtol=2e-12,
                atol=3e-13,
            )
            np.testing.assert_allclose(
                identity_mu * d20,
                identity_lam * (d00 - d11 + d1m1),
                rtol=2e-12,
                atol=3e-13,
            )

        lmax = 1000
        xvals = np.array([-0.4, 0.37, 0.99999])
        pairs = ((0, 0), (1, 1), (-1, 1), (2, 0), (2, 2), (2, -2))
        actual = correlations._wigner_d_low_index(lmax, xvals, pairs)
        for ix, x in enumerate(xvals):
            (P, _), (d11, dm11), (d20, d22, d2m2) = correlations.legendre_funcs(lmax, x, (0, 1, 2))
            np.testing.assert_allclose(actual[0, 0][:, ix], P, rtol=2e-10, atol=2e-12)
            np.testing.assert_allclose(actual[1, 1][1:, ix], d11, rtol=2e-10, atol=1e-11)
            np.testing.assert_allclose(actual[-1, 1][1:, ix], dm11, rtol=2e-10, atol=1e-11)
            np.testing.assert_allclose(actual[2, 0][2:, ix], d20, rtol=2e-10, atol=1e-11)
            np.testing.assert_allclose(actual[2, 2][2:, ix], d22, rtol=2e-10, atol=1e-11)
            # legendre_funcs deliberately switches to a small-angle series for d2m2; its own
            # truncation controls this comparison near x=1 rather than the recurrence accuracy.
            np.testing.assert_allclose(actual[2, -2][2:, ix], d2m2, rtol=2e-8, atol=1e-9)

        # Sparse values generated with the handoff's arbitrary-precision finite Wigner sum exercise
        # the larger response indices independently of legendre_funcs.
        high_precision_cases = (
            (1000, 6, 2, 0.7, -0.016832598012581784),
            (1000, 5, 5, 0.001, 0.764983165967311),
            (250, 5, -1, 2.0, 0.04044586331212576),
            (500, 2, -4, 0.1, -0.09060727353371062),
            (60, 5, 5, 2.0, 0.10627229692955087),
        )
        reference_xvals = np.array(tuple(dict.fromkeys(np.cos(case[3]) for case in high_precision_cases)))
        reference_pairs = tuple(dict.fromkeys((case[1], case[2]) for case in high_precision_cases))
        reference = correlations._wigner_d_low_index(1000, reference_xvals, reference_pairs)
        for case_l, m, n, beta, expected_wigner in high_precision_cases:
            ix = np.flatnonzero(reference_xvals == np.cos(beta))[0]
            self.assertAlmostEqual(
                reference[m, n][case_l, ix], expected_wigner, delta=3e-12 + 3e-11 * abs(expected_wigner)
            )

        # The reduced N=0 spin-2 tables must reproduce the published CL05 xi+/- X-block formulas.
        lmax = 12
        source_ell = 9
        xvals = np.array([np.cos(0.4)])
        sigma2 = np.array([2e-5])
        Cg2 = np.array([1.3e-5])
        source_cl = np.zeros(lmax + 1)
        source_cl[source_ell] = 1
        wigner = correlations._wigner_d_low_index(
            lmax, xvals, ((2, 2), (3, 1), (4, 0), (2, -2), (1, -1), (3, -3), (0, 0), (4, -4))
        )

        def xb(m, n, deriv=0):
            return correlations._response_block(source_ell, sigma2, m, n, deriv)

        c = Cg2
        xi_plus = (
            xb(2, 2) ** 2 * wigner[2, 2][source_ell]
            + 2 * c * xb(3, 2) * xb(2, 1) * wigner[3, 1][source_ell]
            + c**2 * (xb(2, 2, 1) ** 2 * wigner[2, 2][source_ell] + xb(4, 2) * xb(2, 0) * wigner[4, 0][source_ell])
        )
        xi_minus = (
            xb(2, 2) ** 2 * wigner[2, -2][source_ell]
            + c * (xb(2, 1) ** 2 * wigner[1, -1][source_ell] + xb(3, 2) ** 2 * wigner[3, -3][source_ell])
            + c**2
            / 2
            * (
                2 * xb(2, 2, 1) ** 2 * wigner[2, -2][source_ell]
                + xb(2, 0) ** 2 * wigner[0, 0][source_ell]
                + xb(4, 2) ** 2 * wigner[4, -4][source_ell]
            )
        )
        prefactor = (2 * source_ell + 1) / (4 * np.pi)
        actual_plus = correlations._eval_response_terms(
            lmax, xvals, sigma2, Cg2, source_cl, correlations._response_terms(2, 2, "N0")
        )
        actual_minus = correlations._eval_response_terms(
            lmax, xvals, sigma2, Cg2, source_cl, correlations._response_terms(2, -2, "N0")
        )
        np.testing.assert_allclose(actual_plus, prefactor * xi_plus, rtol=2e-14, atol=1e-14)
        np.testing.assert_allclose(actual_minus, prefactor * xi_minus, rtol=2e-14, atol=1e-14)

        # R1_perp is a real Cartesian endpoint response component (not a phase convention), and must
        # vanish identically for scalar TT by parity (Sec. "Special cases": "parity forces the
        # transverse response to vanish" for s=t=0).
        clpp = np.zeros(lmax + 1)
        clpp[2:] = 1e-9
        cl_xy = np.zeros(lmax + 1)
        cl_xy[source_ell] = 1
        scalar_perp = correlations.lensed_response_correlations(
            cl_xy, 0, 0, clpp, xvals, lmax, channels=("R1_perp",), sigma2=sigma2, Cg2=Cg2
        )["R1_perp"]
        self.assertEqual(scalar_perp.dtype, np.float64)
        np.testing.assert_array_equal(scalar_perp, 0)
        te_perp = correlations.lensed_response_correlations(
            cl_xy, 2, 0, clpp, xvals, lmax, channels=("R1_perp",), sigma2=sigma2, Cg2=Cg2
        )["R1_perp"]
        self.assertEqual(te_perp.dtype, np.float64)
        self.assertNotEqual(te_perp[0], 0)

    def testCurvedSkyRemappingBackends(self):
        """Check the full Bessel sums, exact rotations/scores, and complex-safe streaming transform."""
        ell_in = 6
        lmax = ell_in
        xvals = np.array([-0.4, 0.2, 0.75])
        sigma2 = np.array([2e-4, 1e-4, 5e-5])
        Cg2 = np.array([3e-5, -2e-5, 1e-5])
        Cgl = np.array([4e-5, 3e-5, 2e-5])
        source = np.zeros(lmax + 1)
        source[ell_in] = 1
        prefactor = (2 * ell_in + 1) / (4 * np.pi)
        for u, v in ((0, 0), (1, 0), (2, -1)):
            one_index = correlations._stream_bessel_kernel_chi(
                lmax, xvals, u, v, sigma2, Cg2, source, backend="bessel_1index"
            )
            two_index = correlations._stream_bessel_kernel_chi(
                lmax, xvals, u, v, sigma2, Cg2, source, Cgl=Cgl, backend="bessel_2index"
            )
            expected_one = []
            expected_two = []
            for index, x in enumerate(xvals):
                A = ell_in * (ell_in + 1) * Cg2[index] / 2
                B = ell_in * (ell_in + 1) * Cgl[index] / 2
                kernel_one = 0
                kernel_two = 0
                for nu in range(-lmax - 4, lmax + 5):
                    a, b = u + nu, v - nu
                    if max(abs(a), abs(b)) <= ell_in:
                        row = correlations._wigner_d_grid(ell_in, np.array([x]), a, b)[ell_in, 0]
                        kernel_one += iv(nu, A) * row
                    for mu in range(-lmax - 4, lmax + 5):
                        a, b = u + mu + nu, v + mu - nu
                        if max(abs(a), abs(b)) <= ell_in:
                            row = correlations._wigner_d_grid(ell_in, np.array([x]), a, b)[ell_in, 0]
                            kernel_two += np.exp(-B) * iv(mu, B) * iv(nu, A) * row
                damping = prefactor * np.exp(-ell_in * (ell_in + 1) * sigma2[index] / 2)
                expected_one.append(damping * kernel_one)
                expected_two.append(damping * kernel_two)
            np.testing.assert_allclose(one_index, expected_one, rtol=2e-13, atol=2e-14)
            np.testing.assert_allclose(two_index, expected_two, rtol=2e-13, atol=2e-14)

        # Suppressing the LC2 common-mode Wigner-index shift makes its mu sum scalar. The resulting
        # exp(-B) sum_mu I_mu(B)=1 is exactly the damping reduction used by LC1, for either sign of B.
        for common_argument in (-0.3, 0.4):
            mu = np.arange(-40, 41)
            self.assertAlmostEqual(np.exp(-common_argument) * np.sum(iv(mu, common_argument)), 1.0, places=14)

        # The level-three four-dimensional Smolyak rule has 49 merged common/difference nodes and
        # integrates the Gaussian moments needed by the N=2 score exactly. A realistic-deflection
        # finite-rotation calculation then agrees with a much larger product reference.
        sparse_points, sparse_weights = correlations._standard_normal_smolyak_grid(3)
        self.assertEqual(sparse_points.shape, (49, 4))
        self.assertAlmostEqual(np.sum(sparse_weights), 1.0, places=14)
        self.assertAlmostEqual(np.dot(sparse_weights, sparse_points[:, 0] ** 2), 1.0, places=14)
        self.assertAlmostEqual(
            np.dot(sparse_weights, sparse_points[:, 0] ** 2 * sparse_points[:, 1] ** 2), 1.0, places=14
        )
        with self.assertRaisesRegex(ValueError, "exact_sparse_level"):
            correlations._standard_normal_smolyak_grid(0)

        sparse_source = np.zeros(12)
        sparse_source[3] = 1
        sparse_source[8] = 0.3
        sparse_mode_directions = np.array(
            (
                (
                    (3e-8, 1e-8, 1.5e-8, 2.5e-8),
                    (1e-8, 3e-8, 3e-8, 1e-8),
                ),
                (
                    (0.5e-8, -0.4e-8, 0.3e-8, -0.2e-8),
                    (-0.3e-8, 0.2e-8, -0.1e-8, 0.4e-8),
                ),
            )
        )
        sparse_common = {
            "lmax": 11,
            "xvals": np.array([0.35, 0.8]),
            "u": 2,
            "v": -1,
            "source_cl": sparse_source,
            "tau2": 3e-7,
            "c_parallel": np.array([1e-7, 2.8e-7]),
            "c_perp": np.array([-0.5e-7, 2.7e-7]),
            "source_oversampling": 24,
            "mean_response_order": 2,
            "mode_covariance_directions": sparse_mode_directions,
        }
        product_reference = correlations._exact_rotation_correlation(cubature_order=9, **sparse_common)
        sparse_reference = correlations._exact_rotation_correlation(
            cubature_backend="smolyak", sparse_level=4, **sparse_common
        )
        np.testing.assert_allclose(sparse_reference["N0"], product_reference["N0"], rtol=2e-12, atol=2e-13)
        np.testing.assert_allclose(
            sparse_reference["mean_first"], product_reference["mean_first"], rtol=2e-10, atol=5e-12
        )
        np.testing.assert_allclose(
            sparse_reference["mean_second"], product_reference["mean_second"], rtol=2e-9, atol=5e-9
        )
        np.testing.assert_allclose(
            sparse_reference["covariance_jvp"], product_reference["covariance_jvp"], rtol=2e-8, atol=1e-15
        )

        # The production exact N=1 path batches all 14 physical helicity correlations. Check its
        # source weights, repeated-pair handling, phases, and recombination against independent
        # single-correlation calls.
        gradient_lmax = 6
        gradient_ell = np.arange(gradient_lmax + 1)
        gradient_cls = np.zeros((gradient_lmax + 1, 4))
        gradient_cls[2:, 0] = np.exp(-gradient_ell[2:] / 5)
        gradient_cls[2:, 1] = 0.4 * np.exp(-gradient_ell[2:] / 4)
        gradient_cls[2:, 2] = 0.02 * np.exp(-gradient_ell[2:] / 3)
        gradient_cls[2:, 3] = 0.2 * np.exp(-gradient_ell[2:] / 4.5)
        gradient_clpp = np.zeros(gradient_lmax + 1)
        gradient_clpp[1:] = 2e-7 * np.exp(-gradient_ell[1:] / 5)
        gradient_x, gradient_weights = np.polynomial.legendre.leggauss(int(1.4 * gradient_lmax) + 1)
        gradient_sigma2, gradient_cg2, gradient_cgl = correlations.lensing_correlations(
            gradient_clpp, gradient_x, gradient_lmax, return_cgl=True
        )
        exact_common = {
            "clpp": gradient_clpp,
            "xvals": gradient_x,
            "weights": gradient_weights,
            "lmax": gradient_lmax,
            "deriv_y": (0, 0),
            "sigma2": gradient_sigma2,
            "Cg2": gradient_cg2,
            "Cgl": gradient_cgl,
            "remapping_backend": "exact_rotation",
            "exact_cubature_backend": "smolyak",
            "exact_sparse_level": 3,
            "exact_source_oversampling": 16,
        }

        def unbatched_components(source_cl, source_spin, target_spin):
            minus = correlations.local_lensed_derivative_spectrum(
                source_cl, -source_spin, target_spin, deriv_x=(1, 1), **exact_common
            )
            plus = correlations.local_lensed_derivative_spectrum(
                source_cl, -source_spin, target_spin, deriv_x=(1, -1), **exact_common
            )
            return (minus + plus) / 2, (minus - plus) / 2

        unbatched_gradient = np.zeros((gradient_lmax + 1, 6))
        unbatched_gradient[:, 0], _ = unbatched_components(gradient_cls[:, 0], 0, 0)
        gradient_parallel = {}
        gradient_perpendicular = {}
        for source_spin in (2, -2):
            for target_spin in (2, -2):
                pp_source = gradient_cls[:, 1] - source_spin * target_spin / 4 * gradient_cls[:, 2]
                gradient_parallel[source_spin, target_spin], gradient_perpendicular[source_spin, target_spin] = (
                    unbatched_components(pp_source, source_spin, target_spin)
                )
        unbatched_gradient[:, 1] = 0.25 * sum(gradient_parallel.values())
        unbatched_gradient[:, 2] = 0.25 * (
            -gradient_parallel[2, 2] + gradient_parallel[2, -2] + gradient_parallel[-2, 2] - gradient_parallel[-2, -2]
        )
        unbatched_gradient[:, 3] = -0.5 * (gradient_perpendicular[2, 2] - gradient_perpendicular[-2, -2])
        tp_parallel = {}
        tp_perpendicular = {}
        for source_spin in (2, -2):
            tp_parallel[source_spin], tp_perpendicular[source_spin] = unbatched_components(
                gradient_cls[:, 3], source_spin, 0
            )
        unbatched_gradient[:, 4] = 0.5 * (tp_parallel[2] + tp_parallel[-2])
        unbatched_gradient[:, 5] = 0.5 * (-tp_perpendicular[2] + tp_perpendicular[-2])
        unbatched_gradient[:3, 1:] = 0
        batched_gradient = correlations.lensed_gradient_cls(
            gradient_cls,
            gradient_clpp,
            lmax=gradient_lmax,
            sampling_factor=1.4,
            cache=False,
            remapping_backend="exact_rotation",
            exact_cubature_backend="smolyak",
            exact_sparse_level=3,
            exact_source_oversampling=16,
        )
        np.testing.assert_allclose(batched_gradient, unbatched_gradient, rtol=2e-8, atol=2e-12)

        # The exact pullback interpolates a band-limited source correlation at cubature-dependent
        # separations. Its default quintic/oversampled grid must be substantially below the physical
        # LC2-to-exact effects in the small spin channels.
        interpolation_lmax = 64
        source_mode = np.zeros(interpolation_lmax + 1)
        source_mode[3:] = np.exp(-np.arange(3, interpolation_lmax + 1) / 30) * np.sin(
            np.arange(3, interpolation_lmax + 1)
        )
        _, source_interpolator = correlations._source_spin_interpolator(interpolation_lmax, source_mode, (3, -2), 16)
        interpolation_angles = np.linspace(0.013, np.pi - 0.017, 173)
        direct_source = correlations._source_spin_correlation(
            interpolation_lmax, np.cos(interpolation_angles), source_mode, (3, -2)
        )
        interpolation_error = np.max(np.abs(source_interpolator(interpolation_angles) - direct_source))
        self.assertLess(interpolation_error / np.max(np.abs(direct_source)), 1e-8)

        # The exact finite-rotation kernel is an average of unitary Wigner matrices, hence a
        # contraction. Build the complete ell=2 block from single-mode correlations as an
        # implementation check independent of the final CMB projection.
        exact_ell = 2
        exact_source = np.zeros(exact_ell + 1)
        exact_source[exact_ell] = 1
        exact_prefactor = (2 * exact_ell + 1) / (4 * np.pi)
        exact_block = np.empty((2 * exact_ell + 1, 2 * exact_ell + 1), dtype=np.complex128)
        for row, u in enumerate(range(-exact_ell, exact_ell + 1)):
            for column, v in enumerate(range(-exact_ell, exact_ell + 1)):
                exact_block[row, column] = (
                    correlations._exact_rotation_correlation(
                        exact_ell,
                        np.array([np.cos(0.7)]),
                        u,
                        v,
                        exact_source,
                        0.01,
                        np.array([0.003]),
                        np.array([-0.002]),
                        cubature_order=7,
                        source_oversampling=24,
                    )[0]
                    / exact_prefactor
                )
        self.assertLessEqual(np.max(np.abs(exact_block)), 1 + 2e-10)
        self.assertLessEqual(np.linalg.svd(exact_block, compute_uv=False)[0], 1 + 2e-10)

        # At coincidence the common modes remain finite while the difference modes collapse. The
        # exact N=0 evaluator handles that reduced support without dividing by a null variance.
        for u, v in ((0, 0), (2, 2), (1, 0)):
            coincidence = (
                correlations._exact_rotation_correlation(
                    exact_ell,
                    np.array([1.0]),
                    u,
                    v,
                    exact_source,
                    0.01,
                    np.array([0.01]),
                    np.array([0.01]),
                    cubature_order=7,
                    source_oversampling=24,
                )[0]
                / exact_prefactor
            )
            self.assertAlmostEqual(coincidence, float(u == v), delta=3e-11)

        # Direct matrix phases, including the analytic Euler-pole limits.
        def rz(angle):
            cosine, sine = np.cos(angle), np.sin(angle)
            return np.array(((cosine, -sine, 0), (sine, cosine, 0), (0, 0, 1)))

        def ry(angle):
            cosine, sine = np.cos(angle), np.sin(angle)
            return np.array(((cosine, 0, sine), (0, 1, 0), (-sine, 0, cosine)))

        rng = np.random.default_rng(1234)
        for gamma in (0, 1e-7, 0.7, np.pi - 1e-7, np.pi):
            zeta1, zeta2 = rng.uniform(-np.pi, np.pi, 2)
            rotation = rz(zeta1) @ ry(gamma) @ rz(zeta2)
            for u, v in ((0, 0), (2, 2), (2, -2), (-1, 1)):
                if (gamma == 0 and u != v) or (gamma == np.pi and u != -v):
                    continue
                _, phase = correlations._relative_rotation_spin_phase(rotation[None], u, v)
                self.assertAlmostEqual(phase[0], np.exp(-1j * (u * zeta1 + v * zeta2)), places=12)

        # Complex spectra survive both streaming passes. Every backend is the identity at zero lensing.
        lmax = 16
        ell = np.arange(lmax + 1)
        complex_cl = np.zeros(lmax + 1, dtype=np.complex128)
        complex_cl[3:] = np.exp(-ell[3:] / 9) * (1 + 0.2j)
        zero_pp = np.zeros(lmax + 1)
        xvals, weights = np.polynomial.legendre.leggauss(2 * lmax + 1)
        for backend in ("quadratic_common", "bessel_1index", "bessel_2index", "exact_rotation"):
            actual = correlations.local_lensed_derivative_spectrum(
                complex_cl,
                2,
                -1,
                zero_pp,
                xvals,
                weights,
                lmax=lmax,
                deriv_x=(0, 0),
                deriv_y=(0, 0),
                remapping_backend=backend,
            )
            np.testing.assert_allclose(actual[3:], complex_cl[3:], rtol=2e-11, atol=2e-12)

        second = correlations.lensed_scalar_second_derivative_cls(
            complex_cl.real, zero_pp, lmax=lmax, sampling_factor=2, cache=False
        )
        expected_second = np.repeat(complex_cl.real[2:, None], 4, axis=1)
        np.testing.assert_allclose(second[2:], expected_second, rtol=2e-11, atol=2e-12)

        # In this module's standard D=Rz Ry Rz convention the fixed-index flat limit is J_(b-a),
        # not J_(a-b). This sign matters whenever a-b is odd (notably the N=1 descendants).
        beta = 0.01
        d10 = correlations._wigner_d_grid(1000, np.array([np.cos(beta)]), 1, 0)[1000, 0]
        self.assertAlmostEqual(d10, jv(-1, 1000.5 * beta), delta=2e-6)

        # Exact Gaussian Hermite scores agree with deterministic endpoint-mean finite differences.
        source = np.zeros(6)
        source[3] = 1
        delta_tau2 = 0.0012
        delta_parallel = np.array([0.0004])
        delta_perpendicular = np.array([-0.0003])
        mode_covariance_direction = np.column_stack(
            (
                delta_tau2 + delta_parallel,
                delta_tau2 - delta_parallel,
                delta_tau2 + delta_perpendicular,
                delta_tau2 - delta_perpendicular,
            )
        )
        response = correlations._exact_rotation_correlation(
            5,
            np.array([0.35]),
            0,
            0,
            source,
            0.01,
            np.array([0.003]),
            np.array([-0.002]),
            cubature_order=8,
            source_oversampling=16,
            mean_response_order=2,
            mode_covariance_directions=mode_covariance_direction,
        )
        exact_channels = correlations._scalar_exact_mean_response_channels(response["mean_second"])
        np.testing.assert_allclose(
            exact_channels["H0_exact"],
            (response["mean_second"][:, 0, 0] + response["mean_second"][:, 1, 1]) / 2,
        )
        np.testing.assert_allclose(
            exact_channels["H2_exact"],
            (response["mean_second"][:, 0, 0] - response["mean_second"][:, 1, 1]) / 2,
        )
        np.testing.assert_allclose(
            exact_channels["G0_exact"],
            (response["mean_second"][:, 0, 2] + response["mean_second"][:, 1, 3]) / 2,
        )
        np.testing.assert_allclose(
            exact_channels["G2_exact"],
            (response["mean_second"][:, 0, 2] - response["mean_second"][:, 1, 3]) / 2,
        )
        source_dl = np.zeros(6)
        source_dl[3] = 3 * 4 / (2 * np.pi)
        public_channels = correlations.exact_gaussian_scalar_response_correlations(
            source_dl,
            np.zeros(6),
            np.array([0.35]),
            lmax=5,
            cubature_order=8,
            source_oversampling=16,
            sigma2=np.array([0.019]),
            Cg2=np.array([-0.005]),
            Cgl=np.array([0.001]),
        )
        np.testing.assert_allclose(public_channels["N0"], response["N0"])
        for channel, value in exact_channels.items():
            np.testing.assert_allclose(public_channels[channel], value)
        with self.assertRaisesRegex(ValueError, "four endpoint Cartesian"):
            correlations._scalar_exact_mean_response_channels(np.zeros((2, 3, 3)))
        step = 3e-4
        plus = np.array([step, 0, 0, 0])
        minus = -plus

        def shifted(shift):
            return correlations._exact_rotation_correlation(
                5,
                np.array([0.35]),
                0,
                0,
                source,
                0.01,
                np.array([0.003]),
                np.array([-0.002]),
                cubature_order=8,
                source_oversampling=16,
                mean_shift=shift,
            )[0]

        first_difference = (shifted(plus) - shifted(minus)) / (2 * step)
        second_difference = (shifted(plus) - 2 * shifted(np.zeros(4)) + shifted(minus)) / step**2
        self.assertAlmostEqual(first_difference, response["mean_first"][0, 0], delta=3e-6)
        self.assertAlmostEqual(second_difference, response["mean_second"][0, 0, 0], delta=2e-4)

        # Whitened Price weights give covariance JVPs without differentiating the finite-rotation
        # geometry. Check an arbitrary physical common/difference direction against a centered
        # covariance finite difference using the same product cubature.
        covariance_step = 3e-3

        def perturbed_covariance(sign):
            return correlations._exact_rotation_correlation(
                5,
                np.array([0.35]),
                0,
                0,
                source,
                0.01 + sign * covariance_step * delta_tau2,
                np.array([0.003]) + sign * covariance_step * delta_parallel,
                np.array([-0.002]) + sign * covariance_step * delta_perpendicular,
                cubature_order=8,
                source_oversampling=16,
            )[0]

        covariance_difference = (perturbed_covariance(1) - perturbed_covariance(-1)) / (2 * covariance_step)
        self.assertAlmostEqual(covariance_difference, response["covariance_jvp"][0, 0], delta=2e-9)

        # The public lens-spectrum path maps an arbitrary D_L^{phi phi} direction into the same four
        # diagonal covariance modes. This is the direct matrix-free lensing-band JVP interface.
        base_clpp = np.zeros(6)
        base_clpp[1:] = 2e-7 * np.exp(-np.arange(1, 6) / 4)
        clpp_direction = np.zeros(6)
        clpp_direction[1:] = base_clpp[1:] * np.linspace(-0.3, 0.5, 5)
        public_common = {
            "cl_xy": source_dl,
            "s": 0,
            "t": 0,
            "xvals": np.array([-0.2, 0.4]),
            "lmax": 5,
            "response_order": 0,
            "cubature_order": 8,
            "source_oversampling": 16,
        }
        public_jvp = correlations.exact_gaussian_spin_response_correlations(
            clpp=base_clpp, clpp_directions=clpp_direction, **public_common
        )["covariance_jvp"][:, 0]
        lensing_step = 1e-2
        plus_clpp = correlations.exact_gaussian_spin_response_correlations(
            clpp=base_clpp + lensing_step * clpp_direction, **public_common
        )
        minus_clpp = correlations.exact_gaussian_spin_response_correlations(
            clpp=base_clpp - lensing_step * clpp_direction, **public_common
        )
        public_correlation_difference = (plus_clpp - minus_clpp) / (2 * lensing_step)
        np.testing.assert_allclose(public_jvp, public_correlation_difference, atol=2e-12)

        public_weights = np.array([0.8, 1.2])
        spectrum_jvp = correlations.exact_gaussian_spin_covariance_jvp_cls(
            clpp=base_clpp,
            clpp_directions=np.array((clpp_direction, -0.4 * clpp_direction)),
            weights=public_weights,
            **{name: value for name, value in public_common.items() if name != "response_order"},
        )
        ell = np.arange(6)
        expected_spectrum_jvp = correlations._wigner_d_transform(
            5, public_common["xvals"], public_weights, public_correlation_difference, (0, 0)
        ) * (ell * (ell + 1) / (2 * np.pi))
        np.testing.assert_allclose(spectrum_jvp[:, 0], expected_spectrum_jvp, atol=2e-12)
        np.testing.assert_allclose(spectrum_jvp[:, 1], -0.4 * spectrum_jvp[:, 0], atol=2e-12)
        output_cotangent = np.linspace(-0.7, 0.9, 6)
        spectrum_vjp = correlations.exact_gaussian_spin_covariance_vjp_cls(
            clpp=base_clpp,
            weights=public_weights,
            output_cotangent=output_cotangent,
            **{name: value for name, value in public_common.items() if name != "response_order"},
        )
        self.assertAlmostEqual(
            np.dot(output_cotangent, spectrum_jvp[:, 0]), np.dot(spectrum_vjp, clpp_direction), delta=2e-12
        )

        with self.assertRaisesRegex(ValueError, "zero-variance Gaussian modes"):
            correlations._exact_rotation_correlation(
                5,
                np.array([1.0]),
                0,
                0,
                source,
                0.01,
                np.array([0.01]),
                np.array([0.01]),
                mode_covariance_directions=np.ones(4),
            )

    def testSave(self):
        pars = def_set_params(
            H0=67.5, ombh2=0.022, omch2=0.122, As=2e-9, ns=0.95, redshifts=[0.4, 31.5], kmax=0.1, silent=True
        )
        pars.set_dark_energy(w=-0.7, wa=0.2, dark_energy_model="ppf")
        from camb.sources import GaussianSourceWindow

        pars.SourceWindows = [GaussianSourceWindow(), GaussianSourceWindow(redshift=1)]
        s = repr(pars)
        pars2 = eval(s)
        assert repr(pars2) == s
        assert "DarkEnergyPPF" in str(pars2)
        b = pickle.dumps(pars)
        pars2 = pickle.loads(b)
        assert repr(pars2) == s
        pars2.InitPower = initialpower.SplinedInitialPower()
        with self.assertRaises(TypeError):
            repr(pars2)

    def testSigmaR(self):
        pars = new_def_params()
        pars.set_cosmology(H0=67.5, ombh2=0.022, omch2=0.122, mnu=0.07, omk=0)
        pars.InitPower.set_params(ns=0.965, As=2e-9)
        pars.set_matter_power(nonlinear=False)
        results = camb.get_results(pars)
        sigma8 = results.get_sigma8_0()
        self.assertAlmostEqual(sigma8, results.get_sigmaR(8)[-1], places=3)
        self.assertAlmostEqual(sigma8, results.get_sigmaR(np.array([8]), z_indices=-1)[-1], places=3)
        self.assertAlmostEqual(results.get_sigmaR(8)[-1], results.get_sigmaR(8, z_indices=-1))
        pars.set_matter_power(nonlinear=False, k_per_logint=0, kmax=2)

        results = camb.get_results(pars)
        P, _z, k = results.get_matter_power_interpolator(
            nonlinear=False, hubble_units=False, k_hunit=False, return_z_k=True, extrap_kmax=100, silent=True
        )
        truth = 0.800679  # from high kmax, high accuracy boost
        self.assertTrue(abs(results.get_sigmaR(8)[-1] / sigma8 - 1) < 1e-3)

        def get_sigma(_ks, dlogk):
            x = _ks * 8 / (pars.H0 / 100)
            w = (3 * (np.sin(x) - x * np.cos(x)) / x**3) ** 2
            w[x < 1e-2] = 1 - x[x < 1e-2] ** 2 / 2
            Ps = P.P(0, _ks) * _ks**3 / (2 * np.pi**2)
            return np.sqrt(np.dot(w, Ps * dlogk))

        logk = np.arange(np.log(1e-5), np.log(20.0), 1.0 / 100)
        ks = np.exp(logk)
        py_sigma = get_sigma(ks, logk[1] - logk[0])
        self.assertAlmostEqual(py_sigma, truth, places=3)
        # no interpolation
        logk = np.log(k)
        diffs = (logk[2:] - logk[:-2]) / 2
        ks = k[1:-1]
        py_sigma2 = get_sigma(ks, diffs)
        self.assertAlmostEqual(py_sigma2, truth, places=3)
        self.assertTrue(abs(results.get_sigmaR(8)[-1] / truth - 1) < 1e-4)
        self.assertTrue(abs(results.get_sigmaR(np.array([8]), z_indices=-1)[-1] / truth - 1) < 1e-4)
        pars.set_matter_power(nonlinear=False, k_per_logint=0, kmax=1.2, redshifts=np.arange(0, 10, 2), silent=True)
        results = camb.get_results(pars)
        sigmas = results.get_sigmaR(np.arange(1, 20, 1), hubble_units=False, z_indices=None)
        pars.Accuracy.AccuracyBoost = 2
        results = camb.get_results(pars)
        sigmas2 = results.get_sigmaR(np.arange(1, 20, 1), hubble_units=False, z_indices=None)
        np.testing.assert_allclose(sigmas, sigmas2, rtol=1e-3)
        pars.Accuracy.AccuracyBoost = 1
        pars.set_matter_power(nonlinear=False, k_per_logint=100, kmax=10, redshifts=np.arange(0, 10, 2), silent=True)
        results = camb.get_results(pars)
        sigmas2 = results.get_sigmaR(np.arange(1, 20, 1), hubble_units=False, z_indices=None)
        self.assertAlmostEqual(sigmas2[4, 2], 1.77346, places=3)
        self.assertTrue(np.all(np.abs(sigmas[:, 1:] / sigmas2[:, 1:] - 1) < 1e-3))
        self.assertTrue(np.all(np.abs(sigmas[:, 0] / sigmas2[:, 0] - 1) < 2e-3))

    def testTimeTransfers(self):
        from camb import initialpower

        pars = def_set_params(H0=69, YHe=0.22, lmax=2000, lens_potential_accuracy=1, ns=0.96, As=2.5e-9)
        results1 = camb.get_results(pars)
        cl1 = results1.get_total_cls()

        pars = def_set_params(H0=69, YHe=0.22, lmax=2000, lens_potential_accuracy=1)
        results = camb.get_transfer_functions(pars, only_time_sources=True)
        inflation_params = initialpower.InitialPowerLaw()
        inflation_params.set_params(ns=0.96, As=2.5e-9)
        results.power_spectra_from_transfer(inflation_params)
        cl2 = results.get_total_cls()
        np.testing.assert_allclose(cl1, cl2, rtol=1e-4)
        inflation_params.set_params(ns=0.96, As=1.9e-9)
        results.power_spectra_from_transfer(inflation_params)
        inflation_params.set_params(ns=0.96, As=2.5e-9)
        results.power_spectra_from_transfer(inflation_params)
        cl2 = results.get_total_cls()
        np.testing.assert_allclose(cl1, cl2, rtol=1e-4)

        pars = new_def_params()
        pars.set_cosmology(H0=78, YHe=0.22)
        pars.set_for_lmax(2000, lens_potential_accuracy=1)
        pars.WantTensors = True
        results = camb.get_transfer_functions(pars, only_time_sources=True)
        cls = []
        for r in [0, 0.2, 0.4]:
            inflation_params = initialpower.InitialPowerLaw()
            inflation_params.set_params(ns=0.96, r=r, nt=0)
            results.power_spectra_from_transfer(inflation_params)
            cls += [results.get_total_cls(CMB_unit="muK")]
        np.testing.assert_allclose((cls[1] - cls[0])[2:300, 2] * 2, (cls[2] - cls[0])[2:300, 2], rtol=1e-3)

    def testDarkEnergy(self):
        pars = new_def_params()
        pars.set_cosmology(H0=71)
        pars.InitPower.set_params(ns=0.965, r=0)
        for m in ["fluid", "ppf"]:
            pars.set_dark_energy(w=-0.7, wa=0.2, dark_energy_model=m)
            C1 = camb.get_results(pars).get_cmb_power_spectra()
            a = np.logspace(-5, 0, 1000)
            w = -0.7 + 0.2 * (1 - a)
            pars2 = pars.copy()
            pars2.set_dark_energy_w_a(a, w, dark_energy_model=m)
            C2 = camb.get_results(pars2).get_cmb_power_spectra()
            for f in ["lens_potential", "lensed_scalar"]:
                np.testing.assert_allclose(C1[f][2:, 0], C2[f][2:, 0], rtol=1e-4, atol=5e-14)
            pars3 = pars2.copy()
            self.assertAlmostEqual(-0.7, pars3.DarkEnergy.w)
        a = np.logspace(-5, 0, 200)
        with self.assertLogs("camb.dark_energy", level="WARNING"):
            dark_energy.DarkEnergyFluid().set_w_a_table(a, -1 + 1e-7 + 0.5 * (0.5 - a) ** 2)
        # phantom models that only touch w=-1 are allowed; crossing and non-finite inputs are errors
        dark_energy.DarkEnergyFluid().set_params(w=-1.0, wa=-0.1)
        with self.assertRaises(CAMBError):
            dark_energy.DarkEnergyFluid().set_params(w=-0.9, wa=-0.3)
        for de in [dark_energy.DarkEnergyFluid(), dark_energy.DarkEnergyPPF()]:
            de.wa = np.nan
            pars.DarkEnergy = de
            with self.assertRaises(CAMBError):
                camb.get_background(pars)
        pars.DarkEnergy = dark_energy.AxionEffectiveFluid()
        pars.DarkEnergy.set_params(w_n=2, fde_zc=0.1, zc=3000)
        with self.assertRaises(CAMBError):
            camb.get_background(pars)

    def testInitialPower(self):
        pars = new_def_params()
        pars.set_cosmology(H0=67)
        import ctypes

        P = camb.InitialPowerLaw()
        P2 = ctypes.pointer(P)
        self.assertEqual(P.As, pars.InitPower.As)
        As = 1.8e-9
        ns = 0.8
        P.set_params(As=As, ns=ns)
        self.assertEqual(P.As, As)
        self.assertEqual(P2.contents.As, As)

        pars2 = new_def_params()
        pars2.set_cosmology(H0=67)
        pars2.InitPower.set_params(As=1.7e-9, ns=ns)
        self.assertEqual(pars2.InitPower.As, 1.7e-9)
        pars.set_initial_power(pars2.InitPower)
        self.assertEqual(pars.InitPower.As, 1.7e-9)
        pars.set_initial_power(P)
        self.assertEqual(pars.InitPower.As, As)

        ks = np.logspace(-5.5, 2, 1000)
        pk = (ks / P.pivot_scalar) ** (ns - 1) * As
        pars2.set_initial_power_table(ks, pk)
        self.assertAlmostEqual(pars2.scalar_power(1.1), pars.scalar_power(1.1), delta=As * 1e-4)
        sp = camb.SplinedInitialPower(ks=ks, PK=pk)
        pars2.set_initial_power(sp)
        self.assertAlmostEqual(pars2.scalar_power(1.1), pars.scalar_power(1.1), delta=As * 1e-4)
        self.assertFalse(sp.has_tensors())
        self.assertFalse(pars2.InitPower.has_tensors())

        sp = camb.SplinedInitialPower()
        sp.set_scalar_log_regular(10 ** (-5.5), 10.0**2, pk)
        pars2.set_initial_power(sp)
        self.assertAlmostEqual(pars2.scalar_power(1.1), pars.scalar_power(1.1), delta=As * 1e-4)

        sp.set_tensor_log_regular(10 ** (-5.5), 10.0**2, pk)
        pars2.set_initial_power(sp)
        self.assertAlmostEqual(pars2.tensor_power(1.1), pars.scalar_power(1.1), delta=As * 1e-4)
        self.assertTrue(sp.has_tensors())
        sp.set_tensor_table([], [])
        self.assertFalse(sp.has_tensors())
        pars2.set_initial_power(sp)

        results = camb.get_results(pars2)
        cl = results.get_lensed_scalar_cls(CMB_unit="muK")
        pars.InitPower.set_params(As=As, ns=ns)
        results2 = camb.get_results(pars)
        cl2 = results2.get_lensed_scalar_cls(CMB_unit="muK")
        np.testing.assert_allclose(cl, cl2, rtol=1e-4)
        P = camb.InitialPowerLaw(As=2.1e-9, ns=0.9)
        pars2.set_initial_power(P)
        pars.InitPower.set_params(As=2.1e-9, ns=0.9)
        self.assertAlmostEqual(pars2.scalar_power(1.1), pars.scalar_power(1.1), delta=As * 1e-4)

        def PK(k, A, n):
            return A * (k / 0.05) ** (n - 1) * (1 + 0.1 * np.sin(10 * k))

        pars.set_initial_power_function(PK, args=(3e-9, 0.95))
        P = pars.scalar_power(ks)
        np.testing.assert_almost_equal(P, PK(ks, 3e-9, 0.95), decimal=4)

    # noinspection PyTypeChecker
    def testSources(self):
        from camb.sources import GaussianSourceWindow, SplinedSourceWindow

        pars = new_def_params()
        pars.set_cosmology(H0=64, mnu=0)
        pars.set_for_lmax(1200, lens_potential_accuracy=0)
        pars.Want_CMB = False
        pars.SourceWindows = [
            GaussianSourceWindow(redshift=0.17, source_type="counts", bias=1.2, sigma=0.04, dlog10Ndm=-0.2),
            GaussianSourceWindow(redshift=0.5, source_type="lensing", sigma=0.07, dlog10Ndm=0),
        ]
        pars.SourceTerms.limber_windows = True
        results = camb.get_results(pars)
        cls = results.get_source_cls_dict()
        zs = np.arange(0, 0.5, 0.02)
        W = np.exp(-((zs - 0.17) ** 2) / 2 / 0.04**2) / np.sqrt(2 * np.pi) / 0.04

        ks = np.logspace(-4, 3, 50)
        bias_kz = 1.2 * np.ones((len(ks), len(zs)))
        test_windows = [
            SplinedSourceWindow(bias=1.2, dlog10Ndm=-0.2, z=zs, W=W),
            SplinedSourceWindow(bias_z=1.2 * np.ones_like(zs), dlog10Ndm=-0.2, z=zs, W=W),
            SplinedSourceWindow(k_bias=ks, bias_kz=bias_kz, dlog10Ndm=-0.2, z=zs, W=W),
        ]
        for window in test_windows:
            pars.SourceWindows[0] = window
            results = camb.get_results(pars)
            cls2 = results.get_source_cls_dict()
            np.testing.assert_allclose(cls2["W1xW1"][2:1200], cls["W1xW1"][2:1200], rtol=1e-3)

        pars.SourceWindows = [GaussianSourceWindow(redshift=1089, source_type="lensing", sigma=30)]
        results = camb.get_results(pars)
        cls = results.get_source_cls_dict()
        PP = cls["PxP"]
        ls = np.arange(0, PP.shape[0])
        np.testing.assert_allclose(PP / 4 * (ls * (ls + 1)), cls["W1xW1"], rtol=1e-3, atol=1e-10)
        np.testing.assert_allclose(PP / 2 * np.sqrt(ls * (ls + 1)), cls["PxW1"], rtol=1e-3, atol=1e-10)
        # test something sharp with redshift distortions (tricky..)
        from scipy import signal

        zs = np.arange(1.9689, 2.1057, (2.1057 - 1.9689) / 2000)
        W = signal.windows.tukey(len(zs), alpha=0.1)
        pars = new_def_params()
        pars.set_cosmology(H0=67.5, ombh2=0.022, omch2=0.122)
        pars.InitPower.set_params(As=2e-9, ns=0.965)
        pars.set_for_lmax(4000, lens_potential_accuracy=0)
        pars.SourceWindows = [SplinedSourceWindow(z=zs, W=W, source_type="counts")]
        pars.SourceTerms.counts_redshift = True
        results = camb.get_results(pars)
        cls = results.get_source_cls_dict()
        self.assertAlmostEqual(np.sum(cls["PxW1"][10:3000:20]), 0.00020001, places=5)
        self.assertAlmostEqual(np.sum(cls["W1xW1"][10:3000:20]), 2.26350, places=3)
        self.assertAlmostEqual(np.sum(cls["W1xW1"][10]), 0.0001097, places=6)

    def test_memory(self):
        if platform.system() != "Windows":
            import gc
            import resource

            last_usage = -1
            for i in range(3):
                pars = new_def_params()
                pars.set_cosmology(H0=70, ombh2=0.022, omch2=0.12, mnu=0.06, omk=0, tau=0.17)
                results = camb.get_results(pars)
                del pars, results
                gc.collect()
                usage = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0, 1)
                if 0 < last_usage != usage:
                    print(f"Memory usage: {usage:2.2f} KB vs {last_usage:2.2f} KB")
                    raise RuntimeError("Apparent memory leak")
                last_usage = usage

        camb.free_global_memory()

    def test_quintessence(self):
        n = 3
        # set zc and fde_zc
        pars = def_set_params(
            ombh2=0.022,
            omch2=0.122,
            thetastar=0.01044341764253,
            dark_energy_model="EarlyQuintessence",
            m=8e-53,
            f=0.05,
            n=n,
            theta_i=3.1,
            use_zc=True,
            zc=1e4,
            fde_zc=0.1,
        )
        camb.get_background(pars)
        pars.set_for_lmax(2500)
        pars.set_matter_power(kmax=1)
        results = camb.get_results(pars)
        self.assertAlmostEqual(results.get_derived_params()["thetastar"], 1.044341764253, delta=1e-5)

        # requested zc and fde_zc are inputs that are not changed; f and m are solved for in the results
        ede = results.Params.DarkEnergy
        self.assertEqual((pars.DarkEnergy.zc, pars.DarkEnergy.fde_zc), (1e4, 0.1))
        self.assertEqual((pars.DarkEnergy.f, pars.DarkEnergy.m), (0.05, 8e-53))
        self.assertGreater(abs(np.log(ede.m / pars.DarkEnergy.m)), 1.0)
        fde = np.array(ede.fde)
        sampled_a = np.array(ede.sampled_a)
        self.assertAlmostEqual(fde.max(), 0.1, delta=1e-5)
        self.assertAlmostEqual(1 / sampled_a[np.argmax(fde)] - 1, 1e4, delta=100)
        self.assertLess(fde[-1], 1e-6)
        self.assertTrue(np.all((fde >= 0) & (fde <= 0.1)))
        # solved parameters reproduce the requested peak when used directly
        direct = camb.get_background(
            def_set_params(
                ombh2=0.022,
                omch2=0.122,
                H0=results.Params.H0,
                dark_energy_model="EarlyQuintessence",
                m=ede.m,
                f=ede.f,
                n=n,
                theta_i=3.1,
                use_zc=False,
            ),
            no_thermo=True,
        )
        self.assertAlmostEqual(direct.Params.DarkEnergy.zc, 1e4, delta=0.01)
        self.assertAlmostEqual(direct.Params.DarkEnergy.fde_zc, 0.1, delta=1e-6)
        # density is relative to the total dark energy density today
        rho, w = results.get_dark_energy_rho_w(1.0)
        self.assertAlmostEqual(rho, 1, delta=1e-6)
        self.assertAlmostEqual(w, -1, delta=1e-6)
        rho, w = results.get_dark_energy_rho_w(1 / (1 + 1e4))
        self.assertAlmostEqual(rho * results.grhov / (3 * results.h_of_z(1e4) ** 2), 0.1, delta=1e-5)

        # late-time approximation for the field perturbations
        cls = results.get_total_cls(2500, CMB_unit="muK")
        pk = results.get_matter_power_spectrum(maxkh=1, npoints=50)[2]
        pars_exact = pars.copy()
        pars_exact.DarkEnergy.late_perturbation_tol = 0
        results_exact = camb.get_results(pars_exact)
        cls_exact = results_exact.get_total_cls(2500, CMB_unit="muK")
        np.testing.assert_allclose(cls[2:, :2], cls_exact[2:, :2], rtol=1e-6)
        np.testing.assert_allclose(
            (cls[2:, 3] - cls_exact[2:, 3]) / np.sqrt(cls_exact[2:, 0] * cls_exact[2:, 1]), 0, atol=1e-6
        )
        np.testing.assert_allclose(pk, results_exact.get_matter_power_spectrum(maxkh=1, npoints=50)[2], rtol=3e-6)

        # ini file round trip, including non-default settings and parameters solved for
        ini_names = ["n", "f", "m", "theta_i", "frac_lambda0", "use_zc", "zc", "fde_zc", "astart", "integrate_tol"]
        ini_names += ["npoints", "min_steps_per_osc", "late_perturbation_tol", "DebugLevel"]
        pars_settings = pars.copy()
        pars_settings.DarkEnergy.astart = 1e-6
        pars_settings.DarkEnergy.npoints = 4000
        pars_settings.DarkEnergy.min_steps_per_osc = 12
        pars_settings.DarkEnergy.integrate_tol = 1e-7
        pars_settings.DarkEnergy.late_perturbation_tol = 2e-6
        for test_pars in [pars, pars_settings, direct.Params]:
            with tempfile.TemporaryDirectory() as tmp_dir:
                ini_file = os.path.join(tmp_dir, "early_quintessence.ini")
                test_pars.write_ini(ini_file)
                ini_pars = camb.read_ini(ini_file)
            self.assertIsInstance(ini_pars.DarkEnergy, dark_energy.EarlyQuintessence)
            for name in ini_names:
                self.assertEqual(getattr(ini_pars.DarkEnergy, name), getattr(test_pars.DarkEnergy, name), name)

        # solution does not depend on the starting values, and works for large fractions
        for start in [{"m": 1e-40}, {"f": 100.0}, {"m": 1e-70, "f": 1e-4}]:
            solved = camb.get_background(
                def_set_params(
                    ombh2=0.022,
                    omch2=0.122,
                    H0=results.Params.H0,
                    dark_energy_model="EarlyQuintessence",
                    n=n,
                    theta_i=3.1,
                    zc=1e4,
                    fde_zc=0.1,
                    **start,
                ),
                no_thermo=True,
            ).Params.DarkEnergy
            self.assertAlmostEqual(solved.f / ede.f, 1, delta=1e-5)
            self.assertAlmostEqual(solved.m / ede.m, 1, delta=1e-5)
        high_fde = camb.get_background(
            def_set_params(H0=67, dark_energy_model="EarlyQuintessence", n=n, zc=3000, fde_zc=0.99, theta_i=3.1),
            no_thermo=True,
        )
        self.assertAlmostEqual(np.max(high_fde.Params.DarkEnergy.fde), 0.99, delta=1e-5)

        # low critical redshifts
        low_z = camb.get_background(
            def_set_params(H0=67, dark_energy_model="EarlyQuintessence", n=n, zc=10, fde_zc=0.03, theta_i=2.0),
            no_thermo=True,
        )
        fde = np.array(low_z.Params.DarkEnergy.fde)
        self.assertAlmostEqual(fde.max(), 0.03, delta=1e-5)
        self.assertAlmostEqual(low_z.get_dark_energy_rho_w(1.0)[0], 1, delta=1e-3)

        # early dark energy left today breaks the input H0; more than 1% is an error
        ede_args = {
            "H0": 70,
            "dark_energy_model": "EarlyQuintessence",
            "n": 1,
            "zc": 1000,
            "fde_zc": 0.1,
            "theta_i": 3.1,
        }
        with self.assertRaises(CAMBError):
            camb.get_background(def_set_params(**ede_args), no_thermo=True)
        # unless compensated by frac_lambda0
        pars = def_set_params(**ede_args)
        pars.DarkEnergy.frac_lambda0 = 0.96
        self.assertAlmostEqual(camb.get_background(pars, no_thermo=True).hubble_parameter(0), 70, delta=0.03)

        # invalid parameters give errors
        for bad in [{"theta_i": 0.0}, {"fde_zc": 0.0}, {"fde_zc": 1.0}, {"zc": -1.0}, {"n": 0.5}]:
            with self.assertRaises(CAMBError):
                args = {"n": n, "zc": 1e4, "fde_zc": 0.05, "theta_i": 0.5}
                args.update(bad)
                camb.get_background(
                    def_set_params(H0=67, dark_energy_model="EarlyQuintessence", **args), no_thermo=True
                )

        # no early dark energy is the same as a cosmological constant (previously corrupted memory)
        base_args = {"ombh2": 0.022, "omch2": 0.122, "H0": 67, "lmax": 1000}
        lcdm_cls = camb.get_results(def_set_params(**base_args)).get_total_cls(1000)
        axion_pars = def_set_params(dark_energy_model="AxionEffectiveFluid", w_n=0.5, fde_zc=0, zc=5000, **base_args)
        np.testing.assert_allclose(camb.get_results(axion_pars).get_total_cls(1000), lcdm_cls, rtol=1e-10, atol=1e-30)
        with self.assertRaises(CAMBError):
            camb.get_background(
                def_set_params(
                    dark_energy_model="AxionEffectiveFluid", w_n=0.5, fde_zc=0.05, zc=5000, theta_i=0, **base_args
                )
            )

        # zc before the start of the background integration cannot be solved for (previously hung or crashed)
        with self.assertRaises(CAMBError):
            camb.get_background(
                def_set_params(H0=67, dark_energy_model="EarlyQuintessence", n=n, zc=1e7, fde_zc=0.05, theta_i=0.5)
            )
