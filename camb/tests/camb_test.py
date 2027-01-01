import copy
import itertools
import os
import pickle
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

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

        # without lmax, ranges already set are not changed, and arguments that need it give a clear error
        pars = camb.set_params(H0=67, cp=camb.CAMBparams().set_for_lmax(4000))
        self.assertEqual((pars.max_l, pars.max_eta_k), (4200, 90000))
        self.assertEqual(camb.set_params(H0=67, nonlinear=True).NonLinear, model.NonLinear_pk)
        for args in ({"max_eta_k": 40000}, {"lens_potential_accuracy": None, "nonlinear": True}):
            with self.assertRaisesRegex(CAMBValueError, "lmax must also be set"):
                camb.set_params(H0=67, **args)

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

        # refining components includes the l boosts, which are not part of AccuracyBoost
        raw_settings = check_accuracy.component_accuracy_settings(camb.CAMBparams())
        boosts = {"AccuracyBoost": 2.0, "lSampleBoost": 3.0, "lAccuracyBoost": 1.5}
        target = check_accuracy.component_target_settings(raw_settings, boosts)
        self.assertEqual([target[key] for key in ("lSampleBoost", "lAccuracyBoost", "TimeStepBoost")], [3, 1.5, 2])

        # nonlinear can be used for matter power without setting lmax
        pars = camb.set_params(H0=67, redshifts=[0.0], kmax=20, nonlinear=True)
        self.assertEqual(pars.NonLinear, model.NonLinear_pk)
        pars = camb.set_params(H0=67, redshifts=[0.0], kmax=20, nonlinear=True, lmax=2000)
        self.assertEqual(pars.NonLinear, model.NonLinear_both)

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
                "omwdmh2",
                "m_wdm",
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
            # Reading an invalid file can stop (or crash) the process, so by default each file is first read in a new
            # process. This is slow, so instead check all the files in one new process before reading them here.
            # (testIniValidation and testWriteIniFromPythonParams test the default validation)
            read_all = (
                "import sys, camb\ncamb.config.print_fortran_warnings = False\n"
                "for ini_file in sys.stdin.read().splitlines():\n"
                "    print(ini_file, flush=True)\n    camb.read_ini(ini_file, no_validate=True)"
            )

            def check_files(files):
                check = subprocess.run(
                    [sys.executable, "-c", read_all],
                    check=False,
                    input="\n".join(files),
                    env=os.environ | {"PYTHONPATH": os.path.dirname(os.path.dirname(camb.__file__))},
                    stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT,
                    text=True,
                )
                # the last file listed is the one that failed
                self.assertEqual(check.returncode, 0, check.stdout[-2000:])

            try:
                check_files(ini_files)
                written_inis = {}
                for ini_file in ini_files:
                    with self.subTest(ini=os.path.basename(ini_file)):
                        written_ini = os.path.join(ini_dir, "written_" + os.path.basename(ini_file))
                        camb.write_ini(camb.read_ini(ini_file, no_validate=True), written_ini, validate=False)
                        written_inis[ini_file] = written_ini
                check_files(written_inis.values())
                with mock.patch("camb.camb.validate_ini_file"):
                    for ini_file, written_ini in written_inis.items():
                        with self.subTest(ini=os.path.basename(ini_file)):
                            # write again, now checking that reading it back gives the same parameters
                            camb.write_ini(camb.read_ini(ini_file), written_ini)
            finally:
                camb.config.print_fortran_warnings = prior_print_fortran_warnings
                os.chdir(cwd)

    def testIniValidation(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            ini_file = os.path.join(temp_dir, "bad.ini")
            with open(ini_file, "w") as f:
                f.write("hubble = 70\n")
            with self.assertRaisesRegex(CAMBValueError, "key not found"):
                camb.read_ini(ini_file)
        # a crash with no output must also be an error
        with (
            mock.patch("subprocess.run", side_effect=subprocess.CalledProcessError(-11, "camb", "", "")),
            self.assertRaisesRegex(CAMBValueError, "return code -11"),
        ):
            camb.read_ini(os.path.join(os.path.dirname(__file__), "..", "..", "inifiles", "planck_2018.ini"))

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
            self.addCleanup(setattr, camb.config, "lensing_method", camb.config.lensing_method)
            camb.config.lensing_method = camb.lensing_method_curv_corr
            pars.write_ini(ini_file)
            self.assertTrue(os.path.exists(ini_file))
            # the global lensing method is saved, and the default if not in the file
            camb.config.lensing_method = camb.lensing_method_optimized
            round_tripped = camb.read_ini(ini_file)
            self.assertEqual(camb.config.lensing_method, camb.lensing_method_curv_corr)
            with open(ini_file) as f:
                lines = [line for line in f if not line.startswith("lensing_method")]
            with open(ini_file, "w") as f:
                f.writelines(lines)
            camb.read_ini(ini_file, no_validate=True)
            self.assertEqual(camb.config.lensing_method, camb.lensing_method_optimized)
            # and the same for the matter power spectrum variable
            self.addCleanup(setattr, camb.config, "transfer_power_var", camb.config.transfer_power_var)
            camb.config.transfer_power_var = model.Transfer_nonu
            pars.write_ini(ini_file)
            camb.config.transfer_power_var = model.Transfer_tot
            camb.read_ini(ini_file)
            self.assertEqual(camb.config.transfer_power_var, model.Transfer_nonu)
            with open(ini_file) as f:
                lines = [line for line in f if not line.startswith("transfer_power_var")]
            with open(ini_file, "w") as f:
                f.writelines(lines)
            camb.read_ini(ini_file, no_validate=True)
            self.assertEqual(camb.config.transfer_power_var, model.Transfer_tot)
            # also without matter power, where it is used for non-linear lensing
            lens_pars = camb.set_params(H0=67, lmax=2000)
            lens_pars.Transfer.high_precision = True
            camb.config.transfer_power_var = model.Transfer_nonu
            lens_pars.write_ini(ini_file)
            self.assertEqual(camb.config.transfer_power_var, model.Transfer_tot)
            self.assertTrue(camb.read_ini(ini_file, no_validate=True).Transfer.high_precision)
            self.assertAlmostEqual(round_tripped.NonLinearModel.HMCode_wiggle_max_fnu, 0.02)
            self.assertAlmostEqual(round_tripped.Accuracy.TimeStepBoost, 1.5)
            self.assertAlmostEqual(round_tripped.Accuracy.LensingBoost, 1.2)
            vector_pars = pars.copy()
            vector_pars.WantScalars = vector_pars.WantTensors = False
            vector_pars.WantVectors = True
            vector_ini = os.path.join(temp_dir, "vector_params.ini")
            vector_pars.write_ini(vector_ini, validate=False)
            # vector_mode is not stored on CAMBparams (only as Fortran module state), so write_ini can only
            # report the regular/magnetic mode last used in this process; check it reflects the default here
            round_tripped_vector = camb.read_ini(vector_ini, no_validate=True)
            self.assertTrue(round_tripped_vector.WantVectors)

            reion_pars = pars.copy()
            reion_pars.Reion.set_extra_params(max_zrei=60)
            reion_ini = os.path.join(temp_dir, "reion_params.ini")
            reion_pars.write_ini(reion_ini, validate=False)
            round_tripped_reion = camb.read_ini(reion_ini, no_validate=True)
            self.assertEqual(round_tripped_reion.Reion.max_redshift, 60)
            reion_pars.Reion.Reionization = False
            reion_pars.write_ini(reion_ini, validate=False)
            round_tripped_reion = camb.read_ini(reion_ini, no_validate=True)
            self.assertFalse(round_tripped_reion.Reion.Reionization)

            iso_pars = camb.set_params(H0=67, ombh2=0.022)
            iso_pars.scalar_initial_condition = "initial_iso_CDM"
            iso_pars.write_ini(reion_ini, validate=False)
            self.assertEqual(camb.read_ini(reion_ini, no_validate=True).scalar_initial_condition, "initial_iso_CDM")

            # the reionization model is saved, and parameters set by a calculation or not used still validate
            exp_pars = camb.set_params(H0=67, tau=0.06, reionization_model="ExpReionization", reion_exp_power=1.2)
            exp_pars.write_ini(reion_ini)
            round_tripped_reion = camb.read_ini(reion_ini)
            self.assertIsInstance(round_tripped_reion.Reion, camb.reionization.ExpReionization)
            self.assertEqual(round_tripped_reion.Reion.reion_exp_power, 1.2)
            exp_pars.Reion.set_zrei(8)
            exp_pars.write_ini(reion_ini)
            results_pars = camb.get_background(camb.set_params(H0=67, tau=0.06, lmax=2000)).Params
            self.assertNotEqual(results_pars.Transfer.kmax, camb.CAMBparams().Transfer.kmax)
            self.assertEqual(results_pars.Reion.fraction, -1)
            results_pars.write_ini(reion_ini)
            window = sources.GaussianSourceWindow(source_type="21cm", redshift=50, sigma=0.0055)
            camb.set_params(H0=67, SourceWindows=[window]).write_ini(reion_ini)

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

            # closed models can have errors for large H0, including the default starting point
            closed = def_set_params(omk=-0.65, cosmomc_theta=0.0104)
            self.assertAlmostEqual(camb.get_background(closed, no_thermo=True).cosmomc_theta(), 0.0104, 8)
            closed = def_set_params(omk=-0.4, thetastar=0.0104)
            self.assertAlmostEqual(camb.get_background(closed).get_derived_params()["thetastar"] / 100, 0.0104, 8)
            closed.write_ini(theta_ini, validate=False)
            ini = inifile.IniFile(theta_ini)
            ini.delete_keys(["hubble"])
            ini.params["thetastar"] = 0.0104
            ini.saveFile()
            self.assertAlmostEqual(camb.read_ini(theta_ini).H0, closed.H0, places=5)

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
            {"SourceWindows": [sources.SplinedSourceWindow(source_type="counts")]},  # no table set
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
        windows = [sources.GaussianSourceWindow(source_type="21cm", redshift=z, sigma=0.01) for z in (7, 9)]
        pars_21cm = camb.set_params(H0=67, lmax=300, SourceWindows=windows)
        pars_21cm.NonLinear = model.NonLinear_lens
        with self.assertRaises(CAMBError):
            camb.get_results(pars_21cm)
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
        self.assertAlmostEqual(bbn.get_predictor("BBN_fitting_parthenope").DH(0.022242), 2.7e-5, delta=2e-6)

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
        self.assertAlmostEqual(camb.get_background(pars).get_derived_params()["thetastar"] / 100, 0.010311, 9)
        pars = def_set_params(thetastar=0.010311, ombh2=0.022, omch2=0.122, omk=-0.05)
        self.assertAlmostEqual(camb.get_background(pars).get_derived_params()["thetastar"] / 100, 0.010311, 9)
        # derived parameters should be smooth, e.g. for numerical derivatives
        offsets = np.linspace(-1, 1, 11)
        names = ("zstar", "zdrag", "thetastar", "rdrag", "kd")
        derived = [camb.get_background(def_set_params(H0=67.5 + x)).get_derived_params() for x in offsets]
        fit = np.polynomial.Polynomial.fit
        for name in names:
            values = [params[name] for params in derived]
            np.testing.assert_allclose(fit(offsets, values, 5)(offsets), values, rtol=3e-8, err_msg=name)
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
        for bad_time in (data.tau0 * 1.01, -1.0, np.nan):
            with self.assertRaises(CAMBError):
                data.redshift_at_conformal_time(bad_time)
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
        self.assertAlmostEqual(pars.nu_mass_fractions[0], 0.921792, places=4)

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
        np.testing.assert_allclose(data.angular_diameter_distance2(0.05, [0.25, 0.05]), dists[1:], atol=1e-10)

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

    def testVisibilityPeak(self):
        # tau_maxvis (the CMB lensing source distance) must vary smoothly, not in steps of the thermal history table
        def tau_maxvis(ombh2, boost=1.0):
            pars = camb.set_params(H0=67.5, ombh2=ombh2, omch2=0.12)
            pars.Accuracy.BackgroundTimeStepBoost = boost
            return camb.get_background(pars).tau_maxvis

        for ombh2 in (0.018, 0.022, 0.026):
            self.assertAlmostEqual(tau_maxvis(ombh2), tau_maxvis(ombh2, 10), delta=1e-4)
        slopes = [(tau_maxvis(0.022 * (1 + h)) - tau_maxvis(0.022 * (1 - h))) / (2 * h) for h in (1e-4, 1e-2)]
        self.assertAlmostEqual(slopes[0] / slopes[1], 1, delta=1e-3)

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
        with self.assertWarns(DeprecationWarning):
            self.assertEqual(recombination.Recfast(use_rosenbrock=False, Nz=1000).Nz, 1000)
        legacy_hist = camb.get_background(legacy).get_background_redshift_evolution(
            redshifts, vars=["x_e", "T_b"], format="array"
        )
        np.testing.assert_array_equal(legacy_hist, base_hist)

        with tempfile.TemporaryDirectory() as temp_dir:
            ini_path = os.path.join(temp_dir, "recfast.ini")
            make_pars(2048).write_ini(ini_path, validate=False)
            roundtrip = camb.read_ini(ini_path, no_validate=True)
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
            legacy_roundtrip = camb.read_ini(legacy_ini_path, no_validate=True)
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
        # super-horizon radiation era: phi = (1 + 2 R_nu / 5) psi from neutrino anisotropic stress, with a correction from
        # matter proportional to time (-2e-3 at 3 Mpc), removed by extrapolating to zero time
        pars.Accuracy.IntTolBoost = 3
        ev = camb.get_background(pars).get_time_evolution([0.01], [3.0, 6.0], ["Psi_N", "Phi_N"])
        pars.Accuracy.IntTolBoost = 1
        ratio = ev[0, :, 1] / ev[0, :, 0]
        rho_nu = 7 / 8 * (4 / 11) ** (4 / 3) * pars.N_eff
        self.assertAlmostEqual(2 * ratio[0] - ratio[1], 1 + 2 / 5 * rho_nu / (1 + rho_nu), places=4)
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

        # does not depend on calculations for other parameters done since the results were calculated
        ks, times = [0.05, 1.0], [300.0, 1000.0, 10000.0]
        pars_nu = def_set_params(H0=67.5, ombh2=0.022, omch2=0.122, mnu=1.0, silent=True)
        results = camb.get_background(pars_nu)
        ref = results.get_time_evolution(ks, times, ["delta_cdm", "delta_nu"])
        camb.get_background(def_set_params(H0=75, ombh2=0.022, omch2=0.122, mnu=0.06, silent=True))
        np.testing.assert_array_equal(results.get_time_evolution(ks, times, ["delta_cdm", "delta_nu"]), ref)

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
        np.testing.assert_allclose(camb.get_results(pars).get_matter_transfer_data().transfer_data, ref, rtol=2e-6)
        self.assertEqual(camb.get_background(pars).get_derived_params()["zstar"], zstar)

        # sigma8 from transfer-only results (not calculated until the power spectra are)
        pars.SourceWindows = []
        results = camb.get_results(pars)
        transfers = camb.get_transfer_functions(pars)
        self.assertAlmostEqual(transfers.get_sigma8()[0], results.get_sigma8()[0], 6)
        self.assertAlmostEqual(camb.get_transfer_functions(pars).get_fsigma8()[0], results.get_fsigma8()[0], 6)
        self.assertIsNone(camb.get_transfer_functions(pars).get_matter_transfer_data().sigma_8)
        with self.assertRaises(CAMBError):
            camb.get_background(pars).get_sigmaR(8)

    def testTensorOnlyTransfers(self):
        # with the default DoLensing=True there are no scalar spectra to lens in tensor-only runs: getting the power
        # spectra from saved transfer functions previously crashed, and total spectra were not available
        pars = camb.set_params(H0=67.5, mnu=0, lmax=300, r=0.1, WantScalars=False, WantTensors=True)
        self.assertTrue(pars.DoLensing)
        tensor = camb.get_results(pars).get_tensor_cls(300)
        self.assertTrue(np.all(tensor[2:, 2] > 0))
        results = camb.get_transfer_functions(pars)
        results.calc_power_spectra()
        np.testing.assert_allclose(results.get_tensor_cls(300), tensor, rtol=1e-6, atol=1e-30)
        np.testing.assert_array_equal(results.get_total_cls(300), results.get_tensor_cls(300))
        with self.assertRaises(CAMBError):
            results.get_lensed_gradient_cls()

    def testNonFlatTensors(self):
        # EE at L=10 of the very open model was 1000 times too large in 2.0.5 (inaccurate Numerov seeds), and BB at L=3
        # of the closed model 13% too small in 2.0.5 (truncation of the hierarchies when they end at nu - 1).
        # L=10 of the very open model was 8% too large in 2.1.1, compared to these results using exact Bessel functions.
        ells = [2, 3, 5, 10, 20, 80]
        for omk, reference in [
            (
                0.3,
                [
                    [7.940205e01, 2.971028e01, 9.200682e00, 2.099851e00, 5.373223e-01, 2.462937e-02],
                    [1.572758e-03, 8.070897e-04, 2.606000e-04, 1.589257e-05, 7.892647e-06, 5.567040e-06],
                    [1.922460e-03, 1.172467e-03, 4.563280e-04, 3.891796e-05, 7.774296e-06, 4.682971e-06],
                ],
            ),
            (
                0.01,
                [
                    [5.288968e01, 2.106766e01, 7.588639e00, 2.041843e00, 5.455193e-01, 1.627432e-02],
                    [1.322253e-03, 8.035137e-04, 2.895712e-04, 1.968662e-05, 1.439875e-05, 7.852844e-06],
                    [2.148619e-03, 1.205393e-03, 3.948703e-04, 2.625541e-05, 1.398754e-05, 5.832079e-06],
                ],
            ),
            (
                -0.3,
                [
                    [3.273842e01, 1.713701e01, 7.636221e00, 2.252256e00, 5.411612e-01, 1.222314e-03],
                    [1.805650e-03, 1.272184e-03, 3.937681e-04, 4.576303e-05, 4.060056e-05, 6.842101e-06],
                    [2.129150e-03, 1.016239e-03, 2.266076e-04, 4.352306e-05, 3.760652e-05, 3.263523e-06],
                ],
            ),
        ]:
            pars = camb.set_params(
                H0=67.5, ombh2=0.022, omch2=0.122, mnu=0.06, omk=omk, r=0.1, lmax=100, DoLensing=False
            )
            pars.WantScalars = False
            pars.WantTensors = True
            cls = camb.get_results(pars).get_tensor_cls(100, CMB_unit="muK", raw_cl=True)
            np.testing.assert_allclose(cls[ells, :3].T, reference, rtol=2e-3, err_msg=f"omk={omk}")

    def testHMcodeOneHaloInterpolation(self):
        # The one-halo sum is only done for some k if they are closely spaced, but with k_per_logint = 13
        # it is done for all k > 0.01, so use this to check the interpolation including at the high-k end
        ratios = {}
        kh = np.exp(np.linspace(0, np.log(28.5), 80))
        for k_per_logint in (13, 14, 60):
            pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.12, WantCls=False, halofit_version="mead2020_feedback")
            pars.set_matter_power(redshifts=[0, 1, 3, 1100], kmax=20, k_per_logint=k_per_logint, silent=True)
            pars.NonLinear = model.NonLinear_both
            results = camb.get_results(pars)
            linear = results.get_matter_power_interpolator(nonlinear=False)
            nonlinear = results.get_matter_power_interpolator(nonlinear=True)
            ratios[k_per_logint] = [nonlinear.P(z, kh) / linear.P(z, kh) for z in (0, 1, 3, 1100)]
        self.assertGreater(ratios[13][0][-1], 5)
        np.testing.assert_allclose(ratios[14], ratios[13], rtol=3e-4)
        np.testing.assert_allclose(ratios[60], ratios[13], rtol=3e-4)
        # one-halo sum underflows at very high redshift
        np.testing.assert_allclose(ratios[60][3], 1, rtol=1e-6)
        # ratios are relative to the exact linear power, so at low k the halo model only adds a constant one-halo term
        pars.set_matter_power(redshifts=[0], kmax=2, silent=True)
        pars.NonLinearModel.set_params(halofit_version="halomodel")
        results = camb.get_results(pars)
        k, _, pk_lin = results.get_linear_matter_power_spectrum()
        one_halo = (results.get_linear_matter_power_spectrum(nonlinear=True)[2] - pk_lin)[0, k < 5e-3]
        np.testing.assert_allclose(one_halo, one_halo[-1], rtol=1e-3)

    def testMatterPowerNonlinearError(self):
        # errors from the non-linear model are raised (previously the uninitialized output array was returned)
        pars = camb.set_params(H0=67.5, mnu=0, WantCls=False, redshifts=[0], kmax=2, halofit_version="mead2020")
        pars.NonLinear = model.NonLinear_pk
        ks = np.geomspace(1e-6, 100, 200)
        pars.InitPower = initialpower.SplinedInitialPower(ks=ks, PK=2e-9 * (ks / 0.05) ** (-0.035))
        results = camb.get_results(pars)
        for getter in (results.get_matter_power_spectrum, results.get_nonlinear_matter_power_spectrum):
            for _ in range(2):  # the failed ratios must not be used by later calls
                with self.assertRaisesRegex(CAMBError, "effective_ns_for_nonlinear"):
                    getter(have_power_spectra=True)
        pars.InitPower.effective_ns_for_nonlinear = 0.965
        pk = camb.get_results(pars).get_matter_power_spectrum(have_power_spectra=True)[2]
        self.assertTrue(np.all(pk > 0))

    def testNoStaleSpectra(self):
        # calculating only transfer functions with a used results object removes the spectra of the old parameters
        # (previously these were returned, and read out of bounds for a larger lmax)
        results = camb.get_results(camb.set_params(H0=67.5, mnu=0, lmax=300))
        pars = camb.set_params(H0=60, mnu=0, lmax=600)
        results.calc_transfers(pars)
        for getter in [results.get_total_cls, results.get_unlensed_scalar_cls, results.get_lens_potential_cls]:
            with self.assertRaises(CAMBError):
                getter()
        results.calc_power_spectra()
        np.testing.assert_allclose(
            results.get_total_cls()[2:, 0], camb.get_results(pars).get_total_cls()[2:, 0], rtol=1e-6
        )

    def testCalcPowerSpectraOwnParams(self):
        # results.Params is a view of the Fortran parameters, which are reset between the tensor and scalar passes
        pars = def_set_params(H0=67.5, ombh2=0.022, omch2=0.122, As=2e-9, ns=0.965, r=0.1, lmax=600, silent=True)
        results = camb.get_results(pars)
        ref = results.get_cmb_power_spectra(CMB_unit="muK")["total"]
        results.calc_power_spectra(results.Params)
        np.testing.assert_allclose(results.get_cmb_power_spectra(CMB_unit="muK")["total"], ref, rtol=1e-6)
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

        np.testing.assert_allclose(pars.scalar_power(1), 1.801e-9, rtol=1e-4)
        np.testing.assert_allclose(pars.scalar_power([1, 1.5])[0], 1.801e-9, rtol=1e-4)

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
        pars.Transfer.kmax = 10

        data.calc_power_spectra(pars)
        _kh3, _z3, pk3 = data.get_matter_power_spectrum(1e-4, 1, 20)
        self.assertAlmostEqual(pk[-1][-3], 51.924, 2)
        self.assertAlmostEqual(pk3[-1][-3], 57.789, 2)
        self.assertAlmostEqual(pk2[-2][-4], 56.451, 2)
        camb.set_feedback_level(0)

        PKnonlin = camb.get_matter_power_interpolator(pars, nonlinear=True)
        # the CMB is not calculated, whether or not the parameters ask for it
        pars_cls = pars.copy()
        pars_cls.WantCls = not pars.WantCls
        kh_test = np.logspace(-4.9, 1, 30)
        np.testing.assert_allclose(
            camb.get_matter_power_interpolator(pars_cls, nonlinear=True).P([0, 1], kh_test),
            PKnonlin.P([0, 1], kh_test),
            rtol=2e-6,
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
        # isocurvature power is not smooth on the largest scales
        pars_iso = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.12, As=2e-9, ns=0.965)
        pars_iso.scalar_initial_condition = "initial_iso_CDM"
        pars_iso.set_matter_power(redshifts=[0, 1], kmax=0.1, silent=True)
        PK_cmb = camb.get_results(pars_iso).get_matter_power_interpolator(nonlinear=False)
        PK_iso = camb.get_matter_power_interpolator(pars_iso, zs=[0, 1], kmax=0.1, nonlinear=False)
        kh_test = np.logspace(np.log10(PK_iso.kmin * 1.001), -3, 200)
        np.testing.assert_allclose(PK_iso.P([0, 1], kh_test), PK_cmb.P([0, 1], kh_test), rtol=2e-3)
        PKnonlin2 = results.get_matter_power_interpolator(nonlinear=True, extrap_kmax=500)
        pk_interp2 = PKnonlin2.P(z, kh)
        self.assertTrue(np.sum((pk_interp / pk_interp2 - 1) ** 2) < 0.005)
        np.testing.assert_array_equal(pickle.loads(pickle.dumps(PKnonlin2)).P(z, kh), pk_interp2)

        # The nonlinear matter grid can move when CMB source sampling changes; compare at a fixed physical k/h.
        def pk_at_fixed_kh(halofit_version, kh_value=0.44223076105117803):
            pars.NonLinearModel.set_params(halofit_version=halofit_version)
            kh, _, pk = results.get_nonlinear_matter_power_spectrum(params=pars)
            return np.exp(np.interp(np.log(kh_value), np.log(kh), np.log(pk[0])))

        self.assertAlmostEqual(pk_at_fixed_kh("mead"), 814.9, delta=0.5)

        self.assertAlmostEqual(pk_at_fixed_kh("mead2016"), 814.9, delta=0.5)

        self.assertAlmostEqual(pk_at_fixed_kh("mead2015"), 791.3, delta=0.5)

        self.assertAlmostEqual(pk_at_fixed_kh("mead2020"), 816.3, delta=0.5)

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

        # Check lensed CL against python, including the same high-L template extension
        unlensed_scalar = data.get_unlensed_scalar_cls(data.Params.max_l)
        clpp = data.get_lens_potential_cls(data.Params.max_l)[:, 0]
        boost = data.Params.Accuracy.AccuracyBoost * data.Params.Accuracy.LensingBoost
        output_lmax = data.Params.max_l - data.Params.lens_output_margin
        lens_lmax = output_lmax + 50 + max(750, int(np.ceil((0.45 * output_lmax + 400) * boost)))
        lens_lmax = min(8000, lens_lmax)
        cls_lensed2 = correlations.lensed_cls(
            unlensed_scalar,
            clpp,
            lmax=lens_lmax,
            lmax_lensed=3000,
            lmax_phi=20000,
            delta_cls=False,
            use_lensing_template=True,
            low_l_ee_taper=True,  # the Fortran short-range (AccurateBB=F) path tapers the kernel
            template_l_scale=data.lensing_template_l_scale(),
        )
        cls_lensed_full = data.get_lensed_cls_with_spectrum(clpp, lmax=3000)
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

        # flat-sky approximation, using a temporary change of the global lensing method
        original_method = camb.config.lensing_method
        cls_flat = data.get_lensed_cls_with_spectrum(clpp, lmax=3000, lensing_method=camb.lensing_method_flat_corr)
        self.assertGreater(np.max(np.abs(cls_flat[100:, :2] / cls_lensed_full[100:, :2] - 1)), 1e-4)
        np.testing.assert_allclose(cls_flat[100:, :2], cls_lensed_full[100:, :2], rtol=5e-3)
        np.testing.assert_allclose(cls_flat[100:, 2], cls_lensed_full[100:, 2], rtol=2e-2)
        self.assertEqual(camb.config.lensing_method, original_method)
        for method, message in ((camb.lensing_method_harmonic, "removed"), (6, "Unknown")):
            with self.assertRaisesRegex(camb.CAMBError, message):
                data.get_lensed_cls_with_spectrum(clpp, lensing_method=method)

        lensed_cls = cls["lensed_scalar"][:1001]
        corr, xvals, weights = correlations.gauss_legendre_correlation(lensed_cls)
        clout = correlations.corr2cl(corr, xvals, weights, 1000)
        np.testing.assert_allclose(clout[2:], lensed_cls[2:], rtol=2e-6, atol=1e-20)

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

    def testSmallLmax(self):
        # the multipole sampling must stay within max_l and end on it exactly once (previously wrote out of bounds)
        for lmax, lSampleBoost in [(2, 1), (5, 1), (10, 1), (10, 2), (32, 1), (40, 2), (150, 1)]:
            pars = camb.CAMBparams()
            pars.set_cosmology(H0=67)
            pars.DoLensing = False
            pars.set_for_lmax(lmax, lens_potential_accuracy=0)
            pars.set_accuracy(lSampleBoost=lSampleBoost)
            data = camb.get_transfer_functions(pars)
            ls = data.get_cmb_transfer_data().L
            self.assertEqual(ls[0], 2)
            self.assertEqual(ls[-1], lmax)
            self.assertTrue(np.all(np.diff(ls) > 0))
            data.calc_power_spectra()
            cls = data.get_unlensed_scalar_cls()
            self.assertEqual(cls.shape[0], lmax + 1)
            self.assertTrue(np.all(cls[2:, :2] > 0))
        pars.max_l = 1
        with self.assertRaises(CAMBError):
            camb.get_results(pars)

    def testMultipoleSamplingLimits(self):
        # log sampling ends on max_l (previously the spectra above the last sample were zero)
        pars = camb.set_params(H0=67, mnu=0, lmax=600, DoLensing=False, Log_lvalues=True)
        results = camb.get_results(pars)
        ls = results.get_cmb_transfer_data().L
        self.assertEqual(ls[-1], 600)
        self.assertTrue(np.all(np.diff(ls) > 0))
        ref = camb.get_results(camb.set_params(H0=67, mnu=0, lmax=600, DoLensing=False)).get_unlensed_scalar_cls(600)
        np.testing.assert_allclose(results.get_unlensed_scalar_cls(600)[2:, 0], ref[2:, 0], rtol=0.02)
        # no sample above max_l with a small lensing margin (previously read the template out of bounds)
        pars = camb.set_params(H0=67, mnu=0, lmax=300, DoLensing=False, lens_output_margin=0, min_l_logl_sampling=240)
        results = camb.get_results(pars)
        ls = results.get_cmb_transfer_data().L
        self.assertEqual(ls[-1], 300)
        self.assertTrue(np.all(np.diff(ls) > 0))
        np.testing.assert_allclose(results.get_unlensed_scalar_cls(300)[2:, 0], ref[2:301, 0], rtol=3e-3)
        # max_l too small for vectors or for any lensed output is reported as an error
        pars = camb.set_params(H0=67, mnu=0, lmax=600, DoLensing=False, WantScalars=False, WantVectors=True)
        pars.max_l = 1
        with self.assertRaises(CAMBError):
            camb.get_results(pars)
        pars = camb.set_params(H0=67, mnu=0, lmax=600)
        pars.max_l = 10
        with self.assertRaises(CAMBError):
            camb.get_results(pars)

    def testUnlensedLmaxAccuracy(self):
        # unlensed spectra are accurate right up to the requested lmax, and on large scales (late-time ISW)
        # (lmax 200 and 220 are just above regular samples, where the extra samples at the end do not all fit)
        for lmax in [200, 220, 600, 1500]:
            pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, lmax=lmax, DoLensing=False)
            self.assertEqual(pars.max_l, lmax)
            cls = camb.get_results(pars).get_unlensed_scalar_cls(lmax)[2:]
            pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, lmax=lmax + 600, max_eta_k=18000, DoLensing=False)
            ref = camb.get_results(pars).get_unlensed_scalar_cls(lmax)[2:]
            np.testing.assert_allclose(cls[:, :2], ref[:, :2], rtol=1.5e-3)
            self.assertLess(np.max(np.abs(cls[:, 3] - ref[:, 3]) / np.sqrt(ref[:, 0] * ref[:, 1])), 1.5e-3)

    def testSmallCurvatureLimit(self):
        # Models just either side of the switch to flat (tensors have k sampling errors just under 1%, which differ).
        # L=18 used to be 0.1% low for flat and open models, because Bessel functions were cut at small k
        def get_cls(omk):
            pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, omk=omk, lmax=300, r=0.1, DoLensing=False)
            pars.WantTensors = True
            results = camb.get_results(pars)
            return results.get_unlensed_scalar_cls(30)[2:, :2], results.get_tensor_cls(30)[2:, :3]

        scalar, tensor = get_cls(0)
        for omk in [-1e-6, 1e-6]:
            scalar_curved, tensor_curved = get_cls(omk)
            np.testing.assert_allclose(scalar_curved, scalar, rtol=2e-4)
            np.testing.assert_allclose(tensor_curved, tensor, rtol=1e-2)
        # 1% low at L=18 for very open models
        pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, omk=0.15, lmax=300, DoLensing=False)
        cls = camb.get_results(pars).get_unlensed_scalar_cls(30)[:, 0]
        self.assertLess(np.max(np.abs(np.diff(cls[14:23], 2) / cls[15:22])), 2e-3)

    def testNoSideEffects(self):
        # Failures reported by a return value should not affect later calls
        pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, lmax=300)
        results = camb.get_results(pars)
        distance = results.comoving_radial_distance(1)
        self.assertEqual(camb.get_zre_from_tau(pars, 0.8), -1)
        self.assertEqual(results.comoving_radial_distance(1), distance)
        pars.set_initial_power_table(np.logspace(-5, 1, 50), np.full(50, 2e-9))
        with self.assertRaises(CAMBError):
            pars.tensor_power(np.array([0.01, 0.1]))
        self.assertEqual(results.comoving_radial_distance(1), distance)
        # Used to crash
        cls = results.get_lensed_gradient_cls(200)
        camb.free_global_memory()
        np.testing.assert_array_equal(results.get_lensed_gradient_cls(200), cls)
        np.testing.assert_allclose(
            results.comoving_radial_distance([5e-7, 1]), [results.comoving_radial_distance(5e-7), distance], rtol=1e-10
        )

    def testReionizationHeating(self):
        pars = camb.set_params(H0=67.5, tau=0.06)
        T_b = camb.get_background(pars).get_background_redshift_evolution([0, 20], ["T_b"])["T_b"]
        pars.Reion.include_heating = True
        T_heated = camb.get_background(pars).get_background_redshift_evolution([0, 20], ["T_b"])["T_b"]
        self.assertAlmostEqual(T_heated[0], pars.Reion.reion_temperature, delta=1)
        self.assertAlmostEqual(T_heated[1], T_b[1], delta=0.01)

    def testTensorMassiveNeutrinos(self):
        # neutrinos heavy enough to be evolved in the tensor hierarchy: their anisotropic stress previously summed
        # the wrong multipoles, reading past the end of the state (results were wrong by several percent and
        # not reproducible)
        cls = []
        for mnu in [2.0, 2.0001]:
            pars = camb.set_params(
                H0=67, mnu=mnu, r=0.1, WantScalars=False, WantTensors=True, DoLensing=False, lmax=400
            )
            cls.append(camb.get_results(pars).get_tensor_cls(400, CMB_unit="muK", raw_cl=True)[2:, :3])
        np.testing.assert_allclose(cls[0], cls[1], rtol=1e-3)
        np.testing.assert_allclose(cls[0][[0, 78, 298], 2], [1.86194e-03, 5.81528e-06, 6.21518e-08], rtol=3e-3)
        np.testing.assert_allclose(cls[0][[0, 78, 298], 0], [5.23321e01, 1.51289e-02, 8.72526e-06], rtol=3e-3)
        # lighter neutrinos use the massless multipoles, but have less stress once non-relativistic
        pars_light = camb.set_params(
            H0=67, mnu=1.2, num_massive_neutrinos=3, r=0.1, WantScalars=False, WantTensors=True, lmax=400
        )
        BB = camb.get_results(pars_light).get_tensor_cls(400, CMB_unit="muK", raw_cl=True)[[2, 80], 2]
        np.testing.assert_allclose(BB, [1.98757e-03, 5.89109e-06], rtol=2e-3)
        # hierarchy ending at the quadrupole
        pars.set_accuracy(lAccuracyBoost=0.1)
        cls = camb.get_results(pars).get_tensor_cls(400, CMB_unit="muK", raw_cl=True)[2:, :3]
        self.assertTrue(np.all(np.isfinite(cls)) and np.all(cls > 0))

    def testNonFlatBesselTableReuse(self):
        # Scalar and tensor Olver maps use an l-last copy of the flat Bessel table. Results must be independent
        # of earlier runs that regenerated, extended or skipped the table.
        def get_cls(omk, lmax=100, **kwargs):
            pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, omk=omk, lmax=lmax, **kwargs)
            results = camb.get_results(pars)
            if not pars.WantScalars:
                return results.get_tensor_cls(lmax, raw_cl=True)[2:]
            return np.hstack([results.get_total_cls(lmax, raw_cl=True)[2:], results.get_lens_potential_cls(lmax)[2:]])

        runs = [
            (0.001, {"lens_potential_accuracy": 0}),
            (0, {"AccuracyBoost": 1.2, "lens_potential_accuracy": 0}),
            (-0.001, {"AccuracyBoost": 1.2, "lens_potential_accuracy": 0}),
            (-0.001, {"AccuracyBoost": 1.2, "lens_potential_accuracy": 1}),
            (-0.3, {"lens_potential_accuracy": 0}),  # Beyond the Olver map limit, skip the table
            (-0.001, {"AccuracyBoost": 1.2, "lens_potential_accuracy": 0}),
            (0.001, {"WantScalars": False, "WantTensors": True, "r": 0.1}),
            (0.001, {"AccuracyBoost": 1.2, "lens_potential_accuracy": 0}),
        ]
        try:
            sequence = [get_cls(omk, **kwargs) for omk, kwargs in runs]
            for (omk, kwargs), cls in zip(runs[1:], sequence[1:]):
                if omk:
                    camb.free_global_memory()
                    np.testing.assert_allclose(cls, get_cls(omk, **kwargs), rtol=1e-5, atol=1e-30)
        finally:
            camb.free_global_memory()

    @staticmethod
    def _nonflat_cl_diffs(cl, ref):
        # maximum relative differences of TT, EE, TE (relative to sqrt(TT EE)), BB if non-zero,
        # and the lensing potential if present as a fifth column
        diffs = [np.max(np.abs(cl[:, i] / ref[:, i] - 1)) for i in (0, 1)]
        diffs.append(np.max(np.abs(cl[:, 3] - ref[:, 3]) / np.sqrt(ref[:, 0] * ref[:, 1])))
        if np.all(ref[:, 2] != 0):
            diffs.append(np.max(np.abs(cl[:, 2] / ref[:, 2] - 1)))
        if cl.shape[1] > 4:
            diffs.append(np.max(np.abs(cl[:, 4] / ref[:, 4] - 1)))
        return np.array(diffs)

    def testNonFlatLensed(self):
        # lensed spectra (with Limber lensing at high l) and the lensing potential of open and closed models
        # are stable to the non-flat integration accuracy
        # (lens_potential_accuracy = 1 for the open model, so that some modes are integrated only by Limber)
        lmax = 200
        for omk, lens_acc in [(0.05, 1), (-0.05, 0)]:
            pars = camb.set_params(H0=67.5, omk=omk, lmax=lmax, lens_potential_accuracy=lens_acc)
            all_cls = []
            for boost in [1, 2]:
                pars.Accuracy.NonFlatIntAccuracyBoost = boost
                results = camb.get_results(pars)
                all_cls.append(
                    np.hstack([results.get_total_cls(lmax, raw_cl=True), results.get_lens_potential_cls(lmax)[:, :1]])[
                        2:
                    ]
                )
            cls, ref = all_cls
            self.assertTrue(np.all(np.isfinite(cls)) and np.all(cls[:, :3] > 0))
            # TT, EE, TE, BB, PP
            self.assertTrue(np.all(self._nonflat_cl_diffs(cls, ref) < [3e-4, 1.5e-3, 1e-3, 5e-4, 1.5e-3]))

    def testIntegrationkSampling(self):
        # spectra are stable to the wavenumbers used for the line of sight integration. In flat models changes of step
        # size give no error (previously 6e-4 at l of about 400, and 2e-3 at l < 30). Closed models do not use every nu
        # up to the lensing kmax.
        for omk, rtol, rtol_high, rtol_lens in [(0, 5e-4, 5e-5, 2e-4), (-0.05, 1e-3, 1e-3, 1e-3)]:
            pars = camb.set_params(H0=67.5, omk=omk, lmax=1200)
            all_cls = []
            for boost in [1, 5]:
                pars.Accuracy.IntkAccuracyBoost = boost
                results = camb.get_results(pars)
                all_cls.append(
                    (results.get_unlensed_scalar_cls(800)[2:, :2], results.get_lens_potential_cls(1200)[2:, 0])
                )
                if boost == 1:
                    self.assertLess(len(results.get_cmb_transfer_data().q), 5000)
            (cls, lens), (cls_ref, lens_ref) = all_cls
            np.testing.assert_allclose(cls, cls_ref, rtol=rtol)
            np.testing.assert_allclose(cls[40:], cls_ref[40:], rtol=rtol_high)
            np.testing.assert_allclose(lens, lens_ref, rtol=rtol_lens)

        for omk in (0, -0.05):
            pars = camb.set_params(H0=67.5, omk=omk, lmax=300, r=0.1, WantTensors=True, WantScalars=False)
            all_cls = []
            for boost in [1, 5]:
                pars.Accuracy.IntkAccuracyBoost = boost
                all_cls.append(camb.get_results(pars).get_tensor_cls(200, raw_cl=True)[2:, :3])
            np.testing.assert_allclose(*all_cls, rtol=2e-3)

    def testNonFlatClosedMaxk(self):
        # DMt0 << tau0, so that the high l are from k much larger than max_eta_k/tau0. For omk = -0.6 last scattering is
        # so close to chi = pi that a third of TT at l = 300 is from the late ISW effect at k*tau > 500
        # Reference TT and EE are with twice max_eta_k, TimeStepBoost=2 and AccuracyBoost=2
        for omk, ells, rtol, ref in [
            (-0.5, [300, 500], 1e-3, [[9.62255e-11, 3.65008e-12], [2.85348e-11, 4.67348e-13]]),
            (-0.6, [200, 300], [0.06, 1e-3], [[6.19965e-12, 1.50056e-13], [4.35217e-13, 7.96118e-15]]),
        ]:
            pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, tau=0.06, omk=omk, lmax=500, DoLensing=False)
            cls = camb.get_results(pars).get_unlensed_scalar_cls(500)[ells, :2]
            self.assertTrue(np.all(np.abs(cls / ref - 1) < rtol), msg=f"{omk}: {cls / ref - 1}")

    def testVectorTransfers(self):
        # vector mode sources have their own k*eta cutoff: fixed values where the transfers are sensitive to it
        pars = camb.set_params(H0=67, mnu=0, lmax=600, DoLensing=False, WantScalars=False, WantVectors=True)
        transfer = camb.get_results(pars).get_cmb_transfer_data("vector")
        self.assertEqual(transfer.L[40], 200)
        self.assertEqual(transfer.L[41], 250)
        self.assertAlmostEqual(transfer.q[316], 0.0347236, places=6)
        self.assertAlmostEqual(transfer.q[263], 0.0280070, places=6)
        np.testing.assert_allclose(transfer.delta_p_l_k[1, 40, 316], -1.52115e-06, rtol=2e-3)
        np.testing.assert_allclose(transfer.delta_p_l_k[2, 41, 263], 2.94239e-06, rtol=2e-3)

    def testLensedGradientCls(self):
        pars = def_set_params(
            H0=67.5, ombh2=0.022, omch2=0.122, As=2e-9, ns=0.965, lmax=2000, lens_potential_accuracy=1
        )
        data = camb.get_results(pars)
        full = data.get_lensed_gradient_cls(1800, full_sky=True)
        flat = data.get_lensed_gradient_cls(1800, full_sky=False)
        ell = np.arange(100, 1801)
        # flat sky is accurate to a few 1e-3 where there is an unlensed part; about 1% for the lensing-only spectra
        for i in (0, 1, 6, 7):
            self.assertLess(np.max(np.abs(flat[ell, i] / full[ell, i] - 1)), 5e-3)
        te_scale = np.sqrt(full[ell, 0] * full[ell, 1])
        self.assertLess(np.max(np.abs(flat[ell, 4] - full[ell, 4]) / te_scale), 2e-3)
        self.assertLess(np.max(np.abs(flat[ell, 2] / full[ell, 2] - 1)), 0.02)
        # the transverse spectra have the same sign conventions; TP_perp crosses zero, so compare to TE scale
        self.assertLess(np.max(np.abs(flat[ell, 3] / full[ell, 3] - 1)), 0.05)
        self.assertLess(np.max(np.abs(flat[ell, 5] - full[ell, 5]) / te_scale), 3e-5)

        # Signs of the transverse spectra, from the definitions (Eqs. C16, C17 of 1101.2234, eps_12 = +1) at first
        # order in C^phiphi, where only the cross term <(grad phi.grad grad_i P) (grad phi.grad P')> is transverse:
        # PP_perp = -int d^2l1/(2pi)^2 [(L-l1).l1]^2 C^phiphi_|L-l1| C^EE_l1 l1 sin(phi) sin(4 phi)/L, TP_perp with
        # C^TE and sin(2 phi). Agrees with the non-perturbative result to about 1% (e.g. 1101.2234 printed C20
        # with the wrong sign, and CAMB before 2.1.0 had the opposite sign for both).
        unlensed_raw = data.get_unlensed_scalar_cls(data.Params.max_l, raw_cl=True)
        phi_raw = data.get_lens_potential_cls(data.Params.max_l, raw_cl=True)[:, 0]
        full_raw = data.get_lensed_gradient_cls(1800, raw_cl=True, full_sky=True)
        flat_raw = data.get_lensed_gradient_cls(1800, raw_cl=True, full_sky=False)
        l1, dl1 = np.linspace(1, 1950, 800, retstep=True)
        phi, dphi = np.linspace(0, 2 * np.pi, 256, endpoint=False, retstep=True)
        l1, phi = np.meshgrid(l1, phi, indexing="ij")
        for L in (300, 600):  # well below lmax, so the l1 integral is complete
            l1x, l1y = l1 * np.cos(phi), l1 * np.sin(phi)
            kernel = ((L - l1x) * l1x - l1y**2) ** 2 * np.interp(
                np.hypot(L - l1x, l1y), np.arange(len(phi_raw)), phi_raw
            )
            kernel *= -l1 * dl1 * dphi / (2 * np.pi) ** 2 * l1y / L
            pp_perp = np.sum(kernel * np.sin(4 * phi) * np.interp(l1, np.arange(len(unlensed_raw)), unlensed_raw[:, 1]))
            tp_perp = np.sum(kernel * np.sin(2 * phi) * np.interp(l1, np.arange(len(unlensed_raw)), unlensed_raw[:, 3]))
            for res in (full_raw, flat_raw):
                self.assertAlmostEqual(res[L, 3] / pp_perp, 1, delta=0.05)
                self.assertAlmostEqual(res[L, 5] / tp_perp, 1, delta=0.05)

        # L=2: no spin -3 modes, so the transverse spectra vanish; the others are close to flat sky
        self.assertEqual(full[2, 3], 0)
        self.assertEqual(full[2, 5], 0)
        self.assertAlmostEqual(full[2, 1] / flat[2, 1], 1, delta=1e-3)
        self.assertAlmostEqual(full[2, 4] / flat[2, 4], 1, delta=1e-3)

        # Python reference implementation, same inputs and high-L template extension as the Fortran
        unlensed = data.get_unlensed_scalar_cls(data.Params.max_l)
        clpp = data.get_lens_potential_cls(data.Params.max_l)[:, 0]
        out_lmax = data.Params.max_l - data.Params.lens_output_margin
        lens_lmax = min(8000, out_lmax + 50 + max(750, int(np.ceil(0.45 * out_lmax + 400))))
        python = correlations.lensed_gradient_cls(
            unlensed,
            clpp,
            lmax=lens_lmax,
            lmax_lensed=1800,
            lmax_phi=20000,
            theta_max=np.pi / 32,
            low_l_ee_taper=True,
            use_lensing_template=True,
            template_l_scale=data.lensing_template_l_scale(),
        )
        ell = np.arange(2, 1801)
        scale = np.abs(full[ell, :]).copy()
        scale[:, 2:4] = full[ell, 1:2]
        scale[:, 4:6] = np.sqrt(full[ell, 0:1] * full[ell, 1:2])
        self.assertLess(np.max(np.abs(python[ell, :] - full[ell, :]) / scale), 1e-9)

        # with min_l=1 the temperature columns are also calculated at L=1
        pars1 = def_set_params(
            H0=67.5, ombh2=0.022, omch2=0.122, As=2e-9, ns=0.965, lmax=1000, lens_potential_accuracy=1, min_l=1
        )
        data1 = camb.get_results(pars1)
        full1 = data1.get_lensed_gradient_cls(800, full_sky=True)
        out_lmax = data1.Params.max_l - data1.Params.lens_output_margin
        python1 = correlations.lensed_gradient_cls(
            data1.get_unlensed_scalar_cls(data1.Params.max_l),
            data1.get_lens_potential_cls(data1.Params.max_l)[:, 0],
            lmax=max(3000, out_lmax + 50 + int(np.ceil(0.45 * out_lmax + 400))),
            lmax_lensed=800,
            lmax_phi=20000,
            theta_max=np.pi / 32,
            low_l_ee_taper=True,
            use_lensing_template=True,
            template_l_scale=data1.lensing_template_l_scale(),
        )
        self.assertGreater(full1[1, 0], 0)
        np.testing.assert_allclose(python1[1], full1[1], rtol=1e-8)

        # the full array of lensing potential spectra is not a valid spectrum (gave wrong results without an error)
        potential_cls = data.get_lens_potential_cls(data.Params.max_l)
        for getter in (
            data.get_lensed_cls_with_spectrum,
            data.get_lensed_gradient_cls,
            data.get_lensed_gradient_gradient_cls,
        ):
            with self.assertRaises(CAMBValueError):
                getter(clpp=potential_cls)
            with self.assertRaises(CAMBValueError):
                getter(clpp=potential_cls[:-1, 0])

        # no lensing: unlensed spectra and vanishing transverse spectra
        nolens = data.get_lensed_gradient_cls(1800, clpp=np.zeros(data.Params.max_l + 1), full_sky=True)
        cls = data.get_unlensed_scalar_cls(1800)
        np.testing.assert_allclose(nolens[ell][:, [0, 1, 4, 6, 7]], cls[ell][:, [0, 1, 3, 0, 0]], rtol=1e-10)
        self.assertEqual(np.max(np.abs(nolens[:, [2, 3, 5]])), 0)

        # asking for more L than were lensed gives zeros above the lensed lmax, with a warning saying where
        lmax_lensed = data.get_lensed_scalar_cls().shape[0] - 1
        with self.assertLogs("camb.results", level="WARNING") as log:
            lensed = data.get_lensed_scalar_cls(data.Params.max_l)
        self.assertIn(f"only calculated to L={lmax_lensed}", log.output[0])
        self.assertEqual(np.max(np.abs(lensed[lmax_lensed + 1 :])), 0)

    def testLensedGradientGradientCls(self):
        pars = def_set_params(
            H0=67.5, ombh2=0.022, omch2=0.122, As=2e-9, ns=0.965, lmax=2000, lens_potential_accuracy=1
        )
        data = camb.get_results(pars)
        full = data.get_lensed_gradient_gradient_cls(1800, full_sky=True)
        flat = data.get_lensed_gradient_gradient_cls(1800, full_sky=False)
        grads = data.get_lensed_gradient_cls(1800, full_sky=True)
        # the temperature columns are those of the gradient spectra
        np.testing.assert_allclose(full[1:, :2], grads[1:, 6:8], rtol=1e-12)

        def scale(cl):
            # TT, EE+BB and TE scales of the twelve columns
            s = np.abs(cl).copy()
            s[:, 2:8] = np.abs(cl[:, 2:3])
            s[:, 8:] = np.sqrt(np.abs(cl[:, 0:1] * cl[:, 2:3]))
            return s

        ell = np.arange(100, 1801)
        self.assertLess(np.max(np.abs(flat[ell] - full[ell]) / scale(full)[ell]), 5e-3)
        # on the flat sky the channels depend only on v - u and the unlensed spectrum
        np.testing.assert_allclose(flat[:, 3], flat[:, 2], rtol=1e-11)
        np.testing.assert_allclose(flat[:, 10], flat[:, 9], rtol=1e-11)  # also at L=2 (no substitution on the flat sky)
        # L=2: spin +-3 channels replaced by the spin +-1 ones
        np.testing.assert_array_equal(full[2, [3, 4, 6, 7, 10, 11]], full[2, [2, 2, 5, 5, 8, 9]])
        self.assertEqual(np.max(np.abs(full[:2, 2:])), 0)

        # Python reference implementation
        unlensed = data.get_unlensed_scalar_cls(data.Params.max_l)
        clpp = data.get_lens_potential_cls(data.Params.max_l)[:, 0]
        out_lmax = data.Params.max_l - data.Params.lens_output_margin
        lens_lmax = min(8000, out_lmax + 50 + max(750, int(np.ceil(0.45 * out_lmax + 400))))
        python = correlations.lensed_gradient_gradient_cls(
            unlensed,
            clpp,
            lmax=lens_lmax,
            lmax_lensed=1800,
            lmax_phi=20000,
            theta_max=np.pi / 32,
            low_l_ee_taper=True,
            use_lensing_template=True,
            template_l_scale=data.lensing_template_l_scale(),
        )
        ell = np.arange(2, 1801)
        # agreement is ~1e-8 of EE at L < 50, with an amplitude that varies with the unlensed spectra
        self.assertLess(np.max(np.abs(python[ell] - full[ell]) / scale(full)[ell]), 3e-8)

        # no lensing: the unlensed spectra
        zero = np.zeros(data.Params.max_l + 1)
        cls = data.get_unlensed_scalar_cls(1800)
        expected = np.hstack([cls[:, [0, 0]], np.repeat(cls[:, 1:2], 6, axis=1), np.repeat(cls[:, 3:4], 4, axis=1)])
        for sky in (True, False):
            nolens = data.get_lensed_gradient_gradient_cls(1800, clpp=zero, full_sky=sky)
            np.testing.assert_allclose(nolens[ell], expected[ell], rtol=1e-10)
        # no lensing with unlensed BB, Python: EE+BB and EE-BB columns
        cls = cls[:301].copy()
        cls[2:, 2] = 0.1 * cls[2:, 1]
        nolens = correlations.lensed_gradient_gradient_cls(cls, np.zeros(301))
        ebp, ebm = cls[:, 1] + cls[:, 2], cls[:, 1] - cls[:, 2]
        expected = np.hstack([cls[:, [0, 0]], np.repeat(ebp[:, None], 3, 1), np.repeat(ebm[:, None], 3, 1)])
        np.testing.assert_allclose(nolens[2:, :8], expected[2:], rtol=1e-10)
        # extrapolated inputs: the unlensed spectra added back are the extended ones
        lensed = correlations.lensed_gradient_cls(cls, clpp[:301], lmax=400, use_lensing_template=True)
        self.assertEqual(lensed.shape, (401, 8))

    def testLensedClDerivatives(self):
        from scipy.sparse import csr_matrix

        # derivatives of the lensed and lensed gradient spectra against the functions giving the spectra
        lmax = 500
        template = correlations._lensing_template()[: lmax + 1]
        cls, clpp = template[:, :4].copy(), template[:, 4]
        ls = np.arange(lmax + 1)
        cls[2:, 2] = 0.1 * cls[2:, 1] * (1 + np.cos(ls[2:] / 25))
        dlogphi = 0.01 * (1 + 0.5 * np.sin(ls / 30))
        for theta_max in (np.pi / 32, None):
            kwargs = {"theta_max": theta_max}
            for spectra, derivatives, derivative_unlensed, source, unlensed_ix in [
                (
                    correlations.lensed_cls,
                    correlations.lensed_cl_derivatives,
                    correlations.lensed_cl_derivative_unlensed,
                    [0, 1, 1, 3],
                    [0, 1, 2, 3],
                ),
                (
                    correlations.lensed_gradient_cls,
                    correlations.lensed_gradient_cl_derivatives,
                    correlations.lensed_gradient_cl_derivative_unlensed,
                    [0, 1, 1, 1, 3, 3, 0, 0],
                    [0, 1, 2, None, 3, None, 0, 0],
                ),
            ]:
                dcl = derivatives(cls, clpp, lmax_lensed=400, **kwargs)
                self.assertEqual(dcl.shape, (len(source), 401, lmax + 1))
                np.testing.assert_array_equal(dcl[:, 0], 0)
                np.testing.assert_array_equal(dcl[:, :, 0], 0)
                up, down = (spectra(cls, clpp * np.exp(sign * dlogphi), **kwargs) for sign in (1, -1))
                diff = (up - down)[1:401].T / 2
                scale = np.max(np.abs(diff), axis=1, keepdims=True)
                self.assertLess(np.max(np.abs((dcl @ dlogphi)[:, 1:] - diff) / scale), 1e-4)

                # bins, with lensing power above lmax (and above the number of integration points)
                phi_args = {"lmax": 200, "lmax_phi": 400, "lmax_lensed": 150} | kwargs
                bin_weights = np.zeros((3, 401))
                for b in range(3):
                    bin_weights[b, 100 * b + 2 : 100 * b + 200] = 1
                dcl = derivatives(cls, clpp, **phi_args)
                self.assertEqual(dcl.shape, (len(source), 151, 401))
                with self.assertRaises(ValueError):
                    derivatives(cls, clpp, bin_weights=bin_weights[0], **phi_args)
                binned = derivatives(cls, clpp, bin_weights=bin_weights, **phi_args)
                np.testing.assert_allclose(binned, dcl @ bin_weights.T, rtol=1e-8, atol=1e-13 * np.max(np.abs(dcl)))
                up, down = (spectra(cls, clpp * np.exp(sign * dlogphi), **phi_args) for sign in (1, -1))
                diff = (up - down)[1:151].T / 2
                scale = np.max(np.abs(diff), axis=1, keepdims=True)
                self.assertLess(np.max(np.abs((dcl @ dlogphi[:401])[:, 1:] - diff) / scale), 1e-4)
                dcl = derivative_unlensed(clpp, **phi_args)
                binned = derivative_unlensed(clpp, bin_weights=csr_matrix(bin_weights[:, :201]), **phi_args)
                np.testing.assert_allclose(binned, dcl @ bin_weights[:, :201].T, rtol=1e-8, atol=1e-13)
                diff = spectra(cls, clpp, **phi_args)[1:151, 0] - cls[1:151, 0]
                np.testing.assert_allclose((dcl[0] @ cls[:201, 0])[1:], diff, rtol=0, atol=1e-7 * np.max(np.abs(diff)))

                dcl = derivative_unlensed(clpp, **kwargs)
                np.testing.assert_array_equal(dcl[:, 0], 0)
                np.testing.assert_array_equal(dcl[:, :, 0], 0)
                diff = spectra(cls, clpp, **kwargs)[1:].T
                res = np.array([d @ cls[:, j] for d, j in zip(dcl, source)])
                res[1:3] += dcl[2:0:-1] @ cls[:, 2]
                if len(source) == 8:
                    res[3] -= dcl[3] @ cls[:, 2]
                for i, j in enumerate(unlensed_ix):
                    if j is not None:
                        diff[i] -= cls[1:, j]
                scale = np.max(np.abs(diff), axis=1, keepdims=True)
                self.assertLess(np.max(np.abs(res[:, 1:] - diff) / scale), 1e-7)

    def testLensedClDerivativeLowMultipoles(self):
        cls = np.ones((13, 4))
        cls[0] = 0
        cls[1, 1:] = 0
        cls[:, 2] *= 0.2
        clpp = np.zeros(13)
        clpp[[1, 2, 12]] = 0.001
        options = {"theta_max": None, "lmax_lensed": 2}
        for spectra, derivatives, derivative_unlensed in (
            (correlations.lensed_cls, correlations.lensed_cl_derivatives, correlations.lensed_cl_derivative_unlensed),
            (
                correlations.lensed_gradient_cls,
                correlations.lensed_gradient_cl_derivatives,
                correlations.lensed_gradient_cl_derivative_unlensed,
            ),
        ):
            dphi = derivatives(cls, clpp, **options)
            dsky = derivative_unlensed(clpp, **options)
            step = 1e-4
            up, down = (spectra(cls, clpp * np.exp(sign * step), **options) for sign in (1, -1))
            np.testing.assert_allclose(dphi[:, 1:].sum(axis=2).T, (up - down)[1:] / (2 * step), atol=1e-10)
            delta = spectra(cls, clpp, **options)[1:, 0] - cls[1:3, 0]
            np.testing.assert_allclose(dsky[0, 1:] @ cls[:, 0], delta, atol=1e-13)
            if spectra is correlations.lensed_gradient_cls:
                for dcl in (dphi, dsky):
                    np.testing.assert_array_equal(dcl[1:6, 1], 0)
                    np.testing.assert_array_equal(dcl[[3, 5], 2], 0)

            # elements that are not used can be NaN
            sky, phi = cls.copy(), clpp.copy()
            sky[0] = sky[1, 1:] = phi[0] = np.nan
            np.testing.assert_array_equal(derivatives(sky, phi, **options), dphi)

            # a very weak lens above the number of integration points only gives isotropic damping, diagonal in L
            phi = np.zeros(31)
            phi[30] = 1e-15
            sigma2 = 61 * phi[30] / (2 * 30 * 31)
            ell = np.arange(13)
            damping = np.expm1(-ell * (ell + 1) * sigma2 / 2)
            dsky = derivative_unlensed(phi, lmax=12, lmax_phi=30, theta_max=None)
            np.testing.assert_allclose(dsky[0], np.diag(damping), atol=1e-12 * abs(damping[-1]), rtol=0)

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
        # rings into the top output L; the full-range result (AccurateBB) is insensitive to that step.
        pars = def_set_params(H0=67, ombh2=0.0226, omch2=0.08, As=2.1e-9, ns=0.96, lmax=2800, lens_potential_accuracy=1)
        data = camb.get_results(pars)
        self.assertAlmostEqual(data.scale, 1.0528, places=3)
        clpp = data.get_lens_potential_cls()[:, 0]
        fast = data.get_lensed_cls_with_spectrum(clpp, lmax=2800)
        data.Params.Accuracy.AccurateBB = True
        full = data.get_lensed_cls_with_spectrum(clpp, lmax=2800)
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

    def testLensingSmallScaleDeflections(self):
        # The deflection variance from lenses at L above the range of the lensed C_L sums reduces lensed C_L by about
        # L(L+1)<alpha^2>/4 (8e-4 at L ~ 2400 for lmax = 2500, if neglected). LensingBoost increases the sum ranges.
        # (the lensing method is a global setting, which other tests can change by reading .ini files)
        self.addCleanup(setattr, camb.config, "lensing_method", camb.config.lensing_method)
        camb.config.lensing_method = camb.lensing_method_optimized
        for lmax in (2500, 4000):
            pars = def_set_params(H0=67, ombh2=0.022, omch2=0.12, As=2.1e-9, ns=0.96, lmax=lmax)
            cls = camb.get_results(pars).get_lensed_scalar_cls(lmax)
            pars.Accuracy.LensingBoost = 4
            reference = camb.get_results(pars).get_lensed_scalar_cls(lmax)
            ell = np.arange(500, lmax + 1)
            for i, tol in enumerate((8e-5, 8e-5, 1.5e-3)):
                self.assertLess(np.max(np.abs(cls[ell, i] / reference[ell, i] - 1)), tol)

    def testClInterpolation(self):
        # C_L are calculated at a subset of L and interpolated, using the difference from a Planck template with fitted
        # amplitude. Check against calculating all L, for models far from the template.
        def errors(lmin=30, lmax=1500, **params):
            spectra = []
            for l_sample_boost in (1, 50):
                pars = def_set_params(tau=0.06, lmax=lmax, DoLensing=False, **params)
                pars.Accuracy.lSampleBoost = l_sample_boost
                spectra.append(camb.get_results(pars).get_unlensed_scalar_cls(lmax)[lmin:].T)
            cls, ref = spectra
            te_err = (cls[3] - ref[3]) / np.sqrt(ref[0] * ref[1])
            return [np.sqrt(np.mean(err**2)) for err in (cls[0] / ref[0] - 1, cls[1] / ref[1] - 1, te_err)]

        standard = {"H0": 67, "ombh2": 0.022, "omch2": 0.12, "As": 2.1e-9, "ns": 0.96}
        for params, tols in (
            (standard | {"As": 6e-9, "ns": 0.8}, (2e-4, 1e-3, 3e-4)),
            (standard | {"ombh2": 0.015}, (1e-4, 3e-4, 1.5e-4)),
            # too few L to fit a slope
            (standard | {"As": 1e-12, "lmin": 2, "lmax": 120}, (2e-4, 5e-4, 2e-4)),
        ):
            for err, tol in zip(errors(**params), tols):
                self.assertLess(err, tol, params)

        # increasing lSampleBoost must not reduce the range of L with small steps (this gave 8e-4 error in TT at L = 76)
        pars = def_set_params(lmax=500, DoLensing=False, **standard)
        spectra = []
        for pars.Accuracy.lSampleBoost in (2, 50):
            spectra.append(camb.get_results(pars).get_unlensed_scalar_cls(500)[30:, 0])
        np.testing.assert_allclose(*spectra, rtol=2e-4)

    def testUnlensedIndependentOfLensing(self):
        # Including lensing limits the wavenumbers integrated at each L, which must still cover the CMB damping tail.
        # In open models this is at larger k*D_M.
        for omk in (0.15, 0):
            spectra = []
            for lensing in (True, False):
                pars = def_set_params(
                    H0=67, ombh2=0.0226, omch2=0.112, omk=omk, As=2.1e-9, ns=0.96, tau=0.055, lmax=1000
                )
                pars.DoLensing = lensing
                spectra.append(camb.get_results(pars).get_unlensed_scalar_cls(1000)[100:900, :2])
            self.assertLess(np.max(np.abs(spectra[0] / spectra[1] - 1)), 1.2e-4)

    def testLensingPotentialTailAboveTemplate(self):
        # Lensed C_L near lmax = 7000 depend on the lensing potential well above L = 8000 (where the template data ends;
        # errors are ~1e-1 if truncated there), so the template is continued above that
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

    def testSigmaRErrors(self):
        # kmax below the peak of the matter power: the high-k tail cannot be extrapolated for any redshift
        pars = def_set_params(
            H0=67, ombh2=0.022, omch2=0.12, redshifts=[0, 1, 2], kmax=0.01, WantCls=False, silent=True
        )
        results = camb.get_results(pars)
        for _ in range(3):
            with self.assertRaisesRegex(CAMBError, "get_sigmaR:\nMatterPowerData_k"):
                results.get_sigmaR(8)
        results.get_linear_matter_power_spectrum()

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
        # time evolution starting before the thermal history tables does not change the results
        derived = results.get_derived_params() | {"scale": results.scale}
        results.get_time_evolution(50, [200.0, 400.0], ["delta_photon"])
        self.assertEqual(results.get_derived_params() | {"scale": results.scale}, derived)
        results.power_spectra_from_transfer(inflation_params)
        np.testing.assert_array_equal(results.get_total_cls(), cl2)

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

    def testTensorQuadrupoleBesselSampling(self):
        # The tensor temperature source has a 1/x^2 factor, so the l=2 result depends on j_2 near x=0,
        # where the flat Bessel table must not assume a vanishing second derivative
        pars = def_set_params(H0=67.5, ombh2=0.022, omch2=0.122, As=2e-9, ns=0.965, r=0.1)
        pars.WantScalars = False
        cls = []
        for boost in (1, 8):
            pars.Accuracy.BesselBoost = boost
            cls.append(camb.get_results(pars).get_tensor_cls(4, raw_cl=True))
        np.testing.assert_allclose(cls[0][2:, :3], cls[1][2:, :3], rtol=1e-3)

    def testDarkEnergy(self):
        pars = new_def_params()
        pars.set_cosmology(H0=71)
        pars.InitPower.set_params(ns=0.965, r=0)
        # finer time steps, as errors in the lensing potential at L = 2 otherwise differ by about 1e-4
        pars.Accuracy.TimeStepBoost = 2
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
        # tabulated w(a) requested without a table
        pars.DarkEnergy = dark_energy.DarkEnergyFluid()
        pars.DarkEnergy.use_tabulated_w = True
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
        self.assertEqual(copy.deepcopy(pars2).scalar_power(1.1), pars2.scalar_power(1.1))
        self.assertFalse(pars2.InitPower.has_tensors())
        tensor_power = initialpower.InitialPowerLaw()
        tensor_power.tensor_parameterization = "tensor_param_AT"
        tensor_power.At = 1e-10
        self.assertTrue(tensor_power.has_tensors())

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

        # the matter power interpolator has to sample primordial features on large scales
        pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.12, As=2e-9, ns=0.965)
        PK_lin = camb.get_matter_power_interpolator(pars, zs=[0], kmax=0.5, nonlinear=False, k_per_logint=100)

        def oscillation(k):
            return 1 + 0.05 * np.sin(10 * np.log(k / 0.05))

        pars.set_initial_power_function(
            lambda k: 2e-9 * (k / 0.05) ** (0.965 - 1) * oscillation(k), N_min=400, effective_ns_for_nonlinear=0.965
        )
        PK_osc = camb.get_matter_power_interpolator(pars, zs=[0], kmax=0.5, nonlinear=False)
        kh = np.logspace(-4.7, -0.5, 500)
        np.testing.assert_allclose(PK_osc.P(0, kh), PK_lin.P(0, kh) * oscillation(kh * 0.675), rtol=2e-3)

        def PK(k, A, n):
            return A * (k / 0.05) ** (n - 1) * (1 + 0.1 * np.sin(10 * k))

        pars.set_initial_power_function(PK, args=(3e-9, 0.95))
        P = pars.scalar_power(ks)
        np.testing.assert_allclose(P, PK(ks, 3e-9, 0.95), rtol=1e-4)

        # sampling also has to resolve features that are only in the tensor spectrum
        def tensor_PK(k):
            return 1e-10 * (1 + 0.5 * np.sin(60 * np.log(k)))

        pars.set_initial_power_function(lambda k: 2e-9 * (k / 0.05) ** (0.965 - 1), tensor_PK)
        np.testing.assert_allclose(pars.tensor_power(ks), tensor_PK(ks), rtol=1e-3)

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
            SplinedSourceWindow(bias=1.2, bias_z=2 * np.ones_like(zs), dlog10Ndm=-0.2, z=zs, W=W),
        ]
        test_windows[-1].set_table(zs, W)  # new table without bias_z goes back to using constant bias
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
        self.assertAlmostEqual(np.sum(cls["W1xW1"][10:3000:20]), 2.26194, places=3)
        # (AccuracyBoost=2 gives 1.0908e-4; before the window k range followed the doubled Limber switch, 1.0966e-4)
        self.assertAlmostEqual(np.sum(cls["W1xW1"][10]), 0.0001092, places=6)

    def testWindowCMBSamples(self):
        # multipoles added to resolve the BAO in window spectra are not used for the CMB outputs
        from camb.sources import GaussianSourceWindow

        pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, As=2e-9, ns=0.965, lmax=1825)
        results = camb.get_results(pars)
        cls = results.get_lensed_scalar_cls()
        L = results.get_cmb_transfer_data().L
        pars.SourceWindows = [GaussianSourceWindow(redshift=3.0, source_type="counts", bias=2, sigma=0.05)]
        results = camb.get_results(pars)
        cls_win = results.get_lensed_scalar_cls()
        self.assertEqual(cls.shape, cls_win.shape)
        np.testing.assert_allclose(cls_win[2:, 0], cls[2:, 0], rtol=2e-3)
        data = results.get_cmb_transfer_data()
        self.assertGreater(len(data.L), len(L))
        np.testing.assert_array_equal(data.L[data.cmb_ix], L)
        self.assertEqual(data.num_window_sources, 1)
        L_cmb, _, delta = data.get_transfer(0)
        np.testing.assert_array_equal(L_cmb, L[: len(L_cmb)])
        self.assertTrue(np.all(np.any(delta != 0, axis=1)))
        window_only = np.setdiff1d(np.arange(data.delta_p_l_k.shape[1]), data.cmb_ix)
        self.assertFalse(np.any(data.delta_p_l_k[0:2, window_only, :]))
        self.assertEqual(len(data.get_transfer(3)[0]), len(data.L))
        self.assertEqual(len(data.get_transfer(-1)[0]), len(data.L))

        # T x window over all the k range of the CMB for a broad window
        pars.set_for_lmax(600)
        pars.SourceWindows = [GaussianSourceWindow(redshift=2.0, source_type="counts", bias=2, sigma=0.3)]
        cls = camb.get_results(pars).get_cmb_unlensed_scalar_array_dict(lmax=600)
        self.assertAlmostEqual(cls["TxW1"][405] / 1.4752e-9, 1, delta=0.01)

    def testTwoPeakWindow(self):
        # window with two separate peaks is the sum of the two
        from camb.sources import SplinedSourceWindow

        z = np.linspace(0.38, 0.69, 1500)
        peaks = [np.exp(-(((z - peak) / 0.01) ** 2) / 2) for peak in (0.45, 0.62)]
        pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, lmax=1200, DoLensing=False)
        pars.Want_CMB = False
        pars.SourceWindows = [
            SplinedSourceWindow(z=z, W=W, source_type="counts", bias=1) for W in (peaks[0], peaks[1], sum(peaks))
        ]
        cls = camb.get_results(pars).get_source_cls_dict(lmax=1200)
        expected = (cls["W1xW1"] + cls["W2xW2"] + 2 * cls["W1xW2"])[30:] / 4
        np.testing.assert_allclose(cls["W3xW3"][30:], expected, rtol=1e-2)

        # The Limber switch and time steps must be accurate for a lower peak further away than the tallest one
        z = np.linspace(0.3, 3.5, 800)
        W = np.exp(-(((z - 0.8) / 0.08) ** 2) / 2) + 0.8 * np.exp(-(((z - 2.5) / 0.08) ** 2) / 2)
        pars.set_for_lmax(500)
        pars.SourceWindows = [SplinedSourceWindow(z=z, W=W, source_type="counts", bias=1.5)]
        cls = []
        for pars.SourceTerms.limber_windows in (True, False):
            cls.append(camb.get_results(pars).get_source_cls_dict(lmax=500)["W1xW1"][2:])
        np.testing.assert_allclose(cls[0], cls[1], rtol=2e-3)

    def testBroadWindowWithNarrow(self):
        from camb.sources import GaussianSourceWindow

        # below its Limber switch, a broad window should not depend on also having a much narrower one
        broad = GaussianSourceWindow(redshift=0.52, source_type="counts", bias=2, sigma=0.03)
        narrow = GaussianSourceWindow(redshift=0.5, source_type="counts", bias=1, sigma=0.005)
        cls = []
        for windows in ([broad], [broad, narrow]):
            pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, lmax=1000, DoLensing=False)
            pars.Want_CMB = False
            pars.SourceWindows = windows
            cls.append(camb.get_results(pars).get_source_cls_dict(lmax=1000)["W1xW1"][30:220])
        np.testing.assert_allclose(cls[1], cls[0], rtol=2e-3)

    def testNarrowWindowRadialModes(self):
        # At low lmax the radial modes of narrow bins can need much higher k than the transverse modes.
        from camb.sources import GaussianSourceWindow

        pars = camb.set_params(
            H0=67, ombh2=0.0224, omch2=0.12, lmax=400, DoLensing=False, Want_CMB=False, NonLinear="NonLinear_none"
        )
        for windows in (
            [GaussianSourceWindow(redshift=z, source_type="counts", bias=1.5, sigma=0.005) for z in (3, 3.01)],
            [GaussianSourceWindow(redshift=50, source_type="21cm", sigma=0.1 / 1420)],
        ):
            with self.subTest(source=windows[0].source_type):
                pars.SourceWindows = windows
                cls = camb.get_results(pars).get_source_cls_dict(lmax=400)
                extended = pars.copy()
                extended.max_eta_k = 16000
                extended.Accuracy.IntkAccuracyBoost = 2
                ref = camb.get_results(extended).get_source_cls_dict(lmax=400)
                for i in range(1, len(windows) + 1):
                    key = f"W1xW{i}"
                    norm = np.sqrt(ref["W1xW1"][2:] * ref[f"W{i}xW{i}"][2:])
                    self.assertLess(np.max(np.abs(cls[key][2:] - ref[key][2:]) / norm), 5e-4)

    def testLensingWindowSampling(self):
        # 1/chi needs care in the last few steps near the observer, and non-linear power needs high k above the Limber switch
        pars = camb.set_params(
            H0=67, ombh2=0.0224, omch2=0.12, lmax=400, DoLensing=False, Want_CMB=False, NonLinear="NonLinear_lens"
        )
        pars.SourceWindows = [
            sources.GaussianSourceWindow(redshift=0.1, source_type="lensing", sigma=0.05),
            sources.GaussianSourceWindow(redshift=2, source_type="lensing", sigma=0.16),
        ]
        cls = camb.get_results(pars).get_source_cls_dict(lmax=400)
        pars.Accuracy.BackgroundTimeStepBoost = 5
        pars.max_eta_k = 80000
        ref = camb.get_results(pars).get_source_cls_dict(lmax=400)
        np.testing.assert_allclose(cls["W1xW1"][2:200], ref["W1xW1"][2:200], rtol=5e-4)
        np.testing.assert_allclose(cls["W2xW2"][100:], ref["W2xW2"][100:], rtol=3e-3)

    def testLimberSwitchForCounts(self):
        # No Limber should agree for windows cut before they are zero, where derivatives of the window in the redshift
        # distortions are not valid with Limber, and for evolving counts where the time step changes at a narrower window
        z = np.linspace(0.8, 1.2, 81)
        cut = [sources.SplinedSourceWindow(z=z, W=np.exp(-(((z - 1) / 0.1) ** 2) / 2), bias=1.5)]
        overlapping = [sources.GaussianSourceWindow(redshift=3, sigma=sigma) for sigma in (0.27, 0.014)]
        pars = camb.set_params(
            H0=67, ombh2=0.0224, omch2=0.12, lmax=500, DoLensing=False, Want_CMB=False, NonLinear="NonLinear_none"
        )
        for windows, evolve in ((cut, False), (overlapping, True)):
            pars.SourceWindows = windows
            pars.SourceTerms.counts_evolve = evolve
            cls = []
            for pars.SourceTerms.limber_windows in (True, False):
                cls.append(camb.get_results(pars).get_source_cls_dict(lmax=500)["W1xW1"][2:])
            np.testing.assert_allclose(cls[0], cls[1], rtol=5e-3)

    def testTopHatRedshiftDistortions(self):
        # Compare with direct projection onto j_l and its derivatives, without differentiating the
        # window. A top hat is a hard case, which used to give order-unity errors that varied with the time grid.
        from scipy.interpolate import CubicSpline
        from scipy.special import roots_legendre, spherical_jn

        pars = camb.set_params(
            H0=67, ombh2=0.0224, omch2=0.12, lmax=300, DoLensing=False, Want_CMB=False, NonLinear="NonLinear_none"
        )
        pars.SourceTerms.counts_ISW = False
        pars.SourceTerms.counts_timedelay = False
        pars.SourceTerms.counts_potential = False
        bias = 1.5
        nodes, weights = roots_legendre(36)
        z = 0.5 - 0.01 * nodes
        matter = pars.copy()
        matter.WantCls = False
        matter.set_matter_power(redshifts=z, kmax=1, k_per_logint=100)
        results = camb.get_results(matter)
        transfer = results.get_matter_transfer_data()
        chi = results.comoving_radial_distance(z)
        H = results.h_of_z(z) / (1 + z)
        dk = 1.5 / chi.max()
        k = np.arange(dk / 2, 1, dk)
        indices = np.array([model.Transfer_cdm, model.Transfer_Newt_vel_cdm, model.Transfer_Psi_N]) - 1
        cdm, vel, psi = CubicSpline(np.log(transfer.q), transfer.transfer_data[indices], axis=1)(np.log(k))
        delta = cdm * k[:, None] ** 2
        sigma = -vel * H * k[:, None]
        x = k[:, None] * chi
        power = pars.scalar_power(k) * dk / k
        ells = [2, 30, 100, 300]
        reference = {False: [], True: []}
        for ell in ells:
            j = spherical_jn(ell, x)
            dj = spherical_jn(ell - 1, x) - (ell + 1) * j / x
            ddj = (ell * (ell + 1) / x**2 - 1) * j - 2 * dj / x
            density = (bias * delta - 3 * H * sigma / k[:, None]) * j
            rsd = k[:, None] * sigma / H * ddj
            # For counts_evolve the population is the observed distribution. Integrating its derivative
            # by parts cancels the j'' term and leaves a j' term via sigma' + H sigma = k Psi.
            evolved = ((2 / chi + H) * sigma / k[:, None] - psi) * j + k[:, None] * psi / H * dj
            for evolve, term in ((False, rsd), (True, evolved)):
                window = np.sum((density + term) * weights / 2, axis=1)
                reference[evolve].append(2 * ell * (ell + 1) * np.dot(power, window**2))

        z = np.linspace(0.49, 0.51, 101)
        top_hat = sources.SplinedSourceWindow(z=z, W=np.ones_like(z), bias=bias)
        for evolve, ref in reference.items():
            pars.SourceTerms.counts_evolve = evolve
            pars.SourceTerms.counts_velocity = evolve
            pars.SourceWindows = [top_hat]
            with self.subTest(evolve=evolve):
                cls = camb.get_results(pars).get_source_cls_dict(lmax=300)
                np.testing.assert_allclose(cls["W1xW1"][ells], ref, rtol=6e-3)

    def testWindowMagnificationKRange(self):
        # magnification has the lensing kernel of the window, and needs its higher k range without Limber
        from camb.sources import GaussianSourceWindow

        def source_cls(KmaxBoost):
            pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, As=2e-9, ns=0.965, lmax=400)
            pars.SourceWindows = [
                GaussianSourceWindow(redshift=2.0, source_type="counts", bias=2, sigma=0.3, dlog10Ndm=0.0)
            ]
            pars.SourceTerms.counts_lensing = True
            pars.Accuracy.KmaxBoost = KmaxBoost
            return camb.get_results(pars).get_source_cls_dict(lmax=400)

        cls, ref = source_cls(1), source_cls(3)
        ls = np.arange(10, 401)
        for key in ["W1xW1", "PxW1"]:
            a, b = key.split("x")
            norm = np.sqrt(ref[f"{a}x{a}"][ls] * ref[f"{b}x{b}"][ls])
            self.assertLess(np.max(np.abs(cls[key][ls] - ref[key][ls]) / norm), 2e-3)  # was 1.2e-2

    def testNextOrderLimber(self):
        # number counts use next-order Limber above 7 chi/sigma_chi (here L >= 800); compare with no Limber, for
        # overlapping windows with different biases (so different redshift distortions) and one with kinks, which
        # uses first-order Limber
        from camb.sources import GaussianSourceWindow, SplinedSourceWindow

        pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, As=2e-9, ns=0.965, lmax=1200, DoLensing=False)
        pars.Want_CMB = False
        z = np.linspace(0.46, 0.58, 1201)
        trapezium = np.clip(np.minimum(z - 0.48, 0.56 - z) / 0.015, 0, 1)
        pars.SourceWindows = [
            GaussianSourceWindow(redshift=0.5, source_type="counts", bias=0.8, sigma=0.005),
            GaussianSourceWindow(redshift=0.505, source_type="counts", bias=3, sigma=0.005),
            SplinedSourceWindow(z=z, W=trapezium, source_type="counts", bias=1.5),
            # redshift distortions are significant at low bias, and have no next-order correction
            GaussianSourceWindow(redshift=0.5, source_type="counts", bias=0.3, sigma=0.005),
        ]
        cls = camb.get_results(pars).get_source_cls_dict(lmax=1200)
        pars.SourceTerms.limber_windows = False
        ref = camb.get_results(pars).get_source_cls_dict(lmax=1200)
        ls = np.arange(800, 1201)
        for key in ["W1xW1", "W1xW2", "W2xW2", "W1xW3", "W2xW3", "W2xW4", "W4xW4"]:
            a, b = key.split("x")
            norm = np.sqrt(ref[f"{a}x{a}"][ls] * ref[f"{b}x{b}"][ls])
            self.assertLess(np.max(np.abs(cls[key][ls] - ref[key][ls]) / norm), 2e-3, key)

    def testLimberWindowCrossSpectra(self):
        # Limber is also used for the correlation of the CMB with windows, if not at low L
        pars = camb.set_params(H0=67, ombh2=0.022, omch2=0.12, mnu=0, As=2e-9, ns=0.965, lmax=350)
        pars.SourceWindows = [
            sources.GaussianSourceWindow(redshift=0.6, source_type="counts", bias=1.5, sigma=0.08),
            sources.GaussianSourceWindow(redshift=1, source_type="lensing", sigma=0.07),
        ]
        cls = []
        for pars.SourceTerms.limber_windows in (True, False):
            cls.append(camb.get_results(pars).get_cmb_unlensed_scalar_array_dict(lmax=350))
        for key in itertools.product("TE", ("W1", "W2")):
            norm = np.sqrt(cls[1]["x".join([key[0]] * 2)] * cls[1]["x".join([key[1]] * 2)])[2:]
            delta = (cls[0]["x".join(key)] - cls[1]["x".join(key)])[2:] / norm
            self.assertLess(np.max(np.abs(delta)), 1e-3, key)

        # but not for lensing windows at recombination
        pars.SourceTerms.limber_windows = True
        pars.SourceWindows = [sources.GaussianSourceWindow(redshift=1089, source_type="lensing", sigma=30)]
        cl = camb.get_results(pars).get_cmb_unlensed_scalar_array_dict(lmax=350)
        ls = np.arange(2, 351)
        for x in "TE":
            scale = np.sqrt(cl["W1xW1"][ls] / cl["PxP"][ls])
            norm = np.sqrt(cl[f"{x}x{x}"][ls] * cl["W1xW1"][ls])
            delta = np.abs(np.abs(cl[f"{x}xW1"][ls]) - np.abs(cl[f"{x}xP"][ls]) * scale) / norm
            self.assertLess(np.max(delta), 1e-3)

        # Cross-spectra use the higher of the two Limber switches, so need higher k for the other window
        pars = camb.set_params(H0=67, ombh2=0.022, omch2=0.12, mnu=0, As=2e-9, ns=0.965, lmax=500)
        pars.Want_CMB = False
        pars.SourceWindows = [
            sources.GaussianSourceWindow(redshift=0.17, source_type="counts", bias=1, sigma=0.012),
            sources.GaussianSourceWindow(redshift=4.3, source_type="counts", bias=2, sigma=0.23, dlog10Ndm=0.3),
        ]
        pars.SourceTerms.counts_lensing = True
        cls = []
        for pars.SourceTerms.limber_windows in (True, False):
            cls.append(camb.get_results(pars).get_source_cls_dict(lmax=500))
        delta = (cls[0]["W1xW2"] - cls[1]["W1xW2"])[2:] / np.sqrt(cls[1]["W1xW1"] * cls[1]["W2xW2"])[2:]
        self.assertLess(np.max(np.abs(delta)), 2e-3)

    def testEvolutionOptions(self):
        # Evolving the spin temperature is stiff, but should not take many times longer
        pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.12)
        pars.set_matter_power(redshifts=[50], kmax=1)
        pars.WantCls = False
        power = []
        for pars.Evolve_delta_Ts in (False, True):
            power.append(camb.get_results(pars).get_matter_transfer_data().transfer_data[model.Transfer_b - 1])
        np.testing.assert_allclose(power[0], power[1], rtol=1e-3)
        # E polarization quadrupole near the end of tight coupling
        E_2 = []
        for boost in (1, 5):
            pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.12)
            pars.Accuracy.AccuracyBoost = boost
            E_2.append(camb.get_background(pars).get_time_evolution(0.5, np.linspace(60, 160, 40), ["E_2"])[:, 0])
        np.testing.assert_allclose(E_2[0], E_2[1], atol=0.02 * np.max(np.abs(E_2[1])))
        # Below the lowest wavenumber
        data = camb.get_background(camb.set_params(H0=67.5, ombh2=0.022, omk=-0.05))
        with self.assertRaisesRegex(CAMBError, "below the lowest mode"):
            data.get_time_evolution(1e-4, [100, 1000])

    def testChangedTransferParams(self):
        # Changing the multipoles after calculating transfer functions is an error, not a crash
        pars = camb.set_params(H0=67.5, ombh2=0.022, lmax=300, r=0.1, lens_potential_accuracy=0)
        for name in ("max_l", "max_l_tensor"):
            for only_time_sources in (True, False):
                results = camb.CAMBdata()
                results.calc_transfers(pars, only_time_sources=only_time_sources)
                setattr(results.Params, name, getattr(pars, name) + 50)
                with self.assertRaisesRegex(CAMBError, "max_l has changed"):
                    results.power_spectra_from_transfer()
        for name, value in (("min_l", 1), ("DoLensing", True)):
            results = camb.get_transfer_functions(camb.set_params(H0=67.5, ombh2=0.022, lmax=300, DoLensing=False))
            setattr(results.Params, name, value)
            with self.assertRaisesRegex(CAMBError, "has changed|without the lensing potential"):
                results.power_spectra_from_transfer()
        results = camb.get_transfer_functions(
            camb.set_params(H0=67.5, ombh2=0.022, mnu=0, lmax=200, WantScalars=False, WantVectors=True)
        )
        results.Params.max_l = 300
        with self.assertRaisesRegex(CAMBError, "max_l has changed"):
            results.power_spectra_from_transfer()
        # Tensor wavenumber range ending where steps are logarithmic
        pars.max_l_tensor = 20
        pars.max_eta_k_tensor = 40
        self.assertTrue(np.all(camb.get_results(pars).get_tensor_cls(20)[2:, 0] > 0))

    def testEarlyReionization(self):
        # Reionization during recombination gives an error rather than ending the process
        pars = camb.set_params(H0=67.5, ombh2=0.022, lmax=100, reionization_model="ExpReionization", zrei=100)
        with self.assertRaisesRegex(CAMBError, "Reionization starts before recombination"):
            camb.get_results(pars)

    def testNoDerivedParameters(self):
        # Calculations that need derived background quantities when WantDerivedParameters is False
        pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.12, dark_energy_model="ppf", w=-0.8, wa=0.3, WantCls=False)
        pars.set_matter_power(redshifts=[1, 0], kmax=2)
        pars.NonLinear = model.NonLinear_pk
        pars.NonLinearModel.set_params(halofit_version="casarini")
        outputs = []
        for want_derived in (True, False):
            pars.WantDerivedParameters = want_derived
            results = camb.get_results(pars)
            outputs.append((results.get_BAO([0.3, 0.5]), results.get_matter_power_spectrum(maxkh=1)[2]))
        np.testing.assert_allclose(outputs[1][0], outputs[0][0])
        np.testing.assert_allclose(outputs[1][1], outputs[0][1], rtol=1e-5)
        pars.z_outputs = [0.3]
        with self.assertRaisesRegex(CAMBError, "Outputs have not been calculated"):
            camb.get_background(pars).get_background_outputs()

    def testExtendBesselTable(self):
        # The table is reused for small changes of BesselBoost, also if it then needs a larger range
        spectra = []
        for boost, max_eta_k in ((1.1, 1500), (1.109, 4000)):
            pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.12, lmax=500, DoLensing=False)
            pars.max_eta_k = max_eta_k
            pars.Accuracy.BesselBoost = boost
            spectra.append(camb.get_results(pars).get_unlensed_scalar_cls(500)[2:, :2])
        np.testing.assert_allclose(spectra[1], spectra[0], rtol=3e-3)

    def testInitialVectorIsocurvature(self):
        spectra = []
        for initial_condition in ("initial_vector", "initial_iso_baryon"):
            pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.12, lmax=1000, DoLensing=False)
            pars.scalar_initial_condition = initial_condition
            pars.InitialConditionVector = [0, 0, 1, 0, 0]
            spectra.append(camb.get_results(pars).get_unlensed_scalar_cls(1000)[2:, :2])
        np.testing.assert_allclose(spectra[0], spectra[1], rtol=1e-6)

    def testPhantomFluidTable(self):
        a = np.logspace(-3, 0, 50)
        pars = camb.set_params(H0=67.5, ombh2=0.022, lmax=200, w=-1.1, dark_energy_model="fluid")
        ref = camb.get_results(pars).get_total_cls(200)[2:, 0]
        pars.set_dark_energy_w_a(a, np.full(len(a), -1.1), dark_energy_model="fluid")
        np.testing.assert_allclose(camb.get_results(pars).get_total_cls(200)[2:, 0], ref, rtol=1e-5)
        with self.assertRaises(CAMBError):
            pars.set_dark_energy_w_a(a, -1.1 + 0.2 * a, dark_energy_model="fluid")

    def testReionizationTransfers(self):
        # The relative velocity transfer function depends on reionization, also if CMB spectra are not calculated
        var = {"var1": "v_baryon_cdm", "var2": "v_baryon_cdm", "nonlinear": False}
        pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.12, tau=0.055, lmax=300)
        PK = camb.get_matter_power_interpolator(pars, zs=[0, 3], kmax=1, **var)
        pars.set_matter_power(redshifts=[0, 3], kmax=1)
        ref = camb.get_results(pars).get_matter_power_interpolator(**var)
        k = np.array([1e-3, 0.01, 0.1, 0.5])
        for z in (0, 3):
            np.testing.assert_allclose(PK.P(z, k), ref.P(z, k), rtol=5e-3)

    def testTensorIntegrationAccuracy(self):
        for delta_redshift, lmax in ((0.5, 600), (0.05, 100)):
            spectra = []
            for boost in (1, 6):
                pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.12, r=0.1, WantScalars=False, WantTensors=True)
                pars.Reion.delta_redshift = delta_redshift
                pars.max_l_tensor = lmax
                pars.max_eta_k_tensor = 2 * lmax
                pars.Accuracy.IntTolBoost = boost
                spectra.append(camb.get_results(pars).get_tensor_cls(lmax, raw_cl=True)[2:, :3])
            np.testing.assert_allclose(spectra[0], spectra[1], rtol=5e-5)

    def testVectorIntegrationAccuracy(self):
        def spectra(ombh2):
            pars = camb.set_params(
                H0=67.5, ombh2=ombh2, omch2=0.12, mnu=0, lmax=200, WantScalars=False, WantVectors=True
            )
            pars.Accuracy.SourcekAccuracyBoost = 2
            transfer = camb.get_results(pars).get_cmb_transfer_data("vector")
            self.assertEqual(transfer.L[14], 17)
            return np.sum(transfer.delta_p_l_k**2 * np.gradient(np.log(transfer.q)), axis=2)

        # E at L = 2, and E and B at L = 17, from ending tight coupling much earlier. With a large baryon density
        # recombination starts soon after the tight coupling approximation becomes inaccurate
        for vector_cls, converged in (
            (spectra(0.022), [8.67587e-05, 2.13364e-09, 6.42818e-09]),
            (spectra(0.08), [1.47636e-04, 4.83964e-10, 1.34637e-09]),
        ):
            np.testing.assert_allclose(vector_cls[[1, 1, 2], [0, 14, 14]], converged, rtol=1e-4)

    def testSourceSampling(self):
        # The default sampling in k is accurate, both for integrating the sources and for the non-linear correction
        cls = []
        for source_boost, kmax in ((1, 0), (3, 0), (1, 200)):
            pars = def_set_params(H0=67.5, ombh2=0.022, omch2=0.122, tau=0.055, As=2e-9, ns=0.965, lmax=2000)
            pars.Accuracy.SourcekAccuracyBoost = source_boost
            pars.Transfer.kmax = max(pars.Transfer.kmax, kmax)
            results = camb.get_results(pars)
            cls.append((results.get_lensed_scalar_cls(2000)[100:, :2], results.get_lens_potential_cls(2000)[100:, 0]))
        np.testing.assert_allclose(cls[0][0], cls[1][0], rtol=1.8e-4)
        np.testing.assert_allclose(cls[0][1], cls[2][1], rtol=1.5e-4)

    def testSmallScaleExtrapolation(self):
        # Halo integrals at high redshift use the linear power on smaller scales than calculated for small kmax
        kh = np.logspace(-1, 0.4, 20)
        for params in ({}, {"nrun": -0.02, "mnu": 0.3}):
            pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.12, As=2e-9, ns=0.965, **params)
            P = [camb.get_matter_power_interpolator(pars, zs=[0, 3], kmax=kmax).P([0, 3], kh) for kmax in (2, 100)]
            np.testing.assert_allclose(P[0], P[1], rtol=6e-3)

        # Primordial power that vanishes on scales smaller than calculated
        pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.12, lmax=500)
        pars.set_initial_power_function(lambda k: 2e-9 * np.exp(-((k / 10) ** 4)), effective_ns_for_nonlinear=0.965)
        self.assertTrue(np.all(np.isfinite(camb.get_results(pars).get_lens_potential_cls(500))))

        # A cutoff cannot be extrapolated, here from most of the matter being in a thermal relic with a mass of 3 keV
        omnuh2, mass = 0.11, 3000
        meff = omnuh2 * camb.constants.neutrino_mass_fac
        pars = camb.set_params(lmax=2000, halofit_version="takahashi")
        pars.set_cosmology(
            H0=67.5, ombh2=0.022, omch2=0.01, mnu=0, meffsterile=meff, nnu=3.044 + (meff / mass) ** (4 / 3)
        )
        lensing = []
        for kmax in (0, 100):
            pars.Transfer.kmax = max(pars.Transfer.kmax, kmax)
            lensing.append(camb.get_results(pars).get_lens_potential_cls(2000)[2:, 0])
        np.testing.assert_allclose(lensing[0], lensing[1], rtol=1e-4)

    def testLowLIntegrationTolerance(self):
        # evolution steps through recombination are short enough for the large-scale temperature
        cls = []
        for tol_boost in (1, 3):
            pars = camb.set_params(H0=62, ombh2=0.019, omch2=0.1335, mnu=0, tau=0.06, lmax=2500)
            pars.Accuracy.IntTolBoost = tol_boost
            cls.append(camb.get_results(pars).get_unlensed_scalar_cls()[2:100, 0])
        np.testing.assert_allclose(cls[0], cls[1], rtol=3e-5)

    def testNarrowReionization(self):
        # Long time steps before reionization must not step over the transition
        cls = []
        for boost in (1, 5):
            pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, mnu=0.06, tau=0.08, lmax=300)
            pars.Reion.delta_redshift = 0.02
            pars.Accuracy.IntTolBoost = boost
            cls.append(camb.get_results(pars).get_unlensed_scalar_cls(raw_cl=True)[2:31, :2])
        np.testing.assert_allclose(cls[0], cls[1], rtol=3e-5)

    def testIntegrationAccuracy(self):
        # Errors from the time integration of the perturbations at default accuracy
        for extra in (
            {},
            {"omk": -0.03},
            {"w": -0.9, "wa": 0.2, "dark_energy_model": "ppf"},
            {"dark_energy_model": "AxionEffectiveFluid", "w_n": 0.5, "fde_zc": 0.1, "zc": 3000, "theta_i": 2.8},
            {"dark_energy_model": "AxionEffectiveFluid", "w_n": 1.0, "fde_zc": 0.03, "zc": 5},
            {"initial_condition": "initial_iso_neutrino_vel"},
        ):
            condition = extra.get("initial_condition")
            cls = []
            for boost in (1, 5):
                pars = camb.set_params(
                    H0=67.5,
                    ombh2=0.0223,
                    omch2=0.12,
                    mnu=0,
                    lmax=1500,
                    DoLensing=False,
                    **{key: value for key, value in extra.items() if key != "initial_condition"},
                )
                if condition:
                    pars.scalar_initial_condition = condition
                pars.Accuracy.IntTolBoost = boost
                cls.append(camb.get_results(pars).get_unlensed_scalar_cls(raw_cl=True)[2:1500, :2])
            # typically 5e-5, but varies with the exact steps taken
            np.testing.assert_allclose(cls[0], cls[1], rtol=2e-4, err_msg=str(extra))
        # On large scales the baryon-CDM velocity is much smaller than the velocities
        trans = []
        for boost in (1, 5):
            pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, mnu=0.06)
            pars.set_matter_power(redshifts=[0, 10], kmax=2)
            pars.WantCls = False
            pars.Accuracy.IntTolBoost = boost
            trans.append(camb.get_results(pars).get_matter_transfer_data().transfer_data[12])
        np.testing.assert_allclose(trans[0], trans[1], rtol=1e-3)

    def testTabulatedDarkEnergy(self):
        def results(boost=1, cls=False, table=None, redshifts=(0, 0.5, 2), kmax=1, **kwargs):
            kwargs = {"H0": 67.5, "ombh2": 0.0223, "omch2": 0.12, "mnu": 0, "lmax": 1500} | kwargs
            pars = camb.set_params(**kwargs)
            if table is not None:
                pars.DarkEnergy = dark_energy.DarkEnergyPPF()
                pars.DarkEnergy.set_w_a_table(a, table)
            if not cls:
                pars.WantCls = False
                pars.set_matter_power(redshifts=redshifts, kmax=kmax)
            pars.Accuracy.IntTolBoost = boost
            data = camb.get_results(pars)
            if cls:
                return data.get_total_cls(raw_cl=True)[2:1500, :2]
            return data.get_matter_transfer_data().transfer_data[[model.Transfer_tot - 1, model.Transfer_Weyl - 1]]

        # A smooth table is evolved like the same w, wa model
        a = np.geomspace(0.01, 1, 200)
        params = {"w": -0.9, "wa": 0.2, "dark_energy_model": "ppf"}
        for cls in (False, True):
            table = results(cls=cls, table=params["w"] + params["wa"] * (1 - a))
            np.testing.assert_allclose(table, results(cls=cls, **params), rtol=1e-4)
        # Time steps must resolve any narrow features, though they are long otherwise
        a = np.geomspace(0.02, 1, 2000)
        for w in (
            -1 + 0.3 * np.exp(-((np.log(a / 0.8) / 0.01) ** 2) / 2),
            -1 + 0.2 * np.sin(10 * np.log(a)),
            -1 + 0.2 * np.sin(200 * np.log(a)),
        ):
            np.testing.assert_allclose(results(table=w), results(boost=4, table=w), rtol=5e-6)
        # also with negative dark energy density
        params = {"H0": 30, "omch2": 0.25, "table": w}
        np.testing.assert_allclose(results(**params), results(boost=4, **params), rtol=5e-6)

        # Relaxation of the PPF perturbations should be stable at high redshift, where they are tiny
        for w0, wa in ((-0.9, 0), (-0.7, 0.6)):
            params = {"w": w0, "wa": wa, "dark_energy_model": "ppf", "redshifts": [0, 5, 20, 50, 100], "kmax": 2}
            ref = results(boost=4, **params)
            np.testing.assert_allclose(results(**params), ref, rtol=5e-6)

    def testVeryEarlyTransfers(self):
        # Outputs before the time the evolution would otherwise start: super-horizon perturbations are independent of k
        # (transfer functions are divided by k^2) and grow as tau^2
        pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, mnu=0.06)
        pars.set_matter_power(redshifts=[3e7, 1e7, 0], kmax=1)
        pars.WantCls = False
        results = camb.get_results(pars)
        data = results.get_matter_transfer_data()
        delta = data.transfer_data[model.Transfer_cdm - 1]
        redshifts = np.array(results.transfer_redshifts)
        early = [delta[:, np.argmin(np.abs(redshifts - z))] / results.conformal_time(z) ** 2 for z in (3e7, 1e7)]
        np.testing.assert_allclose(early, early[0][0], rtol=1e-3)

    def testLateTimePhotons(self):
        # Photon multipoles are small at late times, when time steps are long
        evolution = []
        for boost in (1, 6):
            pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, mnu=0.06, tau=0.055)
            pars.Accuracy.IntTolBoost = boost
            evolution.append(
                camb.get_background(pars).get_redshift_evolution(
                    [0.01, 0.028], np.geomspace(0.05, 30, 100), ["pi_photon", "delta_photon", "E_2"]
                )
            )
        error = np.max(np.abs(evolution[0] - evolution[1]), axis=1) / np.max(np.abs(evolution[1]), axis=1)
        self.assertLess(np.max(error), 3e-3)

    def testLowLPolarizationHierarchy(self):
        # Low l against longer hierarchies: large optical depth, closed models where the longest modes have only a few
        # multipoles, and massless neutrinos (TT)
        for kwargs in [{"tau": 0.12}, {"tau": 0.06, "omk": -0.2, "H0": 50}, {"tau": 0.055, "mnu": 0}]:
            cls = []
            for boost in (1, 2.5):
                pars = camb.set_params(
                    **{"H0": 67.5, "ombh2": 0.0223, "omch2": 0.12, "mnu": 0.06, "lmax": 300} | kwargs
                )
                pars.Accuracy.lAccuracyBoost = boost
                pars.Accuracy.IntTolBoost = 3
                cls.append(camb.get_results(pars).get_unlensed_scalar_cls(raw_cl=True)[2:200, :2])
            np.testing.assert_allclose(cls[0], cls[1], rtol=5e-4, err_msg=str(kwargs))

    def testFlatIntegrationMethods(self):
        from camb import symbolic

        # Runs with custom sources should give the same standard spectra (with different time steps)
        # Compare the small correlation of T and lensing with shorter time steps, as it is more sensitive to them
        results = []
        for custom, time_step_boost in ((False, 1), (True, 1), (True, 2)):
            pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, tau=0.12, lmax=2000)
            pars.Accuracy.TimeStepBoost = time_step_boost
            # The default range of wavenumbers depends on whether there are custom sources
            pars.Accuracy.BessIntBoost = 2
            if custom:
                pars.set_custom_scalar_sources([symbolic.get_scalar_temperature_sources()[1]], source_names=["ISW"])
            data = camb.get_results(pars)
            results.append((data.get_unlensed_scalar_cls(1900), data.get_lens_potential_cls(1900)))
        (cls, lens), (cls2, lens2), (cls_ref, lens_ref) = results
        np.testing.assert_allclose(cls[2:, :2], cls2[2:, :2], rtol=1e-4)
        np.testing.assert_allclose(lens[40:, 0], lens2[40:, 0], rtol=1e-4)
        for ell_range in (slice(40, 300), slice(300, 900), slice(900, 1900)):
            self.assertLess(np.max(np.abs(cls[ell_range, 3] - cls2[ell_range, 3])), 1e-2 * np.std(cls2[ell_range, 3]))
            diff = np.abs(lens[ell_range, 1] - lens_ref[ell_range, 1])
            if ell_range.start < 900:
                self.assertLess(np.max(diff), 1e-2 * np.std(lens_ref[ell_range, 1]))
            else:
                # The correlation is < 0.002, and not converged to 1%
                self.assertLess(np.max(diff / np.sqrt(lens_ref[ell_range, 0] * cls_ref[ell_range, 0])), 1e-4)

        # The range of time integrated is long enough for the lowest multipoles
        for omk in (0, 0.05, -0.05):
            cls = []
            for boost in (1, 2):
                pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, omk=omk, lmax=100, DoLensing=False)
                pars.Accuracy.BessIntBoost = boost
                cls.append(camb.get_results(pars).get_unlensed_scalar_cls(40)[2:, :2])
            np.testing.assert_allclose(cls[0], cls[1], rtol=5e-5, err_msg=f"omk = {omk}")

    def testHighKIntegration(self):
        # Times where the temperature sources cancel are skipped at high k, but not with BessIntBoost=6 for this k range.
        # Without lensing the sources can end before the peak of the Bessel functions.
        for omk, lensing in ((0, False), (0, True), (0.05, True), (-0.05, False)):
            pars = camb.set_params(
                H0=67.5,
                omk=omk,
                ombh2=0.0223,
                omch2=0.12,
                tau=0.055,
                lmax=4000,
                max_eta_k=7500,
                lens_potential_accuracy=0,
                DoLensing=lensing,
            )
            data = camb.get_results(pars)
            cls = data.get_unlensed_scalar_cls(4000)[1200:]
            pars.Accuracy.BessIntBoost = 6
            data_ref = camb.get_results(pars)
            ref = data_ref.get_unlensed_scalar_cls(4000)[1200:]
            np.testing.assert_allclose(cls[:, :2], ref[:, :2], rtol=1e-4)
            self.assertLess(np.max(np.abs(cls[:, 3] - ref[:, 3]) / np.sqrt(ref[:, 0] * ref[:, 1])), 1e-4)
            if lensing:
                # The late ISW correlation comes from times near the peak (time steps are too long to compare at higher L)
                lens, lens_ref = (d.get_lens_potential_cls(4000)[1200:2500] for d in (data, data_ref))
                diff = np.abs(lens[:, 1] - lens_ref[:, 1]) / np.sqrt(lens_ref[:, 0] * ref[:1300, 0])
                self.assertLess(np.max(diff), 3e-4)

    def testLensingIntegrationRange(self):
        # A longer range of Bessel integration, longer time steps, or a higher Limber switch should not include
        # lensing potential k that the time steps do not resolve
        for omk in (0, -0.1):
            cls = []
            for accuracy in ({}, {"BessIntBoost": 2}, {"TimeStepBoost": 0.6}):
                pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, omk=omk, lmax=600, NonLinear="NonLinear_none")
                for name, value in accuracy.items():
                    setattr(pars.Accuracy, name, value)
                cls.append(camb.get_results(pars).get_lens_potential_cls(500)[20:, 0])
            for cl in cls[1:]:
                np.testing.assert_allclose(cl, cls[0], rtol=2e-3, err_msg=f"omk = {omk}")
        # Also at l > 850 with LimberBoost increased on its own
        cls = []
        for limber_boost in (1, 10):
            pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, lmax=1200, NonLinear="NonLinear_none")
            pars.Accuracy.LimberBoost = limber_boost
            cls.append(camb.get_results(pars).get_lens_potential_cls(1200)[20:, 0])
        np.testing.assert_allclose(cls[1], cls[0], rtol=2e-3)
        # Also for lensing windows with long time steps
        cls = []
        for time_step_boost in (1, 0.25):
            pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, lmax=300, NonLinear="NonLinear_none")
            pars.SourceWindows = [sources.GaussianSourceWindow(redshift=0.5, source_type="lensing", sigma=0.05)]
            pars.Accuracy.TimeStepBoost = time_step_boost
            cls.append(camb.get_results(pars).get_source_cls_dict(lmax=300)["W1xW1"][20:])
        np.testing.assert_allclose(cls[1], cls[0], rtol=1e-3)

    def testClosedWavenumberGrid(self):
        # Closed models are a sum over integer nu = q*(curvature radius), but can use steps like flat models at high k
        k = np.geomspace(1e-6, 10, 40000)
        power = 2.1e-9 * (k / 0.05) ** (-0.035) * (1 + 0.05 * np.sin(5000 * k) * np.exp(-((k / 0.06) ** 4)))
        for omk, accurate_pol in ((-0.0075, True), (-0.02, True), (-0.08, False), (-0.15, True)):
            pars = camb.set_params(
                H0=67.5, ombh2=0.0224, omch2=0.12, mnu=0, omk=omk, tau=0.054, lmax=1500, DoLensing=False
            )
            pars.Accuracy.AccuratePolarization = accurate_pol
            if omk == -0.0075:
                # oscillations with a shorter period in k
                pars.InitPower = initialpower.SplinedInitialPower(ks=k, PK=power)
            cls, num_q = [], []
            for pars.Accuracy.IntkAccuracyBoost in (1, 4):
                results = camb.get_results(pars)
                cls.append(results.get_unlensed_scalar_cls(1500, CMB_unit="muK")[2:, :2])
                num_q.append(results.get_cmb_transfer_data().q.size)
            self.assertLess(num_q[0], num_q[1] * 0.7)
            np.testing.assert_allclose(*cls, rtol=2e-4, err_msg=str(omk))

    def testNonFlatLensingLimber(self):
        # The Limber approximation agrees with direct integration, including if last scattering is at chi > pi/2
        # (omk = -0.3)
        for omk, L_min, tol in ((-0.3, 402, 1.5e-3), (-0.1, 100, 1.5e-4), (0.05, 100, 1.5e-4)):
            cls = []
            for limber_boost in (0.05, 10):
                pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, omk=omk, lmax=450, NonLinear="NonLinear_none")
                pars.Accuracy.LimberBoost = limber_boost
                cls.append(camb.get_results(pars).get_lens_potential_cls(450)[L_min:, 0])
            np.testing.assert_allclose(cls[0], cls[1], rtol=tol, err_msg=f"omk = {omk}")

    def testWindowsWithoutCMB(self):
        # Spectra with the CMB are still returned and accurate if only the windows and lensing potential are requested
        cls = []
        for want_cmb in (True, False):
            pars = camb.set_params(
                H0=67.5, ombh2=0.0223, omch2=0.12, lmax=400, DoLensing=want_cmb, NonLinear="NonLinear_none"
            )
            pars.SourceWindows = [
                sources.GaussianSourceWindow(redshift=0.3, source_type="counts", bias=1.5, sigma=0.08)
            ]
            pars.Want_CMB = want_cmb
            results = camb.get_results(pars)
            cls.append(results.get_cmb_unlensed_scalar_array_dict(lmax=400))
            np.testing.assert_allclose(results.get_lens_potential_cls(400)[2:, 0], cls[-1]["PxP"][2:], rtol=1e-3)
        for name in ("TxT", "ExE", "PxP", "W1xW1", "TxP", "TxW1", "PxW1"):
            a, b = name.split("x")
            norm = np.sqrt(cls[0][f"{a}x{a}"] * cls[0][f"{b}x{b}"])[2:]
            np.testing.assert_array_less(np.abs(cls[1][name] - cls[0][name])[2:], 5e-3 * norm, err_msg=name)
        # small, but smooth in L where it changes to Limber
        np.testing.assert_allclose(cls[1]["TxW1"][60:200], cls[0]["TxW1"][60:200], rtol=1e-2)

        # Tensors are still calculated
        pars.InitPower.set_params(r=0.1)
        pars.WantTensors = True
        self.assertGreater(camb.get_results(pars).get_tensor_cls(100)[50, 0], 0)

    def testWindowLensingCorrelation(self):
        # Correlations of the lensing potential with T, E and custom sources do not depend on whether there are source windows
        from camb import symbolic

        pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, lmax=400, NonLinear="NonLinear_none")
        pars.set_custom_scalar_sources([symbolic.get_scalar_temperature_sources()[1]], source_names=["ISW"])
        results = camb.get_results(pars)
        cls = results.get_lens_potential_cls(300)[2:]
        isw_cls = results.get_cmb_unlensed_scalar_array_dict(lmax=300)["ISWxP"][2:]
        pars.SourceWindows = [sources.GaussianSourceWindow(redshift=0.5, source_type="counts", bias=1.5, sigma=0.03)]
        results = camb.get_results(pars)
        window_cls = results.get_lens_potential_cls(300)[2:]
        np.testing.assert_allclose(window_cls[:, :2], cls[:, :2], rtol=1e-2)
        np.testing.assert_allclose(window_cls[50:, 2], cls[50:, 2], atol=5e-3 * np.max(np.abs(cls[50:, 2])), rtol=0)
        array_cls = results.get_cmb_unlensed_scalar_array_dict(lmax=300)
        np.testing.assert_allclose(array_cls["TxP"][2:], window_cls[:, 1], rtol=2e-3)
        np.testing.assert_allclose(array_cls["ISWxP"][2:], isw_cls, rtol=1e-2)
        # Limber is never used below limber_phi_lmin, also if that is larger than the L where it is used for the CMB
        pars.Accuracy.LimberBoost = 0.1
        pars.SourceTerms.limber_phi_lmin = 250
        limber_cls = camb.get_results(pars).get_lens_potential_cls(300)[2:]
        np.testing.assert_allclose(limber_cls[:180, 1], cls[:180, 1], rtol=1e-2)
        pars.Accuracy.LimberBoost = 1
        pars.SourceTerms.limber_phi_lmin = 100
        # The correlation with a narrow window does use Limber; reference values are using TimeStepBoost=10
        pars.SourceWindows = [sources.GaussianSourceWindow(redshift=1, source_type="counts", bias=1.5, sigma=0.001)]
        array_cls = camb.get_results(pars).get_cmb_unlensed_scalar_array_dict(lmax=300)
        np.testing.assert_allclose(array_cls["PxW1"][[120, 200, 300]], [8.2995e-6, 8.1630e-6, 6.9872e-6], rtol=1e-2)

    def testCustomSourceWithWindow(self):
        # Custom sources are integrated over all times, also if only wanting the redshift windows
        from camb import symbolic
        from camb.sources import GaussianSourceWindow

        temperature_sources = symbolic.get_scalar_temperature_sources()
        pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, tau=0.06, lmax=300, DoLensing=False)
        pars.set_custom_scalar_sources([temperature_sources[1]], source_names=["ISW"])
        pars.SourceWindows = [GaussianSourceWindow(redshift=0.3, source_type="counts", bias=1.5, sigma=0.03)]
        cls = []
        for want_cmb in (True, False):
            pars.Want_CMB = want_cmb
            pars.Want_CMB_lensing = want_cmb
            cls.append(camb.get_results(pars).get_cmb_unlensed_scalar_array_dict(lmax=200)["ISWxISW"])
        np.testing.assert_allclose(cls[0][2:], cls[1][2:], rtol=2e-3)

        # The total temperature source as a custom source is integrated separately, but should agree with TT (at the
        # sampled multipoles, as the interpolation is different)
        pars.Want_CMB = True
        pars.set_custom_scalar_sources([sum(temperature_sources)], source_names=["Temp"])
        data = camb.get_results(pars)
        transfer = data.get_cmb_transfer_data()
        ls = transfer.L[transfer.cmb_ix]
        ls = ls[ls <= 200]
        cls = data.get_cmb_unlensed_scalar_array_dict(lmax=200)
        np.testing.assert_allclose(cls["TempxTemp"][ls], cls["TxT"][ls], rtol=1e-8)

        # Cross-correlation with windows includes their magnification and lensing convergence factors
        pars.SourceWindows = [
            GaussianSourceWindow(redshift=0.5, source_type="counts", bias=1.5, sigma=0.1),
            GaussianSourceWindow(redshift=0.8, source_type="lensing", sigma=0.05),
        ]
        pars.SourceTerms.counts_lensing = True
        data = camb.get_results(pars)
        transfer = data.get_cmb_transfer_data()
        ls = transfer.L[transfer.cmb_ix]
        ls = ls[ls <= 200]
        cls = data.get_cmb_unlensed_scalar_array_dict(lmax=200)
        for window in ("W1", "W2"):
            np.testing.assert_allclose(cls[f"Tempx{window}"][ls], cls[f"Tx{window}"][ls], rtol=1e-6)

    def testExpReionization(self):
        # The start and end of reionization are smooth enough for the default time steps
        for power, tau, width, rtol in [(1, 0.06, 0.1, 1.5e-3), (0.7, 0.07, 0.1, 3e-3), (2, 0.045, 1, 1.5e-3)]:
            cls = []
            for boost in (1, 5):
                pars = camb.set_params(
                    H0=67.5, ombh2=0.0223, omch2=0.12, tau=tau, lmax=400, reionization_model="ExpReionization"
                )
                pars.Reion.set_extra_params(reion_exp_power=power, reion_exp_smooth_width=width)
                pars.Accuracy.TimeStepBoost = boost
                cls.append(camb.get_results(pars).get_unlensed_scalar_cls(lmax=400)[2:, :2])
            np.testing.assert_allclose(cls[0], cls[1], rtol=rtol)

        def get_zre(**kwargs):
            pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, reionization_model="ExpReionization", **kwargs)
            return camb.get_background(pars).Params.Reion.redshift

        self.assertAlmostEqual(get_zre(tau=0.06, reion_redshift_complete=0), 4.818, 2)
        for invalid in [
            {"tau": 0.06, "max_zrei": 6.1},
            {"zrei": 5.5, "reion_exp_power": 0.5},
            {"zrei": 6.1},
            {"tau": 0.06, "reion_exp_power": 0},
        ]:
            with self.assertRaises(CAMBError, msg=str(invalid)):
                get_zre(**invalid)

    def testChangedNonLinearModel(self):
        # Changing the model after a calculation should not give the cached result of the previous one
        def get_pars(version):
            pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, WantCls=False, halofit_version=version)
            pars.set_matter_power(redshifts=[0.5, 0], kmax=2, silent=True)
            pars.NonLinear = model.NonLinear_both
            pars.max_eta_k = 50000
            return pars

        def get_powers(data):
            return (
                data.get_nonlinear_matter_power_spectrum()[2],
                data.get_matter_power_spectrum(maxkh=1, npoints=20, have_power_spectra=True)[2],
            )

        results = camb.get_results(get_pars("mead2020"))
        # without C_l there are no lensing sources, so only the requested redshifts and kmax are calculated
        self.assertEqual(len(results.transfer_redshifts), 2)
        self.assertEqual(results.Params.Transfer.kmax, 2)
        original = get_powers(results)
        results.Params.NonLinearModel.set_params(halofit_version="takahashi")
        for power, expected in zip(get_powers(results), get_powers(camb.get_results(get_pars("takahashi")))):
            np.testing.assert_allclose(power, expected, rtol=1e-6)
        results.Params.NonLinearModel = camb.nonlinear.Halofit(halofit_version="mead2020")
        for power, expected in zip(get_powers(results), original):
            np.testing.assert_allclose(power, expected, rtol=1e-6)
        linear = results.get_linear_matter_power_spectrum()[2]
        results.Params.NonLinearModel = camb.nonlinear.ExternalNonLinearRatio()
        for ratio in (1.2, 2):
            results.Params.NonLinearModel.set_ratio([1e-5, 1, 10], [0, 1], np.full((2, 3), ratio))
            np.testing.assert_allclose(get_powers(results)[0], linear * ratio**2, rtol=1e-6)
        # models that change their settings when initialized, which is not done for linear results
        pars = get_pars("mead2020")
        pars.NonLinearModel = camb.nonlinear.SPkNonLinear()
        pars.NonLinearModel.BaseModel.Min_kh_nonlinear = 0.1
        pars.NonLinear = model.NonLinear_none
        results = camb.get_results(pars)
        results.get_nonlinear_matter_power_spectrum()
        self.assertAlmostEqual(results.Params.NonLinearModel.Min_kh_nonlinear, 0.1)
        with mock.patch("camb.results.CAMBdata_ResetNonLinear") as reset:
            results.get_nonlinear_matter_power_spectrum()
            reset.assert_not_called()
        results = camb.get_results(get_pars("mead2020"))
        results.Params.NonLinear = model.NonLinear_none
        results.Params.NonLinearModel = None
        power = results.get_matter_power_spectrum(maxkh=1, npoints=20, have_power_spectra=True)[2]
        self.assertTrue(np.all(power > 0))

    def testPerturbationTheory(self):
        nonlinear = camb.nonlinear
        redshifts = [0, 1, 2]

        def get_ratio(non_linear_model, kh, kmax=10, redshifts=redshifts, **kwargs):
            # non-linear/linear power at redshifts
            args = {"H0": 67, "ombh2": 0.0219961, "omch2": 0.121203, "mnu": 0, "ns": 0.96, "As": 2.1109e-9} | kwargs
            pars = camb.set_params(**args)
            pars.set_matter_power(redshifts=redshifts, kmax=kmax, silent=True)
            pars.NonLinearModel = non_linear_model
            pars.NonLinear = model.NonLinear_pk
            data = camb.get_results(pars)
            self.sigma8 = data.get_sigma8_0()
            power = [
                data.get_matter_power_interpolator(nonlinear=nonlinear, extrap_kmax=500, silent=True)
                for nonlinear in (False, True)
            ]
            self.linear_power = power[0]
            self.data = data
            return power[1].P(redshifts, kh) / power[0].P(redshifts, kh)

        # Standard one-loop power spectra against direct integration, using r = q/k and x for the angle.
        # Spectra are for the density and velocity, with P_13 kernel polynomials and small and large r limits
        spectra = {
            ("delta_tot", "delta_tot"): ((12, -158, 100, -42), (7, 2), 252, 232 / 315, -122 / 315),
            ("v_newtonian_cdm", "v_newtonian_baryon"): ((12, -82, 4, -6), (1, 2), 84, -8 / 105, -6 / 5),
            ("delta_cdm", "v_newtonian_cdm"): ((24, -202, 56, -30), (5, 4), 252, 104 / 315, -50 / 63),
        }

        def one_loop(k, z, variables):
            def power(q):
                return self.linear_power.P(z, q, grid=False)

            def panels(edges):
                x, w = np.polynomial.legendre.leggauss(12)
                mid, half = (edges[1:] + edges[:-1]) / 2, np.diff(edges) / 2
                return (mid[:, None] + half[:, None] * x).ravel(), (half[:, None] * w).ravel()

            # q < |k-q|, and double for P_22
            edges = [np.linspace(np.log(q1 / k), np.log(q2 / k), 40) for q1, q2 in [(2e-4, k / 2), (k, 500)]]
            log_r, w_r = panels(np.concatenate(edges))
            r = np.exp(log_r)
            x, w_x = panels(np.linspace(-1, 1, 12))
            half_range = (np.minimum(1, 1 / (2 * r)) + 1)[:, None] / 2
            x = half_range * (x + 1) - 1  # from -1 to min(1, 1/(2r))
            r_x = r[:, None]
            y2 = 1 + r_x**2 - 2 * r_x * x
            kernel = half_range * w_x / y2**2 / 49
            for variable in variables:
                if variable.startswith("v_"):
                    kernel *= -r_x + x * (7 - 6 * r_x * x)
                else:
                    kernel *= 3 * r_x + x * (7 - 10 * r_x * x)
            loop_22 = np.sum(kernel * power(k * np.sqrt(y2)), axis=1)
            p, p_log, norm, small_r, large_r = spectra[variables]
            log_term = 3 / r**3 * (r**2 - 1) ** 3 * (p_log[0] * r**2 + p_log[1]) * np.log((1 + r) / np.abs(1 - r))
            kernel_13 = (p[0] / r**2 + p[1] + p[2] * r**2 + p[3] * r**4 + log_term) / norm
            kernel_13[r < 0.01] = -2 / 3 + small_r * r[r < 0.01] ** 2
            kernel_13[r > 100] = large_r
            integrand = r * power(k * r) * (loop_22 + kernel_13 * power(k))
            return k**3 / (4 * np.pi**2) * np.dot(w_r, integrand)

        ks = np.array([0.03, 0.1, 0.25])
        get_ratio(nonlinear.SecondOrderPK(), ks, kmax=20)
        for var1, var2 in spectra:
            linear, full = (
                self.data.get_matter_power_interpolator(nonlinear=nonlinear, var1=var1, var2=var2).P(redshifts, ks)
                for nonlinear in (False, True)
            )
            for z_ix, z in enumerate(redshifts):
                for k_ix, k in enumerate(ks):
                    expected = 1 + one_loop(k, z, (var1, var2)) / self.linear_power.P(z, k)
                    self.assertAlmostEqual(full[z_ix, k_ix] / linear[z_ix, k_ix], expected, delta=2e-5)
            # also when interpolated in fortran
            kh, _, interpolated = self.data.get_matter_power_spectrum(0.05, 0.2, 5, var1, var2, have_power_spectra=True)
            PK = self.data.get_matter_power_interpolator(var1=var1, var2=var2)
            np.testing.assert_allclose(interpolated, PK.P(redshifts, kh), rtol=1e-3)
        # Correction should still use the density if a velocity is the default variable, also in files
        velocity_power = self.data.get_nonlinear_matter_power_spectrum("v_newtonian_cdm", "v_newtonian_cdm")[2]
        old_var = camb.config.transfer_power_var
        try:
            camb.config.transfer_power_var = model.Transfer_Newt_vel_cdm
            data = camb.get_results(self.data.Params)
            np.testing.assert_allclose(data.get_nonlinear_matter_power_spectrum()[2], velocity_power, rtol=1e-5)
            # Spectra should not be for the previous variable if changed after a calculation
            data.get_nonlinear_matter_power_spectrum()
            camb.config.transfer_power_var = model.Transfer_b
            for get_spectrum in (data.get_linear_matter_power_spectrum, data.get_nonlinear_matter_power_spectrum):
                np.testing.assert_allclose(
                    get_spectrum()[2], get_spectrum("delta_baryon", "delta_baryon")[2], rtol=1e-6
                )
            self.assertGreater(np.max(np.abs(get_spectrum()[2] / get_spectrum("delta_tot", "delta_tot")[2] - 1)), 1e-3)
        finally:
            camb.config.transfer_power_var = old_var

        # Infrared resummed one-loop result without counterterm, against reference values
        ks = np.array([0.05, 0.1, 0.15, 0.2, 0.25])
        resummed = get_ratio(nonlinear.PTHalofit(BaseModel=None, PT_cs2_amp=0), ks)
        np.testing.assert_allclose(resummed[0], [0.9856, 1.0340, 1.1319, 1.2968, 1.5684], rtol=1e-3)
        np.testing.assert_allclose(resummed[2], [0.9975, 1.0061, 1.0228, 1.0494, 1.0984], rtol=1e-3)
        # Counterterm, set by the linear density smoothed with a Gaussian of width 5 Mpc/h
        counterterm = get_ratio(nonlinear.PTHalofit(BaseModel=None), ks) / resummed
        q = np.geomspace(1e-4, 5, 2000)
        for z, ratio_z in zip(redshifts, counterterm):
            integrand = q**3 * self.linear_power.P(z, q) * np.exp(-((5 * q) ** 2)) / (2 * np.pi**2)
            variance = np.sum(integrand) * np.log(q[1] / q[0])
            cs2 = 4 * variance**1.3 * np.exp(-((ks / 0.55) ** 4))
            np.testing.assert_allclose(ratio_z, np.exp(-2 * cs2 * ks**2), rtol=1e-4)

        # Combined with HMcode, against reference values
        ratio = get_ratio(nonlinear.PTHalofit(), ks)
        self.assertAlmostEqual(self.sigma8, 0.83, 3)
        reference = [
            [0.9784, 1.0046, 1.0614, 1.1605, 1.3352],
            [0.9928, 1.0048, 1.0301, 1.0726, 1.1541],
            [0.9968, 1.0031, 1.0160, 1.0372, 1.0791],
        ]
        np.testing.assert_allclose(ratio, reference, rtol=1e-3)

        def get_velocity_ratios(non_linear_model=None, redshifts=redshifts, kh=ks):
            # for the velocity and density-velocity power, by default for the last calculation
            if non_linear_model is not None:
                get_ratio(non_linear_model, kh, redshifts=redshifts)
            ratios = []
            for var in ("v_newtonian_cdm", "delta_tot"):
                power = [
                    self.data.get_matter_power_interpolator(nonlinear, var, "v_newtonian_cdm").P(redshifts, kh)
                    for nonlinear in (False, True)
                ]
                ratios.append(power[1] / power[0])
            return ratios

        # Velocities, combined with fits to simulations on smaller scales, against reference values
        velocity_ratios = get_velocity_ratios()
        reference = [
            [
                [0.9158, 0.8382, 0.7740, 0.7266, 0.7170],
                [0.9677, 0.9262, 0.8930, 0.8704, 0.8716],
                [0.9846, 0.9651, 0.9473, 0.9343, 0.9358],
            ],
            [
                [0.9440, 0.9044, 0.8797, 0.8781, 0.9201],
                [0.9792, 0.9606, 0.9502, 0.9500, 0.9768],
                [0.9902, 0.9821, 0.9773, 0.9782, 0.9953],
            ],
        ]
        np.testing.assert_allclose(velocity_ratios, reference, rtol=1e-3)
        # Other models use the density correction for velocities
        ratio_halofit = get_ratio(nonlinear.Halofit(), ks)
        np.testing.assert_allclose(get_velocity_ratios(), [ratio_halofit] * 2, rtol=1e-4)

        # High redshift, important for CMB lensing
        ratio_highz = get_ratio(nonlinear.PTHalofit(), [0.1, 0.2, 0.3, 0.5, 0.7], redshifts=[0, 4])[1]
        np.testing.assert_allclose(ratio_highz, [1.0014, 1.0148, 1.0494, 1.1284, 1.2304], rtol=1e-3)

        # Only perturbation theory on large scales, only HMcode on small scales
        pt_ratio = get_ratio(nonlinear.PTHalofit(BaseModel=None), ks)
        np.testing.assert_allclose(pt_ratio[:, :2], ratio[:, :2], rtol=1e-3)
        # Integrals should not be sensitive to maximum wavenumber calculated
        np.testing.assert_allclose(get_ratio(nonlinear.PTHalofit(BaseModel=None), ks, kmax=2), pt_ratio, rtol=1e-4)
        np.testing.assert_allclose(get_ratio(nonlinear.PTHalofit(), 2), get_ratio(nonlinear.Halofit(), 2), rtol=1e-5)
        # Baryonic feedback should be the same as in the base model
        feedback = nonlinear.Halofit(halofit_version="mead2020_feedback", HMCode_logT_AGN=8)
        spk = nonlinear.SPkNonLinear(SPk_feedback=True, SPk_fb_a=0.4, SPk_fb_pow=0.3, SPk_fb_pivot=3e13)
        spk_pt = nonlinear.SPkNonLinear(
            BaseModel=nonlinear.PTHalofit(), SPk_feedback=True, SPk_fb_a=0.4, SPk_fb_pow=0.3, SPk_fb_pivot=3e13
        )
        no_feedback = get_ratio(nonlinear.Halofit(), ks)
        for pt_model, base_model in [(nonlinear.PTHalofit(BaseModel=feedback), feedback), (spk_pt, spk)]:
            suppression = get_ratio(base_model, ks) / no_feedback
            self.assertLess(suppression[0, -1], 0.995)
            np.testing.assert_allclose(get_ratio(pt_model, ks) / ratio, suppression, rtol=1e-6)
            self.assertEqual(self.data.Params.NonLinearModel.Min_kh_nonlinear, 0.001)
            # only affects the density for the cross-spectrum
            expected = [velocity_ratios[0], velocity_ratios[1] * np.sqrt(suppression)]
            np.testing.assert_allclose(get_velocity_ratios(), expected, rtol=1e-6)

        # Halofit parameters are for the base model of PTHalofit
        spk_pt.set_params(halofit_version="takahashi")
        self.assertEqual(spk_pt.BaseModel.BaseModel.halofit_version, "takahashi")
        with self.assertRaises(CAMBValueError):
            spk_pt.set_params(SPk_feedback=True, halofit_version="mead2020_feedback")
        spk_pt.set_params(SPk_feedback=True)
        # Setting parameters and .ini files
        pars = camb.set_params(H0=67, non_linear_model="PTHalofit", halofit_version="takahashi", PT_cs2_amp=5)
        models = [
            pars.NonLinearModel.copy(),  # (not a view of memory that is freed when setting pars.NonLinearModel)
            nonlinear.PTHalofit(BaseModel=None),
            nonlinear.Halofit(halofit_version="mead2016"),
            spk,
            nonlinear.SecondOrderPK(),
        ]
        with tempfile.TemporaryDirectory() as tmpdir:
            filename = os.path.join(tmpdir, "model.ini")
            for non_linear_model in models:
                pars.NonLinearModel = non_linear_model
                camb.write_ini(pars, filename, validate=False)
                self.assertEqual(repr(camb.read_ini(filename, no_validate=True).NonLinearModel), repr(non_linear_model))

        # CMB lensing, for a model with massive neutrinos, curvature and dark energy: ratio to HMcode reference values
        pars = camb.set_params(H0=67, ombh2=0.022, omch2=0.12, mnu=0.3, omk=0.01, As=2.1e-9, ns=0.965, lmax=2000)
        pars.set_dark_energy(w=-0.9, wa=-0.2, dark_energy_model="ppf")
        lensing = []
        for non_linear_model in (nonlinear.PTHalofit(), nonlinear.Halofit()):
            pars.NonLinearModel = non_linear_model
            lensing.append(camb.get_results(pars).get_lens_potential_cls(2000)[:, 0])
        np.testing.assert_allclose(
            lensing[0][[50, 300, 1000, 2000]] / lensing[1][[50, 300, 1000, 2000]],
            [0.9986, 0.9970, 0.9999, 1.0081],
            atol=2e-4,
        )

    def testMatterTransferRedshifts(self):
        # transfer functions include the redshifts used for non-linear lensing
        results = camb.get_results(camb.set_params(H0=67, lmax=800, redshifts=[0, 1.0], kmax=2))
        data = results.get_matter_transfer_data()
        np.testing.assert_allclose(data.transfer_redshifts[data.PK_redshifts_index], [1, 0], atol=1e-10)
        self.assertEqual(len(data.sigma_8), 2)
        k, _, PK = results.get_linear_matter_power_spectrum(have_power_spectra=True)
        for i, index in enumerate(data.PK_redshifts_index[::-1]):
            transfer = data.transfer_z("delta_tot", index)
            kh = data.transfer_z("k/h", index)
            power = transfer**2 * kh * results.Params.scalar_power(kh * 0.67) * 2 * np.pi**2 * 0.67**4
            np.testing.assert_allclose(np.interp(0.1, kh, power), np.interp(0.1, k, PK[i]), rtol=5e-3)

    def testEvolutionEarlyLate(self):
        from camb import symbolic

        data = camb.get_background(camb.set_params(H0=67))
        # before the usual start time of the mode
        early = data.get_time_evolution([0.01, 1], [0.01, 0.1], ["a", "delta_cdm"])
        np.testing.assert_allclose(early[0, :, 0], early[1, :, 0], rtol=1e-8)
        self.assertAlmostEqual(early[0, 1, 1] / early[0, 0, 1], 100, delta=0.1)
        # including when the radiation multipoles are no longer evolved
        late = data.get_redshift_evolution(
            [0.02, 0.4], [1000, 100, 0], ["v_photon", symbolic.q_g, "v_neutrino", symbolic.q_r]
        )
        np.testing.assert_allclose(late[:, :, [0, 2]], late[:, :, [1, 3]], rtol=1e-3)
        # frame change with massive neutrino pressure, which is a third of the density at early times
        newt, sync, delta = (
            data.get_time_evolution(0.01, [100.0], [var], frame=frame).item()
            for var, frame in (
                (symbolic.Delta_nu, "Newtonian"),
                (symbolic.Delta_nu, "CDM"),
                (4 * symbolic.H * symbolic.sigma / symbolic.k, "CDM"),
            )
        )
        self.assertAlmostEqual(abs(newt - sync) / abs(delta), 1, delta=0.05)

    def testNeutrinoHierarchyMasses(self):
        # two close masses are approximated by their average (values from solving for the lightest mass)
        for hierarchy, mnu, masses in (
            ("normal", 0.08, [0.014357, 0.051285]),
            ("inverted", 0.12, [0.052297, 0.015407]),
        ):
            pars = camb.set_params(H0=67, mnu=mnu, neutrino_hierarchy=hierarchy)
            np.testing.assert_allclose(np.array(pars.nu_mass_fractions[:2]) * mnu / [2, 1], masses, atol=1e-4)

    def testSetParamsTensors(self):
        for params, tensors in (
            ({"r": 0.1}, True),
            ({"InitPower.r": 0.1}, True),
            ({"InitPower.At": 2e-10, "InitPower.tensor_parameterization": "tensor_param_AT"}, True),
            ({"r": 0.1, "WantTensors": False}, False),
        ):
            self.assertEqual(camb.set_params(H0=67, lmax=50, **params).WantTensors, tensors)

    def testBBNTemperature(self):
        pars = camb.set_params(H0=67, ombh2=0.0224, TCMB=2.8)
        ombh2 = 0.0224 * (constants.COBE_CMBTemp / 2.8) ** 3
        self.assertAlmostEqual(pars.get_DH() / pars.bbn_predictor.DH(ombh2, 0), 1, places=6)
        self.assertAlmostEqual(pars.get_Y_p(), pars.bbn_predictor.Y_p(ombh2, 0), places=6)

    def testIniBoolList(self):
        self.assertEqual(inifile.IniFile({"mask": "T F T"}).bool_list("mask"), [True, False, True])

    def testLensedBBLowLmax(self):
        # B modes come from the E-mode peak, also if lmax is below it
        pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, tau=0.055, lmax=3000)
        original_method = camb.config.lensing_method
        try:
            camb.config.lensing_method = camb.lensing_method_optimized
            BB = camb.get_results(pars).get_lensed_scalar_cls(1000)[:, 2]
            for method, rtol in (
                (camb.lensing_method_optimized, 5e-3),
                (camb.lensing_method_flat_corr, 0.03),
            ):
                camb.config.lensing_method = method
                for lmax in (300, 1000):
                    pars.set_for_lmax(lmax)
                    low_BB = camb.get_results(pars).get_lensed_scalar_cls(lmax)[:, 2]
                    np.testing.assert_allclose(low_BB[2:], BB[2 : lmax + 1], rtol=rtol)
        finally:
            camb.config.lensing_method = original_method

    def testEmissionAngleSampling(self):
        from camb import emission_angle

        pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.12, tau=0.06, r=0.05, WantTensors=True)
        args = {"kmax": 10, "lmax": 300, "non_linear": False, "include_reionization": False}
        ls = np.array([10, 50, 100, 200, 260, 290])
        BB = emission_angle.get_emission_delay_BB(pars, lsamp=ls, **args)
        # does not depend on the sampling, accuracy or which spectra are requested
        pars.WantScalars = False
        np.testing.assert_allclose(BB(ls), emission_angle.get_emission_delay_BB(pars, acc=1.5, **args)(ls), rtol=0.02)

    def testNonLinear21cmWindowRedshift(self):
        # the non-linear scaling is at the window redshift, whatever the matter power redshifts
        pars = camb.set_params(H0=67.5, mnu=0, lmax=70, max_eta_k=4000, DoLensing=False, Want_cl_2D_array=True)
        pars.SourceWindows = [sources.GaussianSourceWindow(redshift=50, source_type="21cm", sigma=0.0005)]
        pars.SourceTerms.limber_windows = False
        pars.NonLinearModel = camb.nonlinear.ExternalNonLinearRatio()
        pars.NonLinearModel.set_ratio([1e-6, 0.2, 2], [0, 50, 100], np.outer([1, 2, 3], np.ones(3)))
        cls = []
        for redshifts in ([50], [100, 50, 0]):
            pars.set_matter_power(redshifts=redshifts, kmax=1, silent=True)
            pars.NonLinear = model.NonLinear_both
            cls.append(camb.get_results(pars).get_cmb_unlensed_scalar_array_dict(raw_cl=True)["W1xW1"][2:])
        np.testing.assert_allclose(cls[1], cls[0], rtol=1e-3)

    def testNonLinear21cmPower(self):
        # Density and velocity power at k = l/chi output with 21cm C_l from .ini file
        redshifts = [12, 8]
        pars = camb.set_params(H0=67.5, mnu=0, As=2e-9, ns=0.965, WantCls=False, Do21cm=True, transfer_21cm_cl=True)
        pars.set_matter_power(redshifts=redshifts, kmax=2, silent=True)
        pars.NonLinearModel = camb.nonlinear.PTHalofit()
        data = camb.get_results(pars)
        with tempfile.TemporaryDirectory() as tmpdir:

            def run(name, **settings):
                settings |= {"output_root": os.path.join(tmpdir, name), "feedback_level": 0}
                for i in (1, 2):
                    settings[f"transfer_filename({i})"] = settings[f"transfer_matterpower({i})"] = ""
                    settings[f"transfer_cl_filename({i})"] = f"cl{i}.dat"
                filename = os.path.join(tmpdir, name + ".ini")
                camb.write_ini(pars, filename, validate=False)
                with open(filename, encoding="utf-8") as f:
                    lines = [line for line in f if line.split("=")[0].strip() not in settings]
                with open(filename, "w", encoding="utf-8") as f:
                    f.write("".join(lines).rstrip() + "\n")
                    f.writelines(f"{key} = {value}\n" for key, value in settings.items())
                camb.run_ini(filename)
                return [np.loadtxt(os.path.join(tmpdir, f"{name}_cl{i}.dat")) for i in (1, 2)]

            linear = run("linear", do_nonlinear=0)
            full = run("nonlinear", do_nonlinear=1)
            for z, linear_z, full_z in zip(redshifts, linear, full):
                kh = linear_z[:, 0] / data.comoving_radial_distance(z) / 0.675
                use = (kh > 0.02) & (kh < 2)
                self.assertGreater(np.sum(use), 20)
                for column, variable in [(2, "delta_tot"), (3, "v_newtonian_baryon")]:
                    power = [
                        data.get_matter_power_interpolator(nonlinear=nonlinear, var1=variable, var2=variable)
                        for nonlinear in (False, True)
                    ]
                    expected = power[1].P(z, kh[use]) / power[0].P(z, kh[use])
                    np.testing.assert_allclose(full_z[use, column] / linear_z[use, column], expected, rtol=1e-3)

            with self.assertRaisesRegex(CAMBError, "does not include non-linear velocities"):
                run("halofit", do_nonlinear=1, nonlinear_model="Halofit")
            for name, message in [("ExternalNonLinearRatio", "only be used from python"), ("Bad", "can be Halofit")]:
                with self.assertRaisesRegex(CAMBValueError, message):
                    run("bad", do_nonlinear=1, nonlinear_model=name)

    def testLateTimeSources(self):
        # Longer steps at late times, where the sources are smooth, against short steps. Most sensitive for early or
        # sharp reionization, and low matter density, where the early ISW lasts longer (other errors are also larger).
        for tau, delta_redshift, density, rtol, rtol_high in [
            (0.15, 0.5, {}, 5e-4, 1e-4),
            (0.08, 0.1, {}, 5e-4, 1e-4),
            (0.06, 0.5, {"H0": 40, "ombh2": 0.01, "omch2": 0.012}, 8e-4, 4e-4),
        ]:
            cls = []
            for boost in (1, 3):
                pars = camb.set_params(
                    **{"H0": 67.5, "ombh2": 0.0223, "omch2": 0.12, "tau": tau, "lmax": 2000} | density
                )
                pars.Reion.delta_redshift = delta_redshift
                pars.Accuracy.TimeStepBoost = boost
                cls.append(camb.get_results(pars).get_unlensed_scalar_cls(lmax=2000)[2:])
            np.testing.assert_allclose(cls[0][:, 0], cls[1][:, 0], rtol=rtol)
            np.testing.assert_allclose(cls[0][400:, 0], cls[1][400:, 0], rtol=rtol_high)
            np.testing.assert_allclose(cls[0][:, 1], cls[1][:, 1], rtol=1e-3)

        # sources that are narrow in time must still be resolved
        from camb import symbolic

        cls = []
        for boost in (1, 3):
            pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, tau=0.06, lmax=500)
            redshift = 1 / symbolic.a - 1
            norm = symbolic.sympy.sqrt(2 * symbolic.sympy.pi)
            source = symbolic.sympy.exp(-(((redshift - 0.35) / 0.1) ** 2) / 2) / norm * symbolic.Delta_c
            pars.set_custom_scalar_sources([source], source_names=["narrow"], source_ell_scales={"narrow": 0})
            pars.Accuracy.TimeStepBoost = boost
            cl = camb.get_results(pars).get_cmb_unlensed_scalar_array_dict(lmax=500, raw_cl=True)
            cls.append(cl["narrowxnarrow"][2:])
        np.testing.assert_allclose(cls[0], cls[1], rtol=1e-3)

    def testRepeatedCalls(self):
        # results do not depend on the Bessel function table of earlier calls (the range in x needed here is a multiple
        # of the table spacing, so the table was extended in the second call because of rounding)
        from camb import symbolic
        from camb.sources import GaussianSourceWindow

        pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, tau=0.06, lmax=500)
        pars.SourceWindows = [
            GaussianSourceWindow(redshift=0.5, source_type="counts", bias=1.5, sigma=0.03),
            GaussianSourceWindow(redshift=1, source_type="lensing", sigma=0.05),
            GaussianSourceWindow(redshift=3, source_type="counts", bias=1.5, sigma=0.2),
        ]
        pars.set_custom_scalar_sources([symbolic.Delta_c * symbolic.visibility], source_names=["c"])
        cls = [camb.get_results(pars).get_cmb_unlensed_scalar_array_dict(raw_cl=True) for _ in range(2)]
        for name in cls[0]:
            np.testing.assert_allclose(cls[0][name], cls[1][name], rtol=1e-6, err_msg=name)

    def testFluidSoundWaves(self):
        # Dark energy sound waves are not followed well inside the sound horizon, where c_s should not matter
        power = []
        for cs2 in (1, 0.5, 100):
            pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, w=-0.8, cs2=cs2, dark_energy_model="fluid")
            pars.WantCls = False
            pars.set_matter_power(redshifts=[0], kmax=10, silent=True)
            transfer = camb.get_results(pars).get_matter_transfer_data()
            kh = transfer.transfer_z("k/h")
            power.append(transfer.transfer_z("delta_tot")[kh > 0.2])
        np.testing.assert_allclose(power[1], power[0], rtol=1e-4)
        np.testing.assert_allclose(power[2], power[0], rtol=1e-4)
        # ... but they are if the dark energy perturbations are used directly
        from camb import symbolic

        pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, tau=0.06, w=-0.8, wa=0.1, lmax=1000)
        self.assertIsInstance(pars.DarkEnergy, dark_energy.DarkEnergyFluid)
        delta_de = camb.get_background(pars).get_redshift_evolution([0.02, 0.1, 1], [0], [symbolic.Delta_de])
        np.testing.assert_allclose(delta_de[:2, 0, 0], [-0.08893, -0.01644], rtol=1e-2)
        self.assertLess(abs(delta_de[2, 0, 0]), 2e-3)
        pars.set_custom_scalar_sources([symbolic.Delta_de], source_names=["DE"])
        cls = camb.get_results(pars).get_cmb_unlensed_scalar_array_dict(lmax=1000)["DExDE"]
        np.testing.assert_allclose(cls[[500, 1000]], [1.398e-6, 1.381e-7], rtol=2e-2)

    def testHierarchyClosure(self):
        # Damped modes representing the higher multipoles against long truncated hierarchies
        for kwargs in [{"mnu": 0}, {"mnu": 0.3, "num_massive_neutrinos": 3}, {"mnu": 0.06, "omk": -0.05}]:
            transfers = []
            for boost in (1, 2.5):
                pars = camb.set_params(**{"H0": 67.5, "ombh2": 0.0223, "omch2": 0.12, "WantCls": False} | kwargs)
                pars.set_matter_power(redshifts=[20, 0], kmax=2, silent=True)
                pars.Accuracy.lAccuracyBoost = boost
                pars.Accuracy.IntTolBoost = 2
                transfers.append(
                    camb.get_results(pars).get_matter_transfer_data().transfer_data[model.Transfer_tot - 1]
                )
            np.testing.assert_allclose(transfers[0], transfers[1], rtol=3e-4, err_msg=str(kwargs))
        # Changing from damped modes to truncated hierarchies, also at high k
        pars = camb.set_params(H0=67.5, mnu=0.12, num_massive_neutrinos=3, WantCls=False, redshifts=[0], kmax=5)
        pars.Accuracy.IntTolBoost = 3
        power = []
        for pars.Accuracy.lAccuracyBoost in (2, 2.01):
            power.append(camb.get_results(pars).get_linear_matter_power_spectrum()[2])
        np.testing.assert_allclose(*power, rtol=1e-4)
        # Curvature matters most for low L polarization, and truncation of non-flat photons for a large optical depth
        for omk, tau in ((0, 0.08), (0.002, 0.08), (-0.05, 0.15)):
            cls = []
            for boost in (1, 2.5):
                pars = camb.set_params(
                    H0=67.5, ombh2=0.0223, omch2=0.12, mnu=0, omk=omk, tau=tau, lmax=200, DoLensing=False
                )
                pars.Accuracy.lAccuracyBoost = boost
                pars.Accuracy.IntTolBoost = 2
                cls.append(camb.get_results(pars).get_unlensed_scalar_cls(200)[2:].T)
            np.testing.assert_allclose(cls[0][1], cls[1][1], rtol=1.5e-4, err_msg=f"omk = {omk}")
            err_TE = (cls[0][3] - cls[1][3]) / np.sqrt(cls[1][0] * cls[1][1])
            self.assertLess(np.max(np.abs(err_TE)), 1.5e-4, omk)

    def testNeutrinoHierarchyOutputs(self):
        # Neutrino densities while free streaming, which the total matter and C_l are insensitive to. Expected values are
        # from long hierarchies without modes for the higher multipoles.
        q399 = 399 * 67.5 * np.sqrt(0.05) / 299792.458  # q*(curvature radius) = 399
        for omk, mnu, q, eta, boost, var, expected in [
            (0.05, 0.06, 0.075, 788, 4, "delta_nu", 0.1055185),
            (0.05, 0.3, q399, 1765, 1, "delta_neutrino", 0.3816741),
            (0, 0.3, 0.056, 278, 1, "delta_neutrino", 0.0873853),
            (0, 0.3, 0.056, 278, 1, "delta_nu", 0.1183990),
        ]:
            pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, mnu=mnu, tau=0.06, omk=omk)
            pars.set_matter_power(redshifts=[0], kmax=1, silent=True)
            value = camb.get_background(pars).get_time_evolution(q, [eta], [var], lAccuracyBoost=boost)[0, 0]
            np.testing.assert_allclose(value, expected, rtol=1e-3, err_msg=f"{var}, omk = {omk}, mnu = {mnu}")

        # Photons long after recombination, without reflections from the end of the hierarchy
        pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, mnu=0.06, tau=0.06, WantCls=False)
        pars.DoLateRadTruncation = False
        data = camb.get_background(pars)
        args = 0.05, np.linspace(2500, 3000, 100), ["delta_photon", "pi_photon"]
        photons = data.get_time_evolution(*args)
        pars.set_matter_power(redshifts=[0], kmax=0.5, silent=True)
        delta_nu = [camb.get_results(pars).get_matter_transfer_data().transfer_z("delta_nu")]
        try:
            camb.config.full_hierarchy_lmax = 255
            reference = data.get_time_evolution(*args)
            # also replaces the short hierarchies of non-relativistic neutrinos
            camb.config.full_hierarchy_lmax = 120
            delta_nu.append(camb.get_results(pars).get_matter_transfer_data().transfer_z("delta_nu"))
        finally:
            camb.config.full_hierarchy_lmax = 0
        self.assertLess(np.max(np.std(photons - reference, axis=0) / np.std(reference, axis=0)), 1e-5)
        err = np.max(np.abs(delta_nu[0] / delta_nu[1] - 1))
        self.assertTrue(2e-4 < err < 3e-3, err)

        # Massive neutrinos when changing to shorter hierarchies as they become non-relativistic, most sensitive for isocurvature
        transfers = []
        for boost in (1, 4):
            pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, mnu=0.06, WantCls=False)
            pars.scalar_initial_condition = "initial_iso_neutrino_vel"
            pars.set_matter_power(redshifts=[1100, 500, 100], kmax=0.5, silent=True)
            pars.Accuracy.lAccuracyBoost = boost
            data = camb.get_results(pars).get_matter_transfer_data()
            # The small scales at high redshift have momenta that are first evolved separately after changing
            transfers.append([data.transfer_z("delta_nu", i)[data.q > q] for i, q in enumerate((0.18, 0.01, 0.01))])
        for default, accurate, tol in zip(*transfers, (0.3, 0.03, 0.03)):
            self.assertLess(np.std(default - accurate), tol * np.std(accurate))

    def testBaryonSoundSpeed(self):
        # Evolved gas temperature perturbations affect the baryons on small scales, mostly without needing those of x_e
        transfers = []
        for option in (None, "Evolve_baryon_cs", "Evolve_delta_xe"):
            pars = camb.set_params(H0=67.5, ombh2=0.0224, omch2=0.12, WantCls=False, redshifts=[50], kmax=100)
            if option:
                setattr(pars, option, True)
            data = camb.get_results(pars).get_matter_transfer_data()
            transfers.append(data.transfer_data[model.Transfer_b - 1, :, 0])
        change, change_xe = (t / transfers[0] - 1 for t in transfers[1:])
        self.assertLess(np.max(np.abs(change[data.q < 1])), 1e-5)
        self.assertGreater(change[-1], 5e-3)
        np.testing.assert_allclose(change[data.q > 10], change_xe[data.q > 10], rtol=0.15)

        # Starting late, when photons would otherwise already have been dropped: they set the initial temperature
        evolution = []
        for truncate in (True, False):
            pars = camb.set_params(H0=67.5, ombh2=0.0224, omch2=0.12, WantCls=False)
            pars.Do21cm = True
            pars.Recomb.min_a_evolve_Tm = 1 / 251.0
            pars.Accuracy.IntTolBoost = 4
            pars.DoLateRadTruncation = truncate
            data = camb.get_background(pars)
            evolution.append(data.get_redshift_evolution([0.04, 0.1], [249.999])[:, 0, model.Transfer_Tmat - 1])
        np.testing.assert_allclose(*evolution, rtol=5e-4)

    def testFullHierarchy(self):
        # Default approximations for the scalar multipoles l > 3, and the truncated hierarchies for lAccuracyBoost > 2,
        # against evolving all multipoles up to l = 120
        try:
            for omk in (0, 0.05, -0.05):
                pars = camb.set_params(
                    H0=67.5, ombh2=0.0223, omch2=0.12, mnu=0.06, omk=omk, tau=0.054, lmax=250, DoLensing=False
                )
                pars.Accuracy.IntTolBoost = 6  # smaller values have errors up to 7e-6 that vary randomly with omk
                for pars.Accuracy.lAccuracyBoost, tol_TT, tol_low_EE, tol_EE in (
                    (1, 1e-4, 3e-4, 1.5e-4),
                    (2, 2e-5, 2e-4, 3e-5),
                    (3, 1.5e-5, 3e-5, 1e-5),  # mostly from short hierarchies for non-relativistic neutrinos
                ):
                    cls = []
                    for camb.config.full_hierarchy_lmax in (0, 120):
                        cls.append(camb.get_results(pars).get_unlensed_scalar_cls(250, CMB_unit="muK")[2:])
                    err = np.abs(cls[0][:, :2] / cls[1][:, :2] - 1)
                    self.assertGreater(err.max(), 0)
                    self.assertLess(err[:, 0].max(), tol_TT, omk)
                    self.assertLess(err[:28, 1].max(), tol_low_EE, omk)
                    self.assertLess(err[28:, 1].max(), tol_EE, omk)
        finally:
            camb.config.full_hierarchy_lmax = 0

    def testDampedRadiation(self):
        # Photons and massless neutrinos not evolved once diffusion has erased acoustic oscillations, against evolving the
        # hierarchies throughout
        for kwargs in [{"mnu": 0}, {"mnu": 0.06, "omk": -0.05}, {"mnu": 0.3, "ombh2": 0.005}]:
            transfers = []
            for truncate in (True, False):
                pars = camb.set_params(
                    **{"H0": 67.5, "ombh2": 0.0223, "omch2": 0.12, "WantCls": False, "redshifts": [300, 0], "kmax": 30}
                    | kwargs,
                    silent=True,
                )
                pars.DoLateRadTruncation = truncate
                pars.Accuracy.IntTolBoost = 3
                data = camb.get_results(pars).get_matter_transfer_data()
                k = data.transfer_data[0, :, 0] * pars.h
                transfers.append(
                    [
                        data.transfer_data[i - 1][k > 2]
                        for i in (model.Transfer_cdm, model.Transfer_b, model.Transfer_Weyl)
                    ]
                )
            for truncated, full in zip(*transfers):
                np.testing.assert_allclose(truncated, full, rtol=2e-4, err_msg=str(kwargs))

        # with little matter, photons still affect its growth at the end of recombination
        transfers = []
        for truncate in (True, False):
            pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.03, WantCls=False, redshifts=[0], kmax=0.2)
            pars.DoLateRadTruncation = truncate
            transfers.append(camb.get_results(pars).get_matter_transfer_data().transfer_z("delta_tot"))
        np.testing.assert_allclose(*transfers, rtol=4e-4)

        # outputs from before the end of recombination use the hierarchies (the damped baryon and photon perturbations are
        # tiny compared to those of the CDM), including the baryon velocity being accurate just after tight coupling
        variables = ["delta_cdm", "delta_baryon", "v_newtonian_baryon", "delta_photon"]
        evolution = []
        for k, tol_boost, truncate in ([0.6, 1, 5], 3, True), ([0.6, 1, 5], 5, False):
            pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, WantCls=False)
            pars.DoLateRadTruncation = truncate
            pars.Accuracy.IntTolBoost = tol_boost
            if not truncate:
                pars.Accuracy.AccuracyBoost = 3
            evolution.append(
                camb.get_background(pars).get_redshift_evolution(k, [1500, 1100], [*variables, "v_photon"])
            )
        np.testing.assert_allclose(*evolution, rtol=1e-2)

    def testEarlyRelativisticNeutrinos(self):
        # The initial perturbations of relativistic massive neutrinos are not dropped if early output is wanted
        results = []
        for method in ("Nu_best", "Nu_int"):
            pars = camb.set_params(H0=67.5, ombh2=0.0224, omch2=0.12, mnu=0.06, WantCls=False)
            pars.MassiveNuMethod = method
            results.append(camb.get_background(pars).get_time_evolution(5, [39, 43, 46], ["delta_nu", "delta_tot"]))
        np.testing.assert_allclose(*results, rtol=1e-5)

    def testMassiveNuFluid(self):
        # The late-time fluid evolution of massive neutrinos, delta_nu/delta_cdm in the CDM frame against a direct
        # line-of-sight solution of the Boltzmann equation (see docs/changelog/perturbation_approximations.tex)
        from scipy.interpolate import CubicSpline

        k_exact = [0.01, 0.02, 0.05, 0.1, 0.3]  # 1/Mpc
        redshifts = [0, 1, 5]
        exact = [
            (
                {"mnu": 0.06},
                [
                    [0.5500, 0.3417, 0.1345, 0.05346, 0.009219],
                    [0.4692, 0.2682, 0.09338, 0.03391, 0.005210],
                    [0.3110, 0.1507, 0.04296, 0.01386, 0.001893],
                ],
            ),
            (
                # (two states of equal mass, and a heavier one)
                {"mnu": 0.1, "neutrino_hierarchy": "normal", "mass_fractions": [0.440847, 0.559153]},
                [
                    [0.4101, 0.2335, 0.08388, 0.03177, 0.005227],
                    [0.3365, 0.1767, 0.05654, 0.01969, 0.002914],
                    [0.2081, 0.09377, 0.02504, 0.007839, 0.001044],
                ],
            ),
            (
                {"mnu": 1.0, "num_massive_neutrinos": 3},
                [
                    [0.9176, 0.8157, 0.5849, 0.3739, 0.1226],
                    [0.8866, 0.7598, 0.5030, 0.2962, 0.08391],
                    [0.7954, 0.6179, 0.3401, 0.1700, 0.03794],
                ],
            ),
        ]

        def transfers(method="Nu_best", mass_fractions=None, **kwargs):
            pars = camb.set_params(
                **{"H0": 67.5, "ombh2": 0.0223, "omch2": 0.12, "WantCls": False, "kmax": 1, "redshifts": redshifts}
                | kwargs,
                silent=True,
            )
            pars.MassiveNuMethod = method
            if mass_fractions:
                pars.nu_mass_fractions = mass_fractions
            data = camb.get_results(pars).get_matter_transfer_data().transfer_data
            return data[0, :, 0] * pars.h, *(
                data[i - 1, :, ::-1] for i in (model.Transfer_nu, model.Transfer_cdm, model.Transfer_tot)
            )

        for kwargs, ratios in exact:
            k, nu, cdm, _ = transfers(**kwargs)
            for iz, z in enumerate(redshifts):
                ratio = np.exp(CubicSpline(np.log(k), np.log(nu[:, iz] / cdm[:, iz]))(np.log(k_exact)))
                np.testing.assert_allclose(ratio, ratios[iz], rtol=6e-3, err_msg=f"{kwargs} z={z}")

        # total matter against the full momentum hierarchy, including non-flat models, dark energy that clusters,
        # and heavy relics that are non-relativistic early and dominate the matter
        for kwargs in [
            {"mnu": 0.06, "meffsterile": 11.2, "nnu": 3.054, "omch2": 0.001},
            {"mnu": 0.3, "omk": 0.05},
            {"mnu": 0.3, "omk": -0.05},
            {"mnu": 0.06, "kmax": 20},  # to where the static response is used
            {"mnu": 1.0, "num_massive_neutrinos": 3, "w": -0.5, "cs2": 0.0},
            {"mnu": 0.3, "w": -0.9, "wa": -0.4, "dark_energy_model": "ppf"},
        ]:
            tot, tot_ref = (transfers(method, **kwargs)[-1] for method in ("Nu_best", "Nu_int"))
            np.testing.assert_allclose(tot, tot_ref, rtol=5e-4, err_msg=str(kwargs))

        # with more multipoles and momenta the hierarchy converges to the fluid result, also for light neutrinos and at
        # high k where the relaxation rate of the fluid is limited
        pars = camb.set_params(H0=67.5, mnu=0.06, WantCls=False, redshifts=[2], kmax=5)
        pars.Transfer.accurate_massive_neutrinos = True
        pars.Accuracy.neutrino_q_boost = 5
        pars.Accuracy.lAccuracyBoost = 4
        nu = []
        for method in ("Nu_best", "Nu_int"):
            pars.MassiveNuMethod = method
            nu.append(camb.get_results(pars).get_matter_transfer_data().transfer_z("delta_nu"))
        np.testing.assert_allclose(nu[0], nu[1], rtol=6e-3)

        # at high k the relaxation must be stable although the perturbations are far below the integration tolerance
        nu = []
        for boost in (1, 4):
            pars = camb.set_params(H0=67.5, ombh2=0.0223, omch2=0.12, WantCls=False, redshifts=[50], kmax=50)
            pars.Accuracy.IntTolBoost = boost
            nu.append(camb.get_results(pars).get_matter_transfer_data().transfer_z("delta_nu")[-10:])
        np.testing.assert_allclose(*nu, rtol=4e-3)

        # when the initial perturbation of nearly relativistic neutrinos has not yet streamed away (against direct
        # solutions), and evolution at very high k where the static response is used
        def evolution(k, z, variables, initial="initial_adiabatic", tol_boost=1, **kwargs):
            pars = camb.set_params(
                H0=67.5, ombh2=0.0223, omch2=0.12, WantCls=False, scalar_initial_condition=initial, **kwargs
            )
            pars.Accuracy.IntTolBoost = tol_boost
            return camb.get_background(pars).get_redshift_evolution(k, z, variables)

        for initial, mnu, k, z, exact_ratio in [
            ("initial_adiabatic", 0.06, 0.05, 300, 0.003523),
            ("initial_adiabatic", 0.06, 0.033, 137, 0.008337),
            ("initial_adiabatic", 0.01, 0.06, 10, 0.0007823),  # with a limited relaxation rate
            ("initial_iso_neutrino", 0.06, 0.0369, 154, 0.003342),
            ("initial_iso_neutrino", 0.0005, 0.0026, 0, -0.005493),
        ]:
            cdm, nu = evolution(k, [z], ["delta_cdm", "delta_nu"], initial, mnu=mnu)[0]
            tol = 0.02 if initial == "initial_adiabatic" else 0.4
            np.testing.assert_allclose(nu / cdm, exact_ratio, rtol=tol, err_msg=f"{initial} {mnu} {k} {z}")
        tot, tot_ref = (
            evolution([100, 500], [0], ["delta_tot"], tol_boost=tol, mnu=1, num_massive_neutrinos=3) for tol in (1, 5)
        )
        np.testing.assert_allclose(tot, tot_ref, rtol=1e-5)

        # heavy neutrinos, sampling k finely as the largest differences are in modes only just inside the horizon enough
        # to be evolved as a fluid
        kwargs = {"mnu": 10.0, "num_massive_neutrinos": 3, "redshifts": [0], "k_per_logint": 50}
        tot, tot_ref = (transfers(method, **kwargs)[-1] for method in ("Nu_best", "Nu_int"))
        np.testing.assert_allclose(tot, tot_ref, rtol=5e-4, err_msg=str(kwargs))

    def testWarmDarkMatter(self):
        from scipy.interpolate import CubicSpline

        cosmo = {"H0": 67.0, "ombh2": 0.0224, "YHe": 0.245, "mnu": 0}
        kh = np.array([1.0, 3.0, 7.0, 10.0, 20.0])

        def linear_power(**kwargs):
            pars = camb.set_params(**{**cosmo, **kwargs}, As=2.1e-9, ns=0.965, WantCls=False)
            pars.set_matter_power(redshifts=[0], kmax=30, k_per_logint=50, silent=True)
            results = camb.get_results(pars)
            k, _, pk = results.get_linear_matter_power_spectrum()
            return np.exp(CubicSpline(np.log(k), np.log(pk[0]))(np.log(kh))), results

        cdm, cdm_results = linear_power(omch2=0.12)
        # Suppression of power from CLASS 3.4.5, without its fluid approximation
        for m_wdm, expected, rtol in [
            (1, [0.9925, 0.9019, 0.4980, 0.2328], [1e-3, 1e-3, 3e-3, 6e-3]),
            (3, [0.9996, 0.9944, 0.9600, 0.9115, 0.6461], 1e-3),
        ]:
            wdm, results = linear_power(omch2=0, omwdmh2=0.12, m_wdm=m_wdm)
            n = len(expected)
            np.testing.assert_array_less(np.abs(wdm[:n] / cdm[:n] / expected - 1), rtol, err_msg=f"{m_wdm} keV")
            np.testing.assert_allclose(results.get_sigma8_0(), cdm_results.get_sigma8_0(), rtol=2e-4)
            for par in ("rdrag", "thetastar", "zeq", "keq", "thetaeq"):
                np.testing.assert_allclose(
                    results.get_derived_params()[par], cdm_results.get_derived_params()[par], rtol=2e-4
                )

        # the relic mass and neutrino masses do not depend on the other neutrino parameters
        for kwargs in [
            {"mnu": 0.06},
            {"mnu": 0.1, "neutrino_hierarchy": "normal", "nnu": 3.3, "TCMB": 2.6},
            {"mnu": 0.06, "meffsterile": 0.1, "nnu": 3.2},
        ]:
            kwargs = {**cosmo, "omch2": 0.1, **kwargs}
            base = camb.set_params(**kwargs)
            pars = camb.set_params(**kwargs, omwdmh2=0.02, m_wdm=3)
            n = base.nu_mass_eigenstates
            self.assertEqual(pars.nu_mass_eigenstates, n + 1)
            self.assertAlmostEqual(pars.omnuh2, base.omnuh2 + 0.02, 12)
            masses, base_masses = (np.array(camb.get_background(p).nu_masses) for p in (pars, base))
            np.testing.assert_allclose(masses[:n], base_masses[:n], rtol=1e-6)
            # mass / temperature today, where the relic temperature is (degeneracy)^(1/4) times that of neutrinos
            t_relic = 8.617333e-5 * pars.TCMB * (4 / 11) ** (1 / 3) * pars.nu_mass_degeneracies[n] ** 0.25
            np.testing.assert_allclose(masses[n] * t_relic, 3000, rtol=1e-4)
            self.assertAlmostEqual(pars.N_eff, base.N_eff + pars.nu_mass_degeneracies[n], 10)

        with tempfile.TemporaryDirectory() as tmp_dir:
            ini_file = os.path.join(tmp_dir, "wdm.ini")
            pars.write_ini(ini_file)
            read = camb.read_ini(ini_file)
        self.assertEqual(read.nu_mass_eigenstates, pars.nu_mass_eigenstates)
        np.testing.assert_allclose(read.nu_mass_degeneracies, pars.nu_mass_degeneracies, rtol=1e-8)
        np.testing.assert_allclose(read.nu_mass_fractions, pars.nu_mass_fractions, rtol=1e-8)

        # baryon isocurvature modes with no CDM, for which the CDM mode is not defined
        iso_args = {"scalar_initial_condition": "initial_iso_baryon", "omch2": 0, "omwdmh2": 0.12, "m_wdm": 10}
        iso_cdm, _ = linear_power(omch2=0.12, scalar_initial_condition="initial_iso_baryon")
        np.testing.assert_allclose(linear_power(**iso_args)[0][:3], iso_cdm[:3], rtol=2e-3)
        with self.assertRaises(camb.CAMBError):
            linear_power(**{**iso_args, "scalar_initial_condition": "initial_iso_CDM"})
        with self.assertRaises(camb.CAMBError):
            linear_power(
                **{**iso_args, "scalar_initial_condition": "initial_vector", "InitialConditionVector": [0, 1, 0, 0, 0]}
            )

        for kwargs in [{}, {"m_wdm": 0}, {"m_wdm": 0.01}, {"m_wdm": np.inf}, {"m_wdm": 3, "omwdmh2": -0.1}]:
            with self.assertRaises(camb.CAMBValueError):
                camb.CAMBparams().set_cosmology(**{"H0": 67, "omwdmh2": 0.12, **kwargs})

    def testNonlinearHeavyNeutrinos(self):
        # Heavy sterile neutrinos and warm dark matter must become equivalent to CDM in the non-linear models
        kh = np.array([0.1, 0.3, 1.0, 3.0])

        def nonlinear_power(version, kmax=10, **kwargs):
            pars = camb.set_params(H0=67, ombh2=0.0224, YHe=0.245, As=2.1e-9, ns=0.965, WantCls=False, **kwargs)
            pars.set_matter_power(redshifts=[0, 1], kmax=kmax, silent=True)
            pars.NonLinearModel.set_params(halofit_version=version)
            results = camb.get_results(pars)
            k, _, pk = results.get_nonlinear_matter_power_spectrum()
            return np.exp([np.interp(np.log(kh), np.log(k), np.log(p)) for p in pk])

        omnuh2 = 0.4 / camb.constants.neutrino_mass_fac
        for version in ["mead2016", "mead2020", "mead2020_feedback", "takahashi"]:
            cdm = nonlinear_power(version, omch2=0.12)
            sterile = nonlinear_power(version, omch2=0.12 - omnuh2, meffsterile=0.4, nnu=3.044 + 1e-4)
            np.testing.assert_allclose(sterile, cdm, rtol=2e-3, err_msg=version)
            wdm = nonlinear_power(version, omch2=0, omwdmh2=0.12, m_wdm=10)
            np.testing.assert_allclose(wdm, cdm, rtol=2e-3, err_msg=version)

        # smooth dependence on the mass at fixed density, between unclustered and equivalent to CDM
        power = [
            nonlinear_power("mead2020", omch2=0.12 - omnuh2, meffsterile=0.4, nnu=3.044 + (0.4 / m) ** (4 / 3))
            for m in np.geomspace(1, 200, 12)
        ]
        self.assertLess(np.max(np.abs(np.diff(np.log(power), 2, axis=0))), 0.03)

        # unclustered fraction is extrapolated if kmax is low
        wdm = {"omch2": 0, "omwdmh2": 0.12, "m_wdm": 10}
        for args, kmax, tol in [
            ({"omch2": 0.11, "mnu": 0.9}, 1.2, 2e-4),
            ({"omch2": 0.11, "mnu": 0.9}, 0.5, 0.01),
            (wdm, 0.5, 1e-3),
        ]:
            low, low_cdm = (nonlinear_power("takahashi", kmax, **m)[0, :2] for m in (args, {"omch2": 0.12}))
            high, high_cdm = (nonlinear_power("takahashi", 10, **m)[0, :2] for m in (args, {"omch2": 0.12}))
            np.testing.assert_allclose(low / low_cdm, high / high_cdm, rtol=tol)

    def testNonlinearWindowsWithoutLensing(self):
        # non-linear scaling of source windows needs the transfer functions even when CMB lensing is off
        # (previously crashed)
        cls = {}
        for lensing in [False, True]:
            pars = camb.CAMBparams()
            pars.set_cosmology(H0=67.5)
            pars.DoLensing = lensing
            pars.set_for_lmax(400, lens_potential_accuracy=1)
            pars.Want_cl_2D_array = True
            pars.SourceWindows = [sources.GaussianSourceWindow(redshift=0.5, source_type="counts", sigma=0.06)]
            self.assertEqual(pars.NonLinear, model.NonLinear_lens)
            self.assertFalse(pars.WantTransfer)
            cls[lensing] = camb.get_results(pars).get_cmb_unlensed_scalar_array_dict(lmax=400)["W1xW1"][2:]
        np.testing.assert_allclose(cls[False], cls[True], rtol=1e-3)
        pars.NonLinear = model.NonLinear_none
        linear = camb.get_results(pars).get_cmb_unlensed_scalar_array_dict(lmax=400)["W1xW1"][2:]
        self.assertAlmostEqual(cls[False][-1] / linear[-1], 1.36, delta=0.03)

    def testSavedTimeSourcesIndependent(self):
        # spectra from saved time sources do not depend on other calculations done in between
        # (previously used the lensing/window setting and ranges of the most recent calculation)
        pars = camb.CAMBparams()
        pars.set_cosmology(H0=67.5)
        pars.DoLensing = False
        pars.set_for_lmax(400, lens_potential_accuracy=1)
        pars.Want_cl_2D_array = True
        pars.SourceWindows = [sources.GaussianSourceWindow(redshift=0.5, source_type="counts", sigma=0.06)]
        data = camb.get_transfer_functions(pars, only_time_sources=True)
        data.calc_power_spectra()
        cls = data.get_cmb_unlensed_scalar_array_dict(lmax=400)
        for other in [{"lmax": 600, "DoLensing": False}, {"lmax": 200, "WantScalars": False, "WantTensors": True}]:
            camb.get_results(camb.set_params(H0=60, r=0.1, **other))
            data.calc_power_spectra()
            cls2 = data.get_cmb_unlensed_scalar_array_dict(lmax=400)
            for key in ["W1xW1", "TxW1", "TxT", "ExE"]:
                np.testing.assert_allclose(cls2[key], cls[key], rtol=1e-10, atol=0)
        self.assertAlmostEqual(cls["W1xW1"][400], 0.02045, delta=1e-4)

    def test21cmNarrowWindow(self):
        # 21cm line of sight sources against direct integration of the transfer functions for a narrow window,
        # where the density and velocity terms both include the effect of 21cm self-absorption
        from scipy.interpolate import CubicSpline
        from scipy.special import spherical_jn

        z = 100
        sigma = 1e-4
        ls = np.array([10, 30, 60])
        pars = camb.set_params(H0=67.5, mnu=0, As=2e-9, ns=0.965, tau=0.055, lmax=70, max_eta_k=20000, DoLensing=False)
        pars.SourceWindows = [sources.GaussianSourceWindow(redshift=z, source_type="21cm", sigma=sigma)]
        pars.SourceTerms.limber_windows = False
        cls = {}
        for extra in (False, True):
            pars.SourceTerms.line_extra = extra
            data = camb.get_results(pars)
            cls[extra] = data.get_cmb_unlensed_scalar_array_dict(lmax=70, raw_cl=True)["W1xW1"][ls]

        pars.SourceWindows = []
        pars.Do21cm = True
        pars.WantCls = False
        pars.set_matter_power(redshifts=[z], kmax=2)
        data = camb.get_results(pars)
        transfers = data.get_matter_transfer_data().transfer_data[:, :, 0].astype(np.float64)
        log_k = np.log(transfers[model.Transfer_kh - 1] * 0.675)
        k = np.arange(np.exp(log_k[0]), 20000 / data.tau0, 2e-5)
        monopole = CubicSpline(log_k, transfers[model.Transfer_monopole - 1])(np.log(k)) * k**2
        velocity = CubicSpline(log_k, transfers[model.Transfer_vnewt - 1])(np.log(k)) * k**2
        sigma_eta = sigma * (1 + z) ** 2 / data.h_of_z(z)
        power = 4 * np.pi * pars.scalar_power(k) / k * np.exp(-((k * sigma_eta) ** 2) - 2 * 0.055)
        x = k * (data.tau0 - data.conformal_time(z))
        direct = []
        for ell in ls:
            jl = spherical_jn(ell, x)
            ddjl = -2 / x * spherical_jn(ell - 1, x) + ((ell + 2) * (ell + 1) / x**2 - 1) * jl
            direct.append(np.sum(power * (monopole * jl + velocity * ddjl) ** 2) * 2e-5)
        np.testing.assert_allclose(cls[False], direct, rtol=4e-3)
        np.testing.assert_allclose(cls[True], direct, rtol=8e-3)

    def testLineReionization(self):
        # 21cm polarization from scattering at reionization (the line multipole derivatives were previously
        # offset by one from where they are stored and read, and wrote past the end of the state)
        results = []
        for late_truncation in [True, False]:
            pars = camb.set_params(
                H0=67.5,
                lmax=60,
                max_eta_k=2000,
                DoLensing=False,
                lens_potential_accuracy=0,
                Want_cl_2D_array=True,
                DoLateRadTruncation=late_truncation,
            )
            pars.SourceWindows = [sources.GaussianSourceWindow(redshift=50, source_type="21cm", sigma=0.001)]
            pars.Accuracy.AccurateReionization = False
            pars.Accuracy.SourcekAccuracyBoost = 6
            pars.SourceTerms.line_reionization = True
            pars.SourceTerms.limber_windows = False
            results.append(camb.get_results(pars).get_cmb_unlensed_scalar_array_dict(lmax=60))
        np.testing.assert_allclose(
            results[0]["ExE"][[2, 10, 30, 60]], [2.8404e-11, 3.3762e-11, 7.2424e-11, 5.4819e-11], rtol=2e-3
        )
        for key in ["ExE", "W1xW1", "TxT"]:
            np.testing.assert_allclose(results[0][key][2:], results[1][key][2:], rtol=1e-3)

        # Default accuracy, and a window extending to when the gas and CMB temperatures are equal
        pars.Accuracy.AccurateReionization = True
        pars.Accuracy.SourcekAccuracyBoost = 1
        pars.DoLateRadTruncation = True
        pars.SourceWindows = [sources.GaussianSourceWindow(redshift=50, source_type="21cm", sigma=0.03)]
        cls = camb.get_results(pars).get_cmb_unlensed_scalar_array_dict(lmax=60)
        np.testing.assert_allclose(cls["ExE"][[2, 10, 30]], [2.0893e-12, 4.6590e-12, 1.2253e-12], rtol=2e-3)
        np.testing.assert_allclose(cls["ExE"][60], 4.844e-14, rtol=0.02)
        pars.Accuracy.lAccuracyBoost = 3
        cls_boost = camb.get_results(pars).get_cmb_unlensed_scalar_array_dict(lmax=60)
        np.testing.assert_allclose(cls_boost["ExE"][2:], cls["ExE"][2:], rtol=0.01)
        pars.Accuracy.lAccuracyBoost = 1
        pars.SourceTerms.line_reionization = False
        cls_noreion = camb.get_results(pars).get_cmb_unlensed_scalar_array_dict(lmax=60)
        np.testing.assert_allclose(cls["TxT"][2:], cls_noreion["TxT"][2:], rtol=1e-3)
        np.testing.assert_allclose(cls["W1xW1"][2:], cls_noreion["W1xW1"][2:], rtol=0.04)

    def testBackgroundForNewParams(self):
        # transfer functions and spectra of the previous parameters are not used with new ones
        pars = camb.set_params(H0=67.5, lmax=300)
        pars.set_matter_power(redshifts=[0], kmax=0.5)
        results = camb.get_results(pars)
        results.calc_background(results.Params)
        self.assertEqual(len(results.get_sigma8()), 1)
        pars.set_matter_power(redshifts=[0, 1, 2], kmax=0.5)
        for calc in (results.calc_background, results.calc_background_no_thermo):
            results.calc_power_spectra(camb.set_params(H0=70, lmax=300, redshifts=[0], kmax=0.5, z_outputs=[0.3]))
            self.assertEqual(results.get_background_outputs().shape, (1, 4))
            pars.z_outputs = [0.5]
            pars.WantDerivedParameters = False
            calc(pars)
            for get_result in (
                results.get_sigma8,
                results.get_unlensed_scalar_cls,
                results.get_derived_params,
                results.get_background_outputs,
            ):
                with self.assertRaises(CAMBError):
                    get_result()

    def testUnlensedArrayWithoutLensing(self):
        # T and E are in the array when there are no lensing or other late-time sources
        results = camb.get_results(camb.set_params(H0=67.5, lmax=300, DoLensing=False, Want_cl_2D_array=True))
        cls = results.get_unlensed_scalar_cls()
        arr = results.get_unlensed_scalar_array_cls()
        self.assertGreater(cls[200, 0], 0)
        for (i, j), col in {(0, 0): 0, (1, 1): 1, (0, 1): 3, (1, 0): 3}.items():
            np.testing.assert_allclose(arr[i, j, 2:], cls[2:, col], rtol=1e-10)

    def testLensingBispectrum(self):
        from camb import bispectrum
        from camb.mathutils import threej_pt

        pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, tau=0.06, ns=0.965, As=2e-9, lmax=300)
        results = camb.get_results(pars)
        grads = results.get_lensed_gradient_cls(CMB_unit="muK", raw_cl=True, full_sky=True).T
        TT, EE, BB, PP_perp, TE, TP_perp = grads[:6]
        CMB = np.array([[TT, TE], [TE, EE]])
        # Terms from the perpendicular part of the gradient when the first field is lensed. Make sure they are tested by
        # checking that they are large enough to matter
        perp = np.array([[0 * TP_perp, 0 * TP_perp], [TP_perp, PP_perp / 2]])
        self.assertGreater(np.max(np.abs(PP_perp[2:300] / EE[2:300])), 1e-4)
        cross = results.get_lens_potential_cls(CMB_unit="muK", raw_cl=True)[:, 1:3].T

        def reduced_bispectrum(ls, fields):
            # arXiv:1101.2234; the correlation of E with the lensing potential is neglected at l > 40.
            # Field i is lensed by the potential correlated with field j, so depends on the gradient of field k
            total = 0
            for i, j, k in itertools.permutations(range(3)):
                if fields[j] == 1 and ls[j] > 40:
                    continue
                spin = [0, 0, 0]
                if fields[i] == 1:
                    spin[i], spin[k] = 2, -2
                total += (
                    (ls[j] * (ls[j] + 1) + ls[k] * (ls[k] + 1) - ls[i] * (ls[i] + 1))
                    * threej_pt(*ls, *spin)
                    / threej_pt(*ls, 0, 0, 0)
                    / 2
                    * cross[fields[j], ls[j]]
                    * CMB[fields[i], fields[k], ls[k]]
                )
                if fields[i] == 1:
                    total += (
                        perp_factor(ls[j], ls[k], ls[i], -2)
                        / threej_pt(*(ls[j], ls[k], ls[i]), 0, 0, 0)
                        * cross[fields[j], ls[j]]
                        * perp[1, fields[k], ls[k]]
                    )
            return total

        def perp_factor(L, l_grad, l_lensed, s):
            # The spin s + 1 and s - 1 parts of the gradient have perpendicular spectra with opposite signs
            total = 0
            for sign in (1, -1):
                k2 = l_grad * (l_grad + 1) - s * (s + sign)
                if k2 > 0:
                    total += sign * np.sqrt(k2) * threej_pt(L, l_grad, l_lensed, sign, -s - sign, s)
            return total * np.sqrt(L * (L + 1)) / 2

        # Terms with one B are for odd l1 + l2 + l3
        options = {"Slice_Base_L": 12, "deltas": [1, 2], "do_parity_odd": True}
        with tempfile.TemporaryDirectory() as tmp:
            root = os.path.join(tmp, "test_")
            bpars = bispectrum.BispectrumParams(**options)
            result = bispectrum.get_bispectrum(pars, bpars, output_root=root)
            files = bpars.expected_output_files(root)
            self.assertEqual(sorted(str(f) for f in files), sorted(os.path.join(tmp, f) for f in os.listdir(tmp)))
            from_file = np.loadtxt(files[1])
        odd, even = result.slices["lensing"]
        self.assertEqual(even.shape, (result.lmax + 1, 3, 3, 3))
        self.assertTrue(np.all(odd[..., :2, :2, :2] == 0) and np.all(even[..., 2, :, :] == 0))
        even = even[..., :2, :2, :2]
        L2 = from_file[:, 0].astype(int)
        self.assertEqual((L2[0], L2[-1]), (12, result.lmax - 2))
        np.testing.assert_allclose(from_file[:, 1:], even[L2].reshape(-1, 8), rtol=6e-5)
        for l2 in (12, 30, 41, 200):
            for fields in itertools.product(range(2), repeat=3):
                expected = reduced_bispectrum((12, l2, l2 + 2), fields)
                scale = np.max(np.abs(even[(slice(max(l2 - 5, 12), l2 + 6), *fields)]))
                self.assertAlmostEqual(even[l2][fields] / scale, expected / scale, delta=1e-5)
        # Eq. 23 of arXiv:1101.2234 with B first, and i, j the other two; odd under permutations of (l, field). Also
        # including lensing of the gradient of B, and the perpendicular part of the gradients
        ls = (12, 100, 101)
        for p, i, j, sign in ((0, 1, 2, 1), (1, 0, 2, -1), (2, 0, 1, 1)):
            for f_i, f_j in itertools.product(range(2), repeat=2):
                expected = 0
                for a, f_a, b, f_b, spin in ((i, f_i, j, f_j, (2, 0, -2)), (j, f_j, i, f_i, (2, -2, 0))):
                    if f_a == 0 or ls[a] <= 40:
                        lam_p, lam_a, lam_b = (ls[x] * (ls[x] + 1) for x in (p, a, b))
                        term = threej_pt(ls[p], ls[i], ls[j], *spin) / 2
                        response = (lam_a + lam_b - lam_p) * term * CMB[1, f_b, ls[b]]
                        # the sign relative to the 3j symbol above, for (l_a, l_b, l_p)
                        order = -1 if a == i else 1
                        response += order * perp_factor(ls[a], ls[b], ls[p], -2) * perp[1, f_b, ls[b]]
                        if f_b == 1:
                            response += (lam_a + lam_p - lam_b) * term * BB[ls[p]]
                            response -= order * perp_factor(ls[a], ls[p], ls[b], 2) * PP_perp[ls[p]] / 2
                        else:
                            response -= order * perp_factor(ls[a], ls[p], ls[b], 0) * TP_perp[ls[p]]
                        expected += response * cross[f_a, ls[a]]
                expected *= sign * np.sqrt(np.prod(2 * np.array(ls) + 1) / (4 * np.pi))
                fields = [2, 2, 2]
                fields[i], fields[j] = f_i, f_j
                np.testing.assert_allclose(
                    odd[100][tuple(fields)], expected, rtol=1e-5, atol=1e-14, err_msg=str(fields)
                )

        for invalid in ({"deltas": [1]}, {"deltas": [-2]}, {"deltas": [0], "output_root": "/no_such_folder/x"}):
            root = invalid.pop("output_root", None)
            with self.assertRaises(CAMBValueError):
                bispectrum.get_bispectrum(pars, {"Slice_Base_L": 12, **invalid}, output_root=root)

    def testPrimordialBispectrum(self):
        from camb import bispectrum

        pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, tau=0.06, ns=0.965, As=2e-9, lmax=600)
        bpars = bispectrum.BispectrumParams(
            Slice_Base_L=10, deltas=[2], do_primordial_bispectrum=True, DoFisher=True, FisherNoise=0
        )
        result = bispectrum.get_bispectrum(pars, bpars, output_root=None)
        pickled = pickle.loads(pickle.dumps(result))
        self.assertEqual(pickled.names, result.names)
        np.testing.assert_array_equal(pickled.fisher, result.fisher)
        np.testing.assert_array_equal(pickled.slices["fnl"], result.slices["fnl"])
        # Reference values are from summing over every l1, rather than interpolating
        self.assertEqual(result.lmax, 650)
        np.testing.assert_allclose(result.fisher, [[2.04288e-2, -7.0042e-3], [-7.0042e-3, 19.4804]], rtol=2e-3)
        np.testing.assert_allclose(result.optimal_fisher[:, 1], [-5.2883e-3, 15.3863], rtol=2e-3)
        np.testing.assert_allclose(result.LensingFisherWithVariance, result.optimal_fisher[1, 1], rtol=1e-6)
        np.testing.assert_allclose(result.sigma, np.diag(result.fisher) ** (-0.5))
        self.assertTrue(0.98 < result.optimal_fisher[0, 0] / result.fisher[0, 0] < 1)
        b = result.slices["fnl"][0]
        reference = {
            20: [-2.2890e-3, -4.1532e-6, -3.5575e-6, -1.2122e-8, -3.0828e-6, -5.8155e-9, -4.6746e-9, -2.3114e-11],
            200: [-1.2325e-4, 2.5268e-7, 3.2445e-7, -1.5103e-8, -2.3097e-7, 4.9638e-10, 6.3193e-10, -2.7344e-11],
            500: [-9.1486e-6, 1.9732e-7, 2.1660e-7, -2.8305e-8, -1.6390e-8, 3.6661e-10, 4.0190e-10, -5.2122e-11],
        }
        for L, ref in reference.items():
            np.testing.assert_allclose(b[L].ravel(), ref, rtol=5e-3)

        # Equilateral and orthogonal shapes; reference values are from a separate direct integration in Python
        pars.set_for_lmax(150)
        bpars = bispectrum.BispectrumParams(
            Slice_Base_L=60,
            deltas=[40],
            do_lensing_bispectrum=False,
            do_equilateral_bispectrum=True,
            do_orthogonal_bispectrum=True,
        )
        slices = bispectrum.get_bispectrum(pars, bpars, output_root=None).slices
        self.assertEqual(list(slices), ["fnl_equil", "fnl_ortho"])
        for name, ref in {
            "fnl_equil": [1.1847e-6, -1.1098e-7, -4.5271e-8, 2.7147e-10, -4.5271e-8, 2.7147e-10],
            "fnl_ortho": [5.1022e-6, -1.0181e-7, 3.4037e-8, 1.4180e-10, 3.4037e-8, 1.4180e-10],
        }.items():
            np.testing.assert_allclose(slices[name][0, 60].ravel()[:6], ref, rtol=5e-3)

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
                test_pars.write_ini(ini_file, validate=False)
                ini_pars = camb.read_ini(ini_file, no_validate=True)
            self.assertIsInstance(ini_pars.DarkEnergy, dark_energy.EarlyQuintessence)
            for name in ini_names:
                self.assertEqual(getattr(ini_pars.DarkEnergy, name), getattr(test_pars.DarkEnergy, name), name)

        # solution works for large fractions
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
        # copied results do not depend on the original
        low_z_copy = low_z.copy()
        rho_w = low_z.get_dark_energy_rho_w(0.1)
        low_z.calc_background_no_thermo(def_set_params(H0=80))
        self.assertEqual(low_z_copy.get_dark_energy_rho_w(0.1), rho_w)
        # solving for H0 when the smallest H0 in the search range gives an error (from the field density today)
        for theta in [{"thetastar": 0.0104}, {"cosmomc_theta": 0.0104}]:
            pars = def_set_params(dark_energy_model="EarlyQuintessence", n=n, zc=3, fde_zc=0.03, theta_i=2.8, **theta)
            data = camb.get_background(pars)
            theta_out = (
                data.cosmomc_theta() if "cosmomc_theta" in theta else data.get_derived_params()["thetastar"] / 100
            )
            self.assertAlmostEqual(theta_out, 0.0104, delta=1e-6)
            with tempfile.TemporaryDirectory() as temp_dir:
                ini_file = os.path.join(temp_dir, "theta.ini")
                pars.write_ini(ini_file, validate=False)
                ini = inifile.IniFile(ini_file)
                ini.delete_keys(["hubble"])
                ini.params.update(theta)
                ini.saveFile()
                self.assertAlmostEqual(camb.read_ini(ini_file, no_validate=True).H0, pars.H0, delta=1e-5)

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
        pars.DarkEnergy.frac_lambda0 = 0.945
        n1_background = camb.get_background(pars, no_thermo=True)
        # the background is accurate although the field decreases by a large factor (reference has integrate_tol=1e-10)
        self.assertAlmostEqual(n1_background.hubble_parameter(0), 69.98789, delta=7e-4)
        # but not the perturbations, which are an error
        pars.set_for_lmax(100)
        with self.assertRaisesRegex(CAMBError, "n >= 1.8"):
            camb.get_results(pars)

        # the steps must resolve rapid oscillations at the smallest n, or tiny changes in theta_i give different results
        args = {"dark_energy_model": "EarlyQuintessence", "n": 1.8, "zc": 3500, "fde_zc": 0.08, "lmax": 600}
        pp, pp_shifted = (
            camb.get_results(def_set_params(H0=67, theta_i=theta_i, **args)).get_lens_potential_cls(600)[2:, 0]
            for theta_i in (3.05, 3.05 + 1e-7)
        )
        np.testing.assert_allclose(pp_shifted, pp, rtol=2e-3)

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
        np.testing.assert_allclose(camb.get_results(axion_pars).get_total_cls(1000), lcdm_cls, rtol=1e-6, atol=1e-30)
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

    def testNonFlatLineOfSight(self):
        # Mapping to flat Bessel functions should agree with the slower methods it replaces
        config = camb.config
        for omk in (0.05, -0.05):
            pars = camb.set_params(H0=67, ombh2=0.022, omch2=0.12, mnu=0, As=2e-9, ns=0.965, r=0.1, lmax=350, omk=omk)
            cls = []
            for direct in (False, True):
                config.enable_olver_source_integration = direct
                try:
                    results = camb.get_results(pars)
                finally:
                    config.enable_olver_source_integration = False
                cls.append([f(350) for f in (results.get_unlensed_scalar_cls, results.get_tensor_cls)])
                cls[-1].append(results.get_lens_potential_cls(350)[:, :1])
            for cl, ref in zip(*cls):
                n = min(3, cl.shape[1])
                np.testing.assert_allclose(cl[2:, :n], ref[2:, :n], rtol=6e-4, atol=1e-30)

    def testNonFlatLateTimeSampling(self):
        # Coarse steps after recombination can alias the ISW source into the damping tail.
        # With the full weight on unresolved oscillations the error in unlensed TT reached 1.1%.
        pars = camb.set_params(H0=67.5, ombh2=0.022, omch2=0.122, tau=0.06, omk=-0.1, lmax=6000, As=2e-9, ns=0.965)
        tt = camb.get_results(pars).get_unlensed_scalar_cls(6000)[5000:, 0]
        pars.Accuracy.TimeStepBoost = 4
        ref = camb.get_results(pars).get_unlensed_scalar_cls(6000)[5000:, 0]
        np.testing.assert_allclose(tt, ref, rtol=8e-4)
