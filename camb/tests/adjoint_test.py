"""Tests of the transposes of the line of sight integration, C_l and lensing calculations (fortran/cmb_adjoint.f90)."""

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
from camb._config import config
from camb.baseconfig import lib_import

array_arg = ctypes.c_void_p


def int_arg(value):
    return ctypes.byref(ctypes.c_int(int(value)))


def call(module, name, results, *args):
    """Call a Fortran module subroutine whose first argument is CAMBdata"""
    args = [a.ctypes.data_as(array_arg) if isinstance(a, np.ndarray) else a for a in args]
    lib_import(module, "", name)(ctypes.byref(results), *args)
    config.check_global_error(name)


def zeros(*shape):
    return np.zeros(shape, order="F")


class Adjoint:
    def __init__(self, results):
        self.results = results
        sizes = np.zeros(9, dtype=np.int32)
        call("cmb_adjoint", "getadjointsizes", results, sizes)
        self.nk, self.nsrc, self.nt, self.nl, self.nq, self.lmin, self.lmax, self.ncl, self.lmax_lensed = sizes

    def sources(self):
        S = zeros(self.nk, self.nsrc, self.nt)
        call("cmb_adjoint", "getscalartimesources", self.results, S)
        return S

    def set_sources(self, S):
        """Set the time sources and recalculate the transfer functions and C_l from them"""
        S = np.asfortranarray(S)
        call("cmb_adjoint", "setscalartimesources", self.results, S)
        self.results.power_spectra_from_transfer()

    def transfers(self):
        data = self.results.get_cmb_transfer_data()
        return np.array(data.delta_p_l_k), np.array(data.q)

    def scalar_cls(self):
        Cl = zeros(self.lmax - self.lmin + 1, self.ncl)
        call("cmb_adjoint", "getscalarcls", self.results, int_arg(self.lmin), int_arg(self.lmax), int_arg(self.ncl), Cl)
        return Cl

    def set_scalar_cls(self, Cl):
        Cl = np.asfortranarray(Cl)
        call("cmb_adjoint", "setscalarcls", self.results, int_arg(self.lmin), int_arg(self.lmax), int_arg(self.ncl), Cl)

    def cl_adjoint(self, Cl_bar):
        Cl_bar = np.asfortranarray(Cl_bar)
        Delta_bar = zeros(self.nsrc, self.nl, self.nq)
        P_bar = zeros(self.nq)
        scale_bar = ctypes.c_double()
        call(
            "cmb_adjoint",
            "scalarcladjoint",
            self.results,
            int_arg(self.lmin),
            int_arg(self.lmax),
            int_arg(self.ncl),
            Cl_bar,
            int_arg(self.nsrc),
            int_arg(self.nl),
            int_arg(self.nq),
            Delta_bar,
            P_bar,
            ctypes.byref(scale_bar),
        )
        return Delta_bar, P_bar

    def source_adjoint(self, Delta_bar):
        Delta_bar = np.asfortranarray(Delta_bar)
        S_bar = zeros(self.nk, self.nsrc, self.nt)
        call(
            "cmb_adjoint",
            "scalarsourceadjoint",
            self.results,
            int_arg(self.nsrc),
            int_arg(self.nl),
            int_arg(self.nq),
            Delta_bar,
            int_arg(self.nk),
            int_arg(self.nt),
            S_bar,
        )
        return S_bar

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

    def lensing_adjoint(self, lensed_bar):
        lensed_bar = np.asfortranarray(lensed_bar)
        Cl_bar = zeros(self.lmax - self.lmin + 1, 4)
        scale_bar = ctypes.c_double()
        call(
            "lensing",
            "lensclsadjoint",
            self.results,
            int_arg(self.lmin),
            int_arg(self.lmax_lensed),
            lensed_bar,
            int_arg(self.lmax),
            Cl_bar,
            ctypes.byref(scale_bar),
        )
        return Cl_bar


def get_results(nonlinear="NonLinear_none", **kwargs):
    pars = camb.set_params(
        H0=67.5,
        ombh2=0.022,
        omch2=0.12,
        tau=0.055,
        As=2e-9,
        ns=0.965,
        mnu=0.06,
        lmax=500,
        NonLinear=nonlinear,
        **kwargs,
    )
    results = camb.get_transfer_functions(pars, only_time_sources=True)
    results.power_spectra_from_transfer()
    return results


class AdjointTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.results = get_results("NonLinear_lens")
        cls.adjoint = Adjoint(cls.results)
        cls.sources = cls.adjoint.sources()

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
        Delta_bar, P_bar = a.cl_adjoint(weights)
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
            Cl_bar = a.lensing_adjoint(weights)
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

    def test_unsupported(self):
        results = get_results(omk=0.01)
        with self.assertRaisesRegex(camb.CAMBError, "flat"):
            Adjoint(results)


if __name__ == "__main__":
    unittest.main()
