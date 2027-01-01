"""
Fit the constants used to truncate the scalar photon, polarization and neutrino hierarchies (tail_T3 etc.
for intensity and neutrinos, and tail_E3 and tail_E4 for polarization, in fortran/equations.f90, see
docs/changelog/2026-12-23-hierarchy-closure.md).

In flat space without scattering, with x = k*tau, the hierarchy is

    F_l' = l/(2l+1) F_{l-1} - c_l F_{l+1}

with c_l = (l+1)/(2l+1) for the intensity and neutrinos, and c_l = (l+3)(l-1)/((l+1)(2l+1)) for polarization (l >= 2). It is kept
for l <= 3, with F_4 = Re sum_j u_j and u_j' = p_j u_j + r_j F_3. The complex constants p_j and r_j are fitted to make the response
of the l <= 3 multipoles to sources at l <= 2 the same as for an infinite hierarchy, for all x up to 500 (up to 100
for up to 4 intensity modes, which are for neutrinos: these only use them for x up to about 41, or 82 with 4).
Both the response to instantaneous sources and its integral (for slowly varying sources) are fitted, minimizing
approximately the largest error.
The starting point is a rational approximation (AAA) of the Laplace transform of the response of F_4 to F_3.

Usage: python fit_hierarchy_modes.py T|E number_of_modes   (needs scipy 1.15 or later; takes up to a minute or so)
"""

import sys
import warnings

import numpy as np
from scipy.interpolate import AAA
from scipy.linalg import expm
from scipy.optimize import least_squares

dx = 0.5


def couplings(kind, lmax):
    ls = np.arange(lmax + 1.0)
    down = ls / (2 * ls + 1)
    up = (ls + 1) / (2 * ls + 1)
    if kind == "E":
        down[:3] = 0
        up = np.where(ls >= 2, (ls + 3) * (ls - 1) / ((ls + 1) * (2 * ls + 1)), 0)
    return down, up


class ModeFit:
    def __init__(self, kind, x_max):
        self.sources = [2] if kind == "E" else [0, 1, 2]
        self.outputs = [2, 3] if kind == "E" else [0, 1, 2, 3]
        self.xs = np.arange(int(x_max / dx) + 1) * dx
        self.down, self.up = couplings(kind, 8000)

        # numerically exact response, from a hierarchy too long for reflections to return by x_max
        lmax = 700
        step = expm((np.diag(self.down[1 : lmax + 1], -1) - np.diag(self.up[:lmax], 1)) * dx)
        response = np.eye(lmax + 1)[:, self.sources]
        exact = [response[self.outputs]]
        for _ in self.xs[1:]:
            response = step @ response
            exact.append(response[self.outputs])
        self.exact = np.array(exact)

    def matrix(self, p, r):
        n = 4 + 2 * len(p)
        mat = np.zeros((n, n), dtype=complex)
        mat[:4, :4] = np.diag(self.down[1:4], -1) - np.diag(self.up[:3], 1)
        modes = np.arange(4, n)
        mat[modes, modes] = np.r_[p, p.conj()]
        mat[modes, 3] = 1
        mat[3, modes] = -self.up[3] * np.r_[r, r.conj()] / 2
        return mat

    def response(self, p, r):
        w, v = np.linalg.eig(self.matrix(p, r))
        inv = np.linalg.inv(v)[:, self.sources]
        return np.einsum("ij,xj,jk->xik", v[self.outputs], np.exp(np.outer(self.xs, w)), inv).real

    @staticmethod
    def unpack(params):
        log_damping, freq, r_re, r_im = params.reshape(4, -1)
        return -np.exp(log_damping) + 1j * freq, r_re + 1j * r_im

    def errors(self, params):
        diff = self.response(*self.unpack(params)) - self.exact
        return np.concatenate([diff.ravel(), 0.1 * dx * np.cumsum(diff, axis=0).ravel()])

    def start(self, n, sigma):
        d = np.logspace(-3.5, 0, 50)
        w = np.unique(np.r_[1 - d, 1 + d, 1 + np.logspace(0, 1.5, 20)])
        w = w[w > 0]
        s = sigma + 1j * np.r_[-w[::-1], w]
        transfer = np.zeros_like(s)
        for ell in range(8000, 3, -1):
            transfer = self.down[ell] / (s + self.up[ell] * transfer)
        poles = AAA(s, transfer, max_terms=2 * n + 1, rtol=0, clean_up=False).poles()
        p = poles[np.argsort(-poles.imag)][:n]
        p = np.minimum(p.real, -3e-3) + 1j * np.maximum(np.abs(p.imag), 0.05)
        plus, minus = 1 / (s[:, None] - p), 1 / (s[:, None] - p.conj())
        basis = np.c_[plus + minus, 1j * (plus - minus)] / 2 / np.abs(transfer)[:, None]
        target = transfer / np.abs(transfer)
        r = np.linalg.lstsq(np.r_[basis.real, basis.imag], np.r_[target.real, target.imag], rcond=None)[0]
        return np.r_[np.log(-p.real), p.imag, r]

    def fit(self, n):
        best, best_error = None, np.inf
        for sigma in (1 / 20, 1 / 50, 1 / 100, 1 / 200, 1 / 400):
            params = self.start(n, sigma)
            for power in (1, 1, 2, 3):  # approach the minimum of the largest error
                scale = np.abs(self.errors(params)).max()
                scale = min(scale, 1) if np.isfinite(scale) else 1

                def residuals(params, scale=scale, power=power):
                    err = self.errors(params) / scale
                    return np.nan_to_num(np.clip(np.sign(err) * np.abs(err) ** power, -1e6, 1e6), nan=1e6)

                try:
                    params = least_squares(residuals, params, max_nfev=40, x_scale=0.1, xtol=1e-10, ftol=1e-10).x
                except (ValueError, np.linalg.LinAlgError):
                    break
            error = np.abs(self.errors(params)).max()
            if error < best_error:
                best, best_error = params, error
        p, r = self.unpack(best)
        order = np.argsort(p.real)
        return p[order], r[order]


if __name__ == "__main__":
    warnings.filterwarnings("ignore")  # overflows for unstable trial parameters, and AAA not converging at fixed order
    kind, n = sys.argv[1], int(sys.argv[2])
    fitter = ModeFit(kind, x_max=100 if kind == "T" and n <= 4 else 500)
    p, r = fitter.fit(n)
    error = np.abs(fitter.response(p, r) - fitter.exact).max()
    first = fitter.sources[0]  # polarization starts at l = 2
    growth = np.linalg.eigvals(fitter.matrix(p, r)[first:, first:]).real.max()
    print(f"! largest error {error:.1e}, largest growth rate {growth:.1e}")
    for pj, rj in zip(p, r):
        print(", ".join(f"{value:.8f}_dl" for value in (pj.real, pj.imag, rj.real, rj.imag)))
