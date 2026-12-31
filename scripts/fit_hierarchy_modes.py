"""
Fit the constants used to truncate the scalar photon, polarization and neutrino hierarchies (tail_modes_T, tail_modes_E,
tail_curv_T and tail_curv_E in fortran/equations.f90, see docs/changelog/2026-12-23-hierarchy-closure.md).

In flat space without scattering, with x = k*tau, the hierarchy is

    F_l' = l/(2l+1) F_{l-1} - c_l F_{l+1}

with c_l = (l+1)/(2l+1) for the intensity and neutrinos, and c_l = (l+3)(l-1)/((l+1)(2l+1)) for polarization (l >= 2). It is kept
for l <= 3, with F_4 = Re sum_j u_j and u_j' = p_j u_j + r_j F_3. The complex constants p_j and r_j are fitted to make the response
of the l <= 3 multipoles to sources at l <= 2 the same as for an infinite hierarchy, for all x up to 500 (up to 100
for 2 or 3 intensity modes, which are mainly for neutrinos: these only use them for x up to about 41). Both the response to
instantaneous sources and its integral (for slowly varying sources) are fitted, minimizing approximately the largest error.
The starting point is a rational approximation (AAA) of the Laplace transform of the response of F_4 to F_3.

With curvature K, c_l is multiplied by 1 - eps*l*(l+2) with eps = K/k^2. This does not depend on time, so there is still a set
of modes for each k. The constants are taken to be quadratic in u = eps/(1 + 4|eps|), starting from the values for flat space
in equations.f90, and are fitted for all k*R together, where R is the curvature radius. The response is to times tau with
tau/R < 1 (closed) or 1.5 (open). For photons times above 0.6 have a low weight, as only times between recombination and
reionization are important.
Modes that would grow are penalized. The very lowest k*R also have a low weight, as they hardly evolve.

Usage: python fit_hierarchy_modes.py T|E number_of_modes [curved]
(needs scipy 1.15 or later; takes up to a minute or so, or several minutes with curvature)
"""

import re
import sys
import warnings
from pathlib import Path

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


class CurvedResponse:
    """Exact response for one k, with nu = q*R and K = 1 or -1, where k^2 R^2 = nu^2 - K"""

    def __init__(self, kind, nu, K, x_max=250, late_weight=0.05):
        self.sources = [2] if kind == "E" else [0, 1, 2]
        self.outputs = [2, 3] if kind == "E" else [0, 1, 2, 3]
        self.weight = min(1, max(nu, 1) / 12)
        self.eps = K / (nu**2 - K)
        k = np.sqrt(nu**2 - K)
        self.xs = np.arange(int(min(x_max, (1 if K == 1 else 1.5) * k) / dx) + 1) * dx
        lmax = int(self.xs[-1] * 1.3 + 60)
        if K == 1:
            lmax = min(lmax, max(nu - 1, 3))  # l = nu - 1 is the last multipole of a closed mode
        ls = np.arange(lmax + 1)
        self.down, self.up = couplings(kind, lmax)
        self.up = self.up * np.maximum(1 - self.eps * ls * (ls + 2), 0)
        step = expm((np.diag(self.down[1:], -1) - np.diag(self.up[:-1], 1)) * dx)
        response = np.eye(lmax + 1)[:, self.sources]
        exact = [response[self.outputs]]
        for _ in self.xs[1:]:
            response = step @ response
            exact.append(response[self.outputs])
        self.exact = np.array(exact)
        self.time_weight = np.where(self.xs < 0.6 * k, 1, late_weight)[:, None, None]

    matrix = ModeFit.matrix
    response = ModeFit.response

    def errors(self, modes):
        diff = self.response(modes[:, 0] + 1j * modes[:, 1], modes[:, 2] + 1j * modes[:, 3]) - self.exact
        errors = np.array([diff, 0.1 * dx * np.cumsum(diff, axis=0)])
        return self.weight * (self.time_weight * errors).ravel()


def flat_modes(kind, n):
    source = (Path(__file__).parents[1] / "fortran" / "equations.f90").read_text()
    table = source[source.index(f"tail_modes_{kind}(4") :]
    values = re.findall(r"(-?\d+\.\d+)_dl", table[: table.index("[4,")])
    return np.array(values, dtype=float).reshape(-1, 4)[n * (n - 1) // 2 - 1 :][:n]


def fit_curved(kind, n, max_nfev=40):
    flat = flat_modes(kind, n)
    options = {"x_max": 100, "late_weight": 1} if kind == "T" and n <= 3 else {}
    cases = [CurvedResponse(kind, nu, 1, **options) for nu in (5, 6, 8, 10, 14, 20, 35, 70, 150, 400)]
    cases += [CurvedResponse(kind, nu, -1, **options) for nu in (1, 2, 3.5, 6, 10, 20, 40, 80, 200)]
    first = cases[0].sources[0]
    scale_u = max(abs(case.eps / (1 + 4 * abs(case.eps))) for case in cases)

    def modes(params, eps):
        u = eps / (1 + 4 * abs(eps)) / scale_u
        return flat + sum(par * u**i for i, par in enumerate(params.reshape(2, n, 4), 1))

    stable = [CurvedResponse(kind, nu, 1) for nu in (3, 4, 5, 6, 8, 10, 14, 20, 35, 70, 150)]
    stable += [CurvedResponse(kind, nu, -1) for nu in (0.1, 1, 2, 3, 4, 5, 6, 8, 10, 14, 20, 35, 70, 150)]

    def growth(params):
        # growth over times up to pi*R for the modes alone, and with the l <= 3 multipoles
        out = []
        for case in stable:
            m = modes(params, case.eps)
            mat = case.matrix(m[:, 0] + 1j * m[:, 1], m[:, 2] + 1j * m[:, 3])[first:, first:]
            rates = np.array([m[:, 0].max() + 1e-3, np.linalg.eigvals(mat).real.max()])
            out.append(np.maximum(rates, 0) * np.pi / np.sqrt(abs(case.eps)))
        return 0.003 * np.concatenate(out)

    def errors(params):
        return [case.errors(modes(params, case.eps)) for case in cases] + [growth(params)]

    params = np.zeros(8 * n)
    best, best_error = params, np.inf
    for power in (1, 1, 1, 2, 3):
        scale = np.abs(np.concatenate(errors(params))).max()

        def residuals(params, scale=scale, power=power):
            err = np.concatenate(errors(params)) / scale
            return np.nan_to_num(np.clip(np.sign(err) * np.abs(err) ** power, -1e6, 1e6), nan=1e6)

        params = least_squares(residuals, params, max_nfev=max_nfev, x_scale=0.1, xtol=1e-9, ftol=1e-9).x
        error = np.abs(np.concatenate(errors(params))).max()
        if error < best_error:
            best, best_error = params, error
    print(f"! largest weighted error {best_error:.1e}")
    return np.concatenate([best.reshape(2, n, 4)[i] / scale_u ** (i + 1) for i in (0, 1)], axis=1)


if __name__ == "__main__":
    warnings.filterwarnings("ignore")  # overflows for unstable trial parameters, and AAA not converging at fixed order
    kind, n = sys.argv[1], int(sys.argv[2])
    if len(sys.argv) > 3:
        for row in fit_curved(kind, n):
            print(", ".join([f"{value:.5f}_dl" for value in row[:4]] + [f"{value:.3f}_dl" for value in row[4:]]))
        sys.exit()
    fitter = ModeFit(kind, x_max=100 if kind == "T" and n <= 3 else 500)
    p, r = fitter.fit(n)
    error = np.abs(fitter.response(p, r) - fitter.exact).max()
    first = fitter.sources[0]  # polarization starts at l = 2
    growth = np.linalg.eigvals(fitter.matrix(p, r)[first:, first:]).real.max()
    print(f"! largest error {error:.1e}, largest growth rate {growth:.1e}")
    for pj, rj in zip(p, r):
        print(", ".join(f"{value:.8f}_dl" for value in (pj.real, pj.imag, rj.real, rj.imag)))
