# Massive-Neutrino Free-Streaming Approximation

## Summary

At late times, on scales far below the neutrino free-streaming scale, the scalar
evolution no longer integrates the massive-neutrino momentum hierarchies. The
neutrino density and heat flux are instead set algebraically from the potential of
the other matter, the massive analogue of the radiation-streaming approximation
already used for photons and massless neutrinos (`DoLateRadTruncation`).

Before this change the full hierarchy (3 momenta, `l <= 4`) was evolved to the end
for every mode above `k ~ 0.02/Mpc`: the existing velocity-moment approximation
(`MassiveNuApprox`) is only valid, and only switched on, when neutrinos are
non-relativistic before the mode is far inside the horizon. At high `k` those
hierarchies were the only remaining oscillating variables and limited the step size,
accounting for nearly half of all derivative evaluations in a default run.

## Approximation

For `k` much larger than the free-streaming wavenumber the distribution is the static
response to the Newtonian potential `psi = -dgrho/(2 k^2)`:

- Newtonian gauge: `delta_nu = -R psi`, no heat flux or anisotropic stress, with
  `R = int dq q eps^3 (-df/dq) / (rho a^4)`, which is 4 for relativistic neutrinos
  and `(a m/T)^2 ln2 / 1.803` when non-relativistic. `R` is obtained from a small
  table of `int dq sqrt(q^2 + (am)^2) f(q)` built once.
- The slowest neutrinos lag the static limit. This is included to first order as
  `R -> R/(1 + c k_fs/k)^2`, where `(k_fs/k)^2` is the static `delta_nu/delta_cb` and
  `c = 1.45` (`nu_stream_lag`) is calibrated against the full hierarchy.
- Synchronous gauge: `delta_nu` gains `3 H (1 + w) z/k` and the heat flux is
  `-(1 + w) z`.

It is used when `DoLateRadTruncation` is set, for
`k tau0 > 15 (m/T_nu) max(1, m/(600 T_nu))^(1/2)` (`k > 0.4/Mpc` for a 0.06 eV state),
from `k tau = 100` once the massless-neutrino hierarchy has been dropped. Both
thresholds scale with `AccuracyBoost*TimeSwitchBoost`.

## Validation

Lensed `lmax = 4000` run with matter power to `kmax = 10`, single thread, comparing
the approximation to the full hierarchy with otherwise identical settings:

| Model | ODE time | TT | EE | lens PP | P_tot(k) |
| --- | --- | --- | --- | --- | --- |
| `mnu = 0.06` | -21% | 2e-6 | 6e-7 | 1.4e-5 | 5.5e-5 |
| `mnu = 0.02` | -35% | 2e-6 | 8e-7 | 8e-6 | 2e-5 |
| `mnu = 0.12` inverted | -37% | 4e-6 | 3e-6 | 4e-5 | 1.3e-4 |
| `mnu = 0.3`, 3 degenerate | -15% | 3e-6 | 8e-7 | 3e-5 | 2.4e-4 |
| `omk = -0.05` / `+0.05` | -23% / -18% | 3e-6 | 1e-6 | 1.5e-5 | 6e-5 |
| `w0wa` PPF | -21% | 2e-6 | 7e-7 | 1.5e-5 | 5e-5 |
| `AccuracyBoost = 2` | -19% | 3e-8 | 8e-9 | 4e-7 | 8e-6 |

Without the matter power request the default run's ODE time falls by 23%. Fluid dark
energy and neutrino masses above about 0.3 eV per state see little change in speed
(for the latter the approximation only applies at `k` of several per Mpc).

Against runs with `accurate_massive_neutrinos`, the total-matter, CDM, Weyl and
velocity transfer functions are as close as, or closer than, with the full default
hierarchy at high `k` (amplitude differences of 1e-5 to 1e-4 for `mnu` from 0.06 to
3 eV), and at most about 1e-4 different just above the switching scale.

The neutrino transfer function itself changes visibly where the approximation is
used, and is more accurate. The default 3-momentum hierarchy gives `delta_nu` 13-23%
low for `k > 0.3/Mpc` (`mnu = 0.06`) compared to converged high-accuracy runs; the
approximation is within about 3% for `0 <= z <= 20`.

The approximation is not used with `MassiveNuMethod = Nu_int` or when
`accurate_massive_neutrino_transfers` is set. Where it starts (in `k`) the neutrino
transfer function steps by 1-3% relative to a converged hierarchy at `z <= 20` (more
relative to the default hierarchy, which is less accurate there), and at high redshift
(`z` of several hundred) the small oscillating early-time neutrino perturbation is not
reproduced; the total matter changes by less than 1e-4.
