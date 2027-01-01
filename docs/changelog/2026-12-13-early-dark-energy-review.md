# Early dark energy correctness review and optimization

## Summary

Review of the early dark energy code (`TEarlyQuintessence` in `DarkEnergyQuintessence.f90`,
`TAxionEffectiveFluid` in `DarkEnergyFluid.f90`, and the Python wrappers). The scalar field equations
themselves were correct (the background was checked against an independent integration); the
problems were in the tables, the parameter search, derived outputs and input handling.

Timings below are for `n=3`, `theta_i=3.1`, `zc=1e4`, `fde_zc=0.1` with 4 threads.

| | before | after |
|---|---|---|
| background table points | 137662 | 5000 |
| background set-up (no thermo) | 103 ms | 8.5 ms |
| same for `zc=1e5` | 837 ms | 8.1 ms |
| `conformal_time(0)` | 10 ms | 0.17 ms |
| `set_params` with `thetastar` | 0.75 s | 0.06 s |
| `get_results`, lmax 2500 + P(k) to kmax=2 | 1.00 s | 0.62 s |

The same `get_results` call takes 0.42 s for LCDM.

## Problems fixed

- With `use_zc`, the fitted peak was only approximately at the requested values (`zc` off by 2e-5)
  because the search used a coarser integration than the final table, and the input `zc` and
  `fde_zc` were then overwritten by the values found. They are now inputs only, and are outputs
  only when `use_zc` is false.
- The `fde` array included the cosmological constant twice in the total density (giving 0.41 today)
  and its first element was never set.
- `get_dark_energy_rho_w` returned the density in internal units rather than relative to today
  (`BackgroundDensityAndPressure` ignored its `grhov` argument), and the density was zero rather
  than that of the frozen field before the start of the table.
- The table used a fixed step in `a` set by the fastest oscillation over the whole evolution, so
  its size grew with `zc` (1.5 million points for `zc=1e5`, 98 million for `zc=5e6`).
- The search for `f` and `m` (bounded NEWUOA minimization in a hard-coded box around the starting
  values) failed for `zc` below a few hundred, and with the Python default `theta_i=0` ran for about
  500 evaluations before failing. A helper for it used `stop`, ending the calling process.
- `ReadParams` read no model parameters, and `zc`, `fde_zc` had no default values, so the model
  could not be used from `.ini` files. All the settings can now be read (`EarlyQuintessence_n`,
  `_f`, `_m`, `_theta_i`, `_frac_lambda0`, `_use_zc`, `_zc`, `_fde_zc`, `_astart`,
  `_integrate_tol`, `_npoints`, `_min_steps_per_osc`, `_late_perturbation_tol`, `_DebugLevel`) and
  are written by the Python `write_ini`; the Python parameter object can also now be pickled
  (without the computed tables).
- Spline end conditions for the field tables assumed zero derivatives.
- `TAxionEffectiveFluid` with `fde_zc = 0` set `is_cosmological_constant` but still requested two
  perturbation equations, which were then written outside the perturbation array (heap corruption).
  `theta_i` outside (0, pi] gave NaN sound speeds and an unrelated error; it is now reported.

## Background table and parameter solution

`Evolve` integrates the field in `log a` with one Runge-Kutta call per table node, and is used both
for the search and to make the table, so the table has exactly the peak that was solved for. The
peak is the first maximum of `fde`: for `theta_i` very close to pi and `n <= 3` a later oscillation
can be slightly higher (2% for `n=2`, `theta_i=3.14159`). Each
log step is subdivided into equal steps in `a` only where needed for `min_steps_per_osc` samples
between turning points of the field. The peak of `fde` is located by golden-section search,
re-integrating from the bracketing node. Runge-Kutta steps can be longer
than the spacing of the table, which is then interpolated, with errors controlled by `integrate_tol`.

`MatchZcFde` solves for `(log f, log m)` by Newton iteration on `(log(fde_zc/(1-fde_zc)),
log(1+zc))` with a finite-difference Jacobian followed by Broyden updates and step limiting. If the
supplied starting values give no peak, or one far from that requested, it starts instead from a
guess with the field starting to roll at `zc` (effective mass, from `2V/phi^2`, of `3H(zc)`) and `f`
giving the requested density there, so the result does not depend on having reasonable starting
values. (Since 2027-01-01 it always starts from this guess, with an approximate analytic Jacobian, and the input `f`
and `m` are not used.) On a grid of 800 models with `n` of 2, 3, 4 and 6, `zc` from 1 to 5e6, `fde_zc` from 1e-8 to
0.999 and `theta_i` from 1e-3 to 3.14159, the solution is found for all but 24, which give an error:
21 with `fde_zc = 0.999` and three with `n=2`, `zc=5e6`, `theta_i=3.14159`.

## Late-time field perturbations

The field perturbation oscillates with frequency of at least `k` until today even when the early
dark energy density is negligible, which limited the time steps of the perturbation evolution
(about doubling the cost of the transfer functions relative to LCDM). In matter domination, once

    fde * (H_conformal^2 + a^2 |V''|) / k^2 < late_perturbation_tol / AccuracyBoost

(using the maximum of the left-hand side at all later times, with a safety factor of 300), the
perturbation is no longer evolved and the sub-horizon solution `k^2 dphi = -k z phi'` sourced by the
metric is used for the heat flux and density perturbation. Where `fde` itself is below 1% of the
tolerance at all later times the perturbations are neglected for all `k`. Simply dropping the
perturbations earlier is not accurate: the sourced part is needed to get the right growth of matter
perturbations on small scales (errors of 4e-3 in P(k) at `k/h=2` otherwise), and neglecting them on
large scales once `fde` is below the tolerance itself gave errors of up to 1e-4 at low multipoles.

The left-hand side is the instantaneous error in the total perturbations. The errors in the power
spectra accumulate over time, and for steep potentials were up to 100 times larger (with a safety
factor of 3, 7e-5 in P(k) and 5e-5 in TT for `n=6`, 2e-5 and 1e-5 for `n=4`, below 4e-6 for
`n=3`), which is the reason for the large safety factor: it costs 2 to 4% in run time for `n` of
2.6 or more. (The default tolerance was changed to `1e-5` on 2027-01-01, with differences below the other
numerical errors.)

With `late_perturbation_tol = 1e-6`, differences from evolving the perturbations
throughout (`late_perturbation_tol = 0`) for 11 models with `n` from 2 to 6, `theta_i` from 0.5 to
3.1, `zc` from 50 to 1e5 and `fde_zc` from 0.03 to 0.5 (lmax 2500, P(k) at `z=0`):

| | typical | worst cases |
|---|---|---|
| lensed TT, EE; TE/sqrt(TT EE) | 1e-9 to 4e-8 | 7e-7 (`n=6`, `zc=1e5`, `fde_zc=0.5`) |
| lensing potential | 1e-8 to 5e-7 | 4e-6 (same model) |
| P(k) to `k/h=2` | 2e-7 to 2e-6 | 5e-6 (`zc=50`); 1.4e-4 (`n=6`, `zc=1e5`, `fde_zc=0.5`) |

The run time is 33 to 43% lower for `n` of 2.6 or more. For `n=2` the field dilutes like matter, so
the approximation applies later or not at all (0 to 20% lower). For the extreme `n=6`, `zc=1e5`,
`fde_zc=0.5` model the P(k) difference is at isolated `k` and only decreases for much smaller
tolerances (4e-6 at 1e-10); the cause was not identified.

Results for the test models with the old and new code agree to better than 1e-5, apart from the
solved `m` (4e-5, from the more accurate peak) and the numerically unstable `n=2.5` case below.

## Conformal time integration

Much of the remaining background time was in the conformal time integral, which is now integrated
in sections of scale factor for all models; see `2026-12-13-conformal-time-sections.md`. The timings
above include that change.

## Early dark energy remaining today

The field potential is added to `frac_lambda0` times the cosmological constant density, which is set
from the input `H0` as if the field had no density today. Any field energy left at `a=1` therefore
makes `H(z=0)` larger than the input `H0`, by about half the field density in units of the critical
density (exactly, `H(z=0)/H0 = sqrt(1 + (rho_field + (frac_lambda0 - 1) rho_Lambda)/rho_crit)`, which
is what is checked, so `frac_lambda0 < 1` can compensate). That is
negligible for the usual `n >= 3` and `zc` of thousands (2e-7 for `n=3`, `zc=3000`, `fde_zc=0.1`),
but not for low `zc` or `n < 3`: with `fde_zc=0.1` and `H0=70` the change is 2.3e-4 for `n=3`,
`zc=20`, 4.5e-3 for `n=3`, `zc=1`, 1.3e-3 for `n=2`, `zc=10`, and 1.4e-2 for `n=1`, `zc=1000`. The
initialization now prints a warning (when Fortran warnings are on) if the change is above 1e-4, and
gives an error above 1e-2. The estimate agrees with `hubble_parameter(0)` to the digits printed (for
`n=1`, `zc=1000` with `frac_lambda0 = 0.96` both give -2.53e-4).

## Known limitations

- Potentials with `n` close to 2 have unstable (resonant) field perturbations for large
  initial angles; `n=2`, `theta_i=3.1` fails in the transfer functions. (Since 2027-01-01 the time steps resolve the
  field oscillations for all `n`. Before, tiny changes of `theta_i` could change the lensing potential by a factor of two or more for
  `n < 2`, and results for `n=2.5` were not stable at low multipoles. Results are still unstable for smaller `n`, so
  perturbations for `n < 1.8` are an error.)
- For `n=2` the potential is quartic near the minimum, so the field oscillates with a constant conformal
  frequency `omega` and stays in resonance with perturbations at `k` of about `1.45` to `1.55 omega`. For
  `zc=3000`, `theta_i=2.8` these (`k` of 0.063 to 0.067/Mpc) grow by about 4e10 between `z=1000` and
  today, so would be non-linear. The default `k` sampling mostly misses the narrow peak: with
  `fde_zc=0.01`, TT at `L=30` is 4% above LCDM, but 4 times larger with `SourcekAccuracyBoost=3`. TT at
  `L=1000` is not affected. The growth is larger for higher `zc`, where it also affects `n` of 1.9 and 2.1, and
  not significant for `zc=1000`, or for `zc=3000` with `theta_i` of 1 or 2. Added 2026-12-24: a
  warning is printed if `n` is within 0.15 of 2 (when Fortran warnings are on).
- For `n < 2` the field keeps oscillating ever faster in `a` and does not dilute quickly, so the
  table is large (6e5 points for `n=1`, `zc=1000`), there is an error if it would need more than
  5e6 points (`n=1` with `zc` of 5000 or more), and the default `min_steps_per_osc = 10` is not
  enough for the late-time density: for `n=1`, `zc=1000` the field density today is 28% low (1% low
  with 20 steps, converged with 40). The old code used a fixed step that did not resolve the late
  oscillations at all, giving nonsense there (`H0` of 266 rather than 71 km/s/Mpc for that model)
  without an error. For `n=2` the same effect is 1% of a density fraction below 1e-4.
- Other quintessence models have time steps of at most 20 Mpc at all times, in case the field oscillates.
  `EarlyQuintessence` instead limits them using the oscillation rate (`MaxRelaxationRate`). (For dark energy fluids the sound speed is now
  limited instead, see [2026-12-24-profile-speedups.md](2026-12-24-profile-speedups.md).)
