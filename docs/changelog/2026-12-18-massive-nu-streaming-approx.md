# Massive-Neutrino Free-Streaming Approximation

## Summary

At late times, on scales inside the neutrino free-streaming scale, the scalar
evolution no longer integrates the massive-neutrino momentum hierarchies. The
neutrino density is instead the linear response to the gravitational potential,
evolved with two relaxation variables per mass eigenstate. This is the massive
analogue of the radiation-streaming approximation already used for photons and
massless neutrinos (`DoLateRadTruncation`).

Before this change the full hierarchy (3 momenta, `l <= 4`) was evolved to the end
for every mode above `k ~ 0.02/Mpc`: the existing velocity-moment approximation
(`MassiveNuApprox`) is only valid, and only switched on, when neutrinos are
non-relativistic before the mode is far inside the horizon. At high `k` those
hierarchies were the only remaining oscillating variables and limited the step size,
accounting for nearly half of all derivative evaluations in a default run.

## Approximation

The derivation, gauge transformation, switching and accuracy are written up in
`massive_nu_streaming_approximation.tex`.

Once the initial perturbation has free-streamed away, the Newtonian-gauge density of
collisionless particles is the linear response to the potential history. For
non-relativistic thermal neutrinos, in terms of `ds = dtau/a`,

`delta_nu(s) = int dx g(x) [R X](s - x m/k)`,

where `-X = -dgrho_N/(2 k^2)` is the potential, `R = int dq q eps^3 (-df/dq)/(rho a^4)`
is the static response (4 for relativistic neutrinos, `(a m/T)^2 ln2/1.803` when
non-relativistic; tabulated once), and `g(x) = x F(x)/int x F dx` with
`F(x) = <sin(q x)/(q x)>` averaged over the Fermi-Dirac distribution.

- The kernel is approximated by two exponentials (fitted to its Laplace transform,
  better than 1% for growth times longer than half the free-streaming time), giving
  two relaxation equations per eigenstate, `Y_j' = (k b_j/(a m)) (R X - Y_j)`,
  with `delta_nu = sum_j w_j Y_j`. There are no tuned parameters.
- The heat flux follows from the continuity equation, `-delta_nu'/k`; anisotropic
  stress is neglected.
- Synchronous gauge: `delta_nu` gains `3 H (1 + w) z/k` and the heat flux `-(1 + w) z`,
  with `z` solved consistently with the neutrino contribution to the density.
- At the switch `Y_1, Y_2` are set from the hierarchy so that the density and heat
  flux are continuous (density only where the rate limit below makes the two rates
  nearly equal).
- At high `k` the relaxation is fast (and would be stiff). Rates above `100 H` are
  limited to that value, relaxing towards a target advanced in time so that the
  quasi-static solution is unchanged to first order; the cost does not grow with `k`.

It is used when `DoLateRadTruncation` is set, for `k tau0 > m/T_nu` of the heaviest
state (`k > 0.025/Mpc` for a 0.06 eV state), from `k tau = 100` once the
massless-neutrino hierarchy has been dropped and `a m/T_nu > 1` for the lightest
state. The `k` and `k tau` thresholds scale with `AccuracyBoost*TimeSwitchBoost`.
The source `X` includes only matter (and baryon velocity), so the approximation is
not used when the dark energy can cluster on these scales (models for which
`assume_scale_indep_lowz_growth` is false, e.g. a fluid with low sound speed);
the hierarchy is kept as before.

An earlier version of this approximation (never released) used the static response with
a calibrated lag factor for `k > 0.4/Mpc` only; it was accurate to about 3% at late
times but not at high redshift or lower `k`.

## Validation

Neutrino transfer function against a deep hierarchy (`lAccuracyBoost = 3`,
`neutrino_q_boost = 5`, no late-time truncation), which is itself converged to about
0.3-1% (increasing with `k`):

| Model | `k` range (1/Mpc) | `z = 0-5` | `z = 100` |
| --- | --- | --- | --- |
| `mnu = 0.06` | 0.03 - 0.2 | 0.2 - 0.8% | 0.5 - 4% |
| `mnu = 0.06` | 0.5 - 4 | 1.2 - 2.6% | 1 - 6% |
| `mnu = 0.3`, 3 degenerate | 0.05 - 4 | 0.1 - 2.4% | 1.5 - 3% |
| `mnu = 1`, 3 degenerate | 0.2 - 4 | 0.1 - 1.5% | 0.5 - 2% |

The differences at high `k` are in the direction in which the reference is still
converging. For comparison the default hierarchy (used below the switching scale, and
everywhere before this change) is 3-18% low over `k = 0.01-0.5/Mpc`, so the neutrino
transfer function still steps by several percent in `k` where the approximation starts;
that step is the error of the default hierarchy.

Lensed `lmax = 4000` with matter power to `kmax = 5`, against the full default
hierarchy (`MassiveNuMethod = Nu_int`) with otherwise identical settings:

| Model | TT | EE | lens PP | P_tot(k) |
| --- | --- | --- | --- | --- |
| `mnu = 0.06` | 1e-5 | 6e-6 | 6e-5 | 2e-5 |
| `mnu = 0.1` normal hierarchy | 2e-5 | 7e-6 | 7e-5 | 3e-5 |
| `mnu = 0.3`, 3 degenerate | 4e-5 | 4e-5 | 3.5e-4 | 1.6e-4 |
| `mnu = 1`, 3 degenerate | 4e-5 | 2e-5 | 2.5e-4 | 1.4e-4 |

Most of the larger differences for heavy masses are improvements: at `lAccuracyBoost = 3`
against a deep-hierarchy reference the same runs differ by no more than runs that keep
the hierarchy to much higher `k` (lens PP 1.3e-4, total matter 1e-4, set by the
momentum sampling of the hierarchy before the switch).

Single-thread run times against the full hierarchy for `mnu = 0.06`: lensed `lmax = 4000`
0.74s against 0.85s (1.22s against 1.65s with matter power to `kmax = 10`), and transfer
functions only to `kmax = 100` 1.6s against 3.1s. Run times are the same as with the
earlier static form.

The approximation is not used with `MassiveNuMethod = Nu_int` or when
`accurate_massive_neutrino_transfers` is set.

## Limitations

The kernel assumes non-relativistic neutrinos whose initial perturbation has
free-streamed away. Just after the switch, while `a m/T_nu` is 1-2 (`z` of about
200-350 for a 0.06 eV state), the neutrino transfer function can be off by up to
about 20% for a short time around `k = 0.1-0.2/Mpc`, partly because the 3-momentum
hierarchy it starts from is itself noisy there. Neutrinos contribute negligibly to
the total perturbation at those redshifts (total matter and CMB differences are in
the tables above), but use `MassiveNuMethod = Nu_int` if the neutrino transfer
function itself is needed to percent accuracy at `z > 100`.
