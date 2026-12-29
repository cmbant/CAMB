# Late-Time Massive Neutrinos as a Fluid

## Summary

Once a mass eigenstate has `a m/T_nu > 2` and a mode has `k tau > 90`, or `a m/T_nu > 6` and
`k tau > 30` (later for masses above 0.1 eV, and 200 if still relativistic), its momentum hierarchy is replaced by a fluid with four variables
(density, pressure, heat flux and anisotropic stress), at all `k` and for all models. This one
scheme replaces

- `MassiveNuApprox`, the truncated velocity expansion used at `k < 0.02/Mpc`;
- the two-exponential free-streaming response used at `k > 0.025/Mpc` (December 2026,
  #240 and #244, never in a release);
- the momentum hierarchy that was evolved to `z = 0` between them, and at all higher `k`
  if any eigenstate was still nearly relativistic or the dark energy could cluster.

The derivation, closure coefficients, and full accuracy tables are in
[perturbation_approximations.tex](perturbation_approximations.tex) ([pdf](perturbation_approximations.pdf)).

## Method

The equations are the velocity moments of the Boltzmann equation, as in
[astro-ph/0203507](https://arxiv.org/abs/astro-ph/0203507), but instead of truncating at the
third moment the stresses relax on the free-streaming time to their values in a static
potential. The two free numbers in the closure are fixed by the exact linear response of
a collisionless Fermi-Dirac gas, which is then reproduced to 0.3% for any ratio of the
free-streaming and expansion times. This is a dynamical version of the scale-dependent sound
speed used by the fluid of [arXiv:2610.40275](https://arxiv.org/abs/2610.40275).

- The variables are in the CDM frame, like all others, and the potential does not appear.
  Neutrinos respond to everything that sources the metric, so nothing special is needed for dark
  energy, curvature or radiation.
- Eigenstates switch independently; the switch is just an integral over momentum.
- Where relaxation is over 300 times faster than the expansion (high `k`, when the neutrino
  density perturbation is tiny) the evolution changes continuously to the static response, so the
  equations are not stiff. (Now where it is over 50 times faster, and including the lag behind the static response.)

## Results

Maximum error of `delta_nu/delta_cdm` against a direct line-of-sight solution of the
Boltzmann equation, for `k = 0.001-0.5/Mpc` (0.3 for the normal hierarchy):

| Model | `z = 0` | `z = 1` | `z = 5` | before: `z = 0` | `z = 1` | `z = 5` |
| --- | --- | --- | --- | --- | --- | --- |
| `mnu = 0.06` | 0.14% | 0.19% | 0.8% | 2.4% | 3.4% | 5.8% |
| `mnu = 0.1` normal hierarchy | 0.13% | 0.26% | 0.8% | 2.8% | 3.8% | 5.9% |
| `mnu = 0.3`, 3 degenerate | 0.18% | 0.17% | 0.25% | 1.9% | 2.9% | 5.1% |
| `mnu = 1`, 3 degenerate | 0.10% | 0.12% | 0.12% | 0.35% | 0.38% | 0.39% |

There is no longer a step in the neutrino transfer function at the `k` where one approximation
changed to another. There are larger errors before the switch (up to about 5% at `z < 100`), from
the momentum sampling of the hierarchy.

- CMB spectra and total matter are as accurate as before (limited by other approximations).
  The lensing potential at `L < 100` improves from 0.8e-4 to 0.2e-4 for `mnu = 0.06`, and from
  4.7e-4 to 1.1e-4 for `mnu = 0.3` (3 degenerate).
- For heavier neutrinos the total matter differs from the full hierarchy by 2e-4 for `mnu = 3`
  (3 degenerate), 2e-4 for a single 6 eV eigenstate, 6e-4 for `mnu = 10` (3 degenerate),
  and less than 1e-4 for a warm relic making up nearly all of the dark matter.
- Run times (single thread) are the same as before or up to 8% faster. Compared with the full
  hierarchy for `mnu = 0.06`, lensed `lmax = 4000` is 14% faster, and transfer functions to
  `kmax = 10` (100) are 1.6 (1.8) times faster.
- `accurate_massive_neutrinos` now also uses the fluid, as it is more accurate than the
  hierarchy with that setting. With `Nu_int`, the setting now also applies where the massless
  neutrino hierarchy is dropped early (it was ignored there): the hierarchy is then within about
  1.5% of the fluid at `z = 0` for `k < 0.5/Mpc`, rather than up to 5% low for `mnu = 0.06` and
  12% for the normal hierarchy.

`MassiveNuMethod = "Nu_int"` (`massive_nu_approx = 0`) still evolves the momentum hierarchy to
`z = 0`. The other values are all equivalent. The closure error does not decrease with
`AccuracyBoost`, although it is used later. `Nu_int` can be used to check it: with
`accurate_massive_neutrinos` and `neutrino_q_boost = 5`, the neutrino density for `mnu = 0.06` agrees
with the fluid to 1.1% at `z <= 1` and `k < 0.5/Mpc` for `lAccuracyBoost = 2`, and 0.3% for 4
(without `accurate_massive_neutrinos` it is up to 8% low for 2).
