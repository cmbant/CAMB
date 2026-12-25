# Wavenumber range of CMB integrals with lensing

With `DoLensing`, wavenumbers much larger than needed for the CMB are sampled for the lensing potential, and the Bessel integrals are
skipped above a maximum `q` at each `l` (the lensing potential then uses the Limber approximation). This was `3.6 max(850, l)/D`, where 850 is to always
include the CMB damping tail, and `D` was `tau_0` for flat and nearly-flat models, and `D_M` for other non-flat models.

- **Too low for `l` of 500 to 1200, especially in open models.** The damping tail is at a fixed physical wavenumber, and open models have `D_M` larger than the
  conformal distance. TT was up to 9e-4 too small at `l = 840` for `omk = 0.15` (3e-4 for `omk = 0.05`, 1.5e-4 for flat models), as also in 2.0.0.
- **Higher than needed at low `l`,** where the integrals are slowest as they include the longest range of time.

The limit is now `l/D_M + min(1600 + 5 l, 2300 + 0.4 l tau_0/D_M)/tau_0`, where `tau_0` is the conformal time today and `D_M` is evaluated at conformal distance `tau_0`.
The part added to `l/D_M` is multiplied by `AccuracyBoost*BessIntBoost`. The constants are chosen to neglect at most about 1e-4 of TT, as more accuracy than that costs time for
little benefit (`min(1900 + 5 l, 2600 + 1.2 l)` gives errors of 2e-5, but is 15% slower for non-flat models).
With redshift windows or custom sources the limit is the larger of this and the previous one, and primordial bispectra still use at least the previous range.

Maximum differences of unlensed TT from using a larger range (`BessIntBoost = 3`):

| `omk` | `l` | before | now |
|---|---|---|---|
| 0.5 | 300-900 | 4e-3 | 3e-5 |
| 0.15 | 300-900 | 9e-4 | 7e-5 |
| 0.05 | 300-900 | 3e-4 | 8e-5 |
| 0 | 300-900 | 2e-4 | 9e-5 |
| -0.05 | 300-900 | 1e-4 | 9e-5 |
| 0, -0.05 | 2-300 | 1e-5 | 5e-5 |

- EE and TE errors are much smaller. TT is within 1.3e-4 for 15 models with different densities, `H0`, `nnu`, `mnu`, `tau`, `ns` up to 1.05 and `omk` from -0.05 to 0.3, and also for
  isocurvature modes, running and `omk = -0.2`. It is within 2e-4 for `ns = 1.4`.
- The lensing potential for `L < 30` changes by up to 2e-4 in non-flat models (9e-5 in flat), from using the Limber approximation at smaller wavenumbers.
- The correlation of T with the lensing potential at `l > 1500` changes by up to 7e-4 of `sqrt(TT*PP)`, as part of it is from late-time ISW at much larger wavenumbers.
  This is much too small to be measured, but is a significant fraction of the correlation there (about 1e-3).

CPU time with one thread, for repeated calculations:

| `omk`, `lmax` | before | now |
|---|---|---|
| -0.05, 2500 | 1.12 s | 0.80 s |
| 0.05, 2500 | 0.66 s | 0.55 s |
| 0.15, 2500 | 1.12 s | 0.88 s |
| 0.15, 4500 | 1.29 s | 1.04 s |
| 0, 2500 | 0.143 s | 0.139 s |

The first calculation is faster by more, as fewer Bessel functions are tabulated: 0.71 rather than 1.62 s for `omk = 0.05` and `lmax = 4500`, and 0.24 rather than 0.30 s for flat.
`testUnlensedIndependentOfLensing` fails without this change.
