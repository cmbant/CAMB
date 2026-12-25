# Wavenumber range of CMB integrals with lensing

With `DoLensing`, wavenumbers much larger than needed for the CMB are sampled for the lensing potential, and the Bessel integrals are
skipped above a maximum `q` at each `l` (the lensing potential then uses the Limber approximation). This was `3.6 max(850, l)/D`, where 850 is to always
include the CMB damping tail, and `D` was `tau_0` for flat and nearly-flat models, and `D_M` for other non-flat models.

- **Too low for `l` of 500 to 1200, especially in open models.** The damping tail is at a fixed physical wavenumber, and open models have `D_M` larger than the
  conformal distance. TT was up to 9e-4 too small at `l = 840` for `omk = 0.15` (3e-4 for `omk = 0.05`, 1.5e-4 for flat models), as also in 2.0.0.
- **Higher than needed at low `l`,** where the integrals are slowest as they include the longest range of time.

The limit is now `l/D_M + min(1900 + 5 l, 2600 + 1.2 l tau_0/D_M)/tau_0`, where `tau_0` is the conformal time today and `D_M` is evaluated at conformal distance `tau_0`.
The part added to `l/D_M` is multiplied by `AccuracyBoost*BessIntBoost`. The CMB would need less at high `l`, but the correlation of the lensing potential with
late-time ISW is from larger wavenumbers. With redshift windows or custom sources the limit is the larger of this and the previous one. Primordial bispectra still use the previous range.

Maximum differences of unlensed TT from using a three times larger range (`BessIntBoost = 3`):

| `omk` | `l` | before | now |
|---|---|---|---|
| 0.5 | 300-900 | 4e-3 | 2e-6 |
| 0.15 | 300-900 | 9e-4 | 7e-6 |
| 0.05 | 300-900 | 3e-4 | 9e-6 |
| 0 | 300-900 | 2e-4 | 1e-5 |
| -0.05 | 300-900 | 1e-4 | 1e-5 |
| any of these | 2-300 | 2e-6 - 2e-4 | 2e-5 |

EE and TE errors are much smaller. TT is also within 3e-5 for models including isocurvature modes, running, `omk = -0.2` and high baryon density, and 6e-5 for `ns = 1.4`.
The lensing potential for `L < 30` changes by up to 2e-4 in non-flat models (2e-5 in flat), from using the Limber approximation at slightly smaller wavenumbers.

Non-flat models are also a bit faster. CPU time with one thread and `lmax = 2500`:

| `omk` | before | now |
|---|---|---|
| -0.05 | 1.09-1.13 s | 0.95 s |
| 0.05 | 0.64-0.66 s | 0.61 s |
| 0.15 | 1.09-1.12 s | 1.05 s |

The time for flat models does not change much. The first calculation is faster by more, as fewer Bessel functions are tabulated.
`testUnlensedIndependentOfLensing` fails without this change.
