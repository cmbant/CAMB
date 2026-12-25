# Wavenumber range of CMB integrals with lensing

With `DoLensing`, wavenumbers much larger than needed for the CMB are sampled for the lensing potential, and the Bessel integrals are
skipped above a maximum `q` at each `l` (the lensing potential then uses the Limber approximation). This was `3.6 max(850, l)/D`, where 850 is to always
include the CMB damping tail, and `D` was `tau_0` for flat and nearly-flat models, and `D_M` for other non-flat models.

- **Too low for `l` of 500 to 1200, especially in open models.** The damping tail is at a fixed physical wavenumber, and open models have `D_M` larger than the
  conformal distance. TT was up to 9e-4 too small at `l = 840` for `omk = 0.15` (3e-4 for `omk = 0.05`, 1.5e-4 for flat models), as also in 2.0.0.
- **Much higher than needed at low and high `l`,** as `C_l` at high `l` need a fixed range above `k = l/D_M`, rather than a multiple of it.

The limit is now `min(1900 + 6 l, 2600 + 1.4 l tau_0/D_M)/tau_0`, where `tau_0` is the conformal time today and `D_M` is evaluated at conformal distance `tau_0`. This is multiplied by
`AccuracyBoost*BessIntBoost` as before. The constants are from the fraction of `C_l` from larger wavenumbers, for 15 models with `omk` from -0.05 to 0.3, `ns` up to 1.05, and different densities, `H0`, `nnu`,
`mnu` and `tau`. This is less than 5e-5 for TT below `l = 3500`, and about 1e-4 at `l = 4200` for `ombh2 = 0.012`. It is much smaller for EE and TE.

Maximum differences of unlensed TT from using a three times larger range (`BessIntBoost = 3`):

| `omk` | `l` | before | now |
|---|---|---|---|
| 0.15 | 300-900 | 9e-4 | 2e-5 |
| 0.15 | 900-2500 | 5e-4 | 2e-5 |
| 0.05 | 300-900 | 3e-4 | 3e-5 |
| 0, -0.05 | 300-900 | 2e-4, 1e-4 | 3e-5 |
| 0, -0.05 | 2-30 | 2e-6 | 1e-5 |

The lensing potential for `L < 30` changes by up to 2e-4 in non-flat models (2e-5 in flat), from using the Limber approximation at slightly smaller wavenumbers.

Non-flat models are also faster, with one thread and `lmax = 2500`:

| `omk` | before | now |
|---|---|---|
| -0.05 | 1.14 s | 0.93 s |
| 0.01 | 0.47 s | 0.42 s |
| 0.05 | 0.67 s | 0.62 s |
| 0.15 | 1.13 s | 1.05 s |

Flat models are 1-3% faster. The first calculation is faster by more, as fewer Bessel functions are tabulated: 0.85 s rather than 1.68 s for `omk = 0.05` and
`lmax = 4500`, and 0.24 s rather than 0.30 s for flat.

Calculations with redshift windows (which are only for flat models) or without lensing do not change.
`testUnlensedIndependentOfLensing` fails without this change.
