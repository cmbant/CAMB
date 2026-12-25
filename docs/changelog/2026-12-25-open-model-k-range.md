# Wavenumber range of open models with lensing

With `DoLensing`, wavenumbers much larger than needed for the CMB are sampled for the lensing potential, and the Bessel integrals for non-flat models are
skipped above a maximum `q` at each `l` (the lensing potential then uses the Limber approximation). This was `3.6 max(850, l)/D_M`, where 850 is to always include the
CMB damping tail. The damping tail is however at a fixed physical wavenumber, and open models have `D_M` larger than the conformal distance, so
the limit was too low: TT was up to 9e-4 too small at `l = 840` for `omk = 0.15` (2e-4 for `omk = 0.05`), as also in 2.0.0. Without lensing there is no limit,
so the unlensed `C_l` depended on whether lensing was included.

The limit is now `3.6 max(850/min(tau_0, D_M), l/D_M)`, where `tau_0` is the conformal time today and `D_M` is evaluated at conformal distance `tau_0`.
For `ombh2 = 0.0224`, `omch2 = 0.12`, `H0 = 67.4`, `ns = 0.965` and `lmax = 2500` the maximum difference of the unlensed `C_l` with and without lensing at `700 <= l <= 1000` is then

| `omk` | TT before | TT now |
|---|---|---|
| 0.15 | 9.0e-4 | 0.9e-4 |
| 0.05 | 2.8e-4 | 1.5e-4 |
| 0.02 | 1.8e-4 | 1.3e-4 |
| 0 | 1.5e-4 | 1.5e-4 |

The size of the remaining difference is similar to flat models, and depends on the other parameters (up to about 3e-4). Closed and flat models are unchanged.
Open models are slower, as more wavenumbers are integrated: by about 10-20% for `omk = 0.05`, 40% for `omk = 0.15` and a factor of two for `omk = 0.5`. `testCurvedUnlensedIndependentOfLensing` fails without this change.
