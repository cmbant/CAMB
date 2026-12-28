# Low-x boundary of the l = 2 flat Bessel table

The flat Bessel tables were splined with a natural boundary (zero second derivative) at `x = 0`. That is right for
`l = 1` and for `l > 2`, but `j_2''(0) = 2/15`, so the first intervals of the `l = 2` table were distorted. The error
only fell on refining the table with `BesselBoost`; `AccuracyBoost` does not change the sampling below `x = 25`.
Sources with a `1/x^2` factor (polarization, and tensor and vector temperature) are sensitive to it.

The spline now uses the exact first derivative at `x = 0` (from `BJL_deriv`), as already done at the upper end. Only `l = 2` changes.

Change at `l = 2` with default accuracy, which is also the previous error relative to `BesselBoost = 32`, for flat
LCDM with `tau = 0.06` (tensor TE depends strongly on `tau`; velocity isocurvature EE and TE change by about 1e-3):

| Spectrum | Change |
|---|---|
| Tensor TT | -5.3e-3 |
| Tensor TE | -8.9e-3 |
| Tensor EE | -4e-4 |
| Vector EE | -7e-4 |
| Scalar EE | -2.3e-4 |
| Scalar TE | -3.0e-4 |
| Scalar EE, TE with some redshift windows (`lensing_base` test file, lensing at z = 0.1 and 0.6) | -2.4e-3, -3.2e-3 |
| Scalar TT, lensing potential power, tensor BB | below 1e-6 |

- With the change the default results agree with those of the previous code at `BesselBoost = 32` to 2e-5 or better,
  and no longer depend on `BesselBoost` at `l = 2` (5.3e-3 before for tensor TT between 1 and 8, 1e-8 now).
- The step in tensor TT at `l = 2` between a flat model and the average of `omk = 1e-4` and `-1e-4` (which do not use
  the table for tensors) falls from 8.7e-3 to 2.2e-3 with `AccuracyBoost = 2`.
- Nothing changes by more than 1e-7 at `l > 2`, and matter power is unchanged.
- The reference file `params_lensing_base_lensedCls.dat` of the text-output tests has the previous `l = 2` values,
  so that comparison now differs by 3.4e-3 in EE at `l = 2` (tolerance 3e-3) until the reference is regenerated.
