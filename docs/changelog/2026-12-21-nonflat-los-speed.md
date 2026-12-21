# Non-flat line-of-sight integration speed-ups

## Change

Faster non-flat source integration (`fortran/cmbmain.f90`), with results unchanged
to rounding level. Flat models are unchanged.

- Numerov stepping in `DoRangeInt`: the recurrence for `u'' = q u` is stepped in
  `w = (1 - h^2 q/12) u`, for which `w_{m+1} = c_m w_m - w_{m-1}`. The coefficients
  `c_m` and `u_m/w_m` do not depend on `u` and need one division per substep, so the
  serial dependency per substep is one multiply-subtract instead of a division chain.
  `sinh`/`sin` of chi is stepped with the three-term recurrence
  `S(chi + d) = 2 C(d) S(chi) - S(chi - d)` (one multiply-add, no `cosh`), the
  intent(inout) `chi` and `y1` are copied to locals in the loop, the
  `mod` test for re-seeding is a countdown, and `phi = u/sinh` is only formed at
  source steps or where the cut-off tests need it. The same `sinh` recurrence replaces
  the per-point `rofChi` calls in `FillShiftedNuPhiVals` and `FillSmallChiPhiVals`.
- `u_olver` at `ChiStart` is evaluated once per `(l, k)` and passed to the first range of
  each pass (`y1_is_olver`), not re-evaluated as the Numerov seed (bit-identical). It, and
  the dissipative-point search, are skipped for scalar lensing modes that only use the
  Limber approximation (high `q`), which is most `(l, k)` pairs in strongly closed models.
- Near-flat integration (`DoNearFlatIntegration`, `DoNearFlatSmallChiIntegration`):
  - Bessel indices and weights are only set up for the integrated time steps, not all
    source steps.
  - The small-chi range ends `n_first`, `n_last` are found by bisection on the
    monotonic `x = nu chi F(chi)` rather than a scan from the first time step, and the
    `sqrt` weights are only evaluated in that range. `chi` at the source steps is
    computed once per `k` and shared by all `l`.
  - New `BesselIndicesDescending` replaces `BessRanges%IndexOfOrdered` plus the separate
    weight loop: the range boundaries are found by bisection, so each run within a range
    is a loop without early exits that can vectorize.
  - The spline table is read from a copy with `l` as the last index,
    `bessel_horner_by_l(4, i, j)` (new `MakeBesselHornerByL` in `bessels.f90`, remade
    only when `bessel_horner` changes). The loops run over `x` at fixed `l`, and with
    `bessel_horner(j, 4, i)` each point touched four cache lines far apart (the copy has
    the same size as `bessel_horner` and is only made for non-flat models).
- `normalize_chi` (closed `K = 1`) skips the `modulo` when chi is already in
  `[0, 2 pi)` (exact, so bit-identical).
- `DoRangeIntTensor`: only the local copies and the shared `ChiStart` seed. The `w`
  form changed low-`l` tensor `C_l` at the `1e-3` level for very small `nu` (open,
  `l = 2`): there the downward Numerov steps reach `h^2 q/12 ~ 1`, where both forms are
  numerically ill-conditioned, so the tensor recurrence is kept as it was.

## Accuracy

Max relative change against the previous code, `L = 2-2500`, default accuracy, lensed
(`TE` relative to `sqrt(TT EE)`; lensing potential `PP`):

| omk | TT | EE | TE | BB | PP |
| --- | --- | --- | --- | --- | --- |
| +0.05 | 2.3e-11 | 3.6e-11 | 1.8e-11 | 7.8e-12 | 1.5e-12 |
| -0.05 | 5.2e-11 | 4.7e-11 | 2.2e-11 | 3.1e-10 | 7.8e-12 |
| +0.01 | 3.5e-12 | 8.9e-12 | 5.4e-12 | 2.9e-12 | 1.2e-13 |
| -0.01 | 2.1e-12 | 3.6e-12 | 2.5e-12 | 1.9e-12 | 4.9e-14 |
| +0.001 | 1.1e-15 | 5.0e-15 | 3.2e-15 | 0 | 0 |
| -0.001 | 6.7e-16 | 4.7e-15 | 3.0e-15 | 0 | 0 |
| -1e-5, -1e-6, +1e-6 | identical | identical | identical | identical | identical |

Tensor `C_l` (`r = 0.1`, omk = +/-0.01, +/-0.05) change by at most `1.3e-14`; with
`AccuracyBoost = 2` or `lmax = 4000` the scalar changes are at most `2e-10`. Flat
models are bit-identical. Non-flat models with source windows are not supported (as
before).

## Timing

Single thread, `lmax = 2500`, default accuracy, time to recompute the `C_l` from saved
time sources (`power_spectra_from_transfer`, mostly the line-of-sight integration),
best of 5 after a discarded first call, on a shared 4-core machine (rough):

| model | before | after |
| --- | --- | --- |
| omk = +0.05 | 1.31 s | 0.72 s |
| omk = +0.01 | 0.76 s | 0.50 s |
| omk = -0.01 | 0.82 s | 0.45 s |
| omk = -0.05 | 8.1 s | 5.0 s |
| flat | 0.16 s | 0.15 s (unchanged code) |

## Notes

- Tried: OpenMP `SCHEDULE(DYNAMIC)` for the `q` loop. From measured per-`q` costs,
  `STATIC, 4` is within 2% of ideal balance at 4 threads for open, closed and flat
  models, so it is unchanged.
- Not done: integrating several `l` at fixed `k` together as SIMD lanes (they share the
  chi grid and substep count, but differ in start points, re-seeding and cut-offs).
  After the changes above the Numerov loop is roughly a third of the open-model
  integration time, and Olver evaluations (seeds, re-seeds and the direct-Olver ranges)
  about a fifth.
