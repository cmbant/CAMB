# Non-flat line-of-sight integration speed-ups

## Change

Faster non-flat source integration (`fortran/cmbmain.f90`, with small changes in
`bessels.f90` and `hyperspherical_bessels_olver.f90`). Results change only at rounding
level, and flat models are bit-identical.

- Numerov stepping in `DoRangeInt`: the recurrence for `u'' = q u` is stepped in
  `w = (1 - h^2 q/12) u`, for which `w_{m+1} = c_m w_m - w_{m-1}`. The coefficients
  `c_m` and `u_m/w_m` do not depend on `u` and cost one division per substep. The serial
  dependency per substep is therefore one multiply-subtract rather than a chain of
  divisions.
  - Substeps are taken in chunks. A chunk is an optional re-seed substep, then an
    optional substep with cut-off tests (only needed downward, or when the range reaches
    the dissipative top), then a branch-free run of plain substeps.
  - `chi` is computed from the substep count, which avoids accumulating rounding error.
  - `phi = u/S_K` is only formed at source steps.
- `S_K(chi)` (`sinh`/`sin`) is stepped with the second-difference form
  `dS += alpha S; S += dS` with `alpha = -4K S_K(d/2)^2` (`SinKStepInit`). This is used in
  `DoRangeInt`, `FillShiftedNuPhiVals`, `FillSmallChiPhiVals` and the direct-Olver ranges.
  The three-term `S(chi + d) = 2 C(d) S(chi) - S(chi - d)` loses accuracy when `C(d)` is
  close to 1: its relative error over a range reaches `1e-6`, compared with `< 1e-11` for
  the form used.
- Upward scalar passes integrate up to four `l` values together (same `k`) as SIMD lanes
  (`DoRangeIntLanes`), on a shared chi grid and one `S_K` recurrence. Each lane has its
  own start, end, re-seed interval and Numerov coefficient. Ranges that need near-flat,
  Limber-skip or direct-Olver handling, or the closed-model cut-off near `chi = pi`, use
  scalar `DoRangeInt`. The phi work arrays are allocated once per thread
  (`IntegrationVars%phi_work`), so the inner loops do no heap allocation.
- Olver seeds: the per-mode invariants of the uniform approximation (turning point,
  `alpha`, endpoint flags) are computed once per `(l, k)` in an `OlverMode`
  (`olver_mode`, `u_olver_mode`, `phi_olver_mode` in `hyperspherical_bessels_olver.f90`).
  Callers pass in the `S_K(chi)` they already have. `u_olver` and `phi_olver` keep their
  interfaces and values.
  - `u_olver` at `ChiStart` is evaluated once per `(l, k)` and passed to the first range.
    A re-seed in the same substep reuses the value instead of calling it again.
  - Scalar lensing modes that only use the Limber approximation (high `q`) skip the
    Olver seed and the dissipative-point search. That is most `(l, k)` pairs in strongly
    closed models.
- Near-flat integration (`DoNearFlatIntegration`, `DoNearFlatSmallChiIntegration`):
  - Bessel indices and weights are only set up for the time steps that are integrated.
  - The small-chi range ends are found by bisection on the monotonic `x = nu chi F(chi)`.
    The time steps at the source points (`chi`, `sqrt` weights) are built once per
    `TimeSourcesToCl` call.
  - New `BesselIndicesDescending` finds the range boundaries by bisection, so the runs
    inside them vectorize.
  - The spline table is read from a copy with `l` as the last index,
    `bessel_horner_by_l(4, i, j)` (new `MakeBesselHornerByL` in `bessels.f90`). The copy is
    only made for near-flat non-flat scalar runs, is freed whenever `bessel_horner` is
    regenerated or extended, and is rebuilt on its next use. Non-flat tensor-only runs do
    not build the Bessel table.
  - The small-chi limit of `x` and of the weights is evaluated directly. Before, `chi < 1e-8`
    was special-cased; the only value that occurs in practice is `chi = 0`, where
    `j_l(0) = 0`.
- `normalize_chi` (closed `K = 1`) skips the `modulo` when `abs(chi) < 2 pi`. This is
  exact, so results are bit-identical.
- `DoRangeIntTensor`: only local copies and the shared `ChiStart` seed. The `w` form
  changed low-`l` tensor `C_l` by `1e-3` for very small `nu` (open, `l = 2`). There the
  downward Numerov steps reach `h^2 q/12 ~ 1`, where both forms are ill-conditioned, so
  the tensor recurrence is kept as it was.

## Accuracy

Maximum relative change against the previous code, `L = 2-2500`, lensed scalar `C_l`. `TE`
is relative to `sqrt(TT EE)`, and `PP` is the lensing potential.

Default accuracy:

| omk | TT | EE | TE | BB | PP |
| --- | --- | --- | --- | --- | --- |
| +0.1 | 9.9e-13 | 2.0e-11 | 8.7e-12 | 2.6e-13 | 6.3e-13 |
| -0.1 | 3.8e-12 | 2.3e-11 | 4.8e-12 | 5.6e-12 | 2.8e-11 |
| +0.05 | 2.5e-12 | 3.9e-12 | 2.1e-12 | 3.2e-13 | 5.8e-13 |
| -0.05 | 7.1e-12 | 1.9e-11 | 4.3e-12 | 1.1e-12 | 8.4e-12 |
| +0.01 | 1.1e-12 | 2.0e-12 | 1.6e-12 | 4.2e-13 | 2.2e-16 |
| -0.01 | 1.5e-12 | 4.0e-12 | 2.0e-12 | 5.1e-13 | 0 |
| +/-0.001 | < 4e-16 | < 4e-16 | < 2e-16 | 0 | 0 |
| +/-1e-6 | identical | identical | identical | identical | identical |

`AccuracyBoost = 3`: all `omk = +/-0.01` to `+/-0.1` cases change by at most `6e-12`, and
`+/-0.001` by at most `2e-16`.

`lmax = 6000`:

- omk = +0.05: at most `9e-12`.
- omk = -0.05: at most `5e-10`. This is in the lensed spectra at `L > 5000`; the unlensed
  change is `< 1e-11`.

Tensor `C_l` (`r = 0.1`, omk = +/-0.01, +/-0.05) change by at most `1.3e-14`.

Flat models (including tensors and `lmax = 6000`) are bit-identical in a fresh process.
The Bessel table is module state, so flat results after a non-flat run depend at the
`1e-6` level on what ran before. This was already the case. Non-flat tensor-only runs no
longer touch the table, so the exact history can differ from before.

Non-flat models with source windows are not supported (as before).

## Timing

Single thread, `lmax = 2500`, default accuracy. The time is for `power_spectra_from_transfer`,
which recomputes the `C_l` from saved time sources and is mostly the line-of-sight
integration. Each time is the best of 5 after a discarded first call, with builds
alternated over 3 rounds on a shared 4-core VM (about +/-10%):

| model | before | after |
| --- | --- | --- |
| omk = +0.05 | 1.36 s | 0.64 s |
| omk = +0.01 | 0.83 s | 0.52 s |
| omk = -0.01 | 0.83 s | 0.46 s |
| omk = -0.05 | 7.78 s | 3.73 s |
| flat | 0.15 s | 0.15 s (unchanged code) |

4 threads (same models): +0.05 0.33 s -> 0.17 s; +0.01 0.23 s -> 0.14 s; -0.01 0.24 s -> 0.13 s;
-0.05 2.08 s -> 1.14 s; flat 0.05 s (unchanged).

## Notes

- Tried: OpenMP `SCHEDULE(DYNAMIC)` for the `q` loop. From the measured per-`q` costs,
  `STATIC, 4` is within 2% of ideal balance at 4 threads for open, closed and flat models,
  so it is unchanged.
- In the strongly closed case, direct uniform-approximation evaluations (for ranges with
  few substeps) are about a third of the remaining time. Changing that switch-over would
  change results beyond rounding level.
