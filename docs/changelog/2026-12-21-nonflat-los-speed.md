# Non-flat line-of-sight integration speed-ups

**Later changes:** scalar and tensor modes now share one integrator, `IntegrateNonFlatSources`, which maps to flat Bessel
functions where possible; `DoRangeInt` and the other Numerov integration, near-flat and small-chi routines below are removed.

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
- The non-flat driver is split into scalar and tensor routines
  (`IntegrateScalarSourcesBessels`, `IntegrateTensorSourcesBessels`), sharing the
  start point search (`BesselIntegrationStart`). Parts of `DoRangeInt` are now separate
  functions (`RangeIntSkipped`, `RangeUsesNearFlat`, `NumerovRebootstrapInterval`,
  `AddRangeSources`).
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
  - For closed modes near the `chi = pi` endpoint (`closed_endpoint_u`), the
    normalization of the recurrence is computed once per mode.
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

- `AccuracyBoost` or `NonFlatIntAccuracyBoost` below 1 no longer lowers the `k` above which
  `DoRangeInt` skips a range (`RangeIntSkipped`). Recombination was dropped at high `k`: TT was up
  to 7% off with `AccuracyBoost = 0.8` for `omk = +/-0.03` (0.4% now). Results with boosts of 1 and
  above do not change.

## Accuracy

Maximum relative change against the previous code, `L = 2-2500`, lensed scalar `C_l`. `TE`
is relative to `sqrt(TT EE)`, and `PP` is the lensing potential.

Default accuracy:

| omk | TT | EE | TE | BB | PP |
| --- | --- | --- | --- | --- | --- |
| +0.1 | 9.6e-13 | 2.0e-11 | 8.6e-12 | 4.4e-13 | 6.5e-13 |
| -0.1 | 1.6e-12 | 2.3e-11 | 4.9e-12 | 4.6e-12 | 2.8e-11 |
| +0.05 | 3.3e-12 | 4.1e-12 | 2.9e-12 | 4.8e-13 | 5.7e-13 |
| -0.05 | 7.0e-12 | 1.9e-11 | 4.3e-12 | 1.0e-12 | 8.4e-12 |
| +0.01 | 1.0e-12 | 1.4e-12 | 9.7e-13 | 3.5e-13 | 2.2e-16 |
| -0.01 | 1.5e-12 | 2.0e-12 | 1.1e-12 | 6.8e-13 | 0 |
| +/-0.001 | < 4e-16 | < 4e-16 | < 2e-16 | 0 | 0 |
| +/-1e-6 | identical | identical | identical | identical | identical |
| -0.85 (`H0 = 37.5`) | 1.5e-10 | 3.2e-11 | 7.9e-11 | 2.0e-10 | 3.0e-11 |

`AccuracyBoost = 3`: all `omk = +/-0.01` to `+/-0.1` cases and `omk = -0.85` change by at
most `2e-11`, and `+/-0.001` by at most `2e-16`.

`lmax = 6000`:

- omk = +0.05: at most `6e-12`.
- omk = -0.05: at most `5e-10`, in the lensed spectra at high `L`.

Tensor `C_l` (`r = 0.1`, omk = +/-0.01, +/-0.05) change by at most `1.3e-14`.

Flat models (including tensors and `lmax = 6000`) are bit-identical in a fresh process.
The Bessel table is module state, so flat results after a non-flat run depend at the
`1e-6` level on what ran before. This was already the case. Non-flat tensor-only runs no
longer touch the table, so the exact history can differ from before.

Non-flat models with source windows are not supported (as before).

## Timing

Single thread, `lmax = 2500`, default accuracy. The time is for `power_spectra_from_transfer`,
which recomputes the `C_l` from saved time sources and is mostly the line-of-sight
integration. Wall time, best of 3 (1 thread) or 4 (4 threads) after a discarded first call,
with the builds alternated over 2 rounds on an otherwise idle 4-core VM:

| model | before, 1 thread | after, 1 thread | before, 4 threads | after, 4 threads |
| --- | --- | --- | --- | --- |
| omk = +0.05 | 1.38 s | 0.82 s | 0.48 s | 0.29 s |
| omk = +0.01 | 0.92 s | 0.57 s | | |
| omk = -0.01 | 0.90 s | 0.53 s | 0.27 s | 0.21 s |
| omk = -0.05 | 9.08 s | 5.48 s | 2.69 s | 1.52 s |
| flat (unchanged code) | 0.17 s | 0.17 s | 0.05 s | 0.05 s |

## Notes

- Tried: OpenMP `SCHEDULE(DYNAMIC)` for the `q` loop. From the measured per-`q` costs,
  `STATIC, 4` is within 2% of ideal balance at 4 threads for open, closed and flat models,
  so it was not changed here (it is now `DYNAMIC, 4`).
- Tried: integrating four `l` values together as SIMD lanes in the upward Numerov pass. It
  saved only about 10-15% for `omk = +/-0.05` and nothing measurable for `+/-0.01`, for about
  300 extra lines, so it was removed.
- Tried: evaluating the direct-Olver ranges in blocks of 16 source steps with loops that
  vectorize (including the `j_l`). It saved about 3% for `omk = +0.05`, 8% for `-0.05` and
  20% for `-0.85`, for about 270 extra lines, so it was removed. The work is mostly
  divisions, square roots and `cos`, which gain little from vector forms on current x86 CPUs.
- In the strongly closed case, direct uniform-approximation evaluations (for ranges with
  many substeps) and the Olver re-seeds of the Numerov integration are still a large part
  of the remaining time. Changing the switch-over between them would
  change results beyond rounding level.
