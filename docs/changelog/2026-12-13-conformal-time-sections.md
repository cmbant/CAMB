# Conformal time and age integration in sections of scale factor

## Summary

`CAMBdata_DeltaTime` (conformal time) and `CAMBdata_DeltaPhysicalTimeGyr` (age) used a single Romberg
integration in `a` over the whole range. For a range starting at `a=0` the number of steps is then
set by the structure at early times (matter-radiation equality, or early dark energy), so the whole
range is sampled at that resolution. They now call `Integrate_a_sections`, which for `a1 < a2/4`
integrates in sections with `a` ratios of 4 (down to `1e-8 a2`, with one final section to `a1`).
Narrower ranges, and negative `a1`, use a single Romberg integration as before.

The tolerance for each section is 100 times smaller than requested. Sections only need a few
steps, so this costs little, and it keeps the result at least as accurate as before: the old
integral was much more accurate than the requested tolerance at late times, and the consistency
check on transfer function output times in `CalcScalarSources` (which compares `tau0` to a sum of
time differences to 5e-5 Mpc, about 4e-9) relies on that.

## Results

Errors are relative to direct integration in `log a` with `scipy.integrate.quad`, at default
accuracy; times are for one call of `conformal_time(0)`.

| model | before | after |
|---|---|---|
| LCDM | 0.37 ms, error 1.2e-9 | 0.017 ms, error 9e-12 |
| massive neutrinos | 0.39 ms, error 1.2e-9 | 0.019 ms, error 9e-12 |
| `w0`, `wa` (PPF) | 0.92 ms, error 1.2e-9 | 0.033 ms, error 9e-12 |
| axion effective fluid | 1.7 ms, error 1.0e-9 | 0.036 ms, error 9e-12 |
| early quintessence, `zc=1e4` | 10 ms, error 3.9e-9 | 0.17 ms, error 1.0e-9 |
| early quintessence, `zc=1e5` | 58 ms, error 2.1e-6 | 0.29 ms, error 8e-10 |

The errors of 9e-12 are the accuracy of the reference. The age integral used a looser tolerance
(1e-4) and for LCDM was 2.1e-5 low; it is now accurate to 2e-10, so **ages increase by a fractional
2e-5**. An age calculation takes 0.008 ms rather than 0.005 ms.

Conformal times change at the 1e-9 level. LCDM lensed spectra change by less than 4e-9 for `l > 30`
(3e-6 at `l=2`), and the matter power spectrum by less than 5e-7.

A unit test that compared `conformal_time_a1_a2(0, 1)` to the sum of two parts to 7 decimal places
(5e-11 relative, well below the integration tolerance) now uses a relative tolerance of 1e-9, and
`testBackground` compares the conformal time and age to direct integrals.
