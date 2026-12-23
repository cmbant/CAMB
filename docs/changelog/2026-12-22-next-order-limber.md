# Next-Order Limber For Number Counts

## Summary

With `AccuracyTarget > 0` and `limber_windows`, number count windows use the next-order
(`O(1/nu^2)`) Limber approximation of LoVerde & Afshordi (2008, arXiv:0809.5112) for the
density term, and switch to Limber at `7 chi/sigma_chi` instead of `12 chi/sigma_chi`. In the
tests the window spectra are 2-4 times more accurate than with first-order Limber at
`12 chi/sigma_chi` (largest errors about 1e-3 of `sqrt(C_ii C_jj)` instead of 2.8-3.5e-3), and
runs with narrow number count windows are about 20-30% faster. CMB spectra of window runs change
by up to 1e-5 (from the `k` sampling); runs without windows or with `AccuracyTarget = 0` do not
change.

## Method

For a source `S(k, chi)` and `nu = l + 1/2`, with `g = chi^(-1/2) S`,

    int dchi S j_l(k chi) = sqrt(pi/(2 nu)) chi^(1/2)/k [g - L[g]/nu^2 + O(nu^-4)]   at chi = nu/k,
    L[g] = chi^2 g''/2 + chi^3 g'''/6 = (chi^3 g'')'/6     (derivatives in chi at fixed k).

This is for flat models only, like source windows in general (in curved models the peak is at
`S_K(chi) = nu/k`, and both orders would need rederiving). It follows from
`j_l(x) = sqrt(pi/(2x)) J_nu(x)` and the moments of `J_nu` about `x = nu`,
`int (x - nu)^n J_nu(x) dx = 1, 0, -1, -nu, 9` for `n = 0..4` (from
`int x^m J_nu = 2^m Gamma((nu+m+1)/2)/Gamma((nu-m+1)/2)`): the `n = 2` and `n = 3` terms give `L`.
In `C_l` only the cross terms are kept,

    C_l^AB = 2 pi^2/nu^3 int dchi chi P(nu/chi) [S_A S_B - chi^(1/2) (S_A L[g_B] + S_B L[g_A])/nu^2],

since `(L g_A)(L g_B)/nu^4` is of the same order as the omitted moments (it is far too large for
narrow windows). For a toy narrow Gaussian source with a power-law spectrum against direct Bessel
integration, the first-order error falls as `(nu sigma/chi)^-2` (4.7e-2 at 6, 2.7e-2 at 8) and the
next-order one as `(nu sigma/chi)^-4` (4.4e-3 at 6, 1.4e-3 at 8); adding the squared term makes it
worse (0.4 and 0.13).

The correction is only applied to the product of the density terms of pairs of windows that both
have it. For a narrow window `chi^3 g'''/nu^2` itself is large, and the correction to `C_l` is
only `O((nu sigma/chi)^-2)` because the leading parts of `S_A L[g_B] + S_B L[g_A]` are a total
derivative. This cancellation is lost if only one of two overlapping narrow windows is corrected
(e.g. next to a window with kinks: 2.5% errors in the cross-spectrum), or if `L` of the density
is combined with redshift distortions but not the reverse (1.6% for windows with bias 0.5 and
3). Redshift distortions are already integrated by parts into the second derivative of the
window, so they are `O(1/nu^2)` relative to the density and their own correction is beyond the
order kept. Magnification, lensing windows and the lensing potential have broad kernels, for
which the correction of their spectra (and crosses with counts, after integrating by parts) is
`O(1/nu^2)` without the `(chi/sigma)^2` enhancement, so it is neglected.

## Implementation

- The density source of each number count window that may use next order
  (`TRedWin%limber_dens_index`) is stored after the other sources in `LinearSrc` (not integrated
  over `l`, but scaled by the non-linear ratio like the others).
- `GetLimberDensityCorrection` computes `L[g]` at each evolved `k` by cubic splines in conformal
  time (`g''`, then the derivative of `chi^3 g''`), and splines it in `k`;
  `GetLimberTransfers` interpolates it and the density source to `k = nu/chi`
  (`LimberRec%DensCorr`, `LimberRec%Dens`), and `CalcLimberScalCls` adds the cross terms.
- Windows with kinks or sharp features would give large spurious third derivatives (a
  trapezium window with linear ramps was 5-9% off). Next order is only used if
  `sigma_tau^3 max|S'''|/max|S| < 10` for the density source on the time steps
  (`DensitySmoothForLimber`, which includes any `z`-dependent bias): 1.4 for a Gaussian, 2.4 for a
  top hat with tanh edges, 6.6 for a Tukey window, 72 for the trapezium, which keeps first-order
  Limber at `12 chi/sigma_chi`.
- The lower switch is only used if the other terms of the counts source, which have no next-order
  correction, are below 2.5% of the density at the switch (`k = 7/sigma_chi`). With redshift
  distortions this needs a bias of about 0.65 at `z = 0.5` and 0.85 at `z = 2`; at lower bias the
  switch stays at `12 chi/sigma_chi`, with the next-order correction. For `z = 0.5`,
  `sigma_z = 0.01` this reduces the largest error from 2.9e-3 to 5e-4 at bias 0.3 and from 1.7e-3
  to 3e-4 at bias 0.5. Windows without density (zero bias) use first-order Limber for the
  redshift distortions, which are 10% off at `12 chi/sigma_chi` (before, 27% at `6 chi/sigma_chi`).
- The time steps and `Max_eta_k` still follow the first-order switch, so that they (and the CMB
  spectra) do not depend on the shape of the windows. The multipoles and `k` range to which the
  window sources are integrated follow the lower switch.

## Accuracy

Max `|dC|/sqrt(C_ii C_jj)` over window x window and lensing potential x window spectra,
`30 <= L <= 2000` (`lmax = 2000`, base cosmology of the previous note), against
`limber_windows = False` with `AccuracyBoost = 2`, `lSampleBoost = 4`, `lAccuracyBoost = 2`
(non-Limber references for `medium`, `lensing` and `magnif` need too much memory with their
lensing windows; for these the Limber references of the previous note are used). "Before" is
first-order Limber at `12 chi/sigma_chi`. Counts windows include redshift distortions unless
stated (`dens`: density only; `rel`: also velocity, time delay, ISW and potential terms and
magnification).

| case | windows | before | now |
| --- | --- | --- | --- |
| narrow | counts `z` 0.5, 0.51 (`sigma_z` 0.005), 1.5 (0.01) | 2.79e-3 | 9.09e-4 |
| medium | counts `z` 0.3 (0.03), 0.7 (0.05), lensing `z` 1 (0.3) | 2.44e-3 | 1.84e-3 |
| lensing | lensing `z` 0.5 (0.05), 2 (0.5), counts 0.3 (0.02) | 2.44e-3 | 1.50e-3 |
| magnif | counts + magnification `z` 1 (0.05), lensing `z` 2 (0.1) | 3.49e-3 | 1.46e-3 |
| highz | counts `z` 4 (0.05), 8 (0.3) | 4.02e-3 | 3.76e-3 |
| z0.3 dens | counts `z` 0.3, 0.304 (0.002) | 3.48e-3 | 9.54e-4 |
| z0.3 | the same with redshift distortions | 3.53e-3 | 1.08e-3 |
| z0.5 dens | counts `z` 0.5, 0.51 (0.005) | 2.72e-3 | 8.94e-4 |
| z0.5 | the same with redshift distortions | 2.77e-3 | 9.09e-4 |
| z1 dens | counts `z` 1, 1.02 (0.01) | 3.13e-3 | 8.29e-4 |
| z1 | the same with redshift distortions | 3.18e-3 | 8.53e-4 |
| z3 | counts `z` 3 (0.03) | 3.57e-3 | 3.57e-3 |
| top hat | `z` 0.45-0.55 with tanh edges of width 0.005, counts `z` 0.56 (0.005) | 2.85e-3 | 9.29e-4 |
| Tukey | `z` 0.45-0.55, `alpha = 0.2` | 1.07e-3 | 9.31e-4 |
| trapezium | `z` 0.44-0.56, linear ramps of 0.01 (first-order Limber) | 1.64e-3 | 1.64e-3 |

The largest errors are now mostly at `L = 2000` and the same with and without Limber (in `highz`
and `z3` a smooth error growing to 3.6e-3 at `L = 2000` that the non-Limber part has too). The
error added at the switch is about 2-4e-4 (8e-4 at `6 chi/sigma_chi`, 1.3e-2 for first-order
Limber at `6 chi/sigma_chi`). At `8 chi/sigma_chi` the largest errors are within 1e-5 of these; at
`6 chi/sigma_chi` they are 1.1-1.2e-3 (`narrow`, `z0.3`, `z0.5`, `top hat`).

For overlapping narrow windows the largest cross-spectrum differences from no Limber (default
accuracy, `lmax = 2000`) are 4e-5 for `z` 0.5 and 0.503 (`sigma_z` 0.003) with bias 0.5 and 3,
and 1.1e-4 for a Gaussian (`sigma_z` 0.006) next to a trapezium.

Each number counts term (redshift distortions, magnification, velocity, radial, time delay, ISW,
potential, evolution) was also switched on by itself, and all together, for counts at `z` 0.5 and
0.505 (`sigma_z` 0.005, bias 0.5 and 3) and 0.56 (0.03, bias 1.5) and lensing windows at `z` 0.5
(0.005) and 1 (0.2), comparing with no Limber at default accuracy for `110 <= L < 1250`. In units
of `sqrt(C_ii C_jj)` the crosses with the CMB lensing potential are within 2.2e-4, and all other
spectra (including T and E crosses) within 1.2e-3. Without the redshift distortions the largest
are lensing windows at `L = 1249` (1e-3, where the non-Limber run lacks high `k`); otherwise it is
within 4e-4. The terms that next order leaves out are only visible for redshift distortions at low
bias: just above `7 chi/sigma_chi` the auto-spectrum for `sigma_z = 0.005` would be off by 1.4e-3
for bias 0.5, 5e-4 for bias 1 and 1e-4 for bias 2, falling as `1/L^4`. (So low-bias windows now
keep the higher switch, see above; these tests were made before that.)

CMB spectra of window runs change by up to 1e-5 (lensed) and 5e-8 (unlensed).

## Speed

Wall time in seconds on an idle 4-core machine, best of 3 after a discarded first call, over
two alternated rounds:

| case | before, 1 thread | now, 1 thread | before, 4 threads | now, 4 threads |
| --- | --- | --- | --- | --- |
| narrow | 1.88 | 1.26 | 0.65 | 0.53 |
| medium | 1.76 | 1.72 | 0.63 | 0.60 |
| lensing | 2.66 | 2.50 | 0.93 | 0.80 |
| magnif | 1.15 | 1.13 | 0.49 | 0.41 |
| highz | 0.99 | 0.78 | 0.41 | 0.26 |
| counts `z = 10` + lensing | 2.50 | 2.61 | 0.97 | 0.82 |
| 21cm `z = 40` + lensing (unchanged) | 4.54 | 4.67 | 1.61 | 1.31 |

The cost of the correction itself (splines over the evolved `k` and window time steps) is
negligible.

## Not done

- 21cm windows keep first-order Limber (their leading term is `exptau*wing*Delta_b`, but the
  line-of-sight velocity terms are not integrated by parts as for counts, so the density-like
  part would need separating; 21cm windows rarely reach their Limber switch).
- Lensing windows and the lensing potential keep first-order Limber (broad kernels, already
  accurate at their switches).
