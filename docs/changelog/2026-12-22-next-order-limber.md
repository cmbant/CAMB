# Next-Order Limber For Number Counts

## Summary

With `AccuracyTarget > 0` and `limber_windows`, number count windows use the next-order
(`O(1/nu^2)`) Limber approximation of LoVerde & Afshordi (2008, arXiv:0809.5112) for the
density term, and switch to Limber at `7 chi/sigma_chi` instead of `12 chi/sigma_chi`. In the
tests the window spectra are 2-4 times more accurate than with first-order Limber at
`12 chi/sigma_chi` (largest errors about 1e-3 of `sqrt(C_ii C_jj)` instead of 2.8-3.5e-3), and
runs with narrow number count windows are about 5-15% faster. CMB spectra, and runs
without windows or with `AccuracyTarget = 0`, are unchanged (bit-identical).

## Method

For a source `S(k, chi)` and `nu = l + 1/2`, with `g = chi^(-1/2) S`,

    int dchi S j_l(k chi) = sqrt(pi/(2 nu)) chi^(1/2)/k [g - L[g]/nu^2 + O(nu^-4)]   at chi = nu/k,
    L[g] = chi^2 g''/2 + chi^3 g'''/6 = (chi^3 g'')'/6     (derivatives in chi at fixed k).

This follows from `j_l(x) = sqrt(pi/(2x)) J_nu(x)` and the moments of `J_nu` about `x = nu`,
`int (x - nu)^n J_nu(x) dx = 1, 0, -1, -nu, 9` for `n = 0..4` (from
`int x^m J_nu = 2^m Gamma((nu+m+1)/2)/Gamma((nu-m+1)/2)`): the `n = 2` and `n = 3` terms give `L`.
In `C_l` only the cross terms are kept,

    C_l^AB = 2 pi^2/nu^3 int dchi chi P(nu/chi) [S_A S_B - chi^(1/2) (S_A L[g_B] + S_B L[g_A])/nu^2],

since `(L g_A)(L g_B)/nu^4` is of the same order as the omitted moments (it is far too large for
narrow windows). For a toy narrow Gaussian source with a power-law spectrum against direct Bessel
integration, the first-order error falls as `(nu sigma/chi)^-2` (4.7e-2 at 6, 2.7e-2 at 8) and the
next-order one as `(nu sigma/chi)^-4` (4.4e-3 at 6, 1.4e-3 at 8); adding the squared term makes it
worse (0.4 and 0.13).

The correction is applied to the density term only. Redshift distortions are already integrated
by parts into the second derivative of the window, so they are `O(1/nu^2)` relative to the
density and their correction is beyond the order kept (differentiating them three more times
would need fifth derivatives of the window); the other counts terms are smaller by `aH/k` or
`(aH/k)^2`. Magnification and the lensing potential have broad kernels whose correction is
`O(1/nu^2)` without the `(chi/sigma)^2` enhancement; their full Limber sources enter the cross
terms with the density correction of number count windows (`P x W`, magnification and lensing
windows x counts).

## Implementation

- The density source of each number count window that may use next order
  (`TRedWin%limber_dens_index`) is stored after the other sources in `LinearSrc` (not integrated
  over `l`, but scaled by the non-linear ratio like the others).
- `GetLimberDensityCorrection` computes `L[g]` at each evolved `k` by cubic splines in conformal
  time (`g''`, then the derivative of `chi^3 g''`), and splines it in `k`;
  `GetLimberTransfers` interpolates it to `k = nu/chi` as `LimberRec%Source2`, and
  `CalcLimberScalCls` adds the cross terms.
- Windows with kinks or sharp features would give large spurious third derivatives (a
  trapezium window with linear ramps was 5-9% off). Next order is only used if
  `sigma_tau^3 max|W'''|/max|W| < 10` on the time steps (`WindowSmoothForLimber`): 1.4 for a
  Gaussian, 2.4 for a top hat with tanh edges, 6.6 for a Tukey window, 72 for the trapezium, which
  keeps first-order Limber at `12 chi/sigma_chi`.
- The time steps, `Max_eta_k` and the `k` sampling of the integration (`window_qmax_grid`) follow
  the first-order switch, so that CMB results do not change; only the multipoles and `k` range to
  which the window sources are integrated without Limber (`window_qmax`) follow the lower switch.
  Following the lower switch everywhere would be about 1.3 times faster again for narrow windows,
  but changes unlensed TT by up to 7.5e-5 (through `Max_eta_k` with magnification, and the window
  time steps) and lensed spectra by up to 1.5e-5 (through the `k` sampling of the lensing
  potential).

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
| narrow | counts `z` 0.5, 0.51 (`sigma_z` 0.005), 1.5 (0.01) | 2.79e-3 | 9.10e-4 |
| medium | counts `z` 0.3 (0.03), 0.7 (0.05), lensing `z` 1 (0.3) | 2.44e-3 | 1.84e-3 |
| lensing | lensing `z` 0.5 (0.05), 2 (0.5), counts 0.3 (0.02) | 2.44e-3 | 1.50e-3 |
| magnif | counts + magnification `z` 1 (0.05), lensing `z` 2 (0.1) | 3.48e-3 | 1.52e-3 |
| highz | counts `z` 4 (0.05), 8 (0.3) | 4.02e-3 | 3.77e-3 |
| z0.3 dens | counts `z` 0.3, 0.304 (0.002) | 3.48e-3 | 9.54e-4 |
| z0.3 | the same with redshift distortions | 3.53e-3 | 1.02e-3 |
| z0.5 dens | counts `z` 0.5, 0.51 (0.005) | 2.72e-3 | 8.94e-4 |
| z0.5 | the same with redshift distortions | 2.77e-3 | 9.07e-4 |
| z1 dens | counts `z` 1, 1.02 (0.01) | 3.13e-3 | 8.29e-4 |
| z1 | the same with redshift distortions | 3.18e-3 | 8.49e-4 |
| z3 | counts `z` 3 (0.03) | 3.57e-3 | 3.59e-3 |
| top hat | `z` 0.45-0.55 with tanh edges of width 0.005, counts `z` 0.56 (0.005) | 2.85e-3 | 9.29e-4 |
| Tukey | `z` 0.45-0.55, `alpha = 0.2` | 1.07e-3 | 9.31e-4 |
| trapezium | `z` 0.44-0.56, linear ramps of 0.01 (first-order Limber) | 1.64e-3 | 1.64e-3 |

The largest errors are now mostly at `L = 2000` and the same with and without Limber (in `highz`
and `z3` a smooth error growing to 3.6e-3 at `L = 2000` that the non-Limber part has too). The
error added at the switch is about 2-4e-4 (8e-4 at `6 chi/sigma_chi`, 1.3e-2 for first-order
Limber at `6 chi/sigma_chi`). At `8 chi/sigma_chi` the largest errors are within 1e-5 of these; at
`6 chi/sigma_chi` they are 1.1-1.2e-3 (`narrow`, `z0.3`, `z0.5`, `top hat`).

Against next-order Limber at `12 chi/sigma_chi` (Limber error only): `narrow` 3.5e-4 (2.0e-3
before), `z0.5` 2.3e-4 (2.0e-3), `z1` 2.6e-4 (2.4e-3), `magnif` 1.1e-3 (3.4e-3), and the `z1`
bins with magnification (and with `rel`) 1.2e-3 (2.4e-3). With magnification the difference is
an offset of about 1e-3 between the switch and `12 chi/sigma_chi` (Limber against the non-Limber
reference there) rather than an error falling with `L`; no converged non-Limber reference was
available to tell which is right (see below).

CMB spectra of window runs are bit-identical to before, and window x T, E change by < 5e-8.
Runs without windows (lensed with tensors, non-flat, matter power) and window runs with
`AccuracyTarget = 0` are bit-identical.

## Speed

Wall time in seconds on an idle 4-core machine, best of 3 after a discarded first call, over
two alternated rounds:

| case | before, 1 thread | now, 1 thread | before, 4 threads | now, 4 threads |
| --- | --- | --- | --- | --- |
| narrow | 1.70 | 1.48 | 0.49 | 0.45 |
| medium | 1.75 | 1.79 | 0.49 | 0.53 |
| lensing | 2.65 | 2.58 | 0.73 | 0.71 |
| magnif | 1.35 | 1.25 | 0.39 | 0.36 |
| highz | 0.98 | 0.90 | 0.29 | 0.27 |
| ten counts windows | 3.01 | 2.83 | 0.78 | 0.81 |
| 21cm (unchanged code) | 4.74 | 4.82 | 1.40 | 1.37 |

The gain is 5-15% for narrow windows, and within the noise otherwise.

The cost of the correction itself (splines over the evolved `k` and window time steps) is
negligible.

## Not done

- 21cm windows keep first-order Limber (their leading term is `exptau*wing*Delta_b`, but the
  line-of-sight velocity terms are not integrated by parts as for counts, so the density-like
  part would need separating; 21cm windows rarely reach their Limber switch).
- Lensing windows and the lensing potential keep first-order Limber (broad kernels, already
  accurate at their switches).
- Non-Limber number counts with magnification are not converged in `AccuracyBoost`:
  `limber_windows = False` for counts + magnification at `z = 1` (`sigma_z` 0.01) changes
  `W1xW1` by 4% at `L = 600` and 10% at `L = 1200` from `AccuracyBoost` 1 to 1.5 (default
  results, with Limber above the switch, agree with Limber to about 1e-3). This predates these
  changes and was not investigated.
