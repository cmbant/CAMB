# Redshift Window Accuracy And Speed

## Summary

At default settings (`AccuracyTarget > 0`) redshift-window spectra were up to about 1% of
`sqrt(C_ii C_jj)` off for number count, magnification and lensing windows. Three changes bring
the largest errors at `L >= 30` in the test cases to 0.1-0.4%; further changes then remove most
of the extra cost, so window runs are about as fast as before (narrow number count windows up
to 1.3 times slower, lensing windows 1.5 times faster).

## Accuracy changes

- **Projected BAO resolved in L.** Number count and 21cm windows narrower than a few BAO scales
  have `C_l` oscillating in `L` with period `2 pi chi/r_s`. Gaps in the multipole samples are
  subdivided to about six samples per period up to `L = 0.35 chi` (`ResolveWindowBAO` in
  `lSamples_init`).
- **Counts Limber switch** at `12 chi/sigma_chi` instead of `6 chi/sigma_chi` (first-order Limber
  is about 1% off at the old switch).
- **Lensing windows and magnification** are integrated without Limber to twice the `k`
  (`WindowKmaxNonLimber`); number count windows keep the `k` range they had, and window sources
  above their own limit are zeroed (`window_qmax`).

## Speed changes

- **CMB multipoles unchanged.** The samples added for the BAO are recorded (`lSamples%cmb_ix`
  lists the others). CMB spectra, custom-source spectra and their crosses with windows are
  interpolated from the samples they would have without windows, and the CMB and custom sources
  are not integrated at the added samples. Only window x window and lensing potential x window
  spectra use all samples. (`get_cmb_transfer_data` CMB transfer functions are zero at the added
  samples.) The CMB spectra of window runs are then within 1e-4 of those before the accuracy
  changes, and the long-test reference `params_counts_1bin` matches again.
- **Window sources only where used.** At each `k` the window sources are integrated only up to
  the last multipole at which one of the windows whose sources are non-zero at that `k`, or the
  lensing potential, is not yet Limber (window x window spectra use the transfer functions of both
  where either is not Limber), and wherever the CMB is integrated (for their crosses). Above this,
  window and magnification sources contributed nothing to any spectrum. This changes no results.
- **Recombination time steps.** With redshift windows `max_eta_k` is set by the windows' high-`k`
  needs (often `k*tau0 ~ 1e5`), and the recombination time step `4/qmax` with it. As for CMB-only
  runs with lensing, recombination is now sampled for the range the CMB needs (number count and
  lensing windows have their own time steps), except with 21cm windows or custom sources. The
  test cases have 1.4-2 times fewer time steps in total; CMB `C_l` change by up to 1e-4 (their
  error against a high-accuracy reference is unchanged) and window spectra by under 5e-6.
- **High-`k` steps.** Above `max_k_dk` window runs used the CMB's `dk` (set by oscillations with
  period `2 pi/chi_*`); window transfer functions oscillate more slowly, and twice `dk` changes
  window `C_l` by under 3e-4 of `sqrt(C_ii C_jj)` without changing their accuracy (three times:
  6e-4 for the `z = 1.5` narrow window). Above the `k` of the CMB and of the number count windows
  only lensing windows and magnification remain, whose transfer functions are smooth in `k`: the
  step there is four times larger again (changes below 1e-6; 40 times larger changes 1e-4).

`DoFlatIntegration` (windows and custom sources) already loops over time outside and multipoles
inside, with unit-stride vectorized Bessel evaluation, so the loop structure is unchanged; the
multipole list it integrates is now compacted to the samples needed at each `k`.

## Accuracy

Max `|dC|/sqrt(C_ii C_jj)` over window x window and lensing potential x window spectra,
`30 <= L <= 2000`. References: `AccuracyBoost = 2`, `lSampleBoost = 4`, `lAccuracyBoost = 2`,
without Limber for `narrow` and `highz` (the others with Limber; see the case list below).

| case | windows | before | accuracy changes | with speed changes |
| --- | --- | --- | --- | --- |
| narrow | counts `z` 0.5, 0.51 (`sigma_z` 0.005), 1.5 (0.01) | 1.29e-2 | 2.79e-3 | 2.79e-3 |
| medium | counts `z` 0.3 (0.03), 0.7 (0.05), lensing `z` 1 (0.3) | 1.23e-2 | 2.44e-3 | 2.44e-3 |
| lensing | lensing `z` 0.5 (0.05), 2 (0.5), counts 0.3 (0.02) | 7.73e-3 | 2.44e-3 | 2.44e-3 |
| magnif | counts + magnification `z` 1 (0.05), lensing `z` 2 (0.1) | 1.01e-2 | 3.50e-3 | 3.50e-3 |
| highz | counts `z` 4 (0.05), 8 (0.3) | 1.21e-2 | 4.02e-3 | 4.02e-3 |

Window crosses with CMB T and E (`L >= 30`) are unchanged (0.2-1.6e-3 against these
references in all three versions). Without Limber (`limber_windows = False`, medium case) the
window spectra are identical to those with the accuracy changes alone (9.5e-4 against the Limber
reference, 1.2e-2 before).

## Speed

Wall time in seconds, `lmax = 2000`, first call discarded, best of 3 (and of two rounds), on an
otherwise idle 4-core machine:

| case | before, 1 thread | accuracy only | with speed | before, 4 threads | accuracy only | with speed |
| --- | --- | --- | --- | --- | --- | --- |
| narrow | 1.53 | 3.09 | 1.79 | 0.45 | 0.93 | 0.60 |
| medium | 2.17 | 3.30 | 1.73 | 0.62 | 0.94 | 0.52 |
| lensing | 3.93 | 7.11 | 2.58 | 1.10 | 2.01 | 0.78 |
| magnif | 1.10 | 1.80 | 1.11 | 0.36 | 0.53 | 0.38 |
| highz | 0.88 | 1.45 | 0.85 | 0.30 | 0.46 | 0.33 |

The medium case without Limber (4 threads) takes 191 s before, 372 s with the accuracy changes
alone and 180 s with the speed changes.

## Checks

- `AccuracyTarget = 0` results are identical to those before the accuracy changes, and runs
  without redshift windows (lensed, unlensed, tensor, non-flat, matter power) are bit-identical.
- `camb.tests.camb_test` and `camb.tests.batched_evolution_test` pass.
- `params_counts_1bin` matches its long-test reference (unlensed TT within 1e-5).

## Not done

- Integrating the CMB sources above `max_k_dk` only over the window times (their part correlated
  with the windows) would save more for narrow windows but changes TT by 1.7e-4.
- Dropping the window transfer functions above all Limber switches where the CMB is integrated
  (used only for their crosses with T and E) is not safe: those correlations reach 1e-3 at
  `L > 300` for high-redshift windows.
- A next-order Limber approximation, which could let number counts switch to Limber earlier
  again, was not tried.
