# Redshift Window Accuracy And Speed

## Summary

At default settings (`AccuracyTarget > 0`) redshift-window spectra were up to about 1% of
`sqrt(C_ii C_jj)` off for number count, magnification and lensing windows. Three changes bring
the largest errors at `L >= 30` in the test cases to 0.1-0.4%; further changes then remove most
of the extra cost, so window runs are about as fast as before (from 1.15 times slower with
narrow windows to 1.5 times faster with lensing windows).

## Accuracy changes

- **Projected BAO resolved in L.** Number count and 21cm windows narrower than a few BAO scales
  have `C_l` oscillating in `L` with period `2 pi chi/r_s`. Gaps in the multipole samples are
  subdivided to about six samples per period up to `L = 0.35 chi` (`ResolveWindowBAO` in
  `lSamples_init`).
- **Counts Limber switch** at `12 chi/sigma_chi` instead of `6 chi/sigma_chi` (first-order Limber
  is about 1% off at the old switch). Smooth windows now switch at 7, see
  [2026-12-22-next-order-limber.md](2026-12-22-next-order-limber.md).
- **Lensing windows and magnification** are integrated without Limber to twice the `k`
  (`WindowKmaxForL`; the time steps only resolve half of it, `WindowKmaxForSteps`); number count
  windows are integrated to the `k` needed at each `L` (`window_qmax_l`). This includes `L` above their own Limber switch if another window has a higher
  one, as their cross-spectrum uses both transfer functions there: otherwise `z = 0.2` counts lost
  most of their correlation with the magnification of `z = 4` counts at `L = 200-400` (8e-2 of
  `sqrt(C_ii C_jj)`). The magnification source of a number count
  window has the lensing kernel of the window: it is integrated to the `k` a lensing window at
  the same distance would need at the counts Limber switch (`36 L/chi0`), not to the counts
  `k` range (which left it up to 2% of `sqrt(C_ii C_jj)` off for a broad `z = 2` window at
  `lmax = 400` without other lensing windows). `max_eta_k` (the `k` range of the sources) also
  uses `WindowKmaxForL` at `lmax`: with half of it the non-linear power of a `z = 2` lensing window
  was up to 0.9% low above the Limber switch, now 0.13%.
- **Lensing kernels near the observer.** The kernels and single-point Limber sources have a `1/chi`
  factor, so `chi` times them is interpolated: the `L = 2` power of a `z = 0.1` lensing window was
  0.5-1% low.

- **Broad windows next to narrow ones.** Number count and 21cm windows were all integrated
  without Limber to the largest `k` any of them needed, but the time steps over each window only
  resolve the `k` up to its own Limber switch, so a broad window got spurious power when run with
  a much narrower one (also before these changes). Each window now uses its own `k` limit at each
  `L` (`window_qmax_l`). For counts at `z = 0.52` (`sigma_z` 0.03) with a `sigma_z = 0.005`
  neighbour the error falls from 1.6e-2 (3.9e-2 before all changes) to 3.4e-3; for 21cm at
  `z = 1.51` with a narrow counts window from 1.5e-2 (8e-3) to 3.5e-3.
  For counts the limit is at least `8/sigma_tau`, as splined windows can have sharper features than a
  Gaussian, but no window goes beyond the `k` that one still below its Limber switch needs, and the `k` range covers `2.5/sigma_tau`: counts at
  `z = 1` with `sigma_z = 0.001` were 5-15% low at `lmax = 300`. With `1/sigma_tau` counts at `z = 3`
  with `sigma_z = 0.005` were still 5% low at `lmax = 400`, now 5e-4.
  The Bessel table only covers the `k` sampled (`Max_eta_k`), which can be much less than
  `8/sigma_tau`: a 0.01 MHz window at `z = 50` needs 0.5 GB rather than 1.4 GB.
- **Magnification as CMB lensing.** The magnification source of number counts has a broad lensing
  kernel over the whole line of sight, where the time steps do not resolve `j_l(k chi)` at high
  `k`. Its transfer functions now use the same single-point Limber approximation as the CMB
  lensing potential (`l >= limber_phi_lmin`, or high `k`), which also saves its Bessel sums. The
  counts source stays limited to its own `k` range also with `limber_windows = False` (the larger
  `k` range for the magnification had made such runs up to 30% wrong), and `max_eta_k` covers the
  range a lensing window would need. Against runs with four times the time steps, counts with
  magnification (`NonLinear_both`) at `z = 1` (`sigma_z` 0.01, 0.05) and `z = 2` (0.3) are now
  within 1.6e-3 with Limber windows and 1.5e-4 without. CMB spectra of runs with
  magnification change by up to 7e-5.
- **Magnification x lensing windows.** Below the counts Limber switch their cross-spectra use the
  non-Limber transfer functions of both, but the lensing window was only integrated to the `k` it
  needs up to its own switch at `limber_phi_lmin`, losing part of the magnification x lensing
  signal (up to 2.8e-3 of `sqrt(C_ii C_jj)`, with a step at the switch, for `sigma_z = 0.005`
  counts and a lensing window at `z = 0.5`). All lensing kernels now go to the same `k`. Above
  the `k` its own time steps are set for (`window_q_resolved`) each lensing window uses the
  single-point approximation: integrating it further, up to the range of the other windows, gave
  spurious power (1-2e-3 in the auto-spectrum at `L = 90` for a `z = 2` lensing window next to
  `z = 0.5` counts with `sigma_z` 0.005 or 0.001, with `NonLinear_both`). It is not used at lower
  `k`: the end of the kernel is sharp next to a narrow counts window at the same distance, and
  that gave errors of 2e-3 at `L = 110`. Magnification has the same sharp end but no fine time
  steps, and keeps the approximation at all `k`. The error only matters for narrow windows
  dominated by magnification (about 1.4e-3 at `L = 103` for bias 0.05 and `sigma_z = 0.005`, less
  than 2e-4 for bias 0.5).
- **Windows that are not smooth.** The redshift distortions of number counts are integrated by parts,
  giving terms in the second derivative of the window over `k^2`. If a `W(z)` table ends before `W`
  falls to zero this is only limited by the time steps, which had two problems:
  - Spline derivatives did not cancel when integrated where the time step changes, giving spurious
    power at low `L` (24 times the total at `L = 2` for a top hat over `0.49 < z < 0.51`, and 5e-3 of
    the `L = 2` correlation with the lensing potential for a Gaussian cut at 3 sigma). Derivatives are
    now finite differences that sum by parts exactly (`SetCountDerivatives`).
  - In the Limber approximation the spikes are squared: 20% of the total at `L = 165` for a Gaussian
    cut at 2 sigma, and 20 times the total at `L = 112` for a top hat over `0.8 < z < 1.2`. Limber now
    uses the density source alone at time steps where these terms are not small compared to it
    (`SetDensityOnly`), which never happens for smooth windows.

  The cut Gaussians are now accurate to 3e-3 and top hats to about 1% (2% with source evolution).
  There is no other special treatment of sharp edges. Giving the first and last time steps the exact
  fraction of them in the window, and using Limber only at higher `L`, reduces the errors for top
  hats to 3e-3, but they take 2-3 times longer.
- **Windows with separate peaks.** The end of a window was set where it first became negligible,
  so in the Limber approximation the later peaks were lost (also before these changes). The Limber
  switch and time steps also allow for a lower peak further away than the tallest one: `C_l` for peaks
  at `z` 0.8 and 2.5 was 1.4% wrong at `L = 152`, now within 5e-4.

## Speed changes

- **CMB multipoles unchanged.** The samples added for the BAO are recorded (`lSamples%cmb_ix`
  lists the others). CMB spectra, custom-source spectra and their crosses with windows, and the
  lensed spectra (including the size of the lensed arrays, `lmax_lensed`) use the samples they
  would have without windows. The CMB and custom sources are not integrated at the added samples;
  the lensing potential only where it is not Limber (below `limber_phi_lmin`), for its crosses
  with windows. Only window x window and lensing potential x window spectra use all samples. In
  Python, `ClTransferData.cmb_ix` gives the indices of the CMB samples in `L`, and
  `ClTransferData.get_transfer` returns only these for the CMB and custom sources (the CMB transfer
  functions in `delta_p_l_k` are zero at the added samples). The CMB spectra of window runs are
  then within 1e-4 of those before the accuracy changes, and the long-test reference
  `params_counts_1bin` matches again.
- **Window sources only where used.** At each `k` the window sources are integrated only up to
  the last multipole at which one of the windows whose sources are non-zero at that `k`, or the
  lensing potential, is not yet Limber (window x window spectra use the transfer functions of both
  where either is not Limber). Above this, window and magnification sources contribute nothing to
  any spectrum, except for their correlations with the CMB temperature and polarization. These use
  Limber from `L = 103` (`limber_cmb_window_lmin`), changing them by up to 4e-4 of
  `sqrt(C_ii C_jj)`.
- **Recombination time steps.** With redshift windows `max_eta_k` is set by the windows' high-`k`
  needs (often `k*tau0 ~ 1e5`), and the recombination time step `4/qmax` with it. As for CMB-only
  runs with lensing, recombination is now sampled for the range the CMB needs (redshift windows
  have their own time steps), except with custom sources. With 21cm windows this was only done
  later: with a lensing window they then use about 7 times fewer steps, and take 0.3 s rather than
  1.2 s at `lmax = 4000`. The other
  test cases have 1.4-2 times fewer time steps in total; CMB `C_l` change by up to 1e-4 (their
  error against a high-accuracy reference is unchanged) and window spectra by under 5e-6.
- **High-`k` steps.** Above `max_k_dk` window runs used the CMB's `dk`. The `C_l` integrand of a
  narrow window at distance `chi0` oscillates in `k` with period `pi/chi0` (`j_l(k chi0)^2`), and
  the trapezoid sum aliases it to a constant when the step is a multiple of the period; for flat
  models `dk` is about 0.84 of the CMB period (`2.625/tau0`, or `1.875/tau0` with
  `AccuracyTarget = 0`). Up to the `k` of the number count and 21cm windows the step is now up to
  twice `dk`, keeping the same fraction of the shortest period for the most distant part of any
  window (and for its correlation with the CMB, period `2 pi/(tau0 + chi)`; with custom sources
  `dk`). Twice `dk` changes window `C_l` at `z <= 1.5` by under 3e-4 of `sqrt(C_ii C_jj)` without
  changing their accuracy. Above that only lensing windows, magnification and smooth CMB sources
  remain, with twice `dk`, and above the `k` of the CMB and of the number count windows only
  lensing windows and magnification, whose transfer functions are smooth in `log(k)`, with
  logarithmic steps of `0.01/IntSampleBoost`. (A fixed twice `dk` aliased for 21cm windows at `z`
  35-50, where `2 chi0 dk` is close to `2 pi`: 4-8% errors at `z` 37.6 and 40 with a `z = 0.5`
  lensing window at `lmax = 1000`, against 3e-4 now.)
- **Number counts that are not small at `z = 0`** (e.g. a Gaussian at `z = 0.02` with `sigma_z = 0.05`)
  get power from high `k` near the observer, and were 5-15% wrong. They now use the `k` range of
  a lensing window. This makes them slower, but does not affect realistic `n(z)` going to zero at `z = 0`.
- **Windows sampled locally.** The start, end and lensing kernel of each window are found with a
  finer sampling of the window alone (`SampleWindow`), not of the whole thermal history, which also
  changed the CMB slightly.

The integration loops were later replaced by blocks of multipoles, see
[2026-12-23-batched-flat-integration.md](2026-12-23-batched-flat-integration.md). The timings below are from before that.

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

Wall time in seconds, `lmax = 2000` (`lmax = 1000` for the last two), first call discarded, best
of 3 and of two rounds, on an otherwise idle 4-core machine. "Before" is master, "accuracy only"
the accuracy changes without the speed changes (timed earlier on the same machine):

| case | before, 1 thread | accuracy only | now | before, 4 threads | accuracy only | now |
| --- | --- | --- | --- | --- | --- | --- |
| narrow | 1.64 | 3.09 | 1.88 | 0.58 | 0.93 | 0.65 |
| medium | 2.16 | 3.30 | 1.76 | 0.69 | 0.94 | 0.63 |
| lensing | 3.98 | 7.11 | 2.66 | 1.42 | 2.01 | 0.93 |
| magnif | 1.10 | 1.80 | 1.15 | 0.37 | 0.53 | 0.49 |
| highz | 1.00 | 1.45 | 0.99 | 0.37 | 0.46 | 0.41 |
| 21cm `z = 40` + lensing `z = 0.5` | 3.93 | | 4.54 | 1.21 | | 1.61 |
| counts `z = 10` + lensing `z = 0.5` | 2.84 | | 2.50 | 0.84 | | 0.97 |

Repeated timings with 4 threads vary by up to about 20%.

The medium case without Limber (4 threads) takes 191 s before, 372 s with the accuracy changes
alone and 180 s with the speed changes.

## Checks

- `AccuracyTarget = 0` results were identical to those before the first accuracy changes, and runs
  without redshift windows (lensed, unlensed, tensor, non-flat, matter power) bit-identical. The later
  fixes for window derivatives, several peaks and lensing kernels near the observer also apply for
  `AccuracyTarget = 0`: smooth windows change by about 1e-3, and without windows the lensing
  potential power by 4e-4 at `L = 2`.
- `camb.tests.camb_test` and `camb.tests.batched_evolution_test` pass.
- `params_counts_1bin` matches its long-test reference (unlensed TT within 1e-5).
- Unit tests: lensed array sizes, CMB samples and CMB transfer functions with an added window
  (`testWindowCMBSamples`), the magnification `k` range (`testWindowMagnificationKRange`), and
  windows with two peaks or a much narrower neighbour. The other cases here were checked by hand.

## Review follow-up

Changes after an external review, with max `|dC|/sqrt(C_ii C_jj)` (window x window and lensing
potential x window, `L >= 30` unless stated) before and after them:

| case | reference | master | before | after |
| --- | --- | --- | --- | --- |
| 21cm `z = 37.6` + lensing `z = 0.5`, `lmax = 1000` | `IntkAccuracyBoost = 2` | 8.6e-4 | 8.3e-2 | 8.6e-4 |
| 21cm `z = 40` + lensing `z = 0.5`, `lmax = 1000` | `IntkAccuracyBoost = 2` | 2.8e-4 | 4.1e-2 | 3.1e-4 |
| 21cm `z = 37.6`, `lmax = 2000` | `IntkAccuracyBoost = 2` | 9.4e-4 | 4.4e-2 | 9.4e-4 |
| counts `z = 10` (`sigma_z` 0.005), `lmax = 1000` | `IntkAccuracyBoost = 2` | 2.7e-4 | 8.1e-4 | 2.9e-4 |
| counts + magnification `z = 2` (0.3), `lmax = 400`, `L >= 10` | high accuracy | 4.5e-3 | 1.8e-2 | 3.3e-3 |
| counts + magnification `z = 1` (0.05), `lmax = 400`, `L >= 10` | high accuracy | 9.6e-3 | 4.7e-3 | 2.3e-3 |
| lensing `z = 0.5` (0.05), `lmax = 95`, `L >= 10` | high accuracy | 8.9e-4 | 8.9e-4 | 2.1e-4 |

The five test cases above are unchanged (`narrow`, `medium` and `lensing` window spectra are
identical; `magnif` and `highz` change by < 3.5e-4 and < 1e-5, with the same accuracy). Runs
without windows are bit-identical. Not integrating the CMB at the added samples makes the narrow
case about 1.2 times faster; the magnification `k` range made the `magnif` case about 1.3 times
slower (recovered by the Limber approximation for magnification), and runs with number count or 21cm windows beyond `z ~ 3.7` with other windows reaching
high `k` up to about 1.2 times slower than without the high-`k` step fix.

## Not done

- Using a subset of the time steps for the CMB sources at multipoles where no window is needed: this
  did not make runs with narrow windows faster at `lmax = 6000`.
- Integrating the CMB sources above `max_k_dk` only over the window times (their part correlated
  with the windows) would save more for narrow windows but changes TT by 1.7e-4.
- A next-order Limber approximation for number counts: see `2026-12-22-next-order-limber.md`.
