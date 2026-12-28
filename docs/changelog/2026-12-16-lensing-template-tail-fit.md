# lensing-template-tail-fit: fit the high-L template tail over the last few acoustic peaks

- Date / issue id: 2026-12-16. Follow-up to shifting the template tail by `State%scale`, from a review of
  the merged lensing code.
- Symptom: with the tail shifted by `State%scale` and matched in amplitude at the single point `CP%Max_l`, lensed
  spectra over the top ~500 output multipoles are still biased for models whose acoustic scale or damping differs from
  the Planck 2018 template. Against lensed spectra from unlensed spectra computed to `L = 5000` (13 models: Planck
  2018 fiducial, `ombh2` 0.018-0.030, `omch2` 0.08/0.15, `omk` +0.04/-0.03, `nnu = 4`, `YHe = 0.32`, `H0 = 75`,
  `ns = 0.92`), with the cut at `L = 2700` and errors over `2000 <= L <= 2500`, the worst cases were TT `1.7e-3`,
  EE `3.9e-3` and TE `3.2e-3` (of `sqrt(TT*EE)`), all for `ombh2 = 0.030`.
- Root cause: (1) `State%scale` is the drag-epoch (BAO) scale ratio, not the CMB acoustic scale `theta_*`, and they
  differ by up to ~1% for baryon-density changes, putting the tail visibly out of phase; (2) a single-point amplitude
  match takes whatever peak phase sits at `CP%Max_l`, and the template's damping slope differs from the model's.
- Fix:
  - New `CAMBdata%lensing_template_l_scale()` (Python `CAMBdata.lensing_template_l_scale()`): the ratio of the
    Planck 2018 `theta_*` to the model's, from `z_star` (now computed whenever C_L are wanted); falls back to
    `State%scale` without a thermal history.
  - `FitTemplateTail` (`fortran/lensing.f90`) fits the template at `L/scale` to the model over the last (up to) 600
    multipoles below `CP%Max_l`: an EE phase shift (grid plus parabolic refinement, at most 40), log-linear
    amplitude ratios for TT and EE (slopes clipped to `3e-3`), and TE through the TT-EE correlation coefficient fitted
    with the shifted template coefficient, its phase derivative and a constant (clipped to `|r| < 0.99`). The
    residual at the cut is blended out over 150 L so the tail is continuous. Fewer than 100 usable multipoles fall
    back to the previous point matching.
  - `correlations.lensed_cls` mirrors this (`_fit_template_tail`), agreeing with the Fortran to `1e-6`.
- Result (same 13 models, worst case old -> new):
  - cut 2700, `L` 2000-2500: TT `1.7e-3 -> 6.7e-4`, EE `3.9e-3 -> 3.4e-4`, TE `3.2e-3 -> 2.6e-4`
  - cut 2200, `L` 2000-2100: TT `3.3e-3 -> 1.7e-3`, EE `1.3e-2 -> 1.3e-3`, TE `6.1e-3 -> 4.9e-4`
  - cut 3200, `L` 2000-3000: TT `2.8e-3 -> 7.6e-4`, EE `5.5e-3 -> 5.5e-4`, TE `2.6e-3 -> 1.8e-4`
  - Some individually small TT errors grow (e.g. `omch2` variants `1e-4 -> 4e-4`; fiducial `5e-6 -> 2e-5`), all well
    below the previous worst case.
- Robustness: the template's EE is slightly negative for template `L` ~ 6987-7262 (an artefact of the template
  file). Tails reaching there (lensing ranges up to `L` ~ 8000, e.g. boosted references at `lmax = 4000`) use a zero
  template correlation coefficient where TT*EE <= 0, and the fit falls back to point matching if the template is
  not positive over the fit window, or the fit window extends beyond the template (`L = 8000`, where the fit would
  be to a constant and the TE equations singular). In that fallback the matching at `Max_l` divided by the
  template EE, which near its zero crossing gave lensed EE errors of 6-23% (Planck-like model at `lmax = 6786`,
  `Max_l/scale` 6986.8 to 6986.5); where the template EE/TT is not within a factor 5 of the model's at `Max_l`, the
  EE tail now uses the TT template shape and the TE tail the model's correlation coefficient at `Max_l` decaying
  over 150 L (EE error `1e-4`).
- The template itself is not accurate above `L ~ 6000` (TT differs from a converged CAMB calculation of the same
  model by up to ~30%, EE by much more), and stops at `L = 8000`. Lensed spectra within ~1500 of `lmax` are
  therefore percent-level wrong for `lmax` above ~6000 (e.g. `lmax = 6500`: TT 3%, BB 6% against `lmax = 9500`,
  which needs no template), and for closed models where `Max_l/scale` exceeds 8000. (Follow-up: this was mostly the
  lensing potential cut at `L = 8000`, not the template's unlensed spectra; see
  `2026-12-16-lensing-potential-above-template.md`.)
- Lensing potential tail (found while checking the regenerated test references): lensed BB over the top ~600 output
  L was biased by up to `1.6e-2` with both the old and the new CMB tails (Planck-like models at `Max_l = 3000`,
  comparing against `Max_l = 5000` with the same `C_L^phiphi` below 3000). The cause is the `C_L^phiphi` tail above
  `CP%Max_l`, matched to the template only at `CP%Max_l`: the template's slope differs from linear-lensing models
  (template/model `1.10, 1.31, 1.60` at `Max_l + 500, 1500, 3000`; `1.01-1.06` for non-linear lensing). In Python
  with identical inputs, the phi tail alone gives `+1.2e-2` in BB at `L = 2834`, the CMB tail alone `-4e-4`.
  `FitPhiTail` fits `log(CPP/template)` over the last (up to) 600 L with the same blend as TT/EE (now linear in
  `log L`, see [2026-12-16-lensing-potential-above-template.md](2026-12-16-lensing-potential-above-template.md)); `correlations._fit_phi_tail` mirrors it. Fortran output with `C_L^phiphi` fixed, `L` 2234-2834,
  old -> new (TT, EE, BB, TE): `ombh2 = 0.025` `5.3e-4, 1.2e-3, 7.2e-3, 1.4e-3 -> 3.4e-4, 3.3e-4, 2.4e-4, 7.7e-5`;
  `omch2 = 0.08` `4.3e-4, 1.3e-3, 7.7e-3, 2.9e-4 -> 1.6e-5, 8.5e-5, 1.7e-3, 4.2e-6`; `omk = 0.04`
  `3.6e-4, 1.2e-3, 1.6e-2, 2.2e-4 -> 5.3e-5, 5.7e-5, 6.8e-4, 9.0e-6`; `ombh2 = 0.022`
  `1.1e-4, 7.0e-4, 1.5e-2, 3.1e-4 -> 2.4e-5, 1.5e-4, 1.4e-3, 1.3e-5`; `nu_masssplit`
  `1.1e-4, 5.5e-4, 1.3e-2, 1.3e-4 -> 5.7e-5, 5.4e-5, 2.2e-3, 4.3e-5`. (The phi template above `Max_l` is not
  itself fully converged in `max_eta_k`: raising it 3x changes `C_L^phiphi` by `1.3%` at `L = 3000`, `5%` at 4500.)
- `camb_test_slow` EDE regression value for lensed BB at `L = 3000` (`lmax = 3000`, so `Max_l = 3200`) updated:
  `0.0177716 -> 0.0177003`, against `0.0176896` with `Max_l = 5200` (error `4.6e-3 -> 6e-4`).
- Tests: `camb_test` passes, including the Python vs Fortran lensing comparison (now with
  `template_l_scale=data.lensing_template_l_scale()`), and new `testLensingTemplateTailFit`
  (`ombh2 = 0.03`, cut 2700, checks the lensed spectra at `L` 2000-2500 against the untruncated result; fails with
  the point-matched tail: EE `1.7e-3`); it also checks BB with `C_L^phiphi` truncated at the cut (`1.1e-4`, against
  `8.6e-4` with the point-matched phi tail).
