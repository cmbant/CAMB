# Batched flat line-of-sight integration

**Later changes:** non-flat models now mostly use the same Bessel table, also for batches of wavenumbers, and the other methods for them are
replaced, see `hyperspherical_bessels.tex`.

After the batched evolution of the scalar modes, more than half of the time of a flat lensed CMB run was in the
line-of-sight integration, although its loop over multipoles was already vectorized. It took about 1.3 ns for each Bessel
function used, four times more than the arithmetic needs: most of the time was spent reading the Bessel table (tens of MB) from
memory, and on short vector loops, as there are only about 40 multipoles for each time step.

Changes (`FlatSourceTransfers` in `cmbmain.f90`, used for all flat models):

- The Bessel table is stored in blocks of 8 multipoles, each contiguous in `x`. An integral over time for one block reads the
  table in order, and has a fixed vector length with the sums kept in registers.
- 32 neighbouring wavenumbers are done together, with the loop over blocks outside the loop over wavenumbers. Neighbouring
  wavenumbers use nearby parts of the table, so more of it is read from cache.
- The range of time steps is found once for each block, and the positions in the Bessel table with a vectorized loop.
- The integrals for `l < 32` cover a longer range of time. The previous range (`x < 80 l`) gave errors of 5e-4 in TT and 1e-3 in
  the tensor E and B spectra at `l < 30`. These are now below 1e-5. The same range is used in non-flat models, where the
  error in TT was also 6e-4.
- Redshift windows and custom sources use the same routine. For each block, the Bessel functions are evaluated once for the time
  steps where any source is used, then each source is integrated over the steps where it is non-zero. (The earlier separate
  routine for these looped over all multipoles at each time step, which is slow when the table is stored in blocks.)
- The Bessel function loop has an `!$OMP SIMD` directive, as gfortran 13 with `-march=native` otherwise gives code three times slower.
- Batches have fewer than 32 wavenumbers if needed to share the work between many threads.
- The lensing potential now uses the Limber approximation above the `k` resolved by the late time steps, about `2 pi*500/tau0` by default (1.5 times lower with [longer late-time steps](2026-12-24-late-time-sources.md)).
  Above that the steps are longer than the period of the Bessel functions, which are then aliased. The integral went further with
  increased `BessIntBoost` (errors of 2-5% at `L` of 300-400), reduced `TimeStepBoost` (10% for 0.5), or `LimberBoost` or `limber_phi_lmin` large enough
  not to use Limber above `L = 850` (3-16%), when changed on their own. It also did by default in closed models, where the error for
  `omk = -0.1` falls from 3e-3 to 1e-3. Other default results do not change, except for the lensing potential with narrow redshift windows
  at `L < 20` (by up to 2e-4, closer to the converged result). Lensing windows do the same if `TimeStepBoost < 1`.
- Limber approximation for the lensing potential in non-flat models (used for `L > 400` by default):
  - In closed models `sin(chi) = (L+1/2)/nu` has two solutions, and the second (`chi > pi/2`) was neglected. This matters if last scattering is
    beyond `pi/2`: the lensing potential was 0.6%, 3% and 12% low for `omk = -0.25, -0.3, -0.4` (with `H0 = 67.5`), now 0.1% or better.
  - The amplitude used `L` rather than `L+1/2`, and for closed models is now averaged over each integer step in `nu`.
- Direct integration in non-flat models was not stable going down into the dissipative region with Numerov steps. The lensing potential was up to
  1e-3 low at `L < 400`, and for `omk = 0.05-0.1` EE was 1e-3 off around `L = 30`. The Bessel function is now evaluated directly there if the time
  steps are too long for a single Numerov step, and otherwise at least every 10 steps. The lensing potential at `L` of 10-400 now agrees with the
  slow Olver integration to better than 1e-4 for `omk` of -0.1 to 0.3 (3e-4 for `omk = -0.3`), for up to 4% more CPU time.
- Custom sources with redshift windows and `Want_CMB = False` were only integrated from the start of the first window, so
  their spectra were several times too small. They are now integrated over all times.

## Speed

Time in seconds, for `camb.get_results` with `mnu = 0.06` and default accuracy settings (including non-linear lensing):

| | threads | before | after |
|---|---|---|---|
| `lmax = 2500` | 1 | 0.24 | 0.19 |
| `lmax = 4500` | 1 | 0.34 | 0.255 |
| `lmax = 2500` | 4 | 0.069 | 0.056 |
| `lmax = 4500` | 4 | 0.098 | 0.074 |

The remaining time is mostly the evolution (0.10s) and the non-linear
corrections (0.025s).

## Accuracy

Without redshift windows, the results agree with the previous code to 2e-6 for TT, EE and TE at `l > 32`, 2e-5 for the lensing potential, and 1e-4 for its
correlation with the temperature.

The late-time temperature sources (integrated Sachs-Wolfe and reionization) cannot be neglected at high `l`: they only change TT by 1e-5
for standard parameters, but are most of the correlation with the lensing potential at `l > 900`, and change TT by over 1e-3 for an optical depth of 0.3.

Redshift window spectra agree to 2e-5 of `sqrt(C_ii C_jj)`. Apart from the fixes above, non-flat models are only changed at `l < 32`, by the longer range of time.
