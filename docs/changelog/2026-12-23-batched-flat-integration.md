# Batched flat line-of-sight integration

After the batched evolution of the scalar modes, more than half of the time of a flat lensed CMB run was in the
line-of-sight integration, although its loop over multipoles was already vectorized. It took about 1.3 ns for each Bessel
function used, four times more than the arithmetic needs: most of the time was spent reading the Bessel table (tens of MB) from
memory, and on short vector loops, as there are only about 40 multipoles for each time step.

Changes (flat models without source windows or custom sources, `FlatStandardTransfers` in `cmbmain.f90`):

- The Bessel table is stored in blocks of 8 multipoles, each contiguous in `x`. An integral over time for one block reads the
  table in order, and has a fixed vector length with the sums kept in registers.
- 32 neighbouring wavenumbers are done together, with the loop over blocks outside the loop over wavenumbers. Neighbouring
  wavenumbers use nearby parts of the table, so more of it is read from cache.
- The range of time steps is found once for each block, and the positions in the Bessel table with a vectorized loop.
- The integrals for `l < 32` cover a longer range of time. The previous range (`x < 80 l`) gave errors of 5e-4 in TT and 1e-3 in
  the tensor E and B spectra at `l < 30`. These are now below 1e-5.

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

The results agree with the previous code to 2e-6 for TT, EE and TE at `l > 32`, 2e-5 for the lensing potential, and 1e-5 for its
correlation with the temperature.

The late-time temperature sources (integrated Sachs-Wolfe and reionization) cannot be neglected at high `l`: they only change TT by 1e-5
for standard parameters, but are most of the correlation with the lensing potential at `l > 900`, and change TT by over 1e-3 for an optical depth of 0.3.

Non-flat models, and models with source windows, give identical results.
