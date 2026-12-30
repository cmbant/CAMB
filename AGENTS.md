# Project Overview

This is the CAMB Python cosmology code, wrapping Fortran 2003 for numerics.

---

# Coding Standards

## Python
- Use Python 3.10+ with modern type-hint syntax.
- Use double-quotes for strings; maximum line length is 120.
- Code is auto-formatted by **ruff**, including import reordering.
- Use the **pre-commit** command line to run ruff check/format (e.g., `pre-commit run --all-files`); do not invoke `ruff` directly.
- Ruff/pyupgrade hooks and their configuration live in `.pre-commit-config.yaml`
- All code must be Python or Fortran only—no bash scripts except for devcontainer setup and GitHub Actions.
- In the devcontainer use this python env:

`/home/vscode/.local/share/camb-devcontainer/.venv/`

## Fortran
- Use modern Fortran 2003, compiled with **gfortran** or Intel **ifx**/**ifort** (or - less tested - flang).
- `/forutils` is a git submodule containing shared Fortran utilities and classes.
- Use lowercase for fortran keywords (uppercase for $OMP lines); max line length 120
- For guidance on modifying Fortran or wrapped Fortran code, see `/docs/source/modifying_code.rst`.

---

# Development Workflow

## Installation & Build
- Use `pip install -e .` for the initial editable install.
- After the first install, use `python setup.py make` to quickly rebuild the Fortran for use with Python after any fortran changes.
- If `python setup.py make` produces stale `.mod` type-mismatch errors, or errors after changing fortran type layout, run `python setup.py clean` first (not normally needed).

## Testing
- **Default test:** `python -m unittest camb.tests.camb_test`. This takes about a minute with four cores, allow enough timeout.
  - After changing the perturbation equations or their evolution also run `camb.tests.batched_evolution_test`.
  - After changing the non-linear power also run `camb.tests.hmcode_test` (under a second).
- **Regression test** against precomputed results: `python fortran/tests/run_tests.py --clean --keep_reference` (about a minute;
  keeps the reference outputs in the temporary directory). Run it after changes that can affect numerical results.
- For (hyper-)spherical Bessel functions and other mathutils run `python -m unittest camb.tests.mathutils_test`.
- Only add tests worth their run time (at most a few seconds each), extending existing ones where possible.

## Configuration
- See `CONTRIBUTING.md` for installation, cloning, modification guidelines, contribution instructions, pre-commit setup, and VS Code configuration.

## Temporary Worktrees
- if a temp worktree is needed can use this script: .agents/skills/isolate-accuracy-fix/scripts/make_tmp_tracked_copy.py
  (isolate-accuracy-fix skill should not usually be read unless specifically requested; script can be used separately)
  It prints the commands to rebuild and to remove the copy.
- Never build two worktrees with the same CAMB_BUILD_DIR (set to /tmp/camb-build in the devcontainer): objects from one
  are silently linked into the other. For other temp worktree builds unset it, or set it to a new temp location.
---

# Maintenance & Versioning
- When updating the version, update **both**:
  - the Python `__version__`, and
  - the version defined near the top of `fortran/config.f90`.
- When adding new class or `.ini` file parameters, make sure to check python class write_ini or the corresponding `.ini` write logic in `camb/_ini.py`.

---

# Physics & Numerical Guidance
- When plotting fractional differences for cross-spectra, use e.g. $\Delta TE / \sqrt{TT \cdot EE}$.
- If `lmax` is given, the default `lens_potential_accuracy=None` sets it automatically, which is normally accurate enough.
  Set it to 8 or so for high-accuracy lensing spectra at high ell (this mainly increases `kmax`).
- Changes to the scalar equations must work for both single modes and batches of modes, see
  `/docs/source/modifying_code.rst`.
- Approximations used for the perturbations are described in
  `/docs/changelog/perturbation_approximations.tex`.
- Do not add a `CHANGELOG.md` entry or `/docs/changelog` note by default: see "Change log" in `CONTRIBUTING.md`.
- Use `python -m camb.check_accuracy` to assess numerical stability by comparing a default run to a high-accuracy run.
- Test the accuracy and speed of changes up to at least `lmax` of 4000-6000.
- When testing timing, always discard first camb call (which precompute Bessels etc.)
