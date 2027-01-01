# Contributing to CAMB

Thank you for your interest in contributing to CAMB! This guide will help you set up your development environment and understand our code standards.

## Development Setup

### 1. Clone and Install

```bash
git clone --recursive https://github.com/cmbant/CAMB.git
cd CAMB
pip install -e .[dev]
```

### 2. Install Pre-commit Hooks

```bash
git config core.hooksPath .githooks
```

The repository ships a portable `.githooks/pre-commit` wrapper that looks for `pre-commit` in the CAMB devcontainer
environment first, then in the current checkout's `.venv`, then in the main checkout's `.venv` when you are committing
from a linked worktree, then on your `PATH`. This keeps the same checkout working on a Linux devcontainer and a Windows
host without rewriting the hook each time you switch environments.

### 3. Code Formatting Standards

CAMB uses [Ruff](https://docs.astral.sh/ruff/) for Python formatting and linting:

- **Line length**: 120 characters
- **Quote style**: Double quotes
- **Python version**: 3.10+
- **Import sorting**: Automatic via ruff
- **Target version**: py310

The pre-commit hooks include:

- **Ruff formatting and linting** (Python files)
- [`forformat`](https://github.com/cmbant/forformat) for Fortran formatting, using the `[tool.forformat]` settings in
  `pyproject.toml`
- **Trailing whitespace removal** (Python, Fortran, Jupyter notebooks)
- **End-of-file fixing** (Python, Fortran, Jupyter notebooks)
- **PyUpgrade** for Python 3.10+ syntax

The Fortran hook comes from the [`forformat-pre-commit`](https://github.com/cmbant/forformat-pre-commit) hook
repository, installs the published [`forformat`](https://github.com/cmbant/forformat) wheel, operates on the Fortran
files selected by pre-commit, and excludes the `forutils` submodule. `forformat` uses the surrounding Git checkout to
resolve declarations while modifying only the selected files.

### 4. Before Committing

The pre-commit hooks will run automatically, but you can also run them manually:

```bash
# Run all pre-commit hooks
pre-commit run --all-files

# Run the Fortran hooks on selected files
pre-commit run forformat fortran/path.f90

# Run only ruff formatting
pre-commit run ruff-format --files camb fortran/tests

# Run only ruff linting with fixes
pre-commit run ruff-check --files camb fortran/tests
```

## Testing

Run the test suite to ensure your changes don't break anything:

```bash
python -m unittest camb.tests.camb_test
```

The GitHub workflows run all the Python tests (skipping `camb_test_slow` if `CAMB_TEST_FAST` is set), and compare output
files with reference results. To do the same locally:

```bash
# All Python tests (about 2 minutes with four cores)
python -m unittest discover -s camb/tests -p "*_test*.py"

# Regression test against reference results (about a minute)
python fortran/tests/run_tests.py --clean --keep_reference
```

The regression test can be skipped if numerical results cannot change. If a change is meant to alter the results, explain
any mismatches in the pull request. With `--keep_reference` the reference results are only downloaded the first time, and
kept in the system temporary directory.

To check the effect of a change on speed, `python scripts/benchmark.py --compare DIR` times standard models for a range of
numbers of threads, compared to CAMB built in another directory.

## VS Code Setup

The repository includes VS Code configuration files with:

- **Recommended extensions**: Python, Ruff, Fortran linter
- **Format on save**: Enabled with Ruff as the default Python formatter
- **Rulers at 120 characters**
- **Pylance settings**: Configured to silence most NumPy-related type errors
- **Fortran formatting**: Configured with forformat in `pyproject.toml`; the same settings are used by the `forformat`
  pre-commit hook
- **Fortran project context**: The Modern Fortran adapter passes the workspace folder to forformat so it can find the
  checkout and its `pyproject.toml`

### Recommended Extensions

The following extensions will be suggested when you open the project:

- `ms-python.python` - Python support
- `ms-python.debugpy` - Python debugging
- `charliermarsh.ruff` - Ruff formatter and linter
- `fortran-lang.linter-gfortran` - Fortran support

The committed workspace settings only help VS Code discover a local `./.venv`; the devcontainer sets its
container-local interpreter separately, so host and container environments do not fight each other.

### Optional Fortran Tools

For enhanced Fortran development, you may want to install:

```bash
pip install forformat fortls
```

Note: You may need to configure global VS Code settings for Fortran tool paths.

## Pull Request Guidelines

1. **Install pre-commit hooks** before making changes
2. **Test your changes** locally
3. **Write clear commit messages**
4. **Keep PRs focused** on a single feature or fix
5. **Update documentation** if needed, and the change log for significant changes (see below)
6. **Ensure CI passes** - GitHub Actions will check formatting and run tests

### Change log

- Most changes only need a clear PR description, with before/after numbers if results or speed change, and a short code
  comment where the reason is not obvious.
- Add a line to `CHANGELOG.md` if results or speed change significantly for typical use, or if users need to know about
  a new option, changed behaviour or an important bug fix.
- Add a note in `docs/changelog` only if the change is complex, or needs a derivation or careful justification that will
  still be useful later. Keep it short, and link to it from `CHANGELOG.md` if there is an entry there.

## Questions?

- Check the [documentation](https://camb.readthedocs.io/)
- Ask on [CosmoCoffee](https://cosmocoffee.info/viewforum.php?f=11)
- Open an issue for bugs or feature requests

## For AI Agents

If you're an AI agent contributing code, follow these guidelines:

### 1. Use Standard Ruff/Pre-commit Settings

### 2. Clear Attribution in PRs

- **Use author name "AI agent"** when creating PRs
- **Include clear commit messages** indicating AI authorship:
  ```bash
  git commit -m "Fix issue XYZ (AI agent)"
  ```
