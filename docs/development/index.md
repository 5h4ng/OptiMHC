# Development

Use this page to set up OptiMHC and run local checks. The
[contributing guide](../CONTRIBUTING.md) explains how to report a bug, edit
the manual or submit code.

## Clone the Repository

```bash
git clone https://github.com/5h4ng/OptiMHC.git
cd OptiMHC
```

## Install Dependencies

OptiMHC uses [uv](https://docs.astral.sh/uv/) for dependency management (recommended):

```bash
uv sync --locked --group dev
```

Alternatively, using pip:

```bash
pip install -e .
pip install pytest ruff pre-commit uv
```

## Running Tests

CI runs Ruff and the fast test suite on Python 3.12. To run the same tests locally, use

```bash
uv run pytest -q -m "not integration and not raw_data"
```

The CLI smoke test runs Basic features and Mokapot on synthetic input. Tests for
Koina, NetMHCpan and NetMHCIIpan use simulated responses. When changing a predictor
interface, check it locally with the real service or executable. Before a release,
also run the fast suite on Python 3.10 and 3.11.

For local data tests, set `OPTIMHC_TEST_DATA` to the fixture directory.

```bash
uv run pytest                              # Include available integration tests
OPTIMHC_RUN_RAW_DATA=1 uv run pytest       # Also include the large mzML files
uv run pytest tests/test_psm_container_contract.py  # Single file
uv run pytest tests/ -k "test_config"      # Filter by name
```

## Linting and Formatting

OptiMHC uses [Ruff](https://docs.astral.sh/ruff/) for linting and formatting:

```bash
uv run ruff check .          # Lint
uv run ruff format .         # Format
uv run ruff format --check . # Check without modifying
```

Configuration: `line-length = 99`, rules `["E", "F", "I"]` (pycodestyle errors,
pyflakes, isort). `E501` (line too long) is ignored. Ruff excludes `docs/`.

## Pre-commit Hooks

```bash
uv run pre-commit install              # Install hooks
uv run pre-commit run --all-files      # Run all hooks manually
```

## Preparing a release

Keep the version unchanged during development. Add user-visible changes to
`CHANGELOG.md` under `Unreleased` as you make them. Document changes to results,
defaults and migration steps when applicable.

Choose a release milestone and preview the update from the repository root.
For example, to prepare a minor release, run

```bash
uv run --locked scripts/bump_version.py minor --dry-run
uv run --locked scripts/bump_version.py minor
uv run --locked optimhc --version
git diff -- pyproject.toml uv.lock CHANGELOG.md
```

Use `patch` for compatible fixes and `minor` for new functionality. During 0.x,
announce migrations in a minor release. Use `major` for the first stable release
and subsequent incompatible changes to the public interface.

The script requires at least one change under `Unreleased`. It uses the version
in `pyproject.toml`, updates the local package entry
in `uv.lock` and moves the pending changelog entries into a dated section. Review
these three files together for a dedicated release commit. Tagging the reviewed
commit as `vX.Y.Z` and publishing its changelog section are separate steps.

## Building Documentation

From the repository root, preview the manual locally or run a strict build
to check pages and links. Both commands load the documentation dependencies.

```bash
uv run --with-requirements docs/requirements.txt mkdocs serve
uv run --with-requirements docs/requirements.txt mkdocs build --strict
```
