# Contributing to OptiMHC

We welcome bug reports, documentation fixes and code contributions. To report
a bug, [open an issue](https://github.com/5h4ng/OptiMHC/issues) with your
OptiMHC version, a small reproducible example and the result you expected.
Use synthetic examples to keep experimental data private.

## Improve the documentation

For a small fix, edit the Markdown page in `docs/` on GitHub and propose a
pull request against `main`. The Python API reference comes from docstrings
in `optimhc/`. For larger edits, [preview the manual locally](development/index.md#building-documentation).

## Contribute code

1. Fork and clone the repository. Create a descriptive branch from the latest
   `main` and follow the [development setup](development/index.md).
2. Make one focused change. Add a small test that demonstrates the behavior.
   Mock external predictors so the test can run offline.
3. Update affected documentation. For user-visible changes, add a bullet under
   `Unreleased` in `CHANGELOG.md`. Leave the version unchanged.

Run the [local checks](development/index.md#running-tests) before opening a PR.

```bash
uv run ruff check .
uv run ruff format --check .
uv run pytest -q -m "not integration and not raw_data"
```

Push your branch and open a pull request against `main`. In English, explain
what changed, how you tested it and whether users should expect different
results. Maintainers [prepare releases](development/index.md#preparing-a-release) separately.
