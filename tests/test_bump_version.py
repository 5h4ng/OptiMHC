"""Check release preparation on disposable projects, without publishing anything."""

import re
import shutil
import subprocess
import sys
from datetime import date
from importlib.metadata import version
from pathlib import Path

import pytest
from click.testing import CliRunner

import optimhc
from optimhc.cli import cli

ROOT = Path(__file__).resolve().parents[1]
FILES = ("pyproject.toml", "uv.lock", "CHANGELOG.md")
NOTES = """# Changelog

## Unreleased

### Added

- Support a new input format.

## 0.2.1 - 2026-08-29

### Fixed

- Preserve previous notes.
"""


@pytest.fixture
def project(tmp_path):
    (tmp_path / "scripts").mkdir()
    shutil.copy(ROOT / "scripts/bump_version.py", tmp_path / "scripts")
    (tmp_path / "pyproject.toml").write_text(
        '[project]\nname = "optimhc"\nversion = "0.2.1"\nrequires-python = ">=3.10"\n'
        '\n[build-system]\nrequires = ["setuptools"]\nbuild-backend = "setuptools.build_meta"\n'
    )
    (tmp_path / "CHANGELOG.md").write_text(NOTES)
    subprocess.run(
        ["uv", "lock", "--offline", "--no-cache", "--python", sys.executable],
        cwd=tmp_path,
        check=True,
    )
    return tmp_path


def bump(project, *args):
    return subprocess.run(
        [sys.executable, str(project / "scripts/bump_version.py"), *args],
        cwd=project / "scripts",
        capture_output=True,
        text=True,
    )


def snapshot(project):
    return {name: (project / name).read_text() for name in FILES}


@pytest.mark.parametrize(
    "kind, expected", [("patch", "0.2.2"), ("minor", "0.3.0"), ("major", "1.0.0")]
)
def test_preview_and_prepare_release(project, kind, expected):
    original = snapshot(project)
    preview = bump(project, kind, "--dry-run")
    assert preview.returncode == 0, preview.stderr
    assert expected in preview.stdout
    assert snapshot(project) == original

    result = bump(project, kind)
    assert result.returncode == 0, result.stderr
    updated = snapshot(project)
    for name in ("pyproject.toml", "uv.lock"):
        assert updated[name] == original[name].replace(
            'version = "0.2.1"', f'version = "{expected}"'
        )
    heading = f"## {expected} - {date.today().isoformat()}"
    assert updated["CHANGELOG.md"] == NOTES.replace("## Unreleased", f"## Unreleased\n\n{heading}")
    assert bump(project, kind).returncode != 0
    assert snapshot(project) == updated


@pytest.mark.parametrize(
    "bad_notes",
    [
        NOTES.replace("## Unreleased", "## Pending"),
        NOTES.replace("## Unreleased", "## Unreleased\n\n## Unreleased"),
        NOTES.replace("- Support a new input format.", ""),
        NOTES + "\n## 0.3.0 - 2026-09-01\n",
    ],
)
def test_invalid_changelog_leaves_all_files_untouched(project, bad_notes):
    (project / "CHANGELOG.md").write_text(bad_notes)
    original = snapshot(project)
    result = bump(project, "minor")
    assert result.returncode != 0
    assert "CHANGELOG.md" in result.stderr
    assert snapshot(project) == original


def test_stale_lock_leaves_all_files_untouched(project):
    lock = project / "uv.lock"
    lock.write_text(lock.read_text().replace('version = "0.2.1"', 'version = "0.1.0"'))
    original = snapshot(project)
    result = bump(project, "patch")
    assert result.returncode != 0
    assert "uv.lock" in result.stderr
    assert snapshot(project) == original


def test_invalid_lock_fails_after_staging_without_partial_writes(project):
    lock = project / "uv.lock"
    lock.write_text(lock.read_text() + "\n[invalid\n")
    original = snapshot(project)
    result = bump(project, "major")
    assert result.returncode != 0
    assert snapshot(project) == original


def test_package_and_cli_match_project_version():
    manifest = (ROOT / "pyproject.toml").read_text()
    expected = re.search(r'^version = "([^"]+)"$', manifest, re.MULTILINE).group(1)
    notes = (ROOT / "CHANGELOG.md").read_text()
    headings = re.findall(r"^## (.+)$", notes, re.MULTILINE)
    assert headings[0] == "Unreleased"
    assert headings[1].startswith(f"{expected} - ")
    assert f'name = "optimhc"\nversion = "{expected}"' in (ROOT / "uv.lock").read_text()
    assert optimhc.__version__ == version("optimhc") == expected
    result = CliRunner().invoke(cli, ["--version"])
    assert result.exit_code == 0
    assert result.output.strip() == f"optimhc, version {expected}"
