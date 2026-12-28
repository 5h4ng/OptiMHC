"""Prepare a release in the working tree. Never commit, tag or publish."""

import argparse
import re
import shutil
import subprocess
from datetime import date
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
FILES = ("pyproject.toml", "uv.lock", "CHANGELOG.md")


def uv(directory: Path, *args: str) -> str:
    result = subprocess.run(
        ["uv", *args, "--offline", "--no-cache"],
        cwd=directory,
        capture_output=True,
        text=True,
    )
    if result.returncode:
        raise ValueError(result.stderr.strip() or "uv failed")
    return result.stdout.strip()


def release_notes(notes: str, old: str, new: str) -> str:
    """Move the pending entries into a dated section, preserving previous releases."""
    headings = list(re.finditer(r"^## (.+)$", notes, re.MULTILINE))
    titles = [heading[1].strip() for heading in headings]
    if titles[:1] != ["Unreleased"] or titles.count("Unreleased") != 1:
        raise ValueError("CHANGELOG.md must start with one Unreleased section")
    if any(title.split()[0] == new for title in titles if title):
        raise ValueError(f"CHANGELOG.md already contains {new}")
    if len(titles) < 2 or not titles[1].startswith(f"{old} - "):
        raise ValueError(f"Expected {old} as the latest release in CHANGELOG.md")
    start = headings[0].end()
    if not re.search(r"^- \S", notes[start : headings[1].start()], re.MULTILINE):
        raise ValueError("Add a release note under Unreleased in CHANGELOG.md first")
    return f"{notes[:start]}\n\n## {new} - {date.today().isoformat()}{notes[start:]}"


def prepare(directory: Path, kind: str) -> tuple[str, str]:
    old = uv(directory, "version", "--short")
    if not re.fullmatch(r"(?:0|[1-9]\d*)(?:\.(?:0|[1-9]\d*)){2}", old):
        raise ValueError(f"Expected a MAJOR.MINOR.PATCH version, got {old!r}")
    uv(directory, "version", "--bump", kind, "--frozen")
    new = uv(directory, "version", "--short")

    # A full re-lock can also change unrelated packages' wheel records.
    lock = directory / "uv.lock"
    contents = lock.read_text(encoding="utf-8")
    entry = f'[[package]]\nname = "optimhc"\nversion = "{old}"\nsource = {{ editable = "." }}'
    if contents.count(entry) != 1:
        raise ValueError(f"Expected one editable optimhc {old} entry in uv.lock")
    lock.write_text(contents.replace(entry, entry.replace(old, new)), encoding="utf-8")
    notes = directory / "CHANGELOG.md"
    notes.write_text(release_notes(notes.read_text(encoding="utf-8"), old, new), encoding="utf-8")
    uv(directory, "lock", "--check")
    return old, new


def bump(kind: str, dry_run: bool) -> None:
    """Validate a disposable copy before replacing any project file."""
    with TemporaryDirectory(dir=ROOT) as temp:
        staged = Path(temp)
        backup = staged / "original"
        backup.mkdir()
        for name in FILES:
            shutil.copy2(ROOT / name, backup / name)
            shutil.copy2(backup / name, staged / name)
        old, new = prepare(staged, kind)
        print(f"OptiMHC {old} -> {new} ({', '.join(FILES)})")
        if dry_run:
            print("Dry run. No project files changed.")
            return
        for name in FILES:
            if (ROOT / name).read_bytes() != (backup / name).read_bytes():
                raise ValueError(f"{name} changed during preparation. Run the command again.")
        replaced = []
        try:
            for name in FILES:
                (staged / name).replace(ROOT / name)
                replaced.append(name)
        except OSError:
            for name in replaced:
                (backup / name).replace(ROOT / name)
            raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kind", choices=("patch", "minor", "major"))
    parser.add_argument("--dry-run", action="store_true", help="Validate without writing changes")
    args = parser.parse_args()
    try:
        bump(args.kind, args.dry_run)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
