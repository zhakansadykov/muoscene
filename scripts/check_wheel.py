"""Check what a built wheel of muoscene carries. Run by CI on the wheel it has just built.

A wheel is refused when

- its name is not `muoscene-<version>-py3-none-any.whl`: the package is pure Python and one wheel
  serves Windows, macOS and Linux;
- a file lies outside `muoscene/` and `muoscene-<version>.dist-info/`: tests, examples, documents,
  the folder of the paper and data stay in the repository;
- a file under `muoscene/` is neither a module (`.py`) nor the marker `py.typed`: no compiled
  files, no caches, no maps, no configurations;
- the package, its command-line modules or the command `muoscene = muoscene.cli:main` are missing.

Roadmap task 0.1-14; what is decided and why: `docs/notes/install.md`.

Usage: python scripts/check_wheel.py WHEEL
"""

import pathlib
import re
import sys
import zipfile

NAME = re.compile(r"^muoscene-(?P<version>[^-]+)-py3-none-any\.whl$")
REQUIRED = ("muoscene/__init__.py", "muoscene/__main__.py", "muoscene/cli.py", "muoscene/py.typed")
ENTRY_POINT = "muoscene = muoscene.cli:main"


def problems(wheel: pathlib.Path) -> list[str]:
    """What is wrong with the wheel at `wheel`, one line for each finding; empty when nothing is."""
    match = NAME.match(wheel.name)
    if match is None:
        return [f"{wheel.name}: not a pure-Python wheel of muoscene (muoscene-<version>-py3-none-any.whl)"]
    info = f"muoscene-{match['version']}.dist-info/"
    found = []
    with zipfile.ZipFile(wheel) as archive:
        names = [name for name in archive.namelist() if not name.endswith("/")]
        for name in names:
            if name.startswith(info):
                continue
            if not name.startswith("muoscene/"):
                found.append(f"{name}: outside the package")
            elif "__pycache__" in name.split("/") or not (
                name.endswith(".py") or name == "muoscene/py.typed"
            ):
                found.append(f"{name}: neither a module nor py.typed")
        found.extend(f"{name}: missing" for name in REQUIRED if name not in names)
        entry = info + "entry_points.txt"
        if entry not in names or ENTRY_POINT not in archive.read(entry).decode().splitlines():
            found.append(f"{entry}: the command `{ENTRY_POINT}` is missing")
    return found


def main(argv: list[str]) -> int:
    """Exit code 0 when the wheel is as described above, 1 with the findings, 2 on a wrong call."""
    if len(argv) != 1:
        print("Usage: python scripts/check_wheel.py WHEEL", file=sys.stderr)
        return 2
    wheel = pathlib.Path(argv[0])
    found = problems(wheel)
    for line in found:
        print(line, file=sys.stderr)
    if found:
        return 1
    with zipfile.ZipFile(wheel) as archive:
        count = sum(not name.endswith("/") for name in archive.namelist())
    size_kb = wheel.stat().st_size / 1000
    print(f"{wheel.name}: {count} files, {size_kb:.0f} kB, the package and its metadata only")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
