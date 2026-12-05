"""Run folders: everything a run used and made, and how to make it again.

`muoscene plan` writes one folder per run (decided on 28 November 2026, roadmap 0.1-11):

    runs/<date>-<time>_<name>_<hash>/
        report.html    what was computed and what it says, one file with its figures inside that
                       opens in a browser (`muoscene.report.html`; roadmap 0.1-12)
        report.md      the same in Markdown (`muoscene.report.markdown`)
        run.json       versions of muoscene, Python, Mulder, Calzone and the other packages; how
                       muoscene was installed and its git commit; the command; the times; the hash
                       of the configuration and the SHA-256 of every file read; the seed; the keys
                       of the flux tables; the SHA-256 of every file written
        config/        the files of the configuration as given, byte for byte, in their folders,
                       and `resolved.yaml`: the resolved configuration in one file; with
                       `--strings`, `report_strings.yaml`: the texts the report was written in
        maps/          `expected_<threshold>GeV.nc`, an `ExpectedMap` per threshold (`muoscene.io.maps`)
        figures/       the scene in plan and in section, the figures of the maps and of the flux
                       tables (`muoscene.pipeline.figures`)
        log.txt        what the command printed

The folder is made under `runs/` of the current folder unless another place is given; its name
starts with the local date and time, so that runs sort by when they were made and a run never
writes over another: the same configuration run again makes a new folder with the same last
part, the first 8 characters of the hash of its configuration. Two runs within one second get
`-2`, `-3`.

`muoscene plan config/resolved.yaml` of a run folder makes the same maps again: the same values,
the same hash of the configuration, another time of creation (`tests/unit/test_provenance.py`).
A configuration marked `# PRIVATE-SITE` gives a folder whose `resolved.yaml` and `report.md`
start with that line and whose `report.html` holds it alone on its second line, so that
`scripts/check_private.py` refuses them as it refuses the configuration, and whose `run.json`
says `"private": true`.

The git commit is that of the source tree muoscene is imported from, when it is a clone, read
with `git --no-optional-locks`; a commit with changes not committed is marked `dirty`. A user who
installed a wheel has no clone: `git` is then null, and `install` says what was installed.

Nothing without a run folder goes into a paper.

Layer 5: may import only `muoscene` modules of layer <= 5 (see `muoscene._layers`).
"""

from __future__ import annotations

import datetime
import hashlib
import json
import pathlib
import platform
import subprocess
import sys
from importlib import metadata

from . import __version__

PACKAGES = (
    "mulder",
    "calzone",
    "numpy",
    "scipy",
    "xarray",
    "h5netcdf",
    "h5py",
    "pydantic",
    "pyyaml",
    "matplotlib",
)
"""Packages whose versions a run records."""
RESOLVED = "resolved.yaml"
PRIVATE_MARKER = "# PRIVATE-SITE"


def folder_name(name: str, sha256: str, now: datetime.datetime) -> str:
    """`<date>-<time>_<name>_<first 8 characters of the hash>`, the time local."""
    return f"{now:%Y%m%d-%H%M%S}_{name}_{sha256[:8]}"


def make_folder(base, name: str, sha256: str, now: datetime.datetime) -> pathlib.Path:
    """Make the folder of a run under `base` and return it; never one that exists."""
    base = pathlib.Path(base)
    base.mkdir(parents=True, exist_ok=True)
    stem = folder_name(name, sha256, now)
    for n in range(1, 1000):
        folder = base / (stem if n == 1 else f"{stem}-{n}")
        try:
            folder.mkdir()
            return folder
        except FileExistsError:
            continue
    raise RuntimeError(f"no free name for a run folder under {base}")


def write_inputs(folder: pathlib.Path, loaded) -> list[pathlib.Path]:
    """Copy the files of a configuration into `config/` of a run folder, byte for byte, and write
    the resolved configuration there; returns the paths written."""
    import yaml

    config = folder / "config"
    out = []
    for source in loaded.sources:
        target = config / _inside(source.shown)
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(source.data)
        out.append(target)
    head = (
        f"{PRIVATE_MARKER}\n" if loaded.private else ""
    ) + f"# the resolved configuration of run {loaded.run.name}, configuration {loaded.sha256}\n"
    text = yaml.safe_dump(loaded.resolved, sort_keys=False, allow_unicode=True, width=110)
    resolved = config / RESOLVED
    resolved.write_text(head + text, encoding="utf-8", newline="\n")
    out.append(resolved)
    return out


def _inside(shown: str, flavour=pathlib.PurePath) -> pathlib.Path:
    """The path of a file of a configuration inside `config/`: as shown, with no way out of it.

    A file shown by a path with a drive or a root — one outside the folder of the configuration —
    goes under `outside/`, the letter of its drive first where it has one: on Windows `/srv/x.yaml`
    has a root and no drive and is not "absolute", and joined to a folder it would replace it.
    `flavour` is the kind of path `shown` is read as, that of this system by default.
    """
    path = flavour(shown)
    parts = ["up" if part == ".." else part for part in path.parts]
    if path.anchor:
        drive = "".join(c for c in path.drive if c.isalnum())
        return pathlib.Path("outside", *([drive] if drive else []), *parts[1:])
    return pathlib.Path(*parts)


def sha256(path) -> str:
    """SHA-256 of a file."""
    return hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest()


def installed() -> dict:
    """How muoscene was installed: from an archive, a folder or an index, editable, or not at all.

    `direct_url.json` of the installation says it (PEP 610): `archive_info` for an archive or a
    wheel given by its address, as `docs/install.md` does; `dir_info` for a folder, editable or not;
    no file for a package index.
    """
    source = pathlib.Path(__file__).resolve().parent
    try:
        distribution = metadata.distribution("muoscene")
    except metadata.PackageNotFoundError:
        return {"how": "not installed: imported from a source tree", "from": str(source)}
    direct = distribution.read_text("direct_url.json")
    url = json.loads(direct) if direct else {}
    editable = bool(url.get("dir_info", {}).get("editable"))
    if editable:
        how = "editable, from a clone"
    elif "archive_info" in url:
        how = f"from the archive {url.get('url')}"
    elif url:
        how = "from a folder"
    else:
        how = "from a package index"
    return {"how": how, "version": distribution.version, "url": url.get("url"), "from": str(source)}


def git_commit() -> dict | None:
    """The commit of the clone muoscene is imported from, and whether it has changes; None without one."""
    root = pathlib.Path(__file__).resolve().parents[2]
    if not (root / ".git").exists():
        return None
    try:
        head = _git(root, "rev-parse", "HEAD")
        changes = _git(root, "status", "--porcelain", "--untracked-files=no")
    except (OSError, subprocess.SubprocessError, ValueError) as error:
        return {"commit": None, "why": f"git could not be run: {error}"}
    return {"commit": head, "dirty": bool(changes)}


def _git(root: pathlib.Path, *arguments) -> str:
    run = subprocess.run(
        ["git", "--no-optional-locks", "-C", str(root), *arguments],
        capture_output=True,
        text=True,
        timeout=20,
    )
    if run.returncode != 0:
        raise ValueError(run.stderr.strip() or f"git {arguments[0]} failed")
    return run.stdout.strip()


def versions() -> dict:
    """Versions of the packages a run depends on; None for one that is not installed."""
    out = {}
    for name in PACKAGES:
        try:
            out[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            out[name] = None
    return out


def record(loaded, *, command, started, finished, tables, written, folder) -> dict:
    """The content of `run.json`."""
    return {
        "run": loaded.run.name,
        "private": loaded.private,
        "muoscene": __version__,
        "install": installed(),
        "git": git_commit(),
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "packages": versions(),
        "command": list(command) if command is not None else None,
        "started": started.isoformat(timespec="seconds"),
        "finished": finished.isoformat(timespec="seconds"),
        "seconds": round((finished - started).total_seconds(), 1),
        "configuration": {
            "sha256": loaded.sha256,
            "top": str(loaded.path),
            "files": [{"path": s.shown, "sha256": s.sha256, "bytes": len(s.data)} for s in loaded.sources],
        },
        "seed": loaded.run.seed,
        "flux_tables": [
            {"altitude_m": altitude, "key": getattr(table, "key", None), "class": type(table).__name__}
            for altitude, table in tables.items()
        ],
        "outputs": [
            {"path": p.relative_to(folder).as_posix(), "sha256": sha256(p)} for p in written if p.is_file()
        ],
    }


def write_record(folder: pathlib.Path, content: dict) -> pathlib.Path:
    """Write `run.json`."""
    path = folder / "run.json"
    path.write_text(json.dumps(content, indent=2, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
    return path
