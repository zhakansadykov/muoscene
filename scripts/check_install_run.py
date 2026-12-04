"""Check what `muoscene plan` left after an installation. Run by CI in the folder of the run.

The check passes when, under `runs/` of the current folder,

- there are as many run folders as `--runs` says (1 by default);
- the newest holds `report.html`, `report.md`, `run.json`, `log.txt`, a copy of the configuration,
  at least one figure and at least one map;
- one of its maps has expected counts that are finite and positive in at least one bin: a map,
  not a file of gaps;

and when the caches hold files where `docs/install.md` says they are:

- flux tables of muoscene under `flux/` of `$MUOSCENE_CACHE`, else of `$XDG_CACHE_HOME/muoscene`,
  else of `.cache/muoscene` in the home folder; the rule is written here a second time and
  compared with `muoscene.flux.default_cache_dir`;
- physics tables of Mulder under `$MULDER_CACHE`, else under `.cache/mulder` in the home folder.

With `--home` neither `MUOSCENE_CACHE` nor `MULDER_CACHE` may be set: this is the run of a user who
has set nothing, and the caches must be in the home folder.

Roadmap task 0.1-14; what is decided and why: `docs/notes/install.md`.

Usage: python scripts/check_install_run.py [--runs N] [--home]
"""

import argparse
import os
import pathlib
import sys

FILES = ("report.html", "report.md", "run.json", "log.txt", "config/resolved.yaml")
VARIABLES = ("MUOSCENE_CACHE", "MULDER_CACHE")


def run_problems(folder: pathlib.Path, runs: int = 1) -> list[str]:
    """What is wrong with the run folders under `runs/` of `folder`; empty when nothing is."""
    import numpy as np
    import xarray as xr

    found = sorted(path for path in (folder / "runs").glob("*") if path.is_dir())
    if len(found) != runs:
        return [f"{folder / 'runs'}: {len(found)} run folders, expected {runs}"]
    run = found[-1]
    problems = [f"{run / name}: missing" for name in FILES if not (run / name).is_file()]
    if not list((run / "figures").glob("*.png")):
        problems.append(f"{run / 'figures'}: no figure")
    maps = sorted((run / "maps").glob("*.nc"))
    if not maps:
        problems.append(f"{run / 'maps'}: no map")
    bins = 0
    for path in maps:
        with xr.open_dataset(path, engine="h5netcdf") as data:
            if "counts" not in data:
                problems.append(f"{path}: no variable `counts`")
                continue
            counts = data["counts"].values
            bins = max(bins, int((np.isfinite(counts) & (counts > 0)).sum()))
    if maps and bins == 0:
        problems.append(f"{run / 'maps'}: no map has a bin with finite positive counts")
    return problems


def cache_dirs() -> dict[str, pathlib.Path]:
    """Where the caches are by the rule of `docs/install.md`: of the flux tables and of Mulder."""
    home = pathlib.Path.home()
    explicit = os.environ.get("MUOSCENE_CACHE")
    base = os.environ.get("XDG_CACHE_HOME")
    if explicit:
        ours = pathlib.Path(explicit).expanduser()
    else:
        ours = (pathlib.Path(base).expanduser() if base else home / ".cache") / "muoscene"
    mulder = os.environ.get("MULDER_CACHE")
    return {
        "muoscene": ours / "flux",
        "mulder": pathlib.Path(mulder) if mulder else home / ".cache" / "mulder",
    }


def cache_problems(home: bool = False) -> list[str]:
    """What is wrong with the caches; with `home` the variables that move them must not be set."""
    from muoscene.flux import default_cache_dir

    problems = []
    if home:
        problems.extend(f"{name} is set: not the run of a user" for name in VARIABLES if os.environ.get(name))
    dirs = cache_dirs()
    if default_cache_dir() / "flux" != dirs["muoscene"]:
        problems.append(
            f"muoscene caches under {default_cache_dir()}, the page says {dirs['muoscene'].parent}"
        )
    for name, path in dirs.items():
        if not any(item.is_file() for item in path.rglob("*")):
            problems.append(f"{path}: no file of the cache of {name}")
    return problems


def main(argv: list[str]) -> int:
    """Exit code 0 when the run and the caches are as described above, 1 with the findings."""
    for stream in (sys.stdout, sys.stderr):  # a path with letters the console cannot encode, as on Windows
        stream.reconfigure(errors="backslashreplace")
    parser = argparse.ArgumentParser(description="Check what `muoscene plan` left after an installation.")
    parser.add_argument("--runs", type=int, default=1, help="how many run folders there must be")
    parser.add_argument("--home", action="store_true", help="the caches must be in the home folder")
    args = parser.parse_args(argv)
    problems = run_problems(pathlib.Path.cwd(), args.runs) + cache_problems(args.home)
    for line in problems:
        print(line, file=sys.stderr)
    if problems:
        return 1
    newest = sorted(path for path in (pathlib.Path.cwd() / "runs").glob("*") if path.is_dir())[-1]
    print(f"run folder: {newest}")
    for name, path in cache_dirs().items():
        size = sum(item.stat().st_size for item in path.rglob("*") if item.is_file())
        print(f"cache of {name}: {path}, {size / 1e6:.1f} MB")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
