"""`muoscene plan` and `muoscene.provenance`: the run folder, and the same run made again from it.

Roadmap 0.1-11. The small run of `conftest.py`, with a second hypothesis, its flux tables cached
for the whole session (`flux_cache`); three runs of it here, one with figures, and the command once
in a new interpreter.
"""

import json
import os
import pathlib
import re
import subprocess
import sys

import numpy as np
import pytest
import xarray as xr
from conftest import RUN

from muoscene import pipeline, provenance
from muoscene.cli import main
from muoscene.config.loader import ConfigError
from muoscene.io.maps import read_map

TWO = RUN.replace(
    "  - name: as built\n", "  - name: as built\n  - {name: dense, densities_g_cm3: {ground: 2.0}}\n"
)


@pytest.fixture(scope="module")
def planned(flux_cache, tmp_path_factory):
    folder = tmp_path_factory.mktemp("small")
    from conftest import DETECTORS, SITE

    for name, text in (("run.yaml", TWO), ("site.yaml", SITE), ("detectors.yaml", DETECTORS)):
        (folder / name).write_text(text, encoding="utf-8")
    with pytest.MonkeyPatch.context() as patch:
        patch.setenv("MUOSCENE_CACHE", flux_cache)
        return pipeline.plan(
            folder / "run.yaml", output=folder / "runs", command=["muoscene", "plan", "run.yaml"]
        )


def test_the_run_folder(planned):
    folder = planned.folder
    assert re.fullmatch(r"\d{8}-\d{6}_small_[0-9a-f]{8}", folder.name), folder.name
    assert folder.name.endswith(planned.computed.built.loaded.sha256[:8])
    names = sorted(p.relative_to(folder).as_posix() for p in folder.rglob("*") if p.is_file())
    assert names == [
        "config/detectors.yaml",
        "config/resolved.yaml",
        "config/run.yaml",
        "config/site.yaml",
        "figures/small_flux_1148m.png",
        "figures/small_flux_1150.5m.png",
        "figures/small_low_1GeV.png",
        "figures/small_low_view.png",
        "figures/small_scene_plan.png",
        "figures/small_scene_section.png",
        "figures/small_sky_1GeV.png",
        "figures/small_sky_view.png",
        "log.txt",
        "maps/expected_1GeV.nc",
        "report.html",
        "report.md",
        "run.json",
    ]
    loaded = planned.computed.built.loaded
    for source in loaded.sources:
        assert (folder / "config" / source.shown).read_bytes() == source.data


def test_run_json(planned):
    record = json.loads((planned.folder / "run.json").read_text(encoding="utf-8"))
    loaded = planned.computed.built.loaded
    assert record["configuration"]["sha256"] == loaded.sha256 and record["seed"] == 3
    assert [f["sha256"] for f in record["configuration"]["files"]] == [s.sha256 for s in loaded.sources]
    assert record["command"] == ["muoscene", "plan", "run.yaml"] and record["private"] is False
    assert record["packages"]["mulder"] == "0.3.7" and record["packages"]["h5py"]
    assert [t["altitude_m"] for t in record["flux_tables"]] == [1150.5, 1148.0]
    for output in record["outputs"]:
        assert provenance.sha256(planned.folder / output["path"]) == output["sha256"], output["path"]
    assert "report.md" in [o["path"] for o in record["outputs"]]
    git = record["git"]
    assert git is None or re.fullmatch(r"[0-9a-f]{40}", git["commit"]), git
    assert record["install"]["how"]


def test_the_map_file_holds_the_map(planned):
    """The file is the map: variables, coordinates and attributes, the boolean `reference` included."""
    expected = planned.computed.maps[1.0]
    again = read_map(planned.folder / "maps" / "expected_1GeV.nc")
    xr.testing.assert_identical(again, expected)
    assert (
        again["reference"].dtype == bool
        and again.attrs["configuration_sha256"] == expected.attrs["configuration_sha256"]
    )


def test_the_report(planned):
    text = (planned.folder / "report.md").read_text(encoding="utf-8")
    loaded = planned.computed.built.loaded
    assert text.startswith("# Run small\n") and f"`{loaded.sha256}`" in text
    heads = ("## The scene", "## The detectors at a glance", "### sky", "## How far the numbers hold")
    for head in (*heads, "## All the numbers", "## Files and versions", "## Make it again"):
        assert head in text, head
    assert re.search(
        r"\| low \| film \| 5.00 \| 0.00 \| -2.00 \| 1148.0 \| 0 \| 0 \| 0 \| 30 \| ground \| 60 \| 0 \|",
        text,
    )
    assert re.search(r"\| sky \| 16 of 16 \| — \| [0-9.e+]+ \| mean [-+]\d", text)
    assert re.search(r"\| low \| [-+]\d+ \([-+]\d+\.\d\d %\), largest \d+\.\d %", text)
    assert "[small_sky_1GeV.png](figures/small_sky_1GeV.png)" in text
    assert "muoscene plan config/resolved.yaml" in text
    log = (planned.folder / "log.txt").read_text(encoding="utf-8")
    assert "Detectors as read" in log and f"Run folder: {planned.folder}" in log


def test_the_resolved_configuration_makes_the_same_maps(planned, flux_cache, monkeypatch):
    """The run again from `config/resolved.yaml` of its folder: the same maps and the same hash.

    Only the time of creation differs, and the deviations of the check against Mulder, by less than
    1e-12: the flux of Mulder through a local geometry depends on the order of the calculations in
    a process by 6e-14 (`tests/regression/mulder_cases.py`).
    """
    monkeypatch.setenv("MUOSCENE_CACHE", flux_cache)
    again = pipeline.plan(
        planned.folder / "config" / "resolved.yaml", output=planned.folder.parent, figures_too=False
    )
    assert again.folder != planned.folder and again.folder.name[-8:] == planned.folder.name[-8:]
    first, second = planned.computed.maps[1.0], read_map(again.folder / "maps" / "expected_1GeV.nc")
    assert second.attrs["configuration_sha256"] == first.attrs["configuration_sha256"]
    loose = ("created", "fast_vs_direct", "fast_vs_direct_max")
    bare = [m.copy() for m in (first, second)]
    for m in bare:
        m.attrs = {}
    xr.testing.assert_identical(*bare)
    assert {k: v for k, v in second.attrs.items() if k not in loose} == {
        k: v for k, v in first.attrs.items() if k not in loose
    }
    a, b = json.loads(first.attrs["fast_vs_direct"]), json.loads(second.attrs["fast_vs_direct"])
    for name in a:
        for key in ("mean", "rms", "max"):
            assert a[name][key] == pytest.approx(b[name][key], abs=1e-12), (name, key)
    assert not (again.folder / "figures").exists()


def test_a_private_configuration(small_run, flux_cache, monkeypatch, tmp_path):
    """`# PRIVATE-SITE` in a file: the resolved configuration and the report start with it."""
    monkeypatch.setenv("MUOSCENE_CACHE", flux_cache)
    path = small_run(run="# PRIVATE-SITE\n" + RUN.replace("check_directions: 8", "check_directions: 0"))
    lines = []
    planned = pipeline.plan(path, output=tmp_path / "runs", figures_too=False, echo=lines.append)
    assert lines[0].startswith("This configuration is marked # PRIVATE-SITE")
    for name in ("config/resolved.yaml", "report.md"):
        assert (planned.folder / name).read_text(encoding="utf-8").startswith("# PRIVATE-SITE\n"), name
    assert json.loads((planned.folder / "run.json").read_text(encoding="utf-8"))["private"] is True
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "scripts"))
    import check_private

    # on macOS the temporary folder lies under /private, which the check also names
    assert "contains the PRIVATE-SITE marker" in check_private.problems(
        planned.folder / "config" / "resolved.yaml"
    )


def test_a_refused_run_leaves_no_folder(small_run, flux_cache, monkeypatch, tmp_path):
    monkeypatch.setenv("MUOSCENE_CACHE", flux_cache)
    path = small_run(run=RUN.replace("undefined: mask", "undefined: refuse").replace("[1.0]", "[0.2]"))
    with pytest.raises(ConfigError, match='field "undefined": "refuse"'):
        pipeline.plan(path, output=tmp_path / "runs")
    assert not (tmp_path / "runs").exists()


@pytest.mark.parametrize(
    ("flavour", "shown", "inside"),
    [
        (pathlib.PurePosixPath, "site.yaml", "site.yaml"),
        (pathlib.PurePosixPath, "common/site.yaml", "common/site.yaml"),
        (pathlib.PurePosixPath, "../shared/site.yaml", "up/shared/site.yaml"),
        (pathlib.PurePosixPath, "/srv/site.yaml", "outside/srv/site.yaml"),
        (pathlib.PurePosixPath, "/srv/../site.yaml", "outside/srv/up/site.yaml"),
        (pathlib.PureWindowsPath, "site.yaml", "site.yaml"),
        (pathlib.PureWindowsPath, "common\\site.yaml", "common/site.yaml"),
        (pathlib.PureWindowsPath, "..\\shared\\site.yaml", "up/shared/site.yaml"),
        (pathlib.PureWindowsPath, "D:\\work\\site.yaml", "outside/D/work/site.yaml"),
        (pathlib.PureWindowsPath, "/srv/site.yaml", "outside/srv/site.yaml"),  # a root and no drive
        (pathlib.PureWindowsPath, "D:site.yaml", "outside/D/site.yaml"),  # a drive and no root
        (pathlib.PureWindowsPath, "\\\\server\\share\\site.yaml", "outside/servershare/site.yaml"),
    ],
)
def test_files_of_a_configuration_outside_its_folder(flavour, shown, inside):
    """A file outside the folder of a configuration is kept under `outside/` or `up/`, never out of
    `config/` — as a path of this system and as one of the other: on Windows a path with a root and
    no drive is not absolute, and joined to a folder it would replace it (the CI of 29 November 2026)."""
    got = provenance._inside(shown, flavour)
    assert got.as_posix() == inside
    assert not got.is_absolute() and not got.anchor and ".." not in got.parts


def test_a_file_outside_is_written_inside_the_run_folder():
    """With the paths of this system: the default flavour is the one `write_inputs` uses."""
    outside = str(pathlib.Path("/srv/site.yaml").absolute())
    assert provenance._inside(outside).parts[0] == "outside"
    assert provenance._inside("site.yaml") == pathlib.Path("site.yaml")


def test_the_command(small_run, flux_cache, tmp_path, capsys, monkeypatch):
    """`muoscene plan` in this process, then in a new interpreter from the folder of the run."""
    monkeypatch.setenv("MUOSCENE_CACHE", flux_cache)
    path = small_run(run=RUN.replace("check_directions: 8", "check_directions: 0"))
    assert main(["plan", str(path), "--output", str(tmp_path / "out"), "--no-figures"]) == 0
    out = capsys.readouterr().out
    assert re.search(r"Run folder: .*out.\d{8}-\d{6}_small_[0-9a-f]{8}", out) and "Done in" in out
    environment = dict(os.environ, MUOSCENE_CACHE=flux_cache, PYTHONIOENCODING="cp1251")
    run = subprocess.run(
        [sys.executable, "-m", "muoscene", "plan", "run.yaml", "--no-figures"],
        cwd=path.parent,
        env=environment,
        capture_output=True,
        timeout=300,
    )
    assert run.returncode == 0, run.stderr.decode("cp1251")
    (made,) = (path.parent / "runs").iterdir()
    assert (made / "report.md").is_file() and (made / "maps" / "expected_1GeV.nc").is_file()
    assert np.isfinite(read_map(made / "maps" / "expected_1GeV.nc")["counts"].values).all()


class _Installed:
    """A distribution of muoscene as `importlib.metadata` gives it, with a given `direct_url.json`."""

    version = "0.1.0"

    def __init__(self, direct):
        self.direct = direct

    def read_text(self, name):
        return json.dumps(self.direct) if name == "direct_url.json" and self.direct is not None else None


@pytest.mark.parametrize(
    ("direct", "how"),
    [
        (
            {
                "url": "https://github.com/zhakansadykov/muoscene/archive/refs/heads/main.zip",
                "archive_info": {},
            },
            "from the archive https://github.com/zhakansadykov/muoscene/archive/refs/heads/main.zip",
        ),
        ({"url": "file:///home/u/muoscene", "dir_info": {"editable": True}}, "editable, from a clone"),
        ({"url": "file:///home/u/muoscene", "dir_info": {}}, "from a folder"),
        (None, "from a package index"),
    ],
)
def test_how_muoscene_was_installed(monkeypatch, direct, how):
    """`docs/install.md` installs from an archive; on 4 December 2026 a report said "from a folder"."""
    monkeypatch.setattr(provenance.metadata, "distribution", lambda name: _Installed(direct))
    assert provenance.installed()["how"] == how
