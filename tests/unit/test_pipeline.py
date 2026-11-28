"""`muoscene.pipeline`: a configuration to its objects, its check and its maps.

Roadmap 0.1-11. The scenes of the examples are built from their YAML and compared with what the
examples built before (`tests/unit/test_example_*.py` compare the numbers of the maps); the
small run of `conftest.py` is computed once, with a grid of 4 × 4 bins and 8 lines of the check
against Mulder per film. Flux tables are cached in a temporary folder.
"""

import json
import pathlib

import numpy as np
import pytest
from conftest import DETECTORS, RUN

from muoscene import pipeline
from muoscene.config.loader import ConfigError

EXAMPLES = pathlib.Path(__file__).resolve().parents[2] / "examples"


def test_the_canyon_of_the_example():
    """The bodies in the order the example made them before 0.1-11: ground, piers, niches, anomalies."""
    built = pipeline.build(EXAMPLES / "canyon_demo" / "run.yaml")
    names = [body.name for body in built.scene.bodies]
    assert names == [
        "ground",
        "left pier cap",
        "left pier piles",
        "right pier cap",
        "right pier piles",
        "niche L12n",
        "niche L22n",
        "niche R12",
        "void",
        "decompaction",
    ]
    assert built.placed("L12n").scene_point_m == (-0.25, -1.0, -12.0)
    assert built.placed("R22").scene_point_m == (29.85, 0.0, -17.0)
    assert built.placed("R22").exposure_days == 90.0 and built.placed("R22").exposure is None
    assert built.reference_material == built.canyon.soil.material
    assert built.hypotheses.names == ("none", "void", "decompaction")
    assert built.grid.shape == (40, 40)


def test_the_lines_moved_off_the_edges_of_the_slab():
    """The films under 2 and 20 m look through the diagonal of the top of the ground (roadmap 0.1-10b)."""
    checked = pipeline.check(EXAMPLES / "slab" / "run.yaml")
    moved = {name: traced.moved for name, traced in checked.traced.items()}
    assert moved == {"0.5 m": 0, "2 m": 114, "20 m": 106}
    assert {traced.inside for traced in checked.traced.values()} == {"ground"}
    assert all(traced.n_lines == 20388 for traced in checked.traced.values())
    text = "\n".join(pipeline.describe(checked))
    assert "Run slab: run.yaml, site.yaml, detectors.yaml" in text and "1 body: ground" in text


def test_an_exposure_by_dates(small_run):
    rows = DETECTORS.replace(
        "exposure_days: 30}", "exposure_start: 2026-10-01, exposure_end: 2026-10-31T12:00}"
    )
    built = pipeline.build(small_run(detectors=rows))
    sky = built.placed("sky")
    assert sky.exposure_days == 30.5 and sky.exposure == {"start": "2026-10-01", "end": "2026-10-31T12:00:00"}


@pytest.fixture(scope="module")
def computed(tmp_path_factory):
    folder = tmp_path_factory.mktemp("small")
    for name, text in (("run.yaml", RUN), ("detectors.yaml", DETECTORS)):
        (folder / name).write_text(text, encoding="utf-8")
    from conftest import SITE

    (folder / "site.yaml").write_text(SITE, encoding="utf-8")
    with pytest.MonkeyPatch.context() as patch:
        patch.setenv("MUOSCENE_CACHE", str(tmp_path_factory.mktemp("cache")))
        return pipeline.compute(folder / "run.yaml")


def test_the_maps_of_a_run(computed):
    """One map per threshold, with the hash of the configuration and the lines moved off edges."""
    (expected,) = computed.maps.values()
    assert list(computed.maps) == [1.0] and sorted(computed.tables) == [1148.0, 1150.5]
    assert expected.attrs["configuration_sha256"] == computed.built.loaded.sha256
    assert expected.attrs["run_name"] == "small"
    assert json.loads(expected.attrs["moved_off_edges"]) == {"sky": 0, "low": 0}
    assert expected.attrs["conventions"] == "muoscene docs/conventions.md, revision 7"
    assert expected.attrs["check_seed"] == 3 and expected.attrs["supersample"] == 2
    checks = json.loads(expected.attrs["fast_vs_direct"])
    assert all(c["compared"] and c["n_directions"] == 8 and c["max"] < 5e-3 for c in checks.values())
    status = expected["status"].values
    assert status.shape == (2, 1, 4, 4) and np.all(status[:, :, 1:3, 1:3] == 0)
    counts = expected["counts"].sel(detector="low").values
    assert np.nansum(counts) < np.nansum(expected["counts"].sel(detector="sky").values)


def test_bins_without_a_number(computed):
    lines = pipeline.bins_without_a_number(computed)
    assert lines[0].startswith("Flux table at 1150.5 m: cut-off of the reference 0.28")
    assert any(
        line.strip().startswith("low") and "16 of 16 accepted bins have a number" in line for line in lines
    )


def test_the_figures_of_a_run(computed, tmp_path):
    """A sheet of every film above every threshold and the flux of every table; nothing else."""
    written = pipeline.figures("small", computed.tables, computed.maps, tmp_path)
    assert sorted(p.name for p in written) == [
        "small_flux_1148m.png",
        "small_flux_1150.5m.png",
        "small_low_1GeV.png",
        "small_sky_1GeV.png",
    ]
    assert all(p.stat().st_size > 10_000 for p in written)


def test_a_refused_check_names_the_detector(small_run, monkeypatch, tmp_path):
    """A refusal of `expected_map` that names a station is placed at its line."""
    monkeypatch.setenv("MUOSCENE_CACHE", str(tmp_path / "cache"))
    path = small_run(run=RUN.replace("undefined: mask", "undefined: refuse").replace("[1.0]", "[0.2]"))
    with pytest.raises(
        ConfigError,
        match=r'(?s)field "undefined": "refuse"\n  sky, hypothesis .* has no flux.*'
        r"In the configuration: raise thresholds_gev",
    ):
        pipeline.compute(path, check_directions=0)
