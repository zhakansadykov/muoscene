"""`examples/window_sill`: tracks against the model around the normal of a film, as a user runs it and inside.

Roadmap 0.1-16. The film lies in the window of a wall, with a higher building across the street;
the scene has no ground and the cone of the film reaches a slope of 1.6. The tracks are drawn from
the expected map and turned as if the film had lain rolled by 7 degrees. Checked: the roll comes
back, on the list of rolls and within a step between two of them; at that roll every ring agrees
with the model within Poisson errors, sector by sector; tracks that were not rolled have their
least χ² at zero; the shadows of the scene are where its sizes put them. The example is run once
as a user starts it, `python run.py`, in a fresh interpreter, and once loaded from its file (one
map: 53 000 lines of sight, 64 of them given to Mulder). Flux tables are cached in a temporary
folder.
"""

import importlib.util
import math
import os
import pathlib
import subprocess
import sys

import matplotlib
import numpy as np
import pytest

from muoscene import pipeline
from muoscene.transport import DEFINED

PATH = pathlib.Path(__file__).resolve().parents[2] / "examples" / "window_sill" / "run.py"


def load():
    spec = importlib.util.spec_from_file_location("window_sill_run", PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


EXAMPLE = load()


@pytest.fixture(scope="module")
def computed(tmp_path_factory):
    with pytest.MonkeyPatch.context() as patch:
        patch.setenv("MUOSCENE_CACHE", str(tmp_path_factory.mktemp("cache")))
        return EXAMPLE.run(check_directions=64)


@pytest.fixture(scope="module")
def tracks(computed):
    return EXAMPLE.exposed(computed)


@pytest.fixture(scope="module")
def scan(computed, tracks):
    return EXAMPLE.compare(computed, tracks)


def test_as_a_user_runs_it(tmp_path):
    """A fresh interpreter, from another folder: every check holds, the exit code is 0, one file written."""
    environment = dict(os.environ, MUOSCENE_CACHE=str(tmp_path / "cache"))
    folder = tmp_path / "папка с пробелом"
    folder.mkdir()
    run = subprocess.run(
        [sys.executable, str(PATH)], cwd=folder, env=environment, capture_output=True, text=True, timeout=600
    )
    assert run.returncode == 0, run.stdout + run.stderr
    assert "checks passed: 6 of 6" in run.stdout and "FAILED" not in run.stdout
    assert "least chi2 at 7 degrees" in run.stdout
    written = sorted(path.relative_to(folder).as_posix() for path in folder.rglob("*") if path.is_file())
    assert written == ["runs/window_sill_compare.png"]


def test_the_scene_and_its_map(computed):
    expected, hypothesis, pose, tan_max = EXAMPLE.setup(computed)
    assert hypothesis == "as built" and tan_max == 1.6 and pose.tilt_deg == 0.0
    assert computed.built.site.altitude_m == 300.0
    status = expected["status"].sel(detector="sill", hypothesis=hypothesis).values
    # at 300 m the cut-off of the sea-level reference is below 0.2 GeV down to 32 degrees of elevation
    assert status.shape == (64, 64) and np.count_nonzero(status == DEFINED) == 3332
    total = float(expected["counts"].sel(detector="sill", hypothesis=hypothesis).sum())
    assert 5.6e5 < total < 6.2e5  # 5.912e5 with Mulder 0.3.7
    lines = "\n".join(pipeline.describe(computed))
    for body in ("wall", "floors", "neighbour", "open sky"):
        assert body in lines


def test_the_roll_of_the_film_comes_back(computed, tracks, scan):
    assert len(tracks) > 5.5e5 and tracks.source == "synthetic" and tracks.frame == "detector"
    assert tracks.meta["rolled_deg"] == -EXAMPLE.TRUE_ROLL_DEG
    assert np.all(np.hypot(tracks.tx, tracks.ty) <= 1.6)
    assert scan.rolls_deg.size == 31 and scan.best_deg == EXAMPLE.TRUE_ROLL_DEG == 7.0
    total = scan.total
    assert np.all(np.diff(total[: scan.best + 1]) < 0) and np.all(np.diff(total[scan.best :]) > 0)
    assert total[scan.best - 1] > total[scan.best] + 50 and total[scan.best + 1] > total[scan.best] + 50
    # a roll between two of the list comes back within the step of the list
    between = EXAMPLE.compare(
        computed, EXAMPLE.exposed(computed, roll_deg=7.4), rolls_deg=(5.0, 6.0, 7.0, 8.0, 9.0)
    )
    assert abs(between.best_deg - 7.4) <= 1.0 and between.best_deg in (7.0, 8.0)


def test_at_that_roll_the_rings_agree_within_poisson_errors(scan):
    profile = scan.profile
    assert [tuple(ring) for ring in profile.rings_deg[profile.compared]] == list(EXAMPLE.RINGS_DEG)
    assert list(profile.compared) == [False, True, True, True, True, False]
    assert np.array_equal(profile.ndf, np.full(6, 35))
    # χ² of every ring within 4 sigma of its mean, and no sector further than 4.5 of its errors
    assert np.all(np.abs(profile.chi2 - profile.ndf) < 4.0 * np.sqrt(2.0 * profile.ndf))
    pulls = (profile.ratio - 1.0) / profile.ratio_error
    assert float(np.ma.max(np.ma.abs(pulls))) < 4.5
    assert (
        profile.bins_without_number == 0 and profile.bins_cut == 8
    )  # all in the ring at the edge of the cone
    assert profile.counts.sum() == sum(row["tracks"] for row in profile.summary())


def test_the_shadows_are_where_the_scene_puts_them(scan):
    """Sectors of 10 degrees from x (east, into the room) towards y (north, along the wall)."""
    profile = scan.profile
    model = profile.model
    centers = list(profile.centers_deg)
    along_north, along_south = centers.index(85.0), centers.index(275.0)
    # along the wall the lines run inside it: the two deepest sectors of every compared ring
    for ring in (1, 2, 3, 4):
        deepest = set(np.argsort(model[ring].filled(np.inf))[:4])
        assert {along_north, along_south} <= deepest | {along_north + 1, along_south - 1} and deepest <= {
            along_north,
            along_north + 1,
            along_south - 1,
            along_south,
            along_south + 1,
            along_north - 1,
        }
    # the neighbour stands to the west and north of the film, at 130-168 degrees, its roof 36 degrees
    # from the normal: no shadow in the ring 20-30, one of 0.88 in the ring 40-50 and of 0.77 in the
    # ring 50-56, against the mirror sectors
    shadow, mirror = centers.index(155.0), centers.index(205.0)
    assert model[1, shadow] / model[1, mirror] == pytest.approx(1.0, abs=0.03)
    assert 0.80 < model[3, shadow] / model[3, mirror] < 0.93
    assert 0.70 < model[4, shadow] / model[4, mirror] < 0.83
    # the street side, open sky through the window and past the wall, is above the room side, under two floors
    street, room = centers.index(185.0), centers.index(5.0)
    assert np.all(model[2:5, street] > model[2:5, room])


def test_a_film_that_was_not_rolled(computed):
    straight = EXAMPLE.compare(
        computed, EXAMPLE.exposed(computed, roll_deg=0.0), rolls_deg=(-2.0, -1.0, 0.0, 1.0, 2.0)
    )
    assert straight.best_deg == 0.0
    assert np.all(np.diff(straight.total[:3]) < 0) and np.all(np.diff(straight.total[2:]) > 0)
    assert abs(straight.total[2] - straight.total_ndf) < 4.0 * math.sqrt(2.0 * straight.total_ndf)


def test_tracks_are_not_drawn_from_a_map_with_holes(computed):
    expected, hypothesis, _, tan_max = EXAMPLE.setup(computed)
    holed = expected.copy(deep=True)
    holed["status"].values[0, 0, 40, 40] = 2
    with pytest.raises(ValueError, match="without a number"):
        EXAMPLE.draw_tracks(holed, "sill", hypothesis, tan_max, np.random.default_rng(1))


def test_the_figures(computed, scan, tmp_path):
    path = EXAMPLE.figure(scan, tmp_path / "папка с пробелом" / "compare.png")
    assert path.stat().st_size > 50_000
    # the scene without a ground is drawn in plan, in section and around its detector
    written = pipeline.scene_figures(computed.built, tmp_path / "scene")
    names = sorted(pathlib.Path(path).name for path in written)
    assert names == [
        "window_sill_scene_plan.png",
        "window_sill_scene_section.png",
        "window_sill_sill_view.png",
    ]
    from muoscene.viz import compare

    figure = compare.azimuth_figure(scan.profile)
    titles = [ax.get_title(loc="left") for ax in figure.axes if ax.get_title(loc="left")]
    assert len(titles) == 6 and titles[1].startswith("20–30° · ")
    notes = [
        t.get_text() for t in figure.findobj(matplotlib.text.Text) if t.get_text() == compare.NOT_COMPARED
    ]
    assert len(notes) == 2
