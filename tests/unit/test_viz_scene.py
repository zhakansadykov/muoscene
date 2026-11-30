"""`muoscene.viz.scene`: the scene in plan and in section is the scene Mulder is given.

Roadmap 0.1-12. What a figure draws is read back from its artists by their gids and compared
with the scene and the poses: where every detector is, where its normal and its cone go, where
the walls, the floor and the layers of a canyon are, where north is, how long the scale bar is.
The cones are checked against formulas of their own here — the angle of every point of the edge
with the normal —, not against the code that drew them. Pixels are never compared. The scenes
are those of the examples, built without a flux (`pipeline.build`, about a second), and one of
bodies in the air made here; figures go to a temporary folder.
"""

import json
import math
import pathlib

import numpy as np
import pytest

from muoscene import pipeline
from muoscene.cli import main
from muoscene.detectors import Pose
from muoscene.geometry import Box, Structure
from muoscene.materials.library import CONCRETE
from muoscene.site import Site
from muoscene.viz import scene as S

EXAMPLES = pathlib.Path(__file__).resolve().parents[2] / "examples"


@pytest.fixture(scope="module")
def canyon():
    built = pipeline.build(EXAMPLES / "canyon_demo" / "run.yaml")
    markers = pipeline.markers(built)
    plan = S.plan_figure(built.site, built.scene, markers, title="canyon_demo")
    section = S.section_figure(built.site, built.scene, markers, title="canyon_demo")
    return built, plan, section


def gid(figure, name: str) -> list:
    return figure.findobj(lambda artist: artist.get_gid() == name)


def normal_in_scene(azimuth_deg, tilt_deg, psi_deg):
    """The normal of the conventions ("Detector pose") in the axes of the scene ("Frames")."""
    a, b, p = (math.radians(v) for v in (azimuth_deg, tilt_deg, psi_deg))
    n = np.array([math.sin(b) * math.sin(a), math.sin(b) * math.cos(a), math.cos(b)])
    x_s = np.array([math.cos(p), -math.sin(p), 0.0])
    y_s = np.array([math.sin(p), math.cos(p), 0.0])
    return np.array([n @ x_s, n @ y_s, n[2]])


def test_every_detector_where_it_stands(canyon):
    built, plan, section = canyon
    for placed in built.detectors:
        point = built.site.scene_from_enu(np.array(placed.position_m))
        for figure, axes in ((plan, [0, 1]), (section, [0, 2])):
            drawn = gid(figure, f"muoscene-detector-{placed.name}")
            assert len(drawn) == 2, placed.name  # in the overview and in the close-up
            for line in drawn:
                assert np.allclose(line.get_xydata()[0], point[axes], atol=1e-12)
    # the points the canyon gives: a film in a niche 0.25 m behind the left wall, one on pins 0.15 m in front
    l12n = gid(section, "muoscene-detector-L12n")[0].get_xydata()[0]
    r22 = gid(section, "muoscene-detector-R22")[0].get_xydata()[0]
    assert np.allclose(l12n, (-0.25, -12.0)) and np.allclose(r22, (29.85, -17.0))
    marker = {p.name: gid(section, f"muoscene-detector-{p.name}")[0].get_marker() for p in built.detectors}
    assert marker == {"L12n": "s", "L12w": "o", "L22n": "s", "L22w": "o", "R12": "s", "R22": "o"}


def test_the_normals(canyon):
    built, plan, section = canyon
    psi = built.site.scene_azimuth_deg
    for placed in built.detectors:
        n = normal_in_scene(placed.row.azimuth_deg, placed.row.tilt_deg, psi)
        (arrow,) = gid(section, f"muoscene-normal-{placed.name}")
        drawn = np.subtract(arrow.xy, arrow.xyann)
        assert np.allclose(drawn / np.hypot(*drawn), n[[0, 2]] / np.hypot(*n[[0, 2]]), atol=1e-12)
        on_plan = gid(plan, f"muoscene-normal-{placed.name}")
        if placed.row.tilt_deg == 0:
            assert not on_plan  # a horizontal film looks straight up: no arrow on the plan
        else:
            drawn = np.subtract(on_plan[0].xy, on_plan[0].xyann)
            assert np.allclose(drawn / np.hypot(*drawn), n[:2] / np.hypot(*n[:2]), atol=1e-12)
    # L12n looks into the left massif: 20 degrees from the vertical towards -x of the scene
    (arrow,) = gid(section, "muoscene-normal-L12n")
    drawn = np.subtract(arrow.xy, arrow.xyann)
    assert math.degrees(math.atan2(drawn[1], drawn[0])) == pytest.approx(110.0, abs=1e-9)


def test_the_cones_in_the_section(canyon):
    """Normals in the plane of the section: the cone is the normal ± 45 degrees, all above the horizon."""
    built, _, section = canyon
    psi = built.site.scene_azimuth_deg
    for placed in built.detectors:
        n = normal_in_scene(placed.row.azimuth_deg, placed.row.tilt_deg, psi)
        assert abs(n[1]) < 1e-12  # every normal of the canyon lies across it
        centre = math.degrees(math.atan2(n[2], n[0]))
        polygons = gid(section, f"muoscene-cone-{placed.name}")
        assert len(polygons) == 1
        xy = polygons[0].get_xy()
        apex = built.site.scene_from_enu(np.array(placed.position_m))[[0, 2]]
        assert np.allclose(xy[0], apex)
        angles = np.degrees(np.arctan2(xy[1:-1, 1] - apex[1], xy[1:-1, 0] - apex[0]))
        assert angles.min() == pytest.approx(centre - 45.0, abs=0.01)
        assert angles.max() == pytest.approx(centre + 45.0, abs=0.01)
        assert not gid(section, f"muoscene-hidden-{placed.name}")
        lowest = pipeline.lowest_elevation_deg(placed)
        assert min(angles.min(), 180.0 - angles.max()) == pytest.approx(lowest, abs=0.01)


def test_the_cones_on_the_plan(canyon):
    """Every point of the trace of a cone sees the detector at 45 degrees from its normal."""
    built, plan, _ = canyon
    plane = S.cone_plane_z_m(built.scene, S.seen(built.site, built.scene, pipeline.markers(built)))
    assert plane == pytest.approx(6.5)  # the level of the right brow
    for placed in built.detectors:
        n = normal_in_scene(placed.row.azimuth_deg, placed.row.tilt_deg, built.site.scene_azimuth_deg)
        point = built.site.scene_from_enu(np.array(placed.position_m))
        (polygon,) = gid(plan, f"muoscene-cone-{placed.name}")
        xy = polygon.get_xy()[:-1]
        towards = np.column_stack([xy - point[:2], np.full(len(xy), plane - point[2])])
        cosine = towards @ n / np.linalg.norm(towards, axis=1)
        assert np.allclose(cosine, 1.0 / math.sqrt(2.0), atol=1e-9), placed.name
    # a horizontal film 22 m down: a circle of 28.5 m about it
    point = built.site.scene_from_enu(np.array(built.placed("L22n").position_m))
    xy = gid(plan, "muoscene-cone-L22n")[0].get_xy()
    assert np.allclose(np.hypot(*(xy - point[:2]).T), 28.5)


def test_a_cone_below_the_horizon():
    """A film tilted by 60 degrees: 15 degrees of its cone below the horizon, hatched in the section and
    out to far away on the plan."""
    site = Site(43.35, 79.08, 1150.0)
    block = Structure("block", Box((2.0, -2.0, 0.0), (6.0, 2.0, 3.0)), CONCRETE)
    scene = site.scene([block])
    marker = S.Marker("tilted", Pose((1.5, 0.0, 1.0), 90.0, 60.0), 1.0)
    section = S.section_figure(site, scene, [marker])
    (counted,) = gid(section, "muoscene-cone-tilted")
    (hidden,) = gid(section, "muoscene-hidden-tilted")
    apex = np.array([1.5, 1.0])
    seen_up = np.degrees(np.arctan2(*(counted.get_xy()[1:-1] - apex).T[::-1]))
    seen_down = np.degrees(np.arctan2(*(hidden.get_xy()[1:-1] - apex).T[::-1]))
    assert seen_up.min() == pytest.approx(0.0, abs=1e-9) and seen_up.max() == pytest.approx(75.0, abs=0.01)
    assert seen_down.min() == pytest.approx(-15.0, abs=0.01) and seen_down.max() == pytest.approx(
        0.0, abs=1e-9
    )
    plan = S.plan_figure(site, scene, [marker])
    xy = gid(plan, "muoscene-cone-tilted")[0].get_xy()
    assert np.hypot(*xy.T).max() > 1e3  # the lines near the horizon cross the plane far away
    # a scene of bodies in the air: no ground, no wall, no limit of a ground; one panel
    assert not gid(plan, "muoscene-wall") and not gid(plan, "muoscene-limit")
    assert len(gid(plan, "muoscene-body-block")) == 1 and not gid(plan, "muoscene-close-up")


def test_the_canyon_itself(canyon):
    built, plan, section = canyon
    walls = sorted({line.get_xdata()[0] for line in gid(plan, "muoscene-wall")})
    assert walls == [0.0, 30.0]
    (surface,) = gid(section, "muoscene-surface-ground")[:1]
    assert list(zip(surface.get_xdata(), surface.get_ydata(), strict=True)) == list(built.canyon.profile_xz_m)
    tops = {
        name: max(p.get_xy()[:, 1].max() for p in gid(section, f"muoscene-body-{name}"))
        for name in ("layer 1", "layer 2")
    }
    assert tops == {"layer 1": -8.0, "layer 2": -18.0}
    assert min(p.get_xy()[:, 1].min() for p in gid(section, "muoscene-body-layer 2")) == -150.0
    (cap,) = {tuple(np.round(p.get_bbox().bounds, 9)) for p in gid(section, "muoscene-body-left pier cap")}
    assert cap == (-14.0, -1.5, 6.0, 1.5)  # x, z, width, height
    void = gid(section, "muoscene-body-void")
    assert {tuple(c.center) for c in void} == {(-6.0, -6.0)} and {c.radius for c in void} == {1.0}
    # the overview reaches the limits of the model, the close-up holds every detector and pier
    overview, close = section.axes[0], section.axes[1]
    assert overview.get_xlim()[0] < -300 and overview.get_xlim()[1] > 330 and overview.get_ylim()[0] < -150
    assert close.get_xlim()[0] < -14 and close.get_xlim()[1] > 45 and close.get_ylim()[0] < -40
    assert len(gid(section, "muoscene-close-up")) == 1 and len(gid(plan, "muoscene-close-up")) == 1
    # a pair 2 m apart has one label; on the plan the films 12 and 22 m down stand on one spot
    assert len(gid(section, "muoscene-label-L12n,L12w")) == len(gid(section, "muoscene-label-R22")) == 1
    assert len(gid(plan, "muoscene-label-L12n,L12w,L22n,L22w")) == 1


def test_north_and_the_scale(canyon):
    built, plan, section = canyon
    for arrow in gid(plan, "muoscene-north"):
        drawn = np.subtract(arrow.xy, arrow.xyann)
        assert np.allclose(
            drawn / np.hypot(*drawn), (-0.5, math.sqrt(3) / 2)
        )  # +y of the scene at 30 degrees
    for figure in (plan, section):
        bars, texts = gid(figure, "muoscene-scale"), gid(figure, "muoscene-scale-text")
        assert len(bars) == len(texts) == 2
        for bar, text in zip(bars, texts, strict=True):
            length = np.ptp(bar.get_xdata())
            assert text.get_text() == f"{length:g} m"
            assert length == S.nice_length(np.ptp(bar.axes.get_xlim()))
    assert S.nice_length(630.0) == 100.0 and S.nice_length(82.0) == 10.0 and S.nice_length(9.0) == 1.0


@pytest.mark.parametrize("example", ["open_sky", "slab"])
def test_the_flat_examples(example, tmp_path):
    built = pipeline.build(EXAMPLES / example / "run.yaml")
    written = pipeline.scene_figures(built, tmp_path)
    assert [p.name for p in written] == [f"{example}_scene_plan.png", f"{example}_scene_section.png"]
    markers = pipeline.markers(built)
    plan = S.plan_figure(built.site, built.scene, markers)
    for placed in built.detectors:
        assert gid(plan, f"muoscene-detector-{placed.name}")
    if (
        example == "slab"
    ):  # three films under 0.5, 2 and 20 m: circles of 1, 2.5 and 20.5 m on the plane z = 0.5 m
        for name, radius in (("0.5 m", 1.0), ("2 m", 2.5), ("20 m", 20.5)):
            point = built.site.scene_from_enu(np.array(built.placed(name).position_m))
            xy = gid(plan, f"muoscene-cone-{name}")[0].get_xy()
            assert np.allclose(np.hypot(*(xy - point[:2]).T), radius)
    else:  # the film tilted by 60 degrees to the south holds the y axis: seen along y it would cover every
        # angle, so the section leaves its cone to the plan and says so
        section = S.section_figure(built.site, built.scene, markers)
        assert not gid(section, "muoscene-cone-tilted") and not gid(section, "muoscene-hidden-tilted")
        (label,) = gid(section, "muoscene-label-tilted")
        assert label.get_text() == "tilted (looks along y: see the plan)"
        assert gid(section, "muoscene-cone-flat") and not gid(section, "muoscene-hidden-flat")


def test_check_draws_the_scene(small_run, tmp_path, monkeypatch, capsys):
    path = small_run()
    monkeypatch.chdir(tmp_path)
    assert main(["check", str(path), "--draw"]) == 0
    out = capsys.readouterr().out
    for view in ("plan", "section"):
        drawn = tmp_path / "scene" / f"small_scene_{view}.png"
        assert drawn.is_file() and f"Scene drawn: {pathlib.Path('scene') / drawn.name}" in out
    assert "sky        16 bins: open sky 16; nothing" in out
    assert "low        16 bins: open sky 0; ground 16" in out
    assert main(["check", str(path), "--draw"]) == 0  # written over, no error


def test_what_is_refused():
    site = Site(43.35, 79.08, 1150.0)
    scene = site.scene([Structure("block", Box((2.0, -2.0, 0.0), (6.0, 2.0, 3.0)), CONCRETE)])
    pose = Pose((1.5, 0.0, 1.0))
    with pytest.raises(ValueError, match="different names"):
        S.plan_figure(site, scene, [S.Marker("a", pose, 1.0), S.Marker("a", pose, 1.0)])
    with pytest.raises(ValueError, match="tan_max"):
        S.Marker("a", pose, 0.0)
    with pytest.raises(ValueError, match="plan"):
        S.extents(scene, (), "side")
    with pytest.raises(ValueError, match="between 20 and 400"):
        S.plan_figure(site, scene, (), width=10)
    figure = S.section_figure(site, scene)  # no detector: the bodies alone
    assert not figure.findobj(lambda artist: str(artist.get_gid()).startswith("muoscene-detector"))
    assert gid(figure, "muoscene-body-block")


def test_what_the_detectors_of_the_canyon_look_through():
    """In bins of its map, for every solid body of the scene (conventions, revision 8); the open sky is
    that of `examples/canyon_demo/README.md`, the bins of the films on the wall without matter."""
    checked = pipeline.check(EXAMPLES / "canyon_demo" / "run.yaml")
    traced = checked.traced
    assert {name: t.open_sky for name, t in traced.items()} == {
        "L12n": 0,
        "L12w": 382,
        "L22n": 52,
        "L22w": 662,
        "R12": 0,
        "R22": 856,
    }
    assert {name: t.in_view["void"] for name, t in traced.items()} == {
        "L12n": 32,
        "L12w": 31,
        "L22n": 9,
        "L22w": 9,
        "R12": 0,
        "R22": 6,
    }
    assert traced["L12n"].in_view == {
        "ground": 1018,
        "layer 1": 1324,
        "layer 2": 0,
        "left pier cap": 86,
        "left pier piles": 135,
        "right pier cap": 0,
        "right pier piles": 0,
        "void": 32,
        "decompaction": 0,
    }
    assert traced["R12"].in_view["decompaction"] == 54 and traced["R12"].in_view["right pier piles"] == 132
    text = "\n".join(pipeline.describe(checked))
    assert (
        "  R22        1324 bins: open sky 856; ground 468, layer 1 228, left pier piles 20, left pier cap 12,"
        " void 6"
    ) in text


def test_a_map_records_what_the_detectors_look_through(small_run, flux_cache, monkeypatch, tmp_path):
    """`bodies_in_view` of a map (conventions, revision 8); its open sky is the `reference` of the map. With
    the objects of the run, `pipeline.figures` draws the plan and the section first."""
    monkeypatch.setenv("MUOSCENE_CACHE", flux_cache)
    computed = pipeline.compute(small_run())
    (expected,) = computed.maps.values()
    assert json.loads(expected.attrs["bodies_in_view"]) == {"sky": {"ground": 0}, "low": {"ground": 16}}
    for name, traced in computed.traced.items():
        assert traced.bins == 16 and traced.open_sky == int(expected["reference"].sel(detector=name).sum())
    drawn = pipeline.figures("small", computed.tables, computed.maps, tmp_path, built=computed.built)
    assert [p.name for p in drawn[:2]] == ["small_scene_plan.png", "small_scene_section.png"]
    assert len(drawn) == 6
