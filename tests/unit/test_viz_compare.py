"""`muoscene.viz.compare`: the figure of tracks against the model, read back from what it draws.

Roadmap 0.1-16. The profile is made by hand, without a flux: three rings of twelve sectors, the
model with a shadow, the tracks equal to the model but for two sectors moved beyond the scale of
the ratio. Checked on the artists of the figure: the points and the stepped line hold the numbers
of the profile, the two ratios beyond 0.8–1.2 are triangles on the limits, the titles carry the
ring, its tracks and χ², a ring only shown says so, nothing is coloured, and the file is written
to a path with a space and Cyrillic letters.
"""

import matplotlib
import numpy as np
import pytest

from muoscene.data import AzimuthProfile
from muoscene.viz import compare, style
from muoscene.viz.maps import RATIO_LIMITS


def a_profile():
    expected = np.full((3, 12), 1000.0)
    expected[:, 4:6] = 400.0
    counts = expected.copy()
    counts[1, 2], counts[1, 9] = 1300.0, 700.0  # 1.3 and 0.7 of the model: beyond the scale
    return AzimuthProfile(
        detector="sill",
        hypothesis="as built",
        rings_deg=[(10.0, 20.0), (20.0, 30.0), (30.0, 40.0)],
        compared=[False, True, True],
        edges_deg=np.arange(13) * 30.0,
        counts=counts,
        expected=expected,
        solid_angle_sr=np.full((3, 12), 0.01),
        bins=np.full((3, 12), 5),
        bins_cut=3,
        bins_without_number=0,
    )


def artists(figure):
    return {a.get_gid(): a for a in figure.findobj() if str(a.get_gid()).startswith("muoscene-")}


def test_the_figure_holds_the_numbers_of_the_profile():
    profile = a_profile()
    figure = compare.azimuth_figure(profile, source="tracks made by hand")
    drawn = artists(figure)
    for ring in range(3):
        points = drawn[compare.DATA_GID.format(ring=ring)]
        assert np.allclose(points.get_xdata(), profile.centers_deg)
        assert np.allclose(points.get_ydata(), profile.data[ring])
        steps = drawn[compare.MODEL_GID.format(ring=ring)]
        assert np.allclose(steps.get_data().values, profile.model[ring])
        assert np.allclose(steps.get_data().edges, profile.edges_deg)
    # the shadow of the model: 0.4 of the sectors outside it
    assert profile.model[0, 4] / profile.model[0, 0] == pytest.approx(0.4)
    assert len(drawn[compare.RATIO_GID.format(ring=0)].get_xdata()) == 12
    assert len(drawn[compare.RATIO_GID.format(ring=1)].get_xdata()) == 10
    above = drawn[compare.BEYOND_GID.format(side="above", ring=1)]
    below = drawn[compare.BEYOND_GID.format(side="below", ring=1)]
    assert list(above.get_xdata()) == [75.0] and list(above.get_ydata()) == [RATIO_LIMITS[1]]
    assert list(below.get_xdata()) == [285.0] and list(below.get_ydata()) == [RATIO_LIMITS[0]]
    assert not [gid for gid in drawn if "above-0" in gid or "below-0" in gid or "above-2" in gid]
    markers = sorted(
        line.get_marker()
        for line in figure.findobj(matplotlib.lines.Line2D)
        if line.get_marker() in ("^", "v")
    )
    assert markers == ["^", "v"]


def test_axes_titles_and_texts():
    profile = a_profile()
    figure = compare.azimuth_figure(profile, source="tracks made by hand")
    panels = [ax for ax in figure.axes if ax.get_title(loc="left")]
    ratios = [ax for ax in figure.axes if not ax.get_title(loc="left")]
    assert len(panels) == 3 and len(ratios) == 3
    assert [ax.get_title(loc="left") for ax in panels] == [compare.ring_title(profile, k) for k in range(3)]
    assert compare.ring_title(profile, 0) == "10–20° · 10 800 tracks · χ² = 0 / 11"
    assert compare.ring_title(profile, 1).startswith("20–30° · 10 800 tracks · χ² = 1")
    assert len({ax.get_ylim() for ax in panels}) == 1 and panels[0].get_ylim()[0] == 0.0
    for ax in ratios:
        assert ax.get_ylim() == RATIO_LIMITS and ax.get_xlim() == (0.0, 360.0)
        assert ax.get_xlabel() == "angle in the plane of the film, degrees"
    drawn = artists(figure)
    assert drawn[compare.NOTE_GID.format(ring=0)].get_text() == "shown, not compared"
    assert compare.NOTE_GID.format(ring=1) not in drawn
    text = " ".join(t.get_text() for t in figure.findobj(matplotlib.text.Text)).replace("\n", " ")
    for part in (
        "detector sill",
        "hypothesis as built",
        "tracks made by hand",
        "sectors of 30°",
        "each ring normalised on its own",
        "left out: 3 bins cut by the acceptance",
        "the model carries none",
        "a ratio beyond 0.8–1.2",
        "χ² describes, it is not a test",
    ):
        assert part in text, part
    # nothing is marked: every line and marker is black or grey
    for line in figure.findobj(matplotlib.lines.Line2D):
        red, green, blue, _ = matplotlib.colors.to_rgba(line.get_color())
        assert red == green == blue
    bare = compare.azimuth_figure(profile, annotate=False, columns=1, limits=(0.5, 1.5))
    assert bare.get_suptitle() == "" and compare.BEYOND_GID.format(side="above", ring=1) not in artists(bare)
    assert bare.get_figheight() > figure.get_figheight()


def test_it_is_written_and_wrong_input_is_refused(tmp_path):
    profile = a_profile()
    path = style.save(compare.azimuth_figure(profile), tmp_path / "папка с пробелом" / "compare.png")
    assert path.stat().st_size > 20_000
    assert style.save(compare.azimuth_figure(profile), tmp_path / "compare.svg").exists()
    with pytest.raises(TypeError, match="AzimuthProfile"):
        compare.azimuth_figure(profile.counts)
    with pytest.raises(ValueError, match="limits of a ratio"):
        compare.azimuth_figure(profile, limits=(1.1, 1.2))
    for columns in (0, 1.5, True):
        with pytest.raises(ValueError, match="columns"):
            compare.azimuth_figure(profile, columns=columns)
