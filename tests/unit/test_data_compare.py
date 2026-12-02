"""`muoscene.data.compare`: tracks against a map in sectors around the normal, ring by ring.

Roadmap 0.1-16. Every map here is made by hand on a grid that reaches a slope of 1.6, the cone of
a film scanned wide: no flux is computed. Checked: a bin goes to the ring and the sector of its
centre; only whole bins with a number enter and the others are counted; each ring is normalised
on its own, so a model three times too low and a ring twice too efficient change nothing; errors
and χ² are those of the formulas; tracks drawn from a map with a shadow and rolled by a known
angle come back to it at that angle, and nowhere else.
"""

import math

import numpy as np
import pytest
import xarray as xr

from muoscene.data import AzimuthProfile, RollScan, azimuth_profile, bin_tracks, roll_scan, rotated
from muoscene.detectors import DirectionGrid, Pose, TrackSet

TAN_MAX = 1.6
GRID = DirectionGrid.square(TAN_MAX, 0.05)
FLAT = Pose((0.0, 0.0, 0.0), 0.0, 0.0)
RINGS = ((20.0, 30.0), (30.0, 40.0), (40.0, 50.0), (50.0, 56.0))
SEED = 20261202
TX, TY = np.meshgrid(GRID.tx_centers, GRID.ty_centers)
FROM_NORMAL = np.degrees(np.arctan(np.hypot(TX, TY)))
AROUND = np.degrees(np.arctan2(TY, TX)) % 360.0
WHOLE = np.isclose(GRID.accepted_solid_angle_sr(TAN_MAX), GRID.solid_angle_sr, rtol=1e-9, atol=0.0)


def tracks(tx, ty, **more):
    return TrackSet(tx, ty, frame="detector", source="synthetic", detector="film", **more)


def a_map(counts, status=None, accepted=None):
    """An `ExpectedMap` with what the comparison reads: counts, status and the two solid angles."""
    accepted = GRID.accepted_solid_angle_sr(TAN_MAX) if accepted is None else accepted
    status = np.where(accepted > 0, 0, 1) if status is None else status
    return xr.Dataset(
        {
            "solid_angle_sr": (("ty", "tx"), GRID.solid_angle_sr),
            "accepted_solid_angle_sr": (("detector", "ty", "tx"), accepted[None]),
            "counts": (("detector", "hypothesis", "ty", "tx"), np.asarray(counts, float)[None, None]),
            "status": (("detector", "hypothesis", "ty", "tx"), status.astype(np.int8)[None, None]),
        },
        coords={
            "detector": ["film"],
            "hypothesis": ["as built"],
            "tx_edges": ("tx_edge", GRID.tx_edges),
            "ty_edges": ("ty_edge", GRID.ty_edges),
        },
        attrs={"supersample": 4},
    )


def binned(tx, ty):
    return bin_tracks(tracks(tx, ty), GRID, tan_max=TAN_MAX, pose=FLAT)


def profile(binned_tracks, expected, **more):
    more = {"rings_deg": RINGS, "step_deg": 10.0, **more}
    return azimuth_profile(binned_tracks, expected, "film", "as built", **more)


def in_bins(rng, counts):
    """Slopes of counts[j, i] tracks drawn evenly inside each bin (j, i)."""
    j, i = np.nonzero(counts)
    n = counts[j, i]
    x0, x1 = np.repeat(GRID.tx_edges[i], n), np.repeat(GRID.tx_edges[i + 1], n)
    y0, y1 = np.repeat(GRID.ty_edges[j], n), np.repeat(GRID.ty_edges[j + 1], n)
    return rng.uniform(x0, x1), rng.uniform(y0, y1)


def shadowed():
    """Counts per whole bin: falling with the angle from the normal, with a shadow at 100–140 degrees."""
    shape = 600.0 * GRID.solid_angle_sr / GRID.solid_angle_sr.max() * np.cos(np.radians(FROM_NORMAL)) ** 2
    shadow = np.where((AROUND > 100.0) & (AROUND < 140.0) & (FROM_NORMAL > 25.0), 0.4, 1.0)
    return np.where(WHOLE, shape * shadow, 0.0)


def test_a_bin_goes_to_the_ring_and_the_sector_of_its_centre():
    one = binned(TX[WHOLE], TY[WHOLE])  # a track at the centre of every whole bin
    result = profile(one, a_map(np.where(WHOLE, 1.0, 0.0)))
    assert isinstance(result, AzimuthProfile)
    assert result.counts.shape == (4, 36) and result.edges_deg[0] == 0.0 and result.edges_deg[-1] == 360.0
    assert np.array_equal(result.counts, result.bins)
    for index, (low, high) in enumerate(RINGS):
        ring = (FROM_NORMAL >= low) & (FROM_NORMAL < high)
        assert result.bins[index].sum() == np.count_nonzero(ring)
        for sector in (0, 9, 17, 35):
            here = ring & (AROUND >= 10.0 * sector) & (AROUND < 10.0 * (sector + 1))
            assert result.bins[index, sector] == np.count_nonzero(here)
            assert result.solid_angle_sr[index, sector] == pytest.approx(GRID.solid_angle_sr[here].sum())
    # 10 degrees of the first ring hold 7 bins of 0.05 on average, of the last one 27
    assert result.bins[0].mean() == pytest.approx(7.0, abs=0.5)
    assert result.bins[3].mean() == pytest.approx(27.0, abs=1.0)
    assert result.bins_cut == 0 and result.bins_without_number == 0
    assert np.allclose(result.ratio, 1.0) and np.allclose(result.chi2, 0.0)
    assert np.array_equal(result.ndf, [35, 35, 35, 35])


def test_bins_cut_by_the_circle_or_without_a_number_are_left_out_and_counted():
    # the ring 56–57.9 degrees reaches the acceptance circle at tan 1.6: its bins on the circle are cut
    wide = profile(
        binned(TX[WHOLE], TY[WHOLE]), a_map(np.where(WHOLE, 1.0, 0.0)), shown_only_deg=[(56.0, 57.9)]
    )
    edge = (FROM_NORMAL >= 56.0) & (FROM_NORMAL < 57.9)
    assert wide.bins_cut == np.count_nonzero(edge & ~WHOLE) > 0
    assert wide.bins[4].sum() == np.count_nonzero(edge & WHOLE)
    assert list(wide.compared) == [True, True, True, True, False]
    # a bin the map has no number for (status 2) is left out with its tracks
    hole = (FROM_NORMAL > 30.0) & (FROM_NORMAL < 40.0) & (AROUND > 200.0) & (AROUND < 215.0)
    status = np.where(GRID.accepted_solid_angle_sr(TAN_MAX) > 0, 0, 1)
    status[hole] = 2
    result = profile(binned(TX[WHOLE], TY[WHOLE]), a_map(np.where(WHOLE, 1.0, 0.0), status=status))
    assert result.bins_without_number == np.count_nonzero(hole) > 0
    assert result.counts.sum() == np.count_nonzero(
        WHOLE & (FROM_NORMAL >= 20.0) & (FROM_NORMAL < 56.0) & ~hole
    )
    assert np.allclose(result.ratio, 1.0)


def test_each_ring_is_normalised_on_its_own():
    model = np.rint(shadowed())
    efficiency = np.where(FROM_NORMAL > 40.0, 2, 1)  # the outer rings record twice as many
    counts = (3 * model * efficiency).astype(int)
    j, i = np.nonzero(counts)
    result = profile(
        binned(np.repeat(TX[j, i], counts[j, i]), np.repeat(TY[j, i], counts[j, i])), a_map(model)
    )
    assert np.allclose(result.scale, [3.0, 3.0, 6.0, 6.0])
    assert np.allclose(result.ratio, 1.0) and np.allclose(result.chi2, 0.0, atol=1e-18)
    assert np.allclose(result.data, result.model)
    # in units of the mean of the ring: the mean over the solid angle is 1
    mean = (result.model * result.solid_angle_sr).sum(axis=1) / result.solid_angle_sr.sum(axis=1)
    assert np.allclose(mean, 1.0)
    # the shadow is in the model as it was made: 0.4 of the sectors outside it, in every ring from 30 degrees
    assert np.allclose(result.model[1:, 11] / result.model[1:, 20], 0.4, rtol=0.05)
    assert [row["tracks"] for row in result.summary()] == list(result.counts.sum(axis=1))


def test_errors_and_chi2_are_those_of_the_formulas():
    rng = np.random.default_rng(SEED)
    model = shadowed()
    drawn = rng.poisson(model)
    result = profile(binned(*in_bins(rng, drawn)), a_map(model), rings_deg=[(30.0, 40.0)])
    ring = WHOLE & (FROM_NORMAL >= 30.0) & (FROM_NORMAL < 40.0)
    sector = np.floor(AROUND / 10.0).astype(int)
    n = np.array([drawn[ring & (sector == k)].sum() for k in range(36)])
    m = np.array([model[ring & (sector == k)].sum() for k in range(36)])
    s = n.sum() / m.sum()
    assert np.array_equal(result.counts[0], n) and np.allclose(result.expected[0], m)
    assert result.scale[0] == pytest.approx(s)
    assert result.chi2[0] == pytest.approx(np.sum((n - s * m) ** 2 / (s * m)))
    assert np.allclose(result.ratio[0], n / (s * m)) and np.allclose(
        result.ratio_error[0], np.sqrt(n) / (s * m)
    )
    assert np.allclose(result.data_error[0] / result.data[0], 1.0 / np.sqrt(n))
    # tracks drawn from the model agree with it: χ² within 5 sigma of its 35 degrees of freedom
    assert result.ndf[0] == 35 and abs(result.chi2[0] - 35) < 5 * math.sqrt(2 * 35)


def test_a_sector_where_the_model_expects_nothing():
    model = np.where(WHOLE & ~((AROUND > 40.0) & (AROUND < 50.0)), 1.0, 0.0)
    result = profile(binned(TX[model > 0], TY[model > 0]), a_map(model))
    assert np.all(result.ratio.mask[:, 4]) and not result.data.mask.any()
    assert np.allclose(result.chi2, 0.0)
    with_a_track = profile(binned(TX[WHOLE], TY[WHOLE]), a_map(model))
    assert np.all(np.isinf(with_a_track.chi2))


def test_wrong_input_is_refused():
    one = binned(TX[WHOLE], TY[WHOLE])
    flat = a_map(np.where(WHOLE, 1.0, 0.0))
    with pytest.raises(TypeError, match="bin_tracks"):
        azimuth_profile(tracks([0.1], [0.1]), flat, "film", "as built", rings_deg=RINGS, step_deg=10.0)
    other = bin_tracks(tracks([0.1], [0.1]), DirectionGrid.square(), tan_max=1.0)
    with pytest.raises(ValueError, match="grid of the map"):
        profile(other, flat)
    for rings, message in (
        ([], "at least one ring"),
        ([(20.0, 30.0), (25.0, 35.0)], "overlap"),
        ([(30.0, 20.0)], "low < high"),
        ([(20.0,)], "pair of angles"),
    ):
        with pytest.raises(ValueError, match=message):
            profile(one, flat, rings_deg=rings)
    for step, message in ((7.0, "divide 360"), (0.0, "positive"), (True, "positive")):
        with pytest.raises(ValueError, match=message):
            profile(one, flat, step_deg=step)
    with pytest.raises(ValueError, match="nothing to normalise"):
        profile(binned([0.1], [0.1]), flat)  # the rings hold no track
    with pytest.raises(KeyError):
        azimuth_profile(one, flat, "another", "as built", rings_deg=RINGS, step_deg=10.0)


def test_rotated_turns_slopes_and_positions_from_x_towards_y():
    some = tracks(
        [1.0, 0.0], [0.0, 0.5], x_m=[0.01, 0.0], y_m=[0.0, 0.02], area_cm2=120.0, cuts={"tan_max": 1.6}
    )
    turned = rotated(some, 90.0)
    assert np.allclose(turned.tx, [0.0, -0.5]) and np.allclose(turned.ty, [1.0, 0.0])
    assert np.allclose(turned.x_m, [0.0, -0.02]) and np.allclose(turned.y_m, [0.01, 0.0])
    assert turned.frame == "detector" and turned.source == "synthetic" and turned.detector == "film"
    assert turned.area_cm2 == 120.0 and turned.cuts == {"tan_max": 1.6}
    assert turned.meta["rolled_deg"] == 90.0 and "rolled_deg" not in some.meta
    back = rotated(turned, -90.0)
    assert np.allclose(back.tx, some.tx, atol=1e-15) and np.allclose(back.ty, some.ty, atol=1e-15)
    assert back.meta["rolled_deg"] == 0.0
    assert rotated(tracks([0.3], [0.1]), 7.0).x_m is None
    # the roll of a Pose: the slopes a film rolled by 7 degrees records, turned by 7, are those of the model
    rolled = Pose((0.0, 0.0, 0.0), 0.0, 0.0, 7.0)
    direction = FLAT.direction(0.3, 0.1)
    seen = rolled.slopes(direction)
    again = rotated(tracks([seen[0]], [seen[1]]), 7.0)
    assert again.tx[0] == pytest.approx(0.3) and again.ty[0] == pytest.approx(0.1)
    for wrong in (math.nan, math.inf, True, "7"):
        with pytest.raises(ValueError, match="finite number"):
            rotated(some, wrong)
    with pytest.raises(TypeError):
        rotated([0.1], 7.0)


ROLLS = np.arange(-15.0, 15.5, 1.0)


def scan(some, expected, rolls=ROLLS, pose=FLAT):
    return roll_scan(
        some,
        expected,
        "film",
        "as built",
        pose=pose,
        tan_max=TAN_MAX,
        rolls_deg=rolls,
        rings_deg=RINGS,
        step_deg=10.0,
    )


def test_a_known_roll_comes_back_and_the_tracks_agree_there_only():
    rng = np.random.default_rng(SEED)
    model = shadowed()
    drawn = tracks(*in_bins(rng, rng.poisson(model)))
    expected = a_map(model)

    straight = scan(drawn, expected, rolls=np.arange(-3.0, 3.5, 1.0))
    assert isinstance(straight, RollScan)
    assert straight.best_deg == 0.0 and straight.total.shape == (7,) and straight.chi2.shape == (7, 4)
    assert straight.total_ndf == 4 * 35

    film = rotated(drawn, -7.0)  # the film lay rolled by 7 degrees
    found = scan(film, expected)
    assert found.best_deg == 7.0
    total, ndf = found.total, found.total_ndf
    assert abs(total[found.best] - ndf) < 5 * math.sqrt(2 * ndf)  # Poisson there
    assert total[found.best - 1] > total[found.best] + 30 and total[found.best + 1] > total[found.best] + 30
    assert np.all(np.diff(total[: found.best + 1]) < 0) and np.all(np.diff(total[found.best :]) > 0)
    assert np.allclose(found.profile.chi2, found.chi2[found.best])
    # a roll between two steps comes back within the step
    between = scan(rotated(drawn, -7.4), expected, rolls=np.arange(5.0, 10.5, 1.0))
    assert abs(between.best_deg - 7.4) <= 0.5
    # the first ring has no shadow in it (it starts at 25 degrees in half of the ring): it weighs least
    assert found.chi2[15, 3] > found.chi2[15, 0]


def test_what_a_scan_refuses():
    some = tracks([0.5, -0.5, 0.7, 0.9], [0.1, 0.4, -0.6, 0.9])
    expected = a_map(np.where(WHOLE, 1.0, 0.0))
    with pytest.raises(ValueError, match="tilted by 20 degrees"):
        scan(some, expected, pose=Pose((0.0, 0.0, 0.0), 180.0, 20.0))
    with pytest.raises(TypeError, match="Pose"):
        scan(some, expected, pose=None)
    for rolls in ([], [1.0, 1.0], [math.nan]):
        with pytest.raises(ValueError, match="rolls_deg"):
            scan(some, expected, rolls=rolls)
    with pytest.raises(ValueError, match="frame of a scan"):
        scan(TrackSet([0.5], [0.1], frame="scan", source="data", detector="film"), expected, rolls=[0.0])


def test_the_grid_of_a_film_scanned_wide():
    """A slope of 1.6 is 58 degrees from the normal: 64 × 64 bins of 0.05, 3332 in the cone, 3080 whole."""
    assert GRID.shape == (64, 64)
    assert np.count_nonzero(GRID.accepted_solid_angle_sr(TAN_MAX) > 0) == 3332
    assert np.count_nonzero(WHOLE) == 3080
    near = binned([1.59, 1.61, 0.0], [0.0, 0.0, -1.6])
    assert near.binned == 2 and near.outside_circle == 1 and near.not_accepted == 0
    assert np.array_equal(near.accepted, GRID.accepted_solid_angle_sr(TAN_MAX) > 0)
