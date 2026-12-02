"""window_sill — a film on a window sill: its tracks against the model, around its normal.

The scene and the film are in `site.yaml`, `detectors.yaml` and `run.yaml` of this folder. Every
size in them is invented. Run from this folder:

    muoscene plan run.yaml     the expected map, its figures and a report, in a run folder
    python run.py              the comparison of tracks with that map, and its checks

A horizontal film lies in the window of a wall; across the street stands a higher building. No
scanned film comes with the program, so this script makes the tracks: it draws them from the
expected map and turns them as if the film had lain rolled by 7 degrees about its normal against
the pose of the configuration. Then it does what is done with a scanned film: it turns the tracks
back by each roll of a list, bins them on the grid of the map, sums tracks and model over sectors
around the normal in rings of the angle from it, normalises each ring on its own and looks where
they disagree least. It prints the rings, the roll it found and "checks passed: N of N", writes
one figure, `runs/window_sill_compare.png` under the current folder, and exits with 0 when every
check holds, with 1 otherwise, with 2 when the configuration is wrong. What such a comparison
tests and what it leaves out: `docs/notes/compare.md`.
"""

import json
import pathlib
import sys
import time

import numpy as np

from muoscene import pipeline
from muoscene.config.loader import ConfigError
from muoscene.data import azimuth_profile, bin_tracks, roll_scan, rotated
from muoscene.detectors import TrackSet
from muoscene.model import expected_counts, grid_of
from muoscene.transport import DEFINED, NOT_ACCEPTED

CONFIG = pathlib.Path(__file__).resolve().parent / "run.yaml"
"""The configuration of the example, next to this file."""

# What is compared. Change it here; a later version reads these from the configuration.
DETECTOR = "sill"
THRESHOLD_GEV = 0.2
RINGS_DEG = ((20.0, 30.0), (30.0, 40.0), (40.0, 50.0), (50.0, 56.0))
"""Rings of the comparison: angle from the normal of the film, degrees."""
SHOWN_ONLY_DEG = ((10.0, 20.0), (56.0, 57.5))
"""Rings summed and drawn, not compared: next to the normal and at the edge of the scan."""
STEP_DEG = 10.0
"""Width of a sector of the angle in the plane of the film, degrees."""
ROLLS_DEG = tuple(float(roll) for roll in range(-15, 16))
"""Rolls of the film tried, degrees."""

# The film of the example.
TRUE_ROLL_DEG = 7.0
"""How the film lay against the pose of `detectors.yaml`: rolled about its normal by this."""
SEED = 20261202
"""Seed of the tracks."""
FIGURE = pathlib.Path("runs") / "window_sill_compare.png"
"""Where `python run.py` writes its figure, under the current folder."""


def run(check_directions=None, config=CONFIG):
    """The scene, the flux table and the expected map of the film: a `pipeline.Computed`.

    check_directions   lines of sight of the check against Mulder; by default that of the
                       configuration
    """
    return pipeline.compute(config, check_directions=check_directions)


def setup(computed):
    """(expected map, hypothesis, pose, tan_max) of the film of the example."""
    expected = computed.maps[THRESHOLD_GEV]
    placed = computed.built.placed(DETECTOR)
    return (
        expected,
        str(expected["hypothesis"].values[0]),
        placed.pose,
        placed.detector(THRESHOLD_GEV).tan_max,
    )


def draw_tracks(expected, detector: str, hypothesis: str, tan_max: float, rng) -> TrackSet:
    """Tracks drawn from an expected map, in the frame of the detector.

    A Poisson number for every bin with a number, each track placed evenly in its bin; in a bin
    the acceptance circle cuts, evenly in the part inside the circle. The map must have a number
    in every accepted bin. This is all the example needs; synthetic tracks with what a scan adds
    to them are the work of `muoscene.synth` (roadmap 0.4).
    """
    counts = expected_counts(expected, detector, hypothesis)
    if np.ma.is_masked(counts):
        raise ValueError("the map has bins without a number: tracks are not drawn from it")
    grid = grid_of(expected)
    j, i = np.nonzero(counts.filled(0.0) > 0.0)
    n = rng.poisson(counts.filled(0.0)[j, i])
    x0, x1 = np.repeat(grid.tx_edges[i], n), np.repeat(grid.tx_edges[i + 1], n)
    y0, y1 = np.repeat(grid.ty_edges[j], n), np.repeat(grid.ty_edges[j + 1], n)
    tx, ty = rng.uniform(x0, x1), rng.uniform(y0, y1)
    outside = np.hypot(tx, ty) > tan_max
    while np.any(outside):
        tx[outside] = rng.uniform(x0[outside], x1[outside])
        ty[outside] = rng.uniform(y0[outside], y1[outside])
        outside = np.hypot(tx, ty) > tan_max
    return TrackSet(
        tx,
        ty,
        frame="detector",
        source="synthetic",
        detector=detector,
        exposure_days=float(expected["exposure_days"].sel(detector=detector)),
        meta={"drawn_from": "examples/window_sill", "seed": SEED},
    )


def exposed(computed, roll_deg: float = TRUE_ROLL_DEG, seed: int = SEED) -> TrackSet:
    """The tracks of a film that lay rolled by `roll_deg` against the pose of the configuration."""
    expected, hypothesis, _, tan_max = setup(computed)
    drawn = draw_tracks(expected, DETECTOR, hypothesis, tan_max, np.random.default_rng(seed))
    return rotated(drawn, -roll_deg)


def compare(computed, tracks: TrackSet, rolls_deg=ROLLS_DEG):
    """Turn the tracks by each roll and compare them with the map: a `muoscene.data.RollScan`."""
    expected, hypothesis, pose, tan_max = setup(computed)
    return roll_scan(
        tracks,
        expected,
        DETECTOR,
        hypothesis,
        pose=pose,
        tan_max=tan_max,
        rolls_deg=rolls_deg,
        rings_deg=RINGS_DEG,
        step_deg=STEP_DEG,
        shown_only_deg=SHOWN_ONLY_DEG,
    )


def as_they_are(computed, tracks: TrackSet):
    """The tracks against the map with no roll: a `muoscene.data.AzimuthProfile`."""
    expected, hypothesis, pose, tan_max = setup(computed)
    binned = bin_tracks(
        tracks, grid_of(expected), tan_max=tan_max, pose=pose, supersample=int(expected.attrs["supersample"])
    )
    return azimuth_profile(
        binned,
        expected,
        DETECTOR,
        hypothesis,
        rings_deg=RINGS_DEG,
        step_deg=STEP_DEG,
        shown_only_deg=SHOWN_ONLY_DEG,
    )


def report(computed, tracks: TrackSet, scan) -> list[str]:
    """The numbers of the comparison, as lines of text."""
    expected, hypothesis, _, tan_max = setup(computed)
    status = expected["status"].sel(detector=DETECTOR, hypothesis=hypothesis).values
    profile = scan.profile
    out = [
        f"Film {DETECTOR} above {THRESHOLD_GEV:g} GeV, cone to a slope of {tan_max:g}:"
        f" {int(np.count_nonzero(status == DEFINED))} bins with a number,"
        f" {float(expected_counts(expected, DETECTOR, hypothesis).sum()):.4g} tracks expected,"
        f" {len(tracks)} drawn",
        f"Rolls tried: {scan.rolls_deg[0]:g} to {scan.rolls_deg[-1]:g} degrees, {scan.rolls_deg.size} in all;"
        f" least chi2 at {scan.best_deg:g} degrees: {scan.total[scan.best]:.0f} for {scan.total_ndf}"
        " degrees of freedom",
        f"At that roll, in sectors of {STEP_DEG:g} degrees (left out: {profile.bins_cut} bins cut by the"
        f" acceptance, {profile.bins_without_number} without a number):",
    ]
    for row in profile.summary():
        low, high = row["ring_deg"]
        out.append(
            f"  {low:4g}-{high:<4g} degrees  {row['tracks']:7d} tracks  {row['bins']:4d} bins"
            f"  chi2 {row['chi2']:7.1f} / {row['ndf']}{'' if row['compared'] else '  (shown, not compared)'}"
        )
    return out


def checks(computed, tracks: TrackSet, scan) -> list[tuple[bool, str]]:
    """What must hold in this example, each with whether it holds and what was found."""
    expected, hypothesis, _, _ = setup(computed)
    out = []
    status = expected["status"].sel(detector=DETECTOR, hypothesis=hypothesis).values
    missing = int(np.count_nonzero((status != DEFINED) & (status != NOT_ACCEPTED)))
    out.append(
        (missing == 0, f"every accepted bin has a number above {THRESHOLD_GEV:g} GeV: {missing} have none")
    )
    check = json.loads(expected.attrs["fast_vs_direct"])[DETECTOR]
    out.append(
        (
            bool(check["compared"]) and check["max"] < 5e-3,
            f"fast path against Mulder: largest deviation {check['max'] * 100:.3f} %",
        )
    )
    step = float(np.min(np.diff(scan.rolls_deg)))
    out.append(
        (
            abs(scan.best_deg - TRUE_ROLL_DEG) <= step,
            f"the roll of the film, {TRUE_ROLL_DEG:g} degrees, comes back within a step: {scan.best_deg:g}",
        )
    )
    profile = scan.profile
    worst = max(
        (chi2 - ndf) / np.sqrt(2.0 * ndf)
        for chi2, ndf, compared in zip(profile.chi2, profile.ndf, profile.compared, strict=True)
        if compared
    )
    out.append(
        (
            worst < 4.0,
            "at that roll every ring agrees within Poisson errors:"
            f" chi2 at most {worst:+.1f} sigma off its mean",
        )
    )
    unrolled = as_they_are(computed, tracks)
    before = float(unrolled.chi2[unrolled.compared].sum())
    out.append(
        (
            before > 3.0 * scan.total[scan.best],
            f"with no roll the same tracks disagree: chi2 {before:.0f} against {scan.total[scan.best]:.0f}",
        )
    )
    straight = compare(computed, exposed(computed, roll_deg=0.0), rolls_deg=(-2.0, -1.0, 0.0, 1.0, 2.0))
    out.append(
        (
            straight.best_deg == 0.0,
            f"tracks of a film that was not rolled: least chi2 at {straight.best_deg:g}",
        )
    )
    return out


def figure(scan, path) -> pathlib.Path:
    """Write the figure of the comparison at the roll found: tracks, model and their ratio, ring by ring."""
    from muoscene.viz import compare as drawing
    from muoscene.viz import style

    source = (
        f"synthetic tracks of a film rolled by {TRUE_ROLL_DEG:g}°,"
        f" turned back by the roll found: {scan.best_deg:g}°"
    )
    return style.save(drawing.azimuth_figure(scan.profile, source=source), path)


def main(config=CONFIG, figure_path=FIGURE) -> int:
    """Run, print the numbers and the checks, write the figure; 0 when every check holds, 1
    otherwise, 2 for a mistake in the configuration. `figure_path=None` writes no figure."""
    start = time.perf_counter()
    try:
        computed = run(config=config)
    except ConfigError as error:
        print(error, file=sys.stderr)
        return 2
    except (ValueError, RuntimeError) as error:
        print(f"window_sill: {error}", file=sys.stderr)
        return 1
    tracks = exposed(computed)
    scan = compare(computed, tracks)
    print("\n".join(report(computed, tracks, scan)))
    found = checks(computed, tracks, scan)
    for holds, text in found:
        print(f"  [{'ok' if holds else 'FAILED'}] {text}")
    if figure_path is not None:
        print(f"figure: {figure(scan, figure_path)}")
    passed = sum(holds for holds, _ in found)
    print(f"checks passed: {passed} of {len(found)} ({time.perf_counter() - start:.1f} s)")
    return 0 if passed == len(found) else 1


if __name__ == "__main__":
    raise SystemExit(main())
