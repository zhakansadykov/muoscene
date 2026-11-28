"""canyon_demo — a synthetic canyon with a pier on each bank and detectors on its walls.

The scene is in `site.yaml`, the detectors in `detectors.yaml`, one line each, and what is
computed in `run.yaml`. Run from this folder:

    muoscene plan run.yaml     the maps, their figures and a report, in a run folder
    python run.py              the same maps, and what they say, printed

For detector thresholds of 1 and 0.2 GeV it prints what every detector is expected to see in
its exposure, how much the void and the decompaction zone change that, and how a detector in a
niche compares with one on pins in front of the wall. The sizes of the scene are invented and
differ from any real site (README.md). The first run builds flux tables and compiles the
physics tables of Mulder, up to a minute or two; later runs take seconds. It writes no file;
`muoscene plan run.yaml` writes the figures.
"""

import json
import math
import pathlib
import sys
from dataclasses import dataclass

import numpy as np

from muoscene import pipeline
from muoscene.config.loader import ConfigError
from muoscene.model import expected_counts
from muoscene.transport import BELOW_CUTOFF, DEFINED, LOW_ELEVATION, NOT_ACCEPTED, TOO_OPAQUE

CONFIG = pathlib.Path(__file__).resolve().parent / "run.yaml"
"""The configuration of the example, next to this file."""
VISIBLE = 0.01
"""A bin "sees" an anomaly when its counts change by more than this share."""
REASONS = {  # why a bin has no number: what is printed, and the explanation printed once
    BELOW_CUTOFF: (
        "below the cut-off of the reference flux",
        "the sea-level reference flux, carried up to the site, has no muons below its cut-off in the"
        " open sky and under thin soil; a reference at the site altitude is roadmap 0.1-05b",
    ),
    LOW_ELEVATION: ("below 14.5 degrees of elevation", "the flux table starts at 14.5 degrees of elevation"),
    TOO_OPAQUE: ("behind too much matter", "the flux table ends at 3e4 g/cm2 of matter"),
}


@dataclass(frozen=True)
class Row:
    """One detector as read."""

    name: str
    bank: str | None
    along_m: float | None
    depth_m: float | None
    mount: str | None
    azimuth_deg: float
    tilt_deg: float
    exposure_days: float
    tan_max: float


@dataclass(frozen=True)
class Setup:
    """The scene and where every detector is: in the axes of the scene and in ENU, m."""

    site: object
    canyon: object
    scene: object
    soil: object
    rows: tuple
    scene_points: dict
    enu: dict
    seed: int


@dataclass(frozen=True)
class Result:
    """What a run gives: the setup, the flux tables by altitude and an ExpectedMap per threshold."""

    setup: Setup
    tables: dict
    maps: dict
    check_directions: int
    seconds: float


def setup_of(built) -> Setup:
    """The `Setup` of a run built by `muoscene.pipeline.build`."""
    rows = tuple(
        Row(
            p.name,
            p.row.bank,
            p.row.along_m,
            p.row.depth_m,
            p.row.mount,
            p.row.azimuth_deg,
            p.row.tilt_deg,
            p.exposure_days,
            p.kind.tan_max,
        )
        for p in built.detectors
    )
    points = {p.name: p.scene_point_m for p in built.detectors}
    enu = {p.name: p.position_m for p in built.detectors}
    soil = built.canyon.soil if built.canyon is not None else None
    return Setup(built.site, built.canyon, built.scene, soil, rows, points, enu, built.run.seed)


def film(threshold_gev: float, config=CONFIG):
    """The film of the configuration with a threshold of `threshold_gev`: every detector is of one type."""
    from muoscene.detectors import EmulsionStack
    from muoscene.flux import EnergyResponse

    configured = pipeline.load(config).run
    kind = configured.detector_types[configured.detectors[0].type]
    return EmulsionStack.from_config(kind, EnergyResponse.threshold(threshold_gev))


def build(config=CONFIG) -> Setup:
    """The site, the canyon with a niche for every detector that has one, the scene and the points."""
    return setup_of(pipeline.build(config))


def run(config=CONFIG, check_directions=None) -> Result:
    """Build the scene and compute an ExpectedMap for every threshold of the configuration."""
    computed = pipeline.compute(config, check_directions=check_directions)
    return Result(
        setup_of(computed.built), computed.tables, computed.maps, computed.check_directions, computed.seconds
    )


# ------------------------------------------------------------------ what is printed


def echo(setup: Setup) -> list[str]:
    """The detectors as the program has read them: where they are in ENU and where they look."""
    lines = [
        "Detectors as read (ENU: x east, y north, z up from the site, m):",
        f"  {'name':6} {'mount':6} {'x':>8} {'y':>8} {'z':>7} {'altitude':>9}"
        "  normal (azimuth, tilt)  lowest elevation",
    ]
    for row in setup.rows:
        x, y, z = setup.enu[row.name]
        lowest = 90.0 - row.tilt_deg - math.degrees(math.atan(row.tan_max))
        low = f"{lowest:.0f} deg" if lowest > 0 else "below the horizon (not counted)"
        lines.append(
            f"  {row.name:6} {row.mount or 'enu':6} {x:8.2f} {y:8.2f} {z:7.2f}"
            f" {setup.site.altitude_m + z:8.1f} m"
            f"  {row.azimuth_deg:5.0f}, {row.tilt_deg:2.0f} deg          {low}"
        )
    return lines


def _effect(expected, detector: str, hypothesis: str, baseline: str):
    base = expected_counts(expected, detector, baseline)
    other = expected_counts(expected, detector, hypothesis)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.ma.masked_invalid(other / np.ma.masked_equal(base, 0.0) - 1.0)
    return float(other.sum() - base.sum()), float(base.sum()), ratio


def report(result: Result) -> list[str]:
    """The summary of a run, one list of lines per threshold."""
    setup = result.setup
    first = next(iter(result.maps.values()))
    baseline, *others = (str(h) for h in first["hypothesis"].values)
    out = [
        f"Scene: synthetic canyon at {setup.site.altitude_m:g} m, {len(setup.rows)} detectors,"
        f" hypotheses {', '.join([baseline, *others])}; continuous transport,"
        " sea-level reference flux (GCCLY15).",
        f"Every run checks the fast path against Mulder on {result.check_directions} random lines of sight"
        f" per detector (seed {setup.seed}); the run is refused above 0.5 %.",
    ]
    for threshold, expected in result.maps.items():
        checks = json.loads(expected.attrs["fast_vs_direct"])
        out += ["", f"Above {threshold:g} GeV at the detector"]
        out.append(
            f"  {'detector':8} {'days':>4}  {'bins with a number':18}  {'tracks in them':>14}"
            "  fast path against Mulder"
        )
        undefined, reasons = [], []
        for row in setup.rows:
            status = expected["status"].sel(detector=row.name, hypothesis=baseline).values
            accepted = int(np.count_nonzero(status != NOT_ACCEPTED))
            defined = int(np.count_nonzero(status == DEFINED))
            tracks = float(expected_counts(expected, row.name, baseline).sum())
            check = checks[row.name]
            if check["compared"]:
                text = (
                    f"mean {check['mean'] * 100:+.3f} %, rms {check['rms'] * 100:.3f} %,"
                    f" largest {check['max'] * 100:.3f} % ({check['n_directions']} lines)"
                )
            else:
                text = f"not compared: {check['why']}"
            out.append(
                f"  {row.name:8} {row.exposure_days:4.0f}  {defined:4d} of {accepted:<10d}"
                f"  {tracks:14.4g}  {text}"
            )
            for code, (what, why) in REASONS.items():
                n = int(np.count_nonzero(status == code))
                if n:
                    undefined.append(f"    {row.name}: {n} {what}")
                    reasons += [] if why in reasons else [why]
        if undefined:
            out += ["  Bins without a number:", *undefined, *(f"    ({why})" for why in reasons)]
        else:
            out.append("  Bins without a number: none.")
        for hypothesis in others:
            out.append(f"  {hypothesis} against {baseline}:")
            for row in setup.rows:
                more, total, ratio = _effect(expected, row.name, hypothesis, baseline)
                seen = int(np.ma.sum(np.abs(ratio) > VISIBLE))
                if seen == 0:
                    out.append(f"    {row.name:6} not seen: no bin changes by more than {VISIBLE * 100:g} %")
                    continue
                j, i = np.unravel_index(np.ma.argmax(np.abs(ratio)), ratio.shape)
                zenith = float(expected["zenith_deg"].sel(detector=row.name).values[j, i])
                azimuth = float(expected["azimuth_deg"].sel(detector=row.name).values[j, i])
                out.append(
                    f"    {row.name:6} {more:+8.0f} tracks ({more / total * 100:+.2f} %), {seen} bins beyond"
                    f" {VISIBLE * 100:g} %; largest {ratio[j, i] * 100:+.1f} % at azimuth {azimuth:.0f},"
                    f" elevation {90.0 - zenith:.0f} deg"
                )
        pairs = _pairs(setup.rows)
        if pairs:
            out.append("  Niche against wall (same bank, depth, azimuth and tilt):")
        for niche, wall in pairs:
            numbers = []
            for row in (niche, wall):
                status = expected["status"].sel(detector=row.name, hypothesis=baseline).values
                sky = int(expected["reference"].sel(detector=row.name).values.sum())
                effects = [_effect(expected, row.name, h, baseline)[0] for h in others]
                numbers.append(
                    (
                        float(expected_counts(expected, row.name, baseline).sum()),
                        effects,
                        int(np.count_nonzero(status == DEFINED)),
                        sky,
                    )
                )
            (n0, e0, d0, s0), (n1, e1, d1, s1) = numbers
            effects = "; ".join(
                f"{h} {a:+.0f} / {b:+.0f}"
                for h, a, b in zip(others, e0, e1, strict=True)
                if abs(a) + abs(b) >= 0.5
            )
            out.append(
                f"    {niche.name} / {wall.name}: tracks {n0:.4g} / {n1:.4g}; {effects or 'no anomaly seen'};"
                f" bins with a number {d0} / {d1}; open-sky bins {s0} / {s1}"
            )
    out += ["", f"Done in {result.seconds:.1f} s."]
    return out


def _pairs(rows) -> list:
    """Detectors in a niche and on the wall at the same bank, depth, azimuth and tilt."""
    out = []
    for niche in rows:
        if niche.mount != "niche":
            continue
        for wall in rows:
            same = (wall.bank, wall.depth_m, wall.azimuth_deg, wall.tilt_deg) == (
                niche.bank,
                niche.depth_m,
                niche.azimuth_deg,
                niche.tilt_deg,
            )
            if wall.mount == "wall" and same:
                out.append((niche, wall))
                break
    return out


def figures(result: Result, folder, names=None) -> list[pathlib.Path]:
    """Write the figures `muoscene plan` writes for this example into `folder`: a sheet of maps for
    every detector above every threshold — counts, opacity and transmission under the first
    hypothesis, the ratio of the counts under each other hypothesis to it — and, unless `names`
    limits the detectors, the flux of every table against the zenith angle. Returns the paths."""
    return pipeline.figures("canyon_demo", result.tables, result.maps, folder, names)


def main(config=CONFIG) -> int:
    """Print the input, run, print the summary. 0 on success, 2 for a mistake in the configuration,
    1 when the check against Mulder refuses the run."""
    try:
        print("\n".join(echo(build(config))))
        print(
            "\nComputing; the first run builds flux tables and compiles Mulder's tables,"
            " up to a minute or two."
        )
        result = run(config)
        print("\n".join(report(result)))
    except ConfigError as error:
        print(error, file=sys.stderr)
        return 2
    except RuntimeError as error:
        print(f"canyon_demo: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
