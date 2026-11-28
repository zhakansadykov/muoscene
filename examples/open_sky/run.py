"""open_sky — two films under the open sky: a scene whose answer is known.

The scene and the films are in `site.yaml`, `detectors.yaml` and `run.yaml` of this folder.
Run from this folder:

    muoscene plan run.yaml     the maps, their figures and a report, in a run folder
    python run.py              the same maps, and the checks of the known answers

Nothing stands between the films and the sky, so the expected map is the flux table itself:
in every bin the counts are the flux of the table times the projected area, the solid angle,
the efficiency and the exposure. This script checks that, checks the fast path against Mulder,
and shows what the sea-level reference flux cannot give at 1150 m: no number above 0.2 GeV in
the open sky, and none below 15.7 degrees of elevation above 1 GeV. It is also the first check
of an installation: it prints "checks passed: N of N" and exits with 0 when everything holds,
with 1 otherwise, with 2 when the configuration is wrong. The first run builds a flux table and
compiles the physics tables of Mulder, up to a minute; later runs take seconds. It writes no
file; `muoscene plan run.yaml` writes the figures.
"""

import json
import math
import pathlib
import sys
import time

import numpy as np

from muoscene import pipeline
from muoscene.config.loader import ConfigError
from muoscene.flux import EnergyResponse
from muoscene.model import grid_of
from muoscene.transport import BELOW_CUTOFF, DEFINED, LOW_ELEVATION, NOT_ACCEPTED, flux_domain

CONFIG = pathlib.Path(__file__).resolve().parent / "run.yaml"
"""The configuration of the example, next to this file."""
M2_PER_CM2 = 1.0e-4
DAY_S = 86400.0


def run(check_directions=None, config=CONFIG):
    """The scene, one flux table and an ExpectedMap per threshold: (site, scene, poses, tables, maps).

    check_directions   lines of sight per film of the check against Mulder; by default that of
                       the configuration
    """
    computed = pipeline.compute(config, check_directions=check_directions)
    built = computed.built
    poses = {placed.name: placed.pose for placed in built.detectors}
    return built.site, built.scene, poses, computed.tables, computed.maps


def film(name: str, threshold_gev: float):
    """The detector `name` of the configuration with a threshold of `threshold_gev`."""
    from muoscene.detectors import EmulsionStack

    configured = pipeline.load(CONFIG).run
    (row,) = [row for row in configured.detectors if row.name == name]
    return EmulsionStack.from_config(
        configured.detector_types[row.type], EnergyResponse.threshold(threshold_gev)
    )


def by_hand(table, threshold_gev: float, expected, name: str, pose) -> np.ndarray:
    """Counts per bin from the table alone: flux × projected area × solid angle × efficiency × time."""
    detector = film(name, threshold_gev)
    days = float(expected["exposure_days"].sel(detector=name))
    grid = grid_of(expected)
    lines = detector.lines_of_sight(pose, grid, int(expected.attrs["supersample"]))
    shape = grid.shape
    out = np.zeros(shape[0] * shape[1])
    sine = lines.direction[:, 2]
    good = flux_domain(table, detector.response, sine, np.zeros(len(lines))) == DEFINED
    flux = np.zeros(len(lines))
    flux[good] = table.integral(detector.response, sine[good], 0.0)
    area = detector.projected_area_cm2(lines.tx, lines.ty) * M2_PER_CM2
    np.add.at(out, lines.bin, flux * area * lines.solid_angle_sr * detector.efficiency * days * DAY_S)
    return out.reshape(shape)


def checks(site, scene, poses, tables, maps) -> list[tuple[bool, str]]:
    """The known answers of the scene, each with whether it holds and what was found."""
    out = []
    worst = 0.0
    for threshold, expected in maps.items():
        for name, pose in poses.items():
            status = expected["status"].sel(detector=name).values[0]
            counts = expected["counts"].sel(detector=name).values[0]
            if np.any(status == DEFINED):
                hand = by_hand(tables[site.altitude_m + pose.position_m[2]], threshold, expected, name, pose)
                inside = status == DEFINED
                worst = max(worst, float(np.max(np.abs(counts[inside] / hand[inside] - 1.0))))
    out.append(
        (worst < 1e-12, f"counts are those of the flux table in every bin with a number: within {worst:.1e}")
    )
    sky = all(
        bool(np.all(expected["reference"].values[(expected["status"].values[:, 0] != NOT_ACCEPTED)]))
        for expected in maps.values()
    )
    out.append((sky, "every accepted bin sees the open sky"))
    deviations = []
    for expected in maps.values():
        for check in json.loads(expected.attrs["fast_vs_direct"]).values():
            if check["compared"]:
                deviations.append(check["max"])
    largest = max(deviations) if deviations else math.nan
    out.append(
        (
            bool(deviations) and largest < 5e-3,
            f"fast path against Mulder: largest deviation {largest * 100:.3f} %",
        )
    )
    if 0.2 in maps:
        n = int(np.count_nonzero(maps[0.2]["status"].values == DEFINED))
        out.append(
            (n == 0, f"above 0.2 GeV no bin has a number, as the cut-off of the reference says: {n} have")
        )
    if 1.0 in maps and "tilted" in poses:
        expected = maps[1.0]
        status = expected["status"].sel(detector="tilted").values[0]
        zenith = expected["zenith_deg"].sel(detector="tilted").values
        below = zenith > 92.0
        low = int(np.count_nonzero(status == LOW_ELEVATION))
        cut = int(np.count_nonzero(status == BELOW_CUTOFF))
        holds = bool(np.all(status[below] == NOT_ACCEPTED)) and low > 0 and cut > 0
        out.append(
            (
                holds,
                f"tilted film above 1 GeV: nothing counted below the horizon; {low} bins below 14.5"
                f" degrees and {cut} below the cut-off have no number",
            )
        )
    return out


def report(site, scene, poses, tables, maps) -> list[str]:
    out = [f"Open sky at {site.altitude_m:g} m; sea-level reference flux (GCCLY15) carried up by Mulder."]
    for altitude, table in tables.items():
        vertical = float(table.integral(EnergyResponse.threshold(1.0), 1.0, 0.0))
        out.append(
            f"  flux table at {altitude:g} m: cut-off {float(table.cutoff(1.0, 0.0)):.3f} GeV at the"
            f" vertical; {vertical:.2f} muons m-2 s-1 sr-1 above 1 GeV at the vertical"
        )
    for threshold, expected in maps.items():
        out.append(f"Above {threshold:g} GeV:")
        for name in poses:
            status = expected["status"].sel(detector=name).values[0]
            counts = float(np.nansum(expected["counts"].sel(detector=name).values[0]))
            defined = int(np.count_nonzero(status == DEFINED))
            tracks = f"tracks {counts:.4g}" if defined else "no number of tracks"
            out.append(
                f"  {name:7} bins: {defined} with a number,"
                f" {int(np.count_nonzero(status == BELOW_CUTOFF))} below the cut-off,"
                f" {int(np.count_nonzero(status == LOW_ELEVATION))} below 14.5 degrees,"
                f" {int(np.count_nonzero(status == NOT_ACCEPTED))} not accepted; {tracks}"
            )
    return out


def figures(result, folder, names=None) -> list[pathlib.Path]:
    """Write the figures `muoscene plan` writes for this example into `folder`: a sheet of each film
    above each threshold and, unless `names` limits the films, the flux of the table against the
    zenith angle. Returns the paths."""
    site, scene, poses, tables, maps = result
    return pipeline.figures("open_sky", tables, maps, folder, names)


def main(config=CONFIG) -> int:
    """Run, print the numbers and the checks; 0 when every check holds, 1 otherwise, 2 for a
    mistake in the configuration."""
    start = time.perf_counter()
    try:
        result = run(config=config)
    except ConfigError as error:
        print(error, file=sys.stderr)
        return 2
    except (ValueError, RuntimeError) as error:
        print(f"open_sky: {error}", file=sys.stderr)
        return 1
    print("\n".join(report(*result)))
    found = checks(*result)
    for holds, text in found:
        print(f"  [{'ok' if holds else 'FAILED'}] {text}")
    passed = sum(holds for holds, _ in found)
    print(f"checks passed: {passed} of {len(found)} ({time.perf_counter() - start:.1f} s)")
    return 0 if passed == len(found) else 1


if __name__ == "__main__":
    raise SystemExit(main())
