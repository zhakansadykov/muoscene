"""slab — films under a uniform slab of soil: a scene whose answer is known.

The scene and the films are in `site.yaml`, `detectors.yaml` and `run.yaml` of this folder.
Run from this folder:

    muoscene plan run.yaml     the maps, their figures and a report, in a run folder
    python run.py              the same maps, and the checks of the known answers

Three horizontal films lie under 0.5, 2 and 20 m of flat ground. Two answers are known. The
opacity along every line of sight is the density of the soil times the depth over the cosine of
the zenith angle, and the map holds exactly that. The flux under the slab is what Mulder gives:
every run compares the fast path with Mulder on random lines of sight, and this script also
computes the flux along the vertical and along 45 degrees, the directions of the numbers frozen
for Mulder in the tests of the program. It prints "checks passed: N of N" and exits with 0 when
everything holds, with 1 otherwise, with 2 when the configuration is wrong. The first run
builds three flux tables and compiles the physics tables of Mulder, up to a minute; later runs
take seconds. It writes no file; `muoscene plan run.yaml` writes the figures.
"""

import dataclasses
import json
import math
import pathlib
import sys
import time

import numpy as np

from muoscene import geometry as G
from muoscene import materials as M
from muoscene import pipeline
from muoscene.config.loader import ConfigError
from muoscene.detectors import DirectionGrid, EmulsionStack, Pose
from muoscene.flux import EnergyResponse
from muoscene.model import Hypothesis, Station, expected_map, grid_of
from muoscene.transport import DEFINED, NOT_ACCEPTED

CONFIG = pathlib.Path(__file__).resolve().parent / "run.yaml"
"""The configuration of the example, next to this file."""
M2_PER_CM2 = 1.0e-4
DAY_S = 86400.0
PENCIL = DirectionGrid([-1.0e-3, 1.0e-3], [-1.0e-3, 1.0e-3])
"""One bin 0.11 degrees wide around the normal of a film: its counts give the flux along the normal."""
ZENITH_DEG = (0.0, 45.0)
"""Directions of the flux along a line: those of the frozen `threshold_slab` cases of the tests."""


def film(threshold_gev: float, config=CONFIG):
    """The film of the configuration with a threshold of `threshold_gev`: all three are of one type."""
    configured = pipeline.load(config).run
    kind = configured.detector_types[configured.detectors[0].type]
    return EmulsionStack.from_config(kind, EnergyResponse.threshold(threshold_gev))


def with_slab(built, soil, density_g_cm3=None):
    """The run with the ground of another material and density: for the tests, which give the loam of
    the frozen cases, a mixture that a configuration does not describe."""
    (ground,) = [body for body in built.scene.bodies if isinstance(body, G.Ground)]
    other = dataclasses.replace(ground, material=soil, density_g_cm3=density_g_cm3)
    material = soil.material if isinstance(soil, M.Soil) else soil
    return dataclasses.replace(built, scene=built.site.scene([other]), reference_material=material)


def run(check_directions=None, soil=None, density_g_cm3=None, config=CONFIG) -> dict:
    """The maps on the grid of the configuration and along two lines, for every threshold.

    check_directions      lines of sight per film of the check against Mulder in the maps; by
                          default that of the configuration
    soil, density_g_cm3   another material of the slab and its density (the tests give the loam of
                          the frozen cases); by default the loam of `site.yaml`
    """
    built = pipeline.build(config)
    if soil is not None:
        built = with_slab(built, soil, density_g_cm3)
    computed = pipeline.compute(built, check_directions=check_directions)
    (ground,) = [body for body in built.scene.bodies if isinstance(body, G.Ground)]
    out = {
        "site": built.site,
        "scene": built.scene,
        "density_g_cm3": ground.bulk_density_g_cm3,
        "tables": computed.tables,
        "maps": computed.maps,
        "lines": {},
        "films": films(built),
    }
    for threshold in built.run.thresholds_gev:
        # along a line: a film whose normal is that line, and one bin around it; every sub-sample
        # of the bin is compared with Mulder
        pencils = [
            Station(
                f"{name} at {zenith:g}",
                built.placed(name).detector(threshold),
                Pose((x, y, -depth), 0.0, zenith),
                computed.tables[built.altitude_m(built.placed(name))],
                days,
            )
            for name, x, y, depth, days in out["films"]
            for zenith in ZENITH_DEG
        ]
        out["lines"][threshold] = expected_map(
            built.site,
            built.scene,
            pencils,
            PENCIL,
            Hypothesis.as_built(built.hypotheses.names[0]),
            rng=np.random.default_rng(built.run.seed),
            undefined="refuse",
            check_directions=16,
        )
    return out


def films(built) -> list[tuple]:
    """The films of a run: (name, x_m, y_m, depth_m, exposure_days)."""
    return [
        (p.name, p.position_m[0], p.position_m[1], -p.position_m[2], p.exposure_days) for p in built.detectors
    ]


def flux_along(expected, name: str, threshold_gev: float, days: float, tilt_deg: float) -> float:
    """Flux along the normal of a pencil station, m-2 s-1 sr-1: its counts over area, angle and time."""
    detector = film(threshold_gev)
    lines = detector.lines_of_sight(Pose((0.0, 0.0, 0.0), 0.0, tilt_deg), PENCIL)
    exposure = float(
        np.sum(detector.projected_area_cm2(lines.tx, lines.ty) * M2_PER_CM2 * lines.solid_angle_sr)
        * detector.efficiency
        * days
        * DAY_S
    )
    return float(expected["counts"].sel(detector=name).values.sum()) / exposure


def along(result) -> dict:
    """Flux along the vertical and along 45 degrees under every depth, with the deviation from Mulder."""
    out = {}
    for threshold, expected in result["lines"].items():
        checks = json.loads(expected.attrs["fast_vs_direct"])
        for name, _, _, depth, days in result["films"]:
            for zenith in ZENITH_DEG:
                station = f"{name} at {zenith:g}"
                out[(threshold, depth, zenith)] = (
                    flux_along(expected, station, threshold, days, zenith),
                    checks[station]["mean"],
                )
    return out


def checks(result) -> list[tuple[bool, str]]:
    """The known answers of the slab, each with whether it holds and what was found."""
    out, worst, defined, total = [], 0.0, 0, 0
    density = result["density_g_cm3"]
    for threshold, expected in result["maps"].items():
        grid = grid_of(expected)
        for name, _, _, depth, _ in result["films"]:
            lines = film(threshold).lines_of_sight(
                Pose((0.0, 0.0, -depth)), grid, int(expected.attrs["supersample"])
            )
            n = grid.shape[0] * grid.shape[1]
            omega = np.bincount(lines.bin, lines.solid_angle_sr, n)
            analytic = np.bincount(
                lines.bin, lines.solid_angle_sr * density * depth * 100.0 / lines.direction[:, 2], n
            )
            status = expected["status"].sel(detector=name).values[0].ravel()
            got = expected["opacity_gcm2"].sel(detector=name).values[0].ravel()
            inside = status != NOT_ACCEPTED
            worst = max(worst, float(np.max(np.abs(got[inside] / (analytic[inside] / omega[inside]) - 1.0))))
            defined += int(np.count_nonzero(status == DEFINED))
            total += int(np.count_nonzero(inside))
    out.append((worst < 1e-9, f"opacity is density x depth / cos(zenith) in every bin: within {worst:.1e}"))
    out.append(
        (defined == total, f"under 0.5 m of soil and more every bin has a number: {defined} of {total}")
    )
    deviations = [
        check["max"]
        for expected in result["maps"].values()
        for check in json.loads(expected.attrs["fast_vs_direct"]).values()
        if check["compared"]
    ]
    largest = max(deviations) if deviations else math.nan
    out.append(
        (
            bool(deviations) and largest < 5e-3,
            f"fast path against Mulder in the maps: largest {largest * 100:.3f} %",
        )
    )
    lines = [abs(deviation) for _, deviation in along(result).values()]
    out.append(
        (
            max(lines) < 5e-3,
            f"along the vertical and 45 degrees against Mulder: largest {max(lines) * 100:.3f} %",
        )
    )
    return out


def report(result) -> list[str]:
    out = [
        f"Uniform slab of {result['density_g_cm3']:.3f} g/cm3 at {result['site'].altitude_m:g} m;"
        " sea-level reference flux (GCCLY15) carried up by Mulder; flux in muons m-2 s-1 sr-1."
    ]
    lines = along(result)
    for threshold, expected in result["maps"].items():
        out.append(f"Above {threshold:g} GeV:")
        for name, _, _, depth, _ in result["films"]:
            counts = float(np.nansum(expected["counts"].sel(detector=name).values))
            vertical, v_dev = lines[(threshold, depth, 0.0)]
            slant, s_dev = lines[(threshold, depth, 45.0)]
            out.append(
                f"  under {name:5}: {counts:.4g} tracks; vertical {vertical:.4g}"
                f" ({v_dev * 100:+.3f} % from Mulder), 45 degrees {slant:.4g} ({s_dev * 100:+.3f} %)"
            )
    return out


def figures(result, folder, names=None) -> list[pathlib.Path]:
    """Write the figures `muoscene plan` writes for this example into `folder`: a sheet of each film
    above each threshold — counts, opacity and transmission — and, unless `names` limits the
    films, the flux of every table against the zenith angle. Returns the paths."""
    return pipeline.figures("slab", result["tables"], result["maps"], folder, names)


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
        print(f"slab: {error}", file=sys.stderr)
        return 1
    print("\n".join(report(result)))
    found = checks(result)
    for holds, text in found:
        print(f"  [{'ok' if holds else 'FAILED'}] {text}")
    passed = sum(holds for holds, _ in found)
    print(f"checks passed: {passed} of {len(found)} ({time.perf_counter() - start:.1f} s)")
    return 0 if passed == len(found) else 1


if __name__ == "__main__":
    raise SystemExit(main())
