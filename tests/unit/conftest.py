"""A small run written by the tests that need a configuration (roadmap 0.1-11).

One flat ground of loam at 1150 m, a film 0.5 m above it, "sky", and one 2 m under it, "low", a grid of 4 × 4
bins of 0.25 in the slopes with 2 × 2 sub-samples: 52 lines of sight a film, a check against
Mulder on 8 of them. Everything is invented. `small_run` writes the three files into a folder of
the temporary folder of the test and returns the path of `run.yaml`; a test changes a file by
giving its text.
"""

import pathlib

import pytest

RUN = """\
# a small run of the tests
name: small
include: [site.yaml, detectors.yaml]
thresholds_gev: [1.0]
undefined: mask
seed: 3
hypotheses:
  - name: as built
grid: {kind: square, tan_max: 0.5, bin_width: 0.25}
supersample: 2
check_directions: 8
"""
SITE = """\
site:
  latitude_deg: 43.35
  longitude_deg: 79.08
  altitude_m: 1150.0
scene:
  kind: bodies
  bodies:
    - kind: ground
      name: ground
      profile_xz_m: [[-50.0, 0.0], [50.0, 0.0]]
      z_bottom_m: -20.0
      y_min_m: -50.0
      y_max_m: 50.0
      material: {kind: loam, dry_density_g_cm3: 1.60, water_content_percent: 15.0}
"""
DETECTORS = """\
detector_types:
  film: {kind: emulsion, area_cm2: 120.0, n_films: 6, tan_max: 0.5, efficiency: 0.9}
detectors:
  - {name: sky, type: film, x_m: 0.0, y_m: 0.0, z_m: 0.5, azimuth_deg: 0.0, tilt_deg: 0.0, exposure_days: 30}
  - {name: low, type: film, x_m: 5.0, y_m: 0.0, z_m: -2.0, azimuth_deg: 0.0, tilt_deg: 0.0, exposure_days: 30}
"""


@pytest.fixture(scope="session")
def flux_cache(tmp_path_factory) -> str:
    """A folder of flux tables shared by the tests of a session that compute the small run."""
    return str(tmp_path_factory.mktemp("flux_cache"))


@pytest.fixture
def small_run(tmp_path):
    """A function that writes the small run and returns the path of its `run.yaml`.

    folder     name of the folder under the temporary folder of the test
    run, site, detectors   the texts of the three files
    encoding   of the files: "utf-8", or "utf-8-sig" for a byte order mark
    newline    "\\n", or "\\r\\n" as Windows writes them
    """

    def write(folder="run", run=RUN, site=SITE, detectors=DETECTORS, encoding="utf-8", newline="\n"):
        path = pathlib.Path(tmp_path) / folder
        path.mkdir(parents=True, exist_ok=True)
        for name, text in (("run.yaml", run), ("site.yaml", site), ("detectors.yaml", detectors)):
            (path / name).write_bytes(text.replace("\n", newline).encode(encoding))
        return path / "run.yaml"

    return write
