# Configuration and commands

Roadmap task 0.1-11, 28 November 2026. Modules `muoscene.config` (layer 0: `defaults`, `schema`, `loader`), `muoscene.pipeline`, `muoscene.provenance`, `muoscene.io.maps`, `muoscene.report.markdown` and `muoscene.cli` (layer 5); the `from_config` of the objects in their own modules; conventions, revision 7. The reference of every field is `docs/configuration.md`, written from the schema by `scripts/make_config_reference.py`. Every number below comes from the named test of `tests/unit/test_config_*.py`, `test_pipeline.py`, `test_provenance.py`, `test_io_maps.py`, `test_cli.py` or `test_example_*.py`, or from the command next to it.

## What is there

A person who does not write code copies the folder of an example, changes a line of a YAML file and runs one command:

```bash
muoscene check run.yaml     # the files, every object, the scene, where every detector stands, its lines of sight
muoscene check run.yaml --draw   # the same, and the scene in plan and in section into scene/ (roadmap 0.1-12)
muoscene plan run.yaml      # the maps, their figures and a report, in a run folder; open its report.html
```

`python -m muoscene` does the same where the command is not on the path. A Python user calls the same functions:

```python
from muoscene import pipeline

checked = pipeline.check("examples/canyon_demo/run.yaml")
print("\n".join(pipeline.describe(checked)))
computed = pipeline.compute("examples/canyon_demo/run.yaml")  # computed.maps[1.0] is an ExpectedMap
planned = pipeline.plan("examples/canyon_demo/run.yaml", output="runs", echo=print)  # planned.folder
```

| Object | Module | What it is |
|---|---|---|
| `Run` and one model per object of version 0.1 | `config.schema` | the options of a run, their types, units, defaults and descriptions; pydantic, `extra="forbid"`, strict types |
| defaults | `config.defaults` | the five defaults of the options of a run that the code has: the grid (`DEFAULT_TAN_MAX`, `DEFAULT_BIN_WIDTH`), `DEFAULT_SUPERSAMPLE`, `CHECK_DIRECTIONS`, `CHECK_LIMIT`; `detectors.grid`, `model.expected` and `transport.direct` import them from here |
| `load`, `Loaded`, `ConfigError` | `config.loader` | a file and its includes to the checked `Run`, the resolved configuration, its hash, the files read, and for every value its file and line |
| `at` | `config` | marks an error raised while an object is built with the place of the configuration it comes from |
| `from_config` | `Site`, `materials.library`, `Layer`, `Ground`, `Structure`, `Cut`, `Anomaly`, `Bank`, `Pier`, `Canyon`, `DirectionGrid`, `EmulsionStack`, `Hypothesis` | each object from its part of the configuration; the constructors and their checks are unchanged |
| `build`, `trace`, `check`, `compute`, `plan`, `describe`, `figures` | `pipeline` | the objects of a run; its lines of sight as Mulder will get them; the check; the flux tables and the maps; all that and a run folder; what was read, as text; the figures |
| `make_folder`, `write_inputs`, `record` | `provenance` | the run folder: its name, the files of the configuration and the resolved one, `run.json` |
| `write_map`, `read_map` | `io.maps` | an `ExpectedMap` to NetCDF-4 and back |
| `report` | `report.markdown` | `report.md` of a run folder |
| `main` | `cli` | the commands `check` and `plan`, their exit codes |

## Files of a run

Three files, as the goal of version 0.1 says: `run.yaml` includes `site.yaml` and `detectors.yaml` (`examples/open_sky`):

```yaml
# run.yaml
name: open_sky
include: [site.yaml, detectors.yaml]
thresholds_gev: [1.0, 0.2]  # kinetic energy a muon needs at the detector to leave a track; one map for each
undefined: mask             # bins the reference flux has no number for: mask them, or refuse the run
seed: 10                    # of the lines of sight on which the run checks itself against Mulder
hypotheses:
  - name: open sky          # the scene as built
```

```yaml
# site.yaml
site:
  latitude_deg: 43.35
  longitude_deg: 79.08
  altitude_m: 1150.0        # of the origin of the scene, above sea level
scene:
  kind: bodies
  bodies:
    - kind: ground          # flat, its surface at z = 0
      name: ground
      profile_xz_m: [[-100.0, 0.0], [100.0, 0.0]]
      z_bottom_m: -20.0
      y_min_m: -100.0
      y_max_m: 100.0
      material: {kind: loam, dry_density_g_cm3: 1.60, water_content_percent: 15.0}
```

```yaml
# detectors.yaml
detector_types:
  film: {kind: emulsion, area_cm2: 120.0, n_films: 6, tan_max: 1.0, efficiency: 0.9}
detectors:
  - {name: flat, type: film, x_m: 0.0, y_m: 0.0, z_m: 0.5, azimuth_deg: 0.0, tilt_deg: 0.0, exposure_days: 60}
  - {name: tilted, type: film, x_m: 5.0, y_m: 0.0, z_m: 0.5, azimuth_deg: 180.0, tilt_deg: 60.0, exposure_days: 60}
```

A detector of `examples/canyon_demo` stands on a wall: its line gives the bank, the distance along the canyon, the depth below the brow and the mount instead of x, y, z:

```yaml
  - {name: L12n, type: film, bank: left, along_m: -1.0, depth_m: 12.0, mount: niche, azimuth_deg: 300.0, tilt_deg: 20.0, exposure_days: 60}
```

## Decisions of 28 November 2026

| Question | Decided | Alternatives and their price |
|---|---|---|
| Files | `run.yaml`, `site.yaml`, `detectors.yaml`, the names of the goal of version 0.1; `include` merges the top keys of the files, a key may be in one file only; one file without `include` works as well | one file: comparing two schemes of detectors would mean copying the scene |
| The list of detectors | `detectors`, one flat line of numbers and words per detector, and `detector_types` for what is the same in many of them; the class of the objects stays `Station` and the attribute of a map `stations` | nested poses and exposures: a line could not be a row of a table, which version 0.2 needs (a CSV of name, type, coordinates, azimuth, tilt, dates) |
| Where a detector is | `x_m`, `y_m`, `z_m` in ENU, or in a canyon `bank`, `along_m`, `depth_m`, `mount`; one of the two | the axes of the scene for the points of detectors as for the bodies: against the conventions, which put detectors in ENU |
| Thresholds | `thresholds_gev`, a list in `run.yaml`, common to every detector; one map, and one file of maps, per threshold; no default (conventions, revision 7) | a threshold in the type of a detector: two thresholds would double the lines of the detectors |
| The kind of an object | the field `kind` of its mapping: a detector type, a scene (`bodies` or `canyon`), a body, a shape, a grid; no registry in version 0.1 | a registry: nothing outside the package adds a type yet |
| Defaults | written once, in `config.defaults`; the code imports them from there; what has no default — the thresholds, `undefined`, `seed` — has none in the schema either | numbers repeated in the schema and kept equal by a test |
| Types | strict: an integer is taken where a number is expected; text, `true` and infinity are not; values are read as YAML 1.2 reads them (next section) | the lax types of pydantic: "1.5" would be a number, a typo in a number would pass |
| Checks | the schema checks form and types, the constructor of an object what makes physical sense, and its `ValueError` reaches the user with the place it comes from (`config.at`); the positive exposure and thresholds are also checked in the schema, because nothing is built without them | the same checks twice, with two texts that drift apart |
| Messages | English, like the messages of the constructors, ASCII except for what the user wrote; the file, the line, the place — `detectors[1] (tilted)` —, the field, the value; then what is wrong. At most ten at once | Russian: the code and the figures are English (decided on 28 November 2026 for the figures) |
| Exit codes | 0 done; 1 the run is refused (the check against Mulder); 2 a mistake in the configuration or the arguments; 3 an error of the program; the traceback only with `--debug` | — |
| Commands | `check` and `plan` in the help; `import-survey`, `scene`, `synth`, `compare`, `invert` say which version brings them and exit with 2; `python -m muoscene` | seven commands in the help and two that work |
| Lines of sight before any flux | `pipeline.trace` gives every detector its lines through the grid as `Scene.traced_lines` gives them to Mulder: a point outside the scene or on a boundary, a line cut by the limits of the model or grazing a face at an edge is refused at the line of the detector, and the lines moved off an edge are counted — the attribute `moved_off_edges` of every map | the refusal of the scan inside `expected_map`, which names no detector: the example rescanned detector by detector to find it |
| The margin of a scene | not in the configuration; a detector outside the bodies and 1 m around them is told so | an option no example needs, with a default that would be written twice |
| A scene without a ground | allowed (structures in the air, roadmap 0.1-16); it needs `flux.reference_material`, the material the flux tables are entered with; with a ground it is the material of the first ground, in a canyon its soil | — |
| `run.py` of the examples | stays, shorter: the parameters are in the YAML of the folder, `run()` calls the pipeline on it, the checks of the known answers and the comparison of a niche with pins stay in the script, which prints them and writes no file | gone: the checks of the known answers would have no place |
| The run folder | `runs/<date>-<time>_<name>_<hash>` under the current folder, another place with `--output`; the time local, the hash the first 8 characters of that of the configuration; a run never writes over another, two in one second get `-2` | the folder of the configuration: a run of an example from the repository would leave files in it; a name without the time: a second run would write over the first |
| What it holds | the files of the configuration byte for byte, the resolved configuration in one file, the maps, the figures, `report.md`, `run.json` with the versions, the install, the git commit, the command, the times, the hashes of the files read and written, and `log.txt` | — |
| The git commit | that of the clone muoscene is imported from, read with `git --no-optional-locks`, marked `dirty` when it has changes; null for a wheel, and `install` says what is installed | the commit of the folder of the configuration: it is the program, not the scene, whose version is meant |
| The file of a map | NetCDF-4 through h5netcdf and h5py; `h5py>=3.12` is a dependency (decided on 28 November 2026): h5netcdf has made it optional since 1.8, and without it `to_netcdf` failed; h5py 3.16.0 (6 March 2026) has wheels for CPython 3.12 to 3.14 on Linux x86_64 and aarch64, macOS arm64 and x86_64, Windows amd64 and arm64 | NetCDF-3 through scipy: no compression, no 64-bit integers, strings as arrays of characters, and h5netcdf among the dependencies for nothing |
| The report | Markdown: the run, where it stands, the detectors as read, for every threshold the bins with a number and why the others have none, the tracks and the check against Mulder, what every other hypothesis changes, the figures and the files, how to make it again | the drawings of the scene and an HTML report (0.1-12) take the same content and add to it; significance is 0.1-09 |
| `# PRIVATE-SITE` | a run of such a configuration says so when it starts; its `resolved.yaml` and `report.md` start with the line, so that `scripts/check_private.py` refuses them as it refuses the configuration; `run.json` says `"private": true`. The run is not refused | refuse it: the private workspace of 0.1-16 needs the command |

## What YAML would read in silence

| Written | YAML 1.1 (PyYAML) reads | Here |
|---|---|---|
| `undefined: yes`, `no`, `on`, `off` | true, false | refused: write true or false, or quotes |
| `seed: 010` | 8 | refused: no leading zero |
| `reference_opacity_g_cm2: 3e4` | the text "3e4" | the number 30000 |
| `name: 1:30` | 90 | the text "1:30" |
| `altitude_m: 1150,5` | the text | refused where a number is expected: write 1150.5 |
| `name: 2026-10-01` | a date | refused where text is expected: quotes; taken in `exposure_start` and `exposure_end` |
| a key twice, a tab in the indentation | the last value; an error without the line | refused with the line |
| `!!python/name:...` | refused by the safe loader | refused: plain YAML only |

A file is UTF-8 with or without a byte order mark, with LF or CRLF; another encoding is refused with the advice to save it as UTF-8 (`test_config_loader.py`).

## Messages

As the user sees them, from `muoscene check` on the small run of `tests/unit/conftest.py` with one line changed (`test_config_errors.py`, 21 cases):

```
error in detectors.yaml, line 4, detectors[0] (sky), field "tilt_degs":
  no such field. Did you mean "tilt_deg"?

error in detectors.yaml, line 4, detectors[0] (sky), field "exposure_days": -30
  must be greater than 0

error in detectors.yaml, line 4, detectors[0] (sky), field "tilt_deg": 120.0
  tilt_deg must lie between 0 (horizontal) and 90 (vertical)

error in site.yaml, line 14, scene.bodies[0] (ground), field "material.kind": "clay"
  no material 'clay'. Soils: loam, loess, sand. Materials: air, calcite, concrete, loess_skeleton, quartz, silicate_skeleton, standard_rock, water

error in run.yaml, field "thresholds_gev":
  is missing: kinetic energy a muon needs at the detector to leave a track, GeV; one map for each. There is no default

error in detectors.yaml, line 4, detectors[0] (sky):
  the point (0.0, 0.0, 0.0) m lies on a boundary of 'ground' (within 1e-06 m): the medium there is ambiguous, move it off

error in run.yaml, line 3, field "include": "detektors.yaml"
  no such file: .../detektors.yaml. In that folder: detectors.yaml, run.yaml, site.yaml
```

A threshold below the cut-off of the reference flux with `undefined: refuse` (`test_pipeline.py`):

```
error in run.yaml, line 5, field "undefined": "refuse"
  sky, hypothesis 'as built': the flux table has no flux for the energy response ... on ... accepted lines of sight: ...
  In the configuration: raise thresholds_gev, narrow tan_max, or write `undefined: mask` to compute the rest and mark these bins
```

## A run folder

`muoscene plan examples/canyon_demo/run.yaml` from an empty folder on the Linux VM: 27 s with the flux tables built and 19 s with them cached, 300 MB of memory; `muoscene check` 0.3 s (command below). The folder, 5.7 MB:

```
runs/20261128-082239_canyon_demo_ea861d65/
  report.html                     the report: one file, its figures inside, opens in a browser (roadmap 0.1-12)
  report.md                       the same in Markdown
  run.json                        versions, install, git commit, command, times, hashes of the files read and written
  log.txt                         what the command printed
  config/run.yaml, site.yaml, detectors.yaml   the files as given
  config/resolved.yaml            the resolved configuration in one file
  maps/expected_1GeV.nc, maps/expected_0.2GeV.nc   an ExpectedMap per threshold, 1.0 MB each
  figures/canyon_demo_<detector>_<threshold>GeV.png   a sheet per detector and threshold, twelve
  figures/canyon_demo_flux_<altitude>m.png            the flux of each of the four tables
  figures/canyon_demo_scene_plan.png, figures/canyon_demo_scene_section.png
                                                      the scene in plan and in section (roadmap 0.1-12)
  figures/canyon_demo_<detector>_view.png             every detector with its cone, six (0.1-12, review)
```

```bash
mkdir /tmp/try && cd /tmp/try && cp <repository>/examples/canyon_demo/*.yaml .
time muoscene check run.yaml
time muoscene plan run.yaml
```

Every map in it carries, besides the attributes of `expected_map`, `run_name`, `configuration_sha256` and `moved_off_edges`, and its `conventions` name revision 7.

## Making a run again

`muoscene plan config/resolved.yaml` of a run folder makes the same maps: the variables bit for bit, the attributes but the time of creation, the same hash of the configuration (`test_the_resolved_configuration_makes_the_same_maps`). The deviations of the check against Mulder may differ by less than 1e-12 when both runs are made in one process, where the flux of Mulder through a local geometry depends by 6e-14 on the calculations before it; from the command line, in two processes, they are the same: on the Mac on 28 November 2026 the run of `examples/canyon_demo` again from its folder gave both maps identical, the check included.

## Tests and their time

On the Linux VM, with the tables of Mulder compiled: the configuration — `test_config_schema.py`, `test_config_loader.py`, `test_config_errors.py`, 69 tests — 2.9 s; `test_pipeline.py`, `test_provenance.py`, `test_io_maps.py` and `test_cli.py`, 29 tests, 20 s, of which 5 s are the flux tables of the small run, shared by the session, and 4 s two commands in a new interpreter. 98 tests in these files, 88 of them new — the 10 tests of `test_cli.py` before checked the stub — in 23 s. The tests of the examples run the pipeline on the YAML of their folder instead of the parameters of their script and pass without a change of a number: 15, 6 and 7 tests in 15, 12 and 19 s against 17, 13 and 19 s before.

## Not here

The tracks of a detector in the configuration (a file of tracks, its `theta`, its `ScanFrame`, the area and the dates of the scan), the rings, the step and the rolls of a comparison, and the command `compare`: version 0.4, as keys added to a line of `detectors`, nothing renamed (decided on 2 December 2026; the first comparison, roadmap 0.1-16, is made by functions, `docs/notes/compare.md`); the margin of a scene, if a scene without a ground needs it. Significance (0.1-09); the wheel and the examples in it (0.1-14); a table of detectors as CSV and the coordinates of a survey (0.2).
