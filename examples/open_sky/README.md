# open_sky

Two films under the open sky at 1150 m, on a flat ground: one horizontal, one tilted by 60° to the south. Nothing stands between them and the sky, so the answer is known: the expected map is the flux table itself. This is also the first check of an installation.

## Run

With muoscene installed (until the installation page of roadmap 0.1-14: `pip install -e .` in the repository), from this folder:

```bash
muoscene check run.yaml
muoscene plan run.yaml
python run.py
```

The scene is in `site.yaml`, the detectors in `detectors.yaml` and what is computed in `run.yaml`, which includes the other two. `muoscene check` reads them and says what it has read — where every detector is, where it looks — in a second, without computing a flux. `muoscene plan` computes the maps and writes them, their figures and a report into a run folder under `runs/` in the current folder (`docs/notes/configuration.md`); the last line it prints names `report.html`, one file that opens in a browser with a double click and says where every detector is, where it looks and what it is expected to see, with the drawings of the scene and the maps inside it (`docs/notes/report.md`); `report.md` beside it says the same in Markdown. `muoscene check run.yaml --draw` draws the scene in plan and in section into `scene/` in the current folder, before any flux. `python run.py` computes the same maps and prints what this example is for; it writes no file. The first run builds a flux table and compiles the physics tables of Mulder, up to a minute; later runs take about a second. `python run.py` ends with `checks passed: 5 of 5` and the exit code 0; a check that fails is marked `FAILED` and the exit code is 1. Where the command `muoscene` is not found, as often on Windows, `python -m muoscene` does the same.

## What it checks

1. In every bin with a number the counts are the flux of the table times the projected area, the solid angle, the efficiency and the exposure, to round-off (met 7·10⁻¹⁶).
2. Every bin the films accept sees the open sky.
3. The fast path agrees with Mulder, computed along 256 random lines of sight per film (met within 0.025 %).
4. Above 0.2 GeV no bin has a number: the sea-level reference flux, carried up to 1150 m, has no muons below its cut-off, 0.284 GeV at the vertical. A reference at the site altitude is roadmap 0.1-05b.
5. The tilted film, above 1 GeV: nothing is counted below the horizon (476 bins are not accepted); 270 bins look below 14.5° of elevation, where the flux table ends, and 34 below the elevation where 1 GeV meets the cut-off; those 304 bins have no number. 820 bins have one.

It also prints the cut-off and the vertical flux above 1 GeV of the table: 69.22 muons m⁻² s⁻¹ sr⁻¹ at 1150.5 m. The numbers are checked by `tests/unit/test_example_open_sky.py`.

## Change it

`detectors.yaml`: one line per film — its name, its position in ENU (x east, y north, z up from the origin of the site, m), the azimuth and the tilt of its normal, its exposure in days (or `exposure_start` and `exposure_end`, dates). The ground is in `site.yaml`, its surface at z = 0; the scene ends 1 m above it, and a film stays below that. Every field and its unit: `docs/configuration.md`. A wrong line is refused with a message that names the file, the line, the film and the field, and the exit code 2.

## Figures

`muoscene plan` writes nine figures into the folder `figures` of the run folder: the scene in plan and in section, `open_sky_scene_plan.png` and `open_sky_scene_section.png`; a drawing of each film with its cone, `open_sky_flat_view.png` and `open_sky_tilted_view.png` — the section of the tilted film leaves its cone to the plan, because seen along y it would cover every angle —; `open_sky_flat_1GeV.png`, `open_sky_tilted_1GeV.png` and the same above 0.2 GeV — a sheet of each film: the expected tracks per bin, the opacity and the transmission, which are zero and one under the open sky — and `open_sky_flux.png`, the flux of the table above 1 and 0.2 GeV against the zenith angle. A map is drawn on the slopes of the film seen from the sky: for the flat film north is up and east to the right. Dotted lines mark the zenith angle every 15°, the thick line the horizon; the grey and hatched bins have no number, and the legend says why and how many: for the tilted film above 1 GeV, 476 not accepted, 34 below the cut-off of the reference and 270 below the table. Above 0.2 GeV every bin is hatched. The flux curve of 1 GeV ends at 74.53° of zenith angle, where the cut-off reaches 1 GeV. What the figures show and why — `docs/notes/figures.md`.
