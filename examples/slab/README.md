# slab

Three horizontal films under 0.5, 2 and 20 m of flat ground at 1150 m: loam with 15 % of water, dry density 1.60 g/cm³, 1.84 g/cm³ with the water. The answer is known twice over: the opacity along every line of sight is the density times the depth over the cosine of the zenith angle, and the flux under the slab is the one Mulder gives.

## Run

With muoscene installed (until the installation page of roadmap 0.1-14: `pip install -e .` in the repository), from this folder:

```bash
muoscene check run.yaml
muoscene plan run.yaml
python run.py
```

The scene is in `site.yaml`, the detectors in `detectors.yaml` and what is computed in `run.yaml`, which includes the other two. `muoscene check` reads them and says what it has read — where every detector is, where it looks — in a second, without computing a flux. `muoscene plan` computes the maps and writes them, their figures and a report into a run folder under `runs/` in the current folder (`docs/notes/configuration.md`); the last line it prints names `report.html`, one file that opens in a browser with a double click and says where every detector is, where it looks and what it is expected to see, with the drawings of the scene and the maps inside it (`docs/notes/report.md`); `report.md` beside it says the same in Markdown. `muoscene check run.yaml --draw` draws the scene in plan and in section into `scene/` in the current folder, before any flux. `python run.py` computes the same maps and prints what this example is for; it writes no file. The first run builds three flux tables and compiles the physics tables of Mulder, up to a minute; later runs take a few seconds. `python run.py` ends with `checks passed: 4 of 4` and the exit code 0; a check that fails is marked `FAILED` and the exit code is 1. Where the command `muoscene` is not found, as often on Windows, `python -m muoscene` does the same.

## What it checks

1. The opacity of every bin is density × depth / cos θ, averaged over the bin (met 2.6·10⁻¹¹: lines of sight of the film under 20 m that leave the ground through the diagonal of the top of its mesh are moved off it by 3 nm, `docs/notes/geometry.md`).
2. Under 0.5 m of soil and more every bin has a number above 0.2 GeV as well: the soil removes the cut-off of the reference flux.
3. The fast path agrees with Mulder along 256 random lines of sight per film (met within 0.026 %).
4. The flux along the vertical and along 45°, from one narrow bin around each, agrees with Mulder along the same lines (met within 0.024 %). These are the directions of the numbers frozen for Mulder in the tests of the program: with the loam of those numbers the example reproduces them within 0.019 % (`tests/unit/test_example_slab.py`).

Above 1 GeV the vertical flux is 64.43, 52.72 and 10.85 muons m⁻² s⁻¹ sr⁻¹ under 0.5, 2 and 20 m; above 0.2 GeV 96.59, 74.07 and 12.74.

## Change it

`site.yaml`: the soil and the size of the ground; `detectors.yaml`: one line per film — its name, its position in ENU (m; `z_m` is minus its depth), the azimuth and tilt of its normal, its exposure. A film stays inside the ground; at 45° from it a line runs as far sideways as the film is deep, so the ground must reach further than that. Every field and its unit: `docs/configuration.md`.

## Figures

`muoscene plan` writes the scene in plan and in section, `slab_scene_plan.png` and `slab_scene_section.png`, a drawing of each film with its cone, `slab_<depth>_view.png`, six sheets into the folder `figures` of the run folder, `slab_<depth>_<threshold>GeV.png`, and the flux of each of the three tables against the zenith angle, `slab_flux_<altitude>m.png`. A sheet holds, for each film above 1 and 0.2 GeV the expected tracks per bin, the opacity and the transmission, on the slopes of the film seen from the sky (north up, east to the right). The opacity grows away from the centre as 1 / cos θ; the transmission is the share of the open-sky tracks that cross the slab. Above 0.2 GeV the transmission has no number: the open sky has none there. What the figures show and why — `docs/notes/figures.md`.
