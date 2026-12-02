# window_sill

A horizontal film on a window sill, inside the thickness of an outer wall; two floors over the room behind it; a higher building across the street. The scene has no ground: the house and the neighbour stand in the air. Every size is invented. The example shows the first comparison of tracks with the model: not the number of tracks, which needs the dates and the efficiency of a scan, but where the shadows stand around the normal of the film.

## Run

With muoscene installed (until the installation page of roadmap 0.1-14: `pip install -e .` in the repository), from this folder:

```bash
muoscene check run.yaml
muoscene plan run.yaml
python run.py
```

The scene is in `site.yaml`, the film in `detectors.yaml` and what is computed in `run.yaml`, which includes the other two. `muoscene plan` computes the expected map of the film above 0.2 GeV and writes it, its figures and a report into a run folder under `runs/` in the current folder. `python run.py` computes the same map and compares tracks with it; it writes one figure, `runs/window_sill_compare.png`, takes 5 s after the first run and ends with "checks passed: 6 of 6".

## What `run.py` does

No scanned film comes with the program, so the script makes the tracks: a Poisson number for every bin of the expected map, each track somewhere in its bin, 5.9·10⁵ in all. It then turns them by −7° about the normal: the film of the example lay rolled by 7° against the pose written in `detectors.yaml`, as a film laid by hand does. From there on it does what is done with a scanned film:

1. It turns the tracks back by each roll from −15° to 15° through 1° and bins them on the grid of the map with the cuts of the model.
2. It sums tracks and model over sectors of 10° of the angle in the plane of the film — from x towards y, here from east towards north — inside rings of the angle from the normal: 20–30°, 30–40°, 40–50°, 50–56°. Two more rings, 10–20° and 56–57.5°, are summed and drawn and not compared.
3. It scales the model of each ring to the tracks of the ring and takes χ² over the sectors.
4. It names the roll with the least χ² — 7° — and draws the rings there.

It checks that every bin of the cone has a number, that the fast path agrees with Mulder, that the roll comes back, that at that roll every ring agrees with the model within Poisson errors, that with no roll the same tracks disagree (χ² 5342 against 160), and that tracks of a film that was not rolled have their least χ² at zero.

## What the figure shows

A panel for each ring: the tracks as points with their errors and the model as a stepped line, both per solid angle with the mean of the ring as one; under it their ratio on a scale from 0.8 to 1.2. In every ring two dips stand at 90° and 270°, where the lines of sight run along the wall and inside it; the half from 90° to 270°, towards the street, is higher than the half towards the room, which lies under two floors; from 40° of the normal a third dip appears at 130–170°, the neighbour, whose roof is 36° from the normal. Nothing is marked on the figure: this paragraph is the only place that says where to look.

What such a comparison tests and what it leaves out — the absolute count, the dependence on the zenith angle, the soft component, scattering — is in `docs/notes/compare.md`.

## Change it

`site.yaml`: the wall, the window, the floors, the neighbour — boxes by two corners. A window is not cut out of a wall: the wall is built around it from four boxes. `detectors.yaml`: the line of the film. The altitude matters: with the reference flux at sea level, 0.2 GeV has a number in the whole cone only up to about 360 m above it; at 400 m the outer 240 bins of the cone are masked, and the script refuses to draw tracks from a map with masked bins. At the top of `run.py`: the rings, the step, the rolls tried, the roll the film was given and the seed; a later version reads the first three from the configuration. For sectors of 5° take `bin_width: 0.025` in `run.yaml`: a sector should hold more than a few bins. Every field and its unit: `docs/configuration.md`.

## Figures

`muoscene plan` writes the scene in plan and in section, `window_sill_scene_plan.png` and `window_sill_scene_section.png`, the film with its cone, `window_sill_sill_view.png`, a sheet of maps, `window_sill_sill_0.2GeV.png`, and the flux of the table, `window_sill_flux.png`, into the folder `figures` of the run folder. `python run.py` writes `runs/window_sill_compare.png`.
