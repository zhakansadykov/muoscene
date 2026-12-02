# Figures

Roadmap task 0.1-12a, 28 November 2026, matplotlib 3.11. Modules `muoscene.viz.maps`, `muoscene.viz.curves` and `muoscene.viz.style` (layer 5); conventions, revision 5, sections "Detector pose", "Direction grid" and "Expected map". Every number below comes from the named test of `tests/unit/test_viz_maps.py`, `test_viz_curves.py` or `test_example_*.py`, or from the command next to it.

## What is there

| Figure | Function | What it shows |
|---|---|---|
| one quantity of a map | `maps.map_figure(expected, detector, quantity, hypothesis)` | `counts`, `opacity` or `transmission` of one detector under one hypothesis |
| ratio of two hypotheses | `maps.ratio_figure(expected, detector, hypothesis, reference)` | the counts under one hypothesis over those under another, bin by bin |
| sheet of a detector | `maps.sheet_figure(expected, detector, panels)` | counts, opacity, transmission and the ratios on one page: what a run gives for one detector |
| any array on the grid | `maps.array_figure(values, grid, mask=, status=, pose=, tan_max=)` | binned tracks (0.1-15), a ratio of data to model (0.1-16), anything per bin |
| an array on an Axes of one's own | `maps.draw_map(ax, values, grid, ...)` | the same, for a figure composed by hand |
| flux of a table | `curves.flux_figure(table, responses, opacity_g_cm2=, others=)` | integral flux above each threshold against the zenith angle, and where the table has no number |
| the numbers of that curve | `curves.flux_curve(table, response, zenith_deg, opacity_g_cm2)` | a `FluxCurve`: the flux, masked where the table has no number, the reason, the angle where it ends |
| tracks against the model around the normal | `compare.azimuth_figure(profile)` | a panel for each ring of the angle from the normal: tracks with Poisson errors, the model as a stepped line, their ratio under it (roadmap 0.1-16, `docs/notes/compare.md`) |
| writing a file | `style.save(figure, path)` | PNG at 200 dpi, PDF, SVG, by the suffix |
| the scene from above | `scene.plan_figure(site, scene, markers)` | the bodies, the walls of a ground, the detectors, their normals and where their cones cross one horizontal plane, north (roadmap 0.1-12) |
| the scene in section | `scene.section_figure(site, scene, markers)` | the ground with its layers across y, the other bodies and the detectors seen along y, their cones and the part of them below the horizon |
| the same on an Axes of one's own | `scene.draw_plan(ax, ...)`, `scene.draw_section(ax, ...)` | for a figure composed by hand; `scene.Marker(name, pose, tan_max)` is a detector to draw |

Every function returns a `matplotlib.figure.Figure` attached to no window: nothing is shown on a screen, and the figures are made the same way on Windows, macOS and Linux and in CI. Importing `muoscene.viz` does not import matplotlib (`test_importing_the_figures_does_not_import_matplotlib`).

## Decisions of 28 November 2026

| Question | Decided | Alternatives and their price |
|---|---|---|
| Axes of a map | the slopes tx, ty of the detector, bins as they are, one unit of slope the same length on both axes | zenith and azimuth: bins of the grid become curved cells, and binned tracks of a scan, whose axes are those of the film, would need a transform before every comparison |
| From which side the plane of the slopes is seen | from the sky, against the normal: tx grows to the right, ty upwards; for a detector with its three angles at zero east is to the right and north up, as on a plan (decided on 28 November 2026). The conventions are not changed: the rule lives here and in the docstring of `viz.maps` | from the detector, as it sees the sky, with ty downwards: the zenith of a tilted detector above its normal, but a horizontal film is the mirror of a plan and ty runs against the histograms of the scanning group |
| Where the detector looks | dotted lines of equal zenith angle every 15° with their values, inside the acceptance circle; the horizon as a thick line; the zenith (a circle) and the normal (a cross, at 0, 0); N, E, S, W where the lines of sight towards those azimuths leave the acceptance circle or reach the horizon inside it | a compass rose in a corner: it shows the axes of the detector, not where its lines of sight go; for a tilted detector the two differ |
| Bins without a number | a grey and a hatch for every reason — not accepted, below the cut-off, elevation outside the table, opacity beyond the table, open sky without a number (for the transmission), masked by the caller, nothing below in a ratio — and a line in the legend with the number of bins; a nan where a number is expected is refused | the colour of zero or an empty place: a missing number would read as no muons |
| Scales | viridis; logarithmic when every value is positive and the largest is at least 30 times the smallest, linear from zero otherwise; limits can be fixed so that data and model share one scale. Ratios: RdBu_r, white at one, with contours solid above one and dashed below; since 1 December 2026 every ratio of a run is drawn on one linear scale, `RATIO_LIMITS`, 0.8 to 1.2, with an arrow on the colour bar where values lie beyond it ("After the review of 1 December 2026" below); `limits=None` gives the scale of the data of one panel, symmetric in the logarithm about one and at least ±1 % wide | jet or rainbow scales: not readable in black and white or with the common forms of colour blindness |
| What "transmission" is | the variable `transmission` of the map: the counts of a bin over the counts the same lines of sight of the same detector would give with no matter, with the same energy response, area, efficiency and exposure. No new variable of the map is needed | a ratio to a flux at the vertical, or to another detector: it would mix the matter with the acceptance |
| Sizes and type | widths of 80 mm (half a page, two side by side), 160 mm (the text width of a paper) and 180 mm (a report); DejaVu Sans, which comes with matplotlib: 8 pt text, 7 pt ticks, 6 pt footer. JINST is set in one column on A4 and its manual gives no text width: 160 mm is A4 less margins of 25 mm, to be checked against `\the\textwidth` of the paper | fonts of the system: other letters and another layout on every system |
| Files | PNG at 200 dpi (the JINST manual asks for 150 to 600 dpi), PDF with the fonts embedded as TrueType, SVG with the text as paths; no date inside the file | — |
| Text on a figure | detector, hypothesis, energy response, exposure, area and efficiency, where the normal points, altitude, number of tracks; in the footer the versions of muoscene, Mulder and Calzone, the date of the map, the transport and the check of the fast path against Mulder. `annotate=False` leaves them out for a figure whose caption carries them | — |
| Tests | what is drawn is read back from the figure: the array of the mesh against the map, the bins of every reason, the lines of the legend, the texts | pixels: fonts and antialiasing differ between systems |
| Where the examples write | the folder `figures` of the run folder that `muoscene plan` makes, with the maps and the report (roadmap 0.1-11, 28 November 2026): a sheet of every detector above every threshold and the flux of every table; `pipeline.figures` draws them, and the `figures` of each `run.py` calls it. Until 0.1-11 the examples wrote into `figures` under the folder they were run from (`FIGURES` at the top of `run.py`); `.gitignore` still keeps `/figures/` and `/examples/*/figures/` out of git | the folder of the example: a run from the repository would leave files in it |

## Scene drawings

Roadmap task 0.1-12, 30 November 2026; module `muoscene.viz.scene`, conventions, revision 8. What a run is about cannot be read from a table of coordinates by someone who did not write the configuration; these two figures show it.

| Question | Decided | Alternatives and their price |
|---|---|---|
| Which drawings | the plan (x–y) and a section (x–z) of the whole scene, `<name>_scene_plan.png` and `<name>_scene_section.png`, and since 1 December 2026 a figure of every detector, `<name>_<detector>_view.png`: the section and the plan around it, with its cone | the two figures alone with every cone on them, as on 30 November: six cones hid the scene of the canyon, and its reader could not tell where R22 looks |
| Axes | those of the scene, in which the bodies are described, with an arrow to true north on the plan; the section shares x with the plan and is seen looking along +y; one metre the same length on both axes; a scale bar on every panel (decided on 30 November 2026) | ENU with north up: the walls of a turned scene become slanted lines, and the section no longer shares an axis with the plan |
| What is drawn | the bodies of the `Scene` as Mulder gets them — niches cut, anomalies in place —, never the configuration; positions, normals and cones computed from `Pose` and `Site` | — |
| Where the section passes | across y: a ground is a profile extruded along y, so its section is the same at every y and is drawn as such, with its layers; structures, cuts, anomalies and detectors are drawn where they are, seen along y, and the legend gives the y of every structure | a cut at one y: a pier and a detector 1 m beside it would not be in the same figure |
| Whole model and detectors | a figure has an overview of the whole model, with its limits (dash-dotted) and the frame of the close-up (dashed), and a close-up of the detectors and of every body but the grounds, with 20 % and at least 2 m of room; one panel when the close-up would cover 60 % of the overview | one panel at the scale of the model: in `canyon_demo` 630 m across, the detectors 0.4 m apart; only a close-up: nothing says how far the model reaches |
| A detector | a marker at its point — a square in a cut, a circle in the air, a diamond in a solid body —, its name, an arrow along its normal projected onto the panel (shorter for a normal out of the plane of the panel), and since 1 December 2026 a second line of its label, the tilt and the azimuth of the normal; no cone on the figures of the scene; detectors closer than 2 mm on the sheet are drawn apart (below) | the 0.5 m of a niche and the 0.15 m of a film on pins at the scale of a canyon: 2 mm on the page, said by the marker instead |
| The cone on the plan | where the lines of sight a detector accepts cross one horizontal plane: the top of the highest solid body, at least 1 m above the detector, named on the figure — since 1 December 2026 the figure of that detector, the only one that draws a cone; a line that reaches the plane far away or not at all is drawn out of the panel | the azimuths alone: says nothing of how far the cone has spread when it reaches the surface |
| The cone in the section | its projection onto the plane of the section; the part below the horizon, which a map does not count, hatched. A cone that holds the y axis — a film tilted towards ±y by more than its half-angle, as the tilted film of `open_sky` — would cover every angle of the section: it is not drawn there, and the figure says so | — |
| Bodies | ground and layers in tans, lighter above, each in the legend with its material and bulk density; structures grey, in the section with their y; cuts white; anomalies dashed grey, labelled as hypotheses with their diameter and relative change of density (red until 1 December 2026); on the plan the elevation of every level stretch of the surface wider than 12 % of the panel. The legend is under the panels | labels on the bodies: they collide on a close-up of a canyon |
| A scene without a ground | its bodies alone, in one panel; no wall and no limit of a ground (roadmap 0.1-16) | — |
| Before a run | `muoscene check run.yaml --draw` writes the same two figures into `scene/` of the current folder, written over at every check, without a run folder and without a flux; `muoscene plan` writes them into `figures/` of its run folder | a command `scene`: it is promised to version 0.1.1 for the 3D scene (roadmap 0.1-12b) |
| What a detector looks through | `pipeline.trace` scans its lines once through the scene as built and counts, for every solid body, its accepted bins with a line through that body, and the bins with no line through any — the open sky; `check` prints it, every map records the first as `bodies_in_view` (conventions, revision 8) | the bins of the map that see open sky and the opacity: they cannot tell the ground from a pile |
| Tests | the artists carry gids (`muoscene-detector-<name>`, `-mark-`, `-leader-`, `-label-`, `-looks-`, `-normal-`, `-cone-`, `-hidden-`, `-body-`, `-hypothesis-`, `-end-`, `-axes`, `-wall`, `-limit`, `-north`, `-scale`), and `tests/unit/test_viz_scene.py` reads them back: every marker at the point of `Site.scene_from_enu`, every arrow along the projection of the normal of the conventions, every point of the trace of a cone on the plan at 45° from the normal, the walls of the canyon at x = 0 and 30 m, its floor at −40 m, its layers at −8 and −18 m, north at 30° | pixels |

In `canyon_demo` the normals of the six films lie across the canyon, so the section of the figure of each shows its cone as it is: L12n, 12 m down the left wall in a niche, looks 20° from the vertical into the left massif, from 25° above the horizon on the side of the massif to 65° on the side of the canyon, and its cone takes in the left pier and the void; R22, 22 m down the right wall on pins, looks 30° from the vertical across the canyon, from 15° of elevation, and the lower part of its cone meets the left wall and the brow above it, the rest is open sky — in bins of its map: 468 of its 1324 look through the ground, 6 through the void, 856 see only the open sky (`muoscene check run.yaml` in the folder of the example).

### After the review of 1 December 2026

The report of `canyon_demo` was read by the person the criterion of 0.1-12 names, one who did not write its configuration. The geometry was right and the criterion was not met: where R22 looks, why a pier has three legs and how the section lies could not be told, and the void drawn in red, with a ratio map scaled to its own change, read as something the program had found. Seven changes, all of the drawing and the wording; no number of a map changed, and the conventions stay at revision 8.

| Question | Decided | Alternatives and their price |
|---|---|---|
| The cones | off the plan and the section; one figure a detector, `detector_figure`: the section and the plan around it, its cone alone, the other detectors left out (decided on 1 December 2026) | thinner cones on the two figures: still six wedges over the piers, and on the plan six ellipses |
| What the figure of a detector holds | the detector, the bodies other than the grounds that its cone reaches above the horizon — judged at 27 points of each box that holds a body — and the surface of the ground above them; at least 5 m on every side; one metre the same length on both axes of both panels | the close-up of the scene for every detector: L12n, which looks at a pier 10 m away, and R22, which looks across 30 m of air, in one frame of 80 m |
| Where the axes point | the two ends of the x axis carry their azimuth and compass point, computed from the site; next to the north arrow of a plan, the azimuths of +x and +y. What lies at an end comes from the caller: `pipeline` names the banks of a canyon, whose left wall is the one at x = 0, and nothing for another scene | the names inside `Scene`: a slab or a window has no banks; the names read from the text of the configuration: the figure would draw the configuration, not the scene |
| Where a normal goes | the second line of the label of a detector, "tilt 20° towards 300° (WNW)", from its pose; "tilt 0°: the normal is vertical" for a level one, which has no arrow on a plan | a table under the figure: the eye goes back and forth |
| Detectors on one spot | points closer than 2 mm on the sheet — a marker is 1.6 mm — are a group: each keeps a small marker at its point, its full marker stands aside in a column 5 mm from the group, 6 mm apart, joined to the point by a thin line, with a label of its own. A label keeps off the texts and the points of the panel: it goes to the side with more room and up or down millimetre by millimetre to the first free place. The distances are those of the sheet, so a figure is laid out before its detectors are named: one more pass over the figure | the points moved apart: a drawing that is wrong by the 0.4 m between a niche and the pins; one label for the group, as on 30 November: two detectors, one name, and in the canyon two pairs of them |
| A hypothesis | an anomaly is a dashed grey circle labelled "hypothesis: void, Ø 2 m, −100 %"; grey is the colour of nothing else. The detectors of a figure of the scene share one dark colour, and the detector of its own figure, with its cone, is blue (decided on 1 December 2026) | red: it is the colour of an alarm, and it was the colour of L12n as well |
| The scale of a ratio | one for the run, 0.8 to 1.2, linear, white at one; a value beyond it takes the colour of the end and puts an arrow on the colour bar (decided on 1 December 2026). The limits are a constant of `viz.maps` and an argument of the functions; the configuration has no field for them | a scale per panel: +3 % of R22 as red as +12 % of L12n; a scale in σ: that is roadmap 0.1-09 |
| The top of a map | under every sheet: "the top of a map is the side towards which the detector is tilted" — +ty leans to where y_d points, the azimuth of the normal; for a level or a rolled detector the azimuth +ty leans to is written instead | the letters of the compass alone: on a tilted film they are spread unevenly, the horizon projected onto the film |

In numbers (`tests/unit/test_viz_scene.py`, `test_viz_maps.py`): on the section of `canyon_demo` L12n and L12w, and L22n and L22w, are less than 2 mm apart and are drawn aside, R12 and R22 stand at their points; on the plan all six are drawn aside, in a group of four and a group of two; R22 reaches the cap and the piles of the left pier and the void, L12n does not reach the right pier.


`muoscene plan run.yaml` of an example writes into the folder `figures` of its run folder (`docs/notes/configuration.md`):

| Example | Files | Content |
|---|---|---|
| `examples/open_sky` | `open_sky_<film>_<threshold>GeV.png` (4), `open_sky_flux.png` | a sheet of each film above 1 and 0.2 GeV: counts, opacity and transmission, which are zero and one under the open sky; the flux of the table at 1150.5 m against the zenith angle |
| `examples/slab` | `slab_<depth>_<threshold>GeV.png` (6), `slab_flux_<altitude>m.png` (3) | a sheet of each film: counts, opacity, transmission; the flux of each table |
| `examples/canyon_demo` | `canyon_demo_<detector>_<threshold>GeV.png` (12), `canyon_demo_flux_<altitude>m.png` (4) | a sheet of each detector: counts, opacity and transmission without the anomalies, the ratios void / none and decompaction / none; the flux of each table |
| `examples/window_sill` | `window_sill_sill_0.2GeV.png`, `window_sill_flux.png`; `python run.py` writes `runs/window_sill_compare.png` | a sheet of the film on a grid to a slope of 1.6: counts, opacity, transmission; the flux of the table at 300 m; tracks against the model around the normal |
| every example | `<name>_scene_plan.png`, `<name>_scene_section.png` | the scene in plan and in section with its detectors and their normals |
| every example | `<name>_<detector>_view.png`, one a detector | the section and the plan around the detector, with its cone |

Commands, from an empty folder outside the repository (the run folder goes to `runs/` there):

```bash
cp <repository>/examples/open_sky/*.yaml . && muoscene plan run.yaml
```

and the same for `slab` and `canyon_demo`.

The figures in `docs/img` are copies of what `muoscene plan` writes for `canyon_demo` and `open_sky`: `canyon_demo_L12n_1GeV.png`, `open_sky_flux.png`, the scene of `canyon_demo`, `canyon_demo_scene_plan.png` and `canyon_demo_scene_section.png`, and its detector R22, `canyon_demo_R22_view.png` (also written by `muoscene check run.yaml --draw` in the folder of the example).

![The sheet of L12n above 1 GeV](../img/canyon_demo_L12n_1GeV.png)

![The scene of canyon_demo in section](../img/canyon_demo_scene_section.png)

![R22 of canyon_demo with its cone](../img/canyon_demo_R22_view.png)

## Numbers

| Quantity | Value | Test or command |
|---|---|---|
| the flux curve of the table of `open_sky` against the open sky of Mulder frozen at 1150 m, above total energies of 1, 5 and 10 GeV at elevations of 90° and 45° | within 6·10⁻⁵ (tolerance 2·10⁻⁴: the table is 0.5 m higher) | `test_example_open_sky.py::test_the_flux_curve_against_mulder` |
| where the open-sky flux above 1 GeV ends at 1150.5 m with the sea-level reference | 74.53° of zenith angle, 15.47° of elevation: the cut-off of the reference plus the 10 MeV of the grid reaches 1 GeV there; above 0.2 GeV no angle has a number | the same test |
| the same with an analytic table whose cut-off is C / sin(elevation) | arccos(C / (K − 0.01)) to 10⁻⁵ degree | `test_viz_curves.py::test_where_the_cut_off_ends_the_curve` |
| the tilted film of `open_sky` above 1 GeV | 820 bins drawn, 476 not accepted, 34 below the cut-off, 270 below the table, each in the legend | `test_example_open_sky.py::test_a_map_figure_draws_the_map` |
| the sheets of `canyon_demo` | 0.8 s a sheet on the Linux VM, 9.5 s and 3.5 MB for the twelve | `figures(run(check_directions=0), folder)` of `examples/canyon_demo/run.py`, timed |
| the drawings of the scene of `canyon_demo` | 2.6 s for the eight on the Linux VM: the plan and the section, 251 and 255 kB, and the six detectors, 215 to 264 kB each (0.9 s for the plan and the section with their cones before 1 December 2026) | `pipeline.scene_figures(pipeline.build("examples/canyon_demo/run.yaml"), folder)`, timed |
| `muoscene check` of `canyon_demo` with the scan of what every detector looks through | 0.8 s on the Linux VM, 0.2 s without it before 0.1-12 | `pipeline.check("examples/canyon_demo/run.yaml")`, timed |
| what the detectors of `canyon_demo` look through, bins of 1324 | open sky: L12n 0, L12w 382, L22n 52, L22w 662, R12 0, R22 856; the void: 32, 31, 9, 9, 0, 6; the decompaction: R12 54 | `muoscene check run.yaml` in the folder of the example; `test_viz_scene.py::test_what_the_detectors_of_the_canyon_look_through` |

## Not here

The report in HTML (roadmap 0.1-12); the 3D scene (0.1-12b); binned tracks (0.1-15) and a ratio of data to model bin by bin — both are drawn by `array_figure`, which takes an array, a mask and status codes; the first comparison with tracks is drawn in rings and sectors (`compare.azimuth_figure`, 0.1-16); significance per bin (0.1-09). Labels are in English only: the figures go into papers.
