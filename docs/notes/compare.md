# Comparison with tracks

Roadmap task 0.1-16, 2 December 2026. Modules `muoscene.data.compare` (layer 4) and `muoscene.viz.compare` (layer 5); the example `examples/window_sill`; conventions, revision 9, sections "Detector pose" (slopes, roll, angles in the frame of a detector), "Direction grid" and "Tracks". Every number below comes from the named test of `tests/unit/test_data_compare.py`, `tests/unit/test_viz_compare.py` or `tests/unit/test_example_window_sill.py`, or from `python run.py` in the folder of the example.

The first comparison of scanned tracks with an expected map is not of counts. An exposure of the scanning group comes without its dates and without the efficiency of the scan, so the number of tracks says nothing; what a film in a building does show is where the shadows of walls and of neighbours stand around it. The comparison is of that: the distribution of the tracks around the normal of the film, in rings of the angle from the normal, against the same distribution of the model, each ring normalised on its own.

## What is there

| What | Function | What it gives |
|---|---|---|
| tracks and model in sectors, ring by ring | `data.azimuth_profile(binned, expected, detector, hypothesis, rings_deg=, step_deg=, shown_only_deg=)` | an `AzimuthProfile`: tracks, expected counts, solid angle and bins of every sector; `data`, `model`, `ratio` with Poisson errors, `chi2` and `ndf` of every ring, `summary()` |
| tracks turned about the normal | `data.rotated(tracks, roll_deg)` | a new `TrackSet`, slopes and positions turned from x_d towards y_d |
| the roll of the film as a parameter | `data.roll_scan(tracks, expected, detector, hypothesis, pose=, tan_max=, rolls_deg=, rings_deg=, step_deg=)` | a `RollScan`: χ² of every ring at every roll, the roll with the least sum, the profile there |
| the figure | `viz.compare.azimuth_figure(profile, limits=, columns=, source=)` | a panel for a ring: tracks with errors, model as a stepped line, their ratio under it |

A user without a scanned film runs the example: `python run.py` in `examples/window_sill` draws tracks from the expected map of a film on a window sill, rolls them by 7°, finds the roll and writes the figure. There is no command `muoscene compare` and no tracks in a configuration yet (version 0.4): the rings, the step and the list of rolls are arguments of the functions, and in the example a block of constants at the top of `run.py`.

## Decisions of 2 December 2026

| Question | Decided | Why, and what was not taken |
|---|---|---|
| What is compared | distributions around the normal in rings of the angle from it, a ring normalised on its own | this is how the group and its paper look at a film in a building. A map of the ratio bin by bin (`maps.array_figure`) needs an absolute scale or one factor for the whole cone, and the efficiency of a scan falls with the angle from the normal by an amount nobody has measured for this scan |
| The two angles | from the normal: arctan sqrt(tx² + ty²), the zenith angle for a horizontal film. In the plane of the film: atan2(ty, tx), from x_d towards y_d, counter-clockwise seen from the tip of the normal, 0 to 360° | the frame of the film is all a scan knows. It is not the azimuth of the conventions, which runs from true north clockwise; the words "azimuth" and "φ" are kept for that one (conventions, revision 9) |
| Which bins make a sector | those whose centre lies in the ring and in the sector, for tracks and model alike | the two are then sums over the same bins, whatever the shape of a sector. Splitting bins between sectors by area would need the density inside a bin, which the map does not hold |
| What a sector shows | tracks, or expected counts, over the solid angle of its bins, in units of the mean of the ring | sectors of square bins differ in solid angle by tens of per cent; per solid angle the open sky is flat around the normal and a shadow is a dip |
| Bins left out | a bin the model accepts in part — cut by the acceptance circle, by the horizon, by the plane of the detector — and a bin the map has no number for; both counted in the profile | the model cuts the horizon by whole sub-samples and the tracks exactly (`docs/notes/tracks.md`), so in such a bin the two differ by construction |
| Normalisation | the model of a ring is scaled to the tracks of the ring | the exposure, the efficiency and its fall with the angle from the normal cancel for a horizontal film. A common factor for all rings would compare the dependence on the zenith angle, which is the efficiency |
| Errors | Poisson for the tracks; none for the model | an expected map has no error per bin. How far the fast path is from Mulder is in its attribute `fast_vs_direct`; what the scene is known to is not a number of the program |
| χ² | Pearson's, with sectors − 1 degrees of freedom; printed and drawn as a description | with 10⁶ tracks a sector is known to 1 % and a scene to much less: χ² of a real exposure is large and says how large the disagreement is, not whether the model is "rejected" |
| The roll of the film | the tracks are turned by each roll of a list and binned again; the map is computed once | for a horizontal film this is turning the model: the flux of the open sky does not depend on the azimuth and the acceptance is a circle. For a tilted film the horizon moves in the frame of the film, and `roll_scan` refuses it: a map for each roll of the pose is needed |
| The error of the roll | none is given | Δχ² = 1 would give hundredths of a degree, a false precision. The honest spread is that of the roll over variants of the scene, and those are made by the user |
| The grid | to a slope of 1.6, 58° from the normal, where a film is scanned that wide: `tan_max: 1.6` of the detector type and of the grid | nothing in the program held the cone at a slope of 1; 64 × 64 bins of 0.05, 3332 in the cone, 3080 whole (`test_the_grid_of_a_film_scanned_wide`) |
| The figure | tracks and model drawn alike, nothing marked; one scale for all panels; the ratio on the scale of the ratio maps, 0.8 to 1.2, a value beyond it a triangle on the limit | decided on 1 December 2026 for the report: a reader sees a deviation by eye and is not told where to look |

## What it tests, and what it does not

It tests the geometry: the position, the width and the depth of the shadows around the normal, ring by ring, and with them the scene, the pose of the film and the opacity of what stands in the way.

It does not test:

- the absolute count — the exposure and the efficiency are scaled away;
- the dependence on the angle from the normal — each ring has its own factor, so the zenith dependence of the flux and the fall of the efficiency of the scan are not seen;
- the soft component and the muons below the threshold in the open directions: the reference flux is that of muons, and in the open sky a film records electrons and slow muons that a wall stops. In data the contrast between the open sky and a wall is then larger than in the model (roadmap 0.1-05b);
- scattering: lines of sight are straight, the edge of a shadow is as sharp as the grid (version 0.3);
- tracks that are not of the exposure: those a film collects before it is laid and after it is taken add a floor that lowers every contrast;
- the efficiency around the normal: it is taken as the same in every sector of a ring. A scan with a preferred direction breaks this, and a tilted film does too.

A disagreement is a result. The scene is not tuned until the figure looks right: a variant of the scene is a stated change of one size, made before looking.

## Numbers

`examples/window_sill`: a horizontal film in a window of a wall 0.6 m thick, two floors over the room, a block 24 m high 14 m across the street, no ground; 300 m above sea level, above 0.2 GeV, 6 days, a cone to a slope of 1.6. Every size is invented.

| Quantity | Value | Test or command |
|---|---|---|
| bins with a number above 0.2 GeV | 3332 of 3332 accepted: at 300 m the cut-off of the sea-level reference is 0.103 GeV at the vertical and stays below 0.2 GeV down to the edge of the cone, 32° of elevation | `test_the_scene_and_its_map`; `muoscene plan run.yaml` prints the cut-off |
| expected tracks | 5.912·10⁵; 591 650 drawn with the seed of the example | `python run.py` |
| how high the scene may stand | to 360 m every bin of the cone has a number above 0.2 GeV; at 400 m the cut-off at the edge of the cone is 0.206 GeV and 240 bins are masked | `altitude_m` of `site.yaml` changed, `muoscene plan run.yaml` |
| what the film looks through, bins of 3332 | open sky 788, floors 1647, wall 890, neighbour 300 | `muoscene check run.yaml` |
| the roll found | 7° of a list from −15 to 15 through 1; χ² = 160 for 140 degrees of freedom there, 5342 with no roll | `python run.py`; `test_the_roll_of_the_film_comes_back` |
| a roll of 7.4° | comes back as 7 or 8 | the same test |
| every ring at the roll found | χ² within 4 σ of its 35 degrees of freedom, no sector further than 4.5 of its errors | `test_at_that_roll_the_rings_agree_within_poisson_errors` |
| the shadow of the neighbour, model, against the mirror sector | none in the ring 20–30°, 0.88 in 40–50°, 0.77 in 50–56° | `test_the_shadows_are_where_the_scene_puts_them` |
| bins of 0.05 to a sector of 10° | 7 on average in the ring 20–30°, 27 in 50–56° | `test_a_bin_goes_to_the_ring_and_the_sector_of_its_centre` |
| time | 5 s for `python run.py` on the Linux VM with the tables cached: 2 s the map, 3 s the 31 rolls of 5.9·10⁵ tracks | `python run.py` prints it |

A sector of 5° in the ring 20–30° holds 3 to 4 bins of 0.05: for a step of 5° the grid needs bins of 0.025, `bin_width: 0.025` in the configuration.

## Not here

A command `muoscene compare` and tracks in a configuration; a section "data / model" in the report; significance (roadmap 0.1-09); the reference at the altitude of the site (0.1-05b); tables of efficiency against the angle, scattering and systematic variants of a scene as objects of the program (0.3); synthetic tracks as a scan gives them (`muoscene.synth`, 0.4) — the example draws its own from the map; fits of densities (`data.fit`).
