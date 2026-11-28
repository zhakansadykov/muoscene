# Configuration

The reference of every option of a run, written from the schema (`muoscene.config.schema`) by
`scripts/make_config_reference.py`; do not edit it by hand. Decisions — `docs/notes/configuration.md`.

A run is one mapping, usually in three files that `run.yaml` includes:

| File | Keys |
|---|---|
| `run.yaml` | `name`, `include`, `thresholds_gev`, `undefined`, `seed`, `hypotheses` and the options |
|  | of the maps: `grid`, `supersample`, `check_directions`, `check_limit`, `reference_opacity_g_cm2` |
| `site.yaml` | `site`, `scene`, `flux` |
| `detectors.yaml` | `detector_types`, `detectors` |

`include` names a file or a list of files, relative to the file that names it; a key may be given
in one file only. The examples of the repository (`examples/open_sky`, `examples/slab`,
`examples/canyon_demo`) are configurations of this form.

Units are in the names of the fields: metres, degrees, g/cm³ (`g_cm3`), cm², GeV of kinetic energy,
days. Azimuths are from true north, clockwise; points of detectors are in ENU — x east, y north,
z up from the origin of the site — and bodies along the axes of the scene, which are turned by
`scene_azimuth_deg`. Where a mapping can be of several kinds, its field `kind` says which.

A field marked *required* has no default; the others take the default shown when they are not
given. Materials by `kind`: the soils `loam`, `loess`, `sand`, which take `dry_density_g_cm3` and
`water_content_percent`, and the materials of the library `air`, `calcite`, `concrete`, `loess_skeleton`, `quartz`, `silicate_skeleton`, `standard_rock`, `water`.

## Run

A run: the site, the scene, the detectors and what is computed for them.

| Field | Type | Default | What it is |
|---|---|---|---|
| `name` | text | *required* | name of the run; the start of the name of its folder: letters, digits, _ - . |
| `site` | [Site](#site) | *required* | where the scene is |
| `scene` | [Bodies](#bodies) or [Canyon](#canyon) | *required* | the bodies of the scene: `kind: bodies` or `kind: canyon` |
| `flux` | [Flux](#flux) | `{"reference_material": null}` | the flux tables |
| `detector_types` | mapping of names to [Emulsion](#emulsion) | *required* | the kinds of detector of the run by name; the lines of `detectors` refer to them |
| `detectors` | list of [Detector](#detector) | *required* | the detectors, one line each |
| `thresholds_gev` | list of number | *required* | kinetic energy a muon needs at the detector to leave a track, GeV; one map for each. There is no default |
| `undefined` | `mask` \| `refuse` | *required* | what to do with bins the reference flux has no number for: `mask` computes the rest and marks them, `refuse` refuses the run |
| `seed` | whole number | *required* | seed of the lines of sight on which the run checks itself against Mulder |
| `hypotheses` | list of [Hypothesis](#hypothesis), at least 1 or null | `null` | what the maps are computed for; by default the scene as built |
| `grid` | [Square](#square) or [EqualAngle](#equalangle) or [Edges](#edges) | `{"kind": "square", "tan_max": 1.0, "bin_width": 0.05}` | bins in the slopes, the same for every detector |
| `supersample` | whole number | `4` | sub-samples per side of a bin |
| `check_directions` | whole number | `256` | lines of sight per detector on which the fast path is compared with Mulder; 0 leaves it out |
| `check_limit` | number | `0.005` | largest relative deviation of the fast path from Mulder a run accepts |
| `reference_opacity_g_cm2` | number | `0.0` | a bin sees open sky when no accepted line of sight has more equivalent opacity than this, g/cm2 |

## Site

Origin of the world frame (ENU: x east, y north, z up) and the axes of the scene.

| Field | Type | Default | What it is |
|---|---|---|---|
| `latitude_deg` | number | *required* | latitude of the origin, degrees, WGS84 |
| `longitude_deg` | number | *required* | longitude of the origin, degrees, WGS84 |
| `altitude_m` | number | *required* | altitude of the origin above sea level, m: z = 0 of the world frame |
| `scene_azimuth_deg` | number | `0.0` | azimuth of the +y axis of the scene from true north, clockwise, degrees; 0: the axes of the scene are east, north, up |

## Bodies

A scene given as a list of bodies along the axes of the scene.

| Field | Type | Default | What it is |
|---|---|---|---|
| `kind` | `bodies` | *required* | `bodies` |
| `bodies` | list of [Ground](#ground) or [Structure](#structure) or [Cut](#cut) or [Anomaly](#anomaly) | *required* | grounds, structures, cuts and anomalies; a scene may have no ground (structures in the air) |

## Canyon

A synthetic canyon between two banks (`muoscene.geometry.canyon`): x across it from the left wall, y along it, z up from the edge of the left brow.

| Field | Type | Default | What it is |
|---|---|---|---|
| `kind` | `canyon` | *required* | `canyon` |
| `floor_z_m` | number | *required* | elevation of the floor of the canyon, m |
| `width_m` | number | *required* | distance between the two vertical walls, m |
| `behind_m` | number | *required* | the model goes this far behind each wall, m |
| `half_length_m` | number | *required* | and this far along the canyon either way, m |
| `z_bottom_m` | number | *required* | and down to here, m |
| `niche_m` | list of number | *required* | a niche: its depth into the wall, its width and its height, m |
| `standoff_m` | number | *required* | a detector on pins (`mount: wall`): its centre this far in front of the wall, m |
| `brows` | [Brows](#brows) | *required* | the brows of the two banks |
| `soil` | [Material](#material) | *required* | the ground from the surface down to the first layer |
| `layers` | list of [Layer](#layer) | `[]` | horizontal layers from the top down, through both banks |
| `piers` | list of [Pier](#pier) | `[]` | piers on the brows |
| `anomalies` | list of [CanyonAnomaly](#canyonanomaly) | `[]` | spheres in the ground of the banks |

## Flux

The flux tables of the detectors: the sea-level reference (GCCLY15) carried up by Mulder.

| Field | Type | Default | What it is |
|---|---|---|---|
| `reference_material` | [Material](#material) or null | `null` | material whose opacity the tables are entered with; by default the material of the first ground of the scene (the soil of a canyon). A scene without a ground needs one |

## Emulsion

A stack of emulsion films at one point (`muoscene.detectors.EmulsionStack`).

| Field | Type | Default | What it is |
|---|---|---|---|
| `kind` | `emulsion` | *required* | `emulsion` |
| `area_cm2` | number | *required* | sensitive area a muon along the normal meets, cm2 |
| `n_films` | whole number | *required* | films of a stack, one above the other along the normal |
| `tan_max` | number | *required* | accepted cone: tracks with sqrt(tx^2 + ty^2) up to this |
| `efficiency` | number | *required* | share of the tracks in the cone that are reconstructed, in (0, 1] |

## Detector

One detector of a run: where it is, how it is turned, how long it was exposed.

| Field | Type | Default | What it is |
|---|---|---|---|
| `name` | text | *required* | name of the detector; it goes into the names of files |
| `type` | text | *required* | one of the names of `detector_types` |
| `x_m` | number or null | `null` | east of the origin of the site, m (ENU) |
| `y_m` | number or null | `null` | north of the origin, m (ENU) |
| `z_m` | number or null | `null` | up from the origin, m (ENU) |
| `bank` | `left` \| `right` or null | `null` | in a canyon: the wall it stands on, instead of x_m, y_m, z_m |
| `along_m` | number or null | `null` | in a canyon: along the canyon, m, positive towards +y |
| `depth_m` | number or null | `null` | in a canyon: below the edge of the brow of its bank, m |
| `mount` | `niche` \| `wall` or null | `null` | in a canyon: `niche`, a niche is cut into the wall there; `wall`, on pins standoff_m in front of it |
| `azimuth_deg` | number | *required* | azimuth of the normal of the detector from true north, clockwise, degrees |
| `tilt_deg` | number | *required* | angle of the normal from the vertical, degrees: 0 is a horizontal film |
| `roll_deg` | number | `0.0` | rotation about the normal, degrees |
| `exposure_days` | number or null | `null` | length of the exposure, days |
| `exposure_start` | datetime or date or text or null | `null` | start of the exposure: a date or a time in ISO 8601 |
| `exposure_end` | datetime or date or text or null | `null` | end of the exposure: a date or a time in ISO 8601 |

## Hypothesis

Densities a map is computed for; bodies it does not name keep those of the scene.

| Field | Type | Default | What it is |
|---|---|---|---|
| `name` | text | *required* | label of the hypothesis in the maps |
| `densities_g_cm3` | mapping of names to number | `{}` | bulk densities of grounds, layers and structures by name, g/cm3 |
| `drho_rel` | mapping of names to number | `{}` | relative density changes of anomalies by name: 0 none, -1 a void |

## Square

Square bins in the slopes (`DirectionGrid.square`).

| Field | Type | Default | What it is |
|---|---|---|---|
| `kind` | `square` | `"square"` | `square` |
| `tan_max` | number | `1.0` | half-width of the grid in the slopes |
| `bin_width` | number | `0.05` | width of a bin in the slopes |

## EqualAngle

Bins of equal angle along each axis (`DirectionGrid.equal_angle`).

| Field | Type | Default | What it is |
|---|---|---|---|
| `kind` | `equal_angle` | *required* | `equal_angle` |
| `tan_max` | number | *required* | half-width of the grid in the slopes |
| `n_bins` | whole number | *required* | bins along each axis |

## Edges

Bins given by their edges in the slopes.

| Field | Type | Default | What it is |
|---|---|---|---|
| `kind` | `edges` | *required* | `edges` |
| `tx_edges` | list of number | *required* | edges along tx, increasing |
| `ty_edges` | list of number | *required* | edges along ty, increasing |

## Ground

The ground as a cross-section in the x-z plane of the scene, extruded along y.

| Field | Type | Default | What it is |
|---|---|---|---|
| `kind` | `ground` | *required* | `ground` |
| `name` | text | *required* | name of the body |
| `profile_xz_m` | list of list of 2 number | *required* | the surface: points [x, z] in m with x not decreasing; two points with one x make a vertical wall. The ground is everything below it |
| `z_bottom_m` | number | *required* | flat bottom of the model, m |
| `y_min_m` | number | *required* | start of the extrusion along y, m |
| `y_max_m` | number | *required* | end of the extrusion along y, m |
| `material` | [Material](#material) | *required* | material from the surface down to the first layer |
| `density_g_cm3` | number or null | `null` | bulk density, g/cm3; only for a material that is not a soil |
| `layers` | list of [Layer](#layer) | `[]` | layers from the top down |

## Structure

A structure of one material: boxes, vertical cylinders, grids of piles.

| Field | Type | Default | What it is |
|---|---|---|---|
| `kind` | `structure` | *required* | `structure` |
| `name` | text | *required* | name of the body |
| `shapes` | list of [Box](#box) or [Cylinder](#cylinder) or [PileGrid](#pilegrid) | *required* | its shapes; they may touch, not overlap |
| `material` | [Material](#material) | *required* | its material |
| `density_g_cm3` | number or null | `null` | bulk density, g/cm3; by default that of the material |

## Cut

A niche or an excavation: a box of air that takes precedence over every other body.

| Field | Type | Default | What it is |
|---|---|---|---|
| `kind` | `cut` | *required* | `cut` |
| `name` | text | *required* | name of the body |
| `lo_m` | list of number | *required* | lowest corner [x, y, z], m |
| `hi_m` | list of number | *required* | highest corner [x, y, z], m |

## Anomaly

A sphere inside one body that scales its density by (1 + drho_rel).

| Field | Type | Default | What it is |
|---|---|---|---|
| `kind` | `anomaly` | *required* | `anomaly` |
| `name` | text | *required* | name of the body |
| `centre_m` | list of number | *required* | centre [x, y, z], m |
| `diameter_m` | number | *required* | diameter, m |
| `drho_rel` | number | *required* | relative change of density in the scene as built: -1 a void, -0.2 a decompaction |

## Brows

The brows of the two banks; left and right as seen looking along +y.

| Field | Type | Default | What it is |
|---|---|---|---|
| `left` | [Brow](#brow) | *required* | brow of the left bank, whose wall is x = 0 |
| `right` | [Brow](#brow) | *required* | brow of the right bank, whose wall is x = width_m |

## Material

A material: a soil by its skeleton, dry density and water content, or a material of the library.

| Field | Type | Default | What it is |
|---|---|---|---|
| `kind` | text | *required* | `loam`, `loess` or `sand` for a soil; otherwise the name of a material of `muoscene.materials.library`, such as `concrete` or `standard_rock` |
| `dry_density_g_cm3` | number or null | `null` | dry density of a soil, g/cm3; only for a soil |
| `water_content_percent` | number or null | `null` | gravimetric water content of a soil, % of the dry mass; only for a soil |

## Layer

A horizontal layer of a ground: everything below its top down to the next layer.

| Field | Type | Default | What it is |
|---|---|---|---|
| `name` | text | *required* | name of the body |
| `z_top_m` | number | *required* | elevation of its top along the axes of the scene, m |
| `material` | [Material](#material) | *required* | its material |
| `density_g_cm3` | number or null | `null` | bulk density, g/cm3; only for a material that is not a soil, whose density it replaces |

## Pier

A pier on a brow: a pile cap level with the surface and a grid of vertical piles under it.

| Field | Type | Default | What it is |
|---|---|---|---|
| `name` | text | *required* | the cap is the body `<name> cap`, the piles `<name> piles` |
| `bank` | `left` \| `right` | *required* | `left` or `right` |
| `along_m` | number | *required* | axis of the pier along the canyon, m |
| `distance_m` | number | *required* | from the wall to the near face of the cap, m |
| `cap_m` | list of number | *required* | sizes of the cap: across the canyon, along it, thickness, m |
| `piles` | list of whole number | *required* | number of piles across and along the canyon |
| `pile_diameter_m` | number | *required* | diameter of a pile, m |
| `pile_length_m` | number | *required* | length of a pile under the cap, m |
| `pile_pitch_m` | number | *required* | distance between the axes of neighbouring piles, both ways, m |
| `material` | [Material](#material) | *required* | material of the cap and the piles |
| `density_g_cm3` | number or null | `null` | bulk density, g/cm3; by default that of the material |

## CanyonAnomaly

A sphere in the ground of a bank, placed in the terms of the canyon.

| Field | Type | Default | What it is |
|---|---|---|---|
| `name` | text | *required* | name of the body |
| `bank` | `left` \| `right` | *required* | `left` or `right` |
| `along_m` | number | *required* | along the canyon, m |
| `behind_m` | number | *required* | behind the wall, m |
| `depth_m` | number | *required* | below the edge of the brow of that bank, m |
| `diameter_m` | number | *required* | diameter, m |
| `drho_rel` | number | *required* | relative change of density in the scene as built: -1 a void, -0.2 a decompaction |

## Box

A box along the axes of the scene, by two opposite corners.

| Field | Type | Default | What it is |
|---|---|---|---|
| `kind` | `box` | *required* | `box` |
| `lo_m` | list of number | *required* | lowest corner [x, y, z], m |
| `hi_m` | list of number | *required* | highest corner [x, y, z], m |

## Cylinder

A vertical cylinder.

| Field | Type | Default | What it is |
|---|---|---|---|
| `kind` | `cylinder` | *required* | `cylinder` |
| `centre_xy_m` | list of number | *required* | axis [x, y], m |
| `z_bottom_m` | number | *required* | bottom, m |
| `z_top_m` | number | *required* | top, m |
| `radius_m` | number | *required* | radius, m |

## PileGrid

Vertical piles on a rectangular grid, hanging from the underside of a cap.

| Field | Type | Default | What it is |
|---|---|---|---|
| `kind` | `pile_grid` | *required* | `pile_grid` |
| `centre_xy_m` | list of number | *required* | centre of the grid [x, y], m |
| `z_top_m` | number | *required* | top of the piles, m |
| `length_m` | number | *required* | length of a pile, m |
| `radius_m` | number | *required* | radius of a pile, m |
| `n_x` | whole number | *required* | number of piles along x |
| `n_y` | whole number | *required* | number of piles along y |
| `pitch_x_m` | number | *required* | distance between the axes of piles along x, m |
| `pitch_y_m` | number or null | `null` | the same along y, m; by default that along x |

## Brow

The brow of one bank: the edge on top of its wall and how the surface goes on from it.

| Field | Type | Default | What it is |
|---|---|---|---|
| `edge_z_m` | number | *required* | elevation of the edge, the top of the wall, m |
| `rise_m` | number | *required* | the surface rises by this much (falls, if negative) going away from the canyon, m |
| `rise_over_m` | number | *required* | over this distance from the edge, m; 0 for a level brow |
