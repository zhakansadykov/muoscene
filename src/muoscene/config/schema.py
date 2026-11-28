"""config.schema — the options of a run: one pydantic model per object of version 0.1.

A run is described by one mapping, usually split into three files that `run.yaml` includes
(`muoscene.config.loader`):

    site.yaml        `site`, `scene` and, when the scene has no ground, `flux`
    detectors.yaml   `detector_types` and `detectors`, one line per detector
    run.yaml         `name`, `include`, `thresholds_gev`, `undefined`, `seed`, `hypotheses`,
                     `grid` and the options of the check against Mulder

Rules of the schema (decided on 28 November 2026, roadmap 0.1-11):

- Every model forbids fields it does not know (`extra="forbid"`) and takes no other type than
  its own: a number given as text, text given as a number, a date where a name is expected and
  `yes` or `no` are refused, an integer is taken where a number is expected. Infinite numbers
  are refused.
- Every field that has a unit carries it in its name (conventions, "Backends and units"):
  lengths in metres, densities in g/cm³, angles in degrees, azimuths from true north,
  clockwise; areas of detectors in cm²; energies in GeV, kinetic; exposures in days or by dates.
- A field has a default only where the program has one, written once in
  `muoscene.config.defaults`. The threshold of a detector, the seed and `undefined` have none.
- The schema checks form and types; what makes physical sense — a tilt between 0 and 90
  degrees, a detector off the boundaries of bodies, a known material — is checked by the
  constructor of the object, and its message reaches the user with the file, the line and the
  field (`muoscene.config.at`). The positive exposure and the positive thresholds are checked
  here as well, because they are needed before any object exists.
- The type of an object is chosen by its field `kind`.

Every field has a description: the schema is the reference of the configuration, written to
`docs/configuration.md` by `scripts/make_config_reference.py`.

Layer 0: imports only pydantic and the standard library.
"""

from __future__ import annotations

import datetime
import re
from types import UnionType
from typing import Annotated, Literal, Union, get_args, get_origin

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from .defaults import CHECK_DIRECTIONS, CHECK_LIMIT, DEFAULT_BIN_WIDTH, DEFAULT_SUPERSAMPLE, DEFAULT_TAN_MAX

SOILS = ("loam", "loess", "sand")
"""Kinds of a material that are soils: the skeleton of `muoscene.materials.library`."""
FILE_NAME = re.compile(r'^[^/\\:*?"<>|\x00-\x1f]+$')
"""What a name that goes into the name of a file may hold: no / \\ : * ? " < > | or control characters."""
RUN_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,63}$")
"""A run name: the start of the name of its folder."""


class Model(BaseModel):
    """Base of every model of the configuration: unknown fields refused, types strict, read-only."""

    model_config = ConfigDict(extra="forbid", strict=True, frozen=True, allow_inf_nan=False)


def _field(description: str, default=..., **constraints):
    return Field(default, description=description, **constraints)


Name = Annotated[str, Field(min_length=1)]
Vector2 = Annotated[list[float], Field(min_length=2, max_length=2)]
Vector3 = Annotated[list[float], Field(min_length=3, max_length=3)]


def _no_padding(value: str) -> str:
    if value != value.strip():
        raise ValueError("a name has no spaces at its start or end")
    return value


# ------------------------------------------------------------------ site and materials


class Site(Model):
    """Origin of the world frame (ENU: x east, y north, z up) and the axes of the scene."""

    latitude_deg: float = _field("latitude of the origin, degrees, WGS84")
    longitude_deg: float = _field("longitude of the origin, degrees, WGS84")
    altitude_m: float = _field("altitude of the origin above sea level, m: z = 0 of the world frame")
    scene_azimuth_deg: float = _field(
        "azimuth of the +y axis of the scene from true north, clockwise, degrees; 0: the axes of the"
        " scene are east, north, up",
        0.0,
    )


class Material(Model):
    """A material: a soil by its skeleton, dry density and water content, or a material of the library."""

    kind: Name = _field(
        "`loam`, `loess` or `sand` for a soil; otherwise the name of a material of"
        " `muoscene.materials.library`, such as `concrete` or `standard_rock`"
    )
    dry_density_g_cm3: float | None = _field("dry density of a soil, g/cm3; only for a soil", None)
    water_content_percent: float | None = _field(
        "gravimetric water content of a soil, % of the dry mass; only for a soil", None
    )


# ------------------------------------------------------------------ bodies


class Layer(Model):
    """A horizontal layer of a ground: everything below its top down to the next layer."""

    name: Name = _field("name of the body")
    z_top_m: float = _field("elevation of its top along the axes of the scene, m")
    material: Material = _field("its material")
    density_g_cm3: float | None = _field(
        "bulk density, g/cm3; only for a material that is not a soil, whose density it replaces", None
    )


class Ground(Model):
    """The ground as a cross-section in the x-z plane of the scene, extruded along y."""

    kind: Literal["ground"] = _field("`ground`")
    name: Name = _field("name of the body")
    profile_xz_m: Annotated[list[Vector2], Field(min_length=2)] = _field(
        "the surface: points [x, z] in m with x not decreasing; two points with one x make a vertical"
        " wall. The ground is everything below it"
    )
    z_bottom_m: float = _field("flat bottom of the model, m")
    y_min_m: float = _field("start of the extrusion along y, m")
    y_max_m: float = _field("end of the extrusion along y, m")
    material: Material = _field("material from the surface down to the first layer")
    density_g_cm3: float | None = _field("bulk density, g/cm3; only for a material that is not a soil", None)
    layers: list[Layer] = _field("layers from the top down", [])


class Box(Model):
    """A box along the axes of the scene, by two opposite corners."""

    kind: Literal["box"] = _field("`box`")
    lo_m: Vector3 = _field("lowest corner [x, y, z], m")
    hi_m: Vector3 = _field("highest corner [x, y, z], m")


class Cylinder(Model):
    """A vertical cylinder."""

    kind: Literal["cylinder"] = _field("`cylinder`")
    centre_xy_m: Vector2 = _field("axis [x, y], m")
    z_bottom_m: float = _field("bottom, m")
    z_top_m: float = _field("top, m")
    radius_m: float = _field("radius, m")


class PileGrid(Model):
    """Vertical piles on a rectangular grid, hanging from the underside of a cap."""

    kind: Literal["pile_grid"] = _field("`pile_grid`")
    centre_xy_m: Vector2 = _field("centre of the grid [x, y], m")
    z_top_m: float = _field("top of the piles, m")
    length_m: float = _field("length of a pile, m")
    radius_m: float = _field("radius of a pile, m")
    n_x: int = _field("number of piles along x")
    n_y: int = _field("number of piles along y")
    pitch_x_m: float = _field("distance between the axes of piles along x, m")
    pitch_y_m: float | None = _field("the same along y, m; by default that along x", None)


Shape = Annotated[Box | Cylinder | PileGrid, Field(discriminator="kind")]


class Structure(Model):
    """A structure of one material: boxes, vertical cylinders, grids of piles."""

    kind: Literal["structure"] = _field("`structure`")
    name: Name = _field("name of the body")
    shapes: Annotated[list[Shape], Field(min_length=1)] = _field("its shapes; they may touch, not overlap")
    material: Material = _field("its material")
    density_g_cm3: float | None = _field("bulk density, g/cm3; by default that of the material", None)


class Cut(Model):
    """A niche or an excavation: a box of air that takes precedence over every other body."""

    kind: Literal["cut"] = _field("`cut`")
    name: Name = _field("name of the body")
    lo_m: Vector3 = _field("lowest corner [x, y, z], m")
    hi_m: Vector3 = _field("highest corner [x, y, z], m")


class Anomaly(Model):
    """A sphere inside one body that scales its density by (1 + drho_rel)."""

    kind: Literal["anomaly"] = _field("`anomaly`")
    name: Name = _field("name of the body")
    centre_m: Vector3 = _field("centre [x, y, z], m")
    diameter_m: float = _field("diameter, m")
    drho_rel: float = _field(
        "relative change of density in the scene as built: -1 a void, -0.2 a decompaction"
    )


Body = Annotated[Ground | Structure | Cut | Anomaly, Field(discriminator="kind")]


class Bodies(Model):
    """A scene given as a list of bodies along the axes of the scene."""

    kind: Literal["bodies"] = _field("`bodies`")
    bodies: Annotated[list[Body], Field(min_length=1)] = _field(
        "grounds, structures, cuts and anomalies; a scene may have no ground (structures in the air)"
    )


# ------------------------------------------------------------------ the synthetic canyon


Bank = Literal["left", "right"]


class Brow(Model):
    """The brow of one bank: the edge on top of its wall and how the surface goes on from it."""

    edge_z_m: float = _field("elevation of the edge, the top of the wall, m")
    rise_m: float = _field(
        "the surface rises by this much (falls, if negative) going away from the canyon, m"
    )
    rise_over_m: float = _field("over this distance from the edge, m; 0 for a level brow")


class Brows(Model):
    """The brows of the two banks; left and right as seen looking along +y."""

    left: Brow = _field("brow of the left bank, whose wall is x = 0")
    right: Brow = _field("brow of the right bank, whose wall is x = width_m")


class Pier(Model):
    """A pier on a brow: a pile cap level with the surface and a grid of vertical piles under it."""

    name: Name = _field("the cap is the body `<name> cap`, the piles `<name> piles`")
    bank: Bank = _field("`left` or `right`")
    along_m: float = _field("axis of the pier along the canyon, m")
    distance_m: float = _field("from the wall to the near face of the cap, m")
    cap_m: Vector3 = _field("sizes of the cap: across the canyon, along it, thickness, m")
    piles: Annotated[list[int], Field(min_length=2, max_length=2)] = _field(
        "number of piles across and along the canyon"
    )
    pile_diameter_m: float = _field("diameter of a pile, m")
    pile_length_m: float = _field("length of a pile under the cap, m")
    pile_pitch_m: float = _field("distance between the axes of neighbouring piles, both ways, m")
    material: Material = _field("material of the cap and the piles")
    density_g_cm3: float | None = _field("bulk density, g/cm3; by default that of the material", None)


class CanyonAnomaly(Model):
    """A sphere in the ground of a bank, placed in the terms of the canyon."""

    name: Name = _field("name of the body")
    bank: Bank = _field("`left` or `right`")
    along_m: float = _field("along the canyon, m")
    behind_m: float = _field("behind the wall, m")
    depth_m: float = _field("below the edge of the brow of that bank, m")
    diameter_m: float = _field("diameter, m")
    drho_rel: float = _field(
        "relative change of density in the scene as built: -1 a void, -0.2 a decompaction"
    )


class Canyon(Model):
    """A synthetic canyon between two banks (`muoscene.geometry.canyon`): x across it from the left
    wall, y along it, z up from the edge of the left brow."""

    kind: Literal["canyon"] = _field("`canyon`")
    floor_z_m: float = _field("elevation of the floor of the canyon, m")
    width_m: float = _field("distance between the two vertical walls, m")
    behind_m: float = _field("the model goes this far behind each wall, m")
    half_length_m: float = _field("and this far along the canyon either way, m")
    z_bottom_m: float = _field("and down to here, m")
    niche_m: Vector3 = _field("a niche: its depth into the wall, its width and its height, m")
    standoff_m: float = _field(
        "a detector on pins (`mount: wall`): its centre this far in front of the wall, m"
    )
    brows: Brows = _field("the brows of the two banks")
    soil: Material = _field("the ground from the surface down to the first layer")
    layers: list[Layer] = _field("horizontal layers from the top down, through both banks", [])
    piers: list[Pier] = _field("piers on the brows", [])
    anomalies: list[CanyonAnomaly] = _field("spheres in the ground of the banks", [])


Scene = Annotated[Bodies | Canyon, Field(discriminator="kind")]


class Flux(Model):
    """The flux tables of the detectors: the sea-level reference (GCCLY15) carried up by Mulder."""

    reference_material: Material | None = _field(
        "material whose opacity the tables are entered with; by default the material of the first"
        " ground of the scene (the soil of a canyon). A scene without a ground needs one",
        None,
    )


# ------------------------------------------------------------------ detectors


class Emulsion(Model):
    """A stack of emulsion films at one point (`muoscene.detectors.EmulsionStack`)."""

    kind: Literal["emulsion"] = _field("`emulsion`")
    area_cm2: float = _field("sensitive area a muon along the normal meets, cm2")
    n_films: int = _field("films of a stack, one above the other along the normal")
    tan_max: float = _field("accepted cone: tracks with sqrt(tx^2 + ty^2) up to this")
    efficiency: float = _field("share of the tracks in the cone that are reconstructed, in (0, 1]")


def _moment(value):
    if value is None:
        return None
    if isinstance(value, datetime.date):  # a datetime is a date too
        return value.isoformat()
    try:
        datetime.datetime.fromisoformat(value)
    except ValueError:
        raise ValueError("a date or a time in ISO 8601, such as 2026-10-01 or 2026-10-01T12:00") from None
    return value


class Detector(Model):
    """One detector of a run: where it is, how it is turned, how long it was exposed."""

    name: Name = _field("name of the detector; it goes into the names of files")
    type: Name = _field("one of the names of `detector_types`")
    x_m: float | None = _field("east of the origin of the site, m (ENU)", None)
    y_m: float | None = _field("north of the origin, m (ENU)", None)
    z_m: float | None = _field("up from the origin, m (ENU)", None)
    bank: Bank | None = _field("in a canyon: the wall it stands on, instead of x_m, y_m, z_m", None)
    along_m: float | None = _field("in a canyon: along the canyon, m, positive towards +y", None)
    depth_m: float | None = _field("in a canyon: below the edge of the brow of its bank, m", None)
    mount: Literal["niche", "wall"] | None = _field(
        "in a canyon: `niche`, a niche is cut into the wall there; `wall`, on pins standoff_m in front of it",
        None,
    )
    azimuth_deg: float = _field("azimuth of the normal of the detector from true north, clockwise, degrees")
    tilt_deg: float = _field("angle of the normal from the vertical, degrees: 0 is a horizontal film")
    roll_deg: float = _field("rotation about the normal, degrees", 0.0)
    exposure_days: float | None = _field("length of the exposure, days", None, gt=0)
    exposure_start: datetime.datetime | datetime.date | str | None = _field(
        "start of the exposure: a date or a time in ISO 8601", None
    )
    exposure_end: datetime.datetime | datetime.date | str | None = _field(
        "end of the exposure: a date or a time in ISO 8601", None
    )

    @field_validator("name")
    @classmethod
    def _file_name(cls, value: str) -> str:
        _no_padding(value)
        if not FILE_NAME.match(value):
            raise ValueError('the name of a detector goes into the names of files: no / \\ : * ? " < > |')
        return value

    @field_validator("exposure_start", "exposure_end")
    @classmethod
    def _iso(cls, value):
        return _moment(value)

    @model_validator(mode="after")
    def _one_way(self) -> Detector:
        enu = [v is not None for v in (self.x_m, self.y_m, self.z_m)]
        wall = [v is not None for v in (self.bank, self.along_m, self.depth_m, self.mount)]
        if any(enu) and any(wall):
            raise ValueError("give x_m, y_m and z_m, or bank, along_m, depth_m and mount, not both")
        if not (all(enu) or all(wall)):
            raise ValueError(
                "where it is: give x_m, y_m and z_m, or, in a canyon, bank, along_m, depth_m and mount"
            )
        if self.exposure_days is None and (self.exposure_start is None or self.exposure_end is None):
            raise ValueError(
                "how long it was exposed: give exposure_days, or exposure_start and exposure_end"
            )
        return self

    @property
    def on_a_wall(self) -> bool:
        """Whether it is placed on a wall of a canyon rather than by coordinates."""
        return self.bank is not None


# ------------------------------------------------------------------ the run


class Square(Model):
    """Square bins in the slopes (`DirectionGrid.square`)."""

    kind: Literal["square"] = _field("`square`", "square")
    tan_max: float = _field("half-width of the grid in the slopes", DEFAULT_TAN_MAX)
    bin_width: float = _field("width of a bin in the slopes", DEFAULT_BIN_WIDTH)


class EqualAngle(Model):
    """Bins of equal angle along each axis (`DirectionGrid.equal_angle`)."""

    kind: Literal["equal_angle"] = _field("`equal_angle`")
    tan_max: float = _field("half-width of the grid in the slopes")
    n_bins: int = _field("bins along each axis")


class Edges(Model):
    """Bins given by their edges in the slopes."""

    kind: Literal["edges"] = _field("`edges`")
    tx_edges: Annotated[list[float], Field(min_length=2)] = _field("edges along tx, increasing")
    ty_edges: Annotated[list[float], Field(min_length=2)] = _field("edges along ty, increasing")


Grid = Annotated[Square | EqualAngle | Edges, Field(discriminator="kind")]


class Hypothesis(Model):
    """Densities a map is computed for; bodies it does not name keep those of the scene."""

    name: Name = _field("label of the hypothesis in the maps")
    densities_g_cm3: dict[str, float] = _field(
        "bulk densities of grounds, layers and structures by name, g/cm3", {}
    )
    drho_rel: dict[str, float] = _field(
        "relative density changes of anomalies by name: 0 none, -1 a void", {}
    )


class Run(Model):
    """A run: the site, the scene, the detectors and what is computed for them."""

    name: Name = _field("name of the run; the start of the name of its folder: letters, digits, _ - .")
    site: Site = _field("where the scene is")
    scene: Scene = _field("the bodies of the scene: `kind: bodies` or `kind: canyon`")
    flux: Flux = _field("the flux tables", Flux())
    detector_types: Annotated[dict[str, Emulsion], Field(min_length=1)] = _field(
        "the kinds of detector of the run by name; the lines of `detectors` refer to them"
    )
    detectors: Annotated[list[Detector], Field(min_length=1)] = _field("the detectors, one line each")
    thresholds_gev: Annotated[list[Annotated[float, Field(gt=0)]], Field(min_length=1)] = _field(
        "kinetic energy a muon needs at the detector to leave a track, GeV; one map for each."
        " There is no default"
    )
    undefined: Literal["mask", "refuse"] = _field(
        "what to do with bins the reference flux has no number for: `mask` computes the rest and marks"
        " them, `refuse` refuses the run"
    )
    seed: int = _field("seed of the lines of sight on which the run checks itself against Mulder", ge=0)
    hypotheses: Annotated[list[Hypothesis], Field(min_length=1)] | None = _field(
        "what the maps are computed for; by default the scene as built", None
    )
    grid: Grid = _field("bins in the slopes, the same for every detector", Square())
    supersample: int = _field("sub-samples per side of a bin", DEFAULT_SUPERSAMPLE, ge=1)
    check_directions: int = _field(
        "lines of sight per detector on which the fast path is compared with Mulder; 0 leaves it out",
        CHECK_DIRECTIONS,
        ge=0,
    )
    check_limit: float = _field(
        "largest relative deviation of the fast path from Mulder a run accepts", CHECK_LIMIT, gt=0
    )
    reference_opacity_g_cm2: float = _field(
        "a bin sees open sky when no accepted line of sight has more equivalent opacity than this, g/cm2",
        0.0,
        ge=0,
    )

    @field_validator("name")
    @classmethod
    def _run_name(cls, value: str) -> str:
        if not RUN_NAME.match(value):
            raise ValueError(
                "the name of a run starts the name of its folder: up to 64 letters, digits, _ - . from a"
                " letter or a digit"
            )
        return value


def cross_check(run: Run) -> list[tuple[tuple, str]]:
    """What one field cannot check by itself: (path of the field, message) for every problem."""
    out = []
    names: dict[str, int] = {}
    for i, detector in enumerate(run.detectors):
        if detector.name in names:
            out.append(((("detectors", i, "name")), f"detectors[{names[detector.name]}] has this name too"))
        names.setdefault(detector.name, i)
        if detector.type not in run.detector_types:
            known = ", ".join(sorted(run.detector_types))
            out.append(
                (
                    (("detectors", i, "type")),
                    f"no detector type {detector.type!r}; detector_types has {known}",
                )
            )
        if detector.on_a_wall and run.scene.kind != "canyon":
            out.append(
                (
                    ("detectors", i, "bank"),
                    "bank, along_m, depth_m and mount place a detector on a wall of a"
                    " canyon; in a scene of bodies give x_m, y_m and z_m",
                )
            )
    seen: dict[float, int] = {}
    for k, threshold in enumerate(run.thresholds_gev):
        if threshold in seen:
            out.append((("thresholds_gev", k), f"the same threshold as thresholds_gev[{seen[threshold]}]"))
        seen.setdefault(threshold, k)
    hypotheses: dict[str, int] = {}
    for j, hypothesis in enumerate(run.hypotheses or ()):
        if hypothesis.name in hypotheses:
            out.append(
                (("hypotheses", j, "name"), f"hypotheses[{hypotheses[hypothesis.name]}] has this name too")
            )
        hypotheses.setdefault(hypothesis.name, j)
    return out


def annotation_at(path, data):
    """The annotation of the schema at `path` of a run (keys and indices), choosing the members of
    unions by the `kind` of the data; None where the path leaves the schema."""
    annotation: object = Run
    node = data
    for element in path:
        model = _model(annotation, node)
        if model is not None:
            if not isinstance(element, str) or element not in model.model_fields:
                return None
            annotation = model.model_fields[element].annotation
        else:
            annotation = _item(annotation, element)
            if annotation is None:
                return None
        node = _child(node, element)
    return annotation


def model_at(path, data) -> type[BaseModel] | None:
    """The model of the mapping at `path` of a run; None where there is none."""
    annotation = annotation_at(path, data)
    if annotation is None:
        return None
    node = data
    for element in path:
        node = _child(node, element)
    return _model(annotation, node)


def kinds_at(path, data) -> tuple[str, ...]:
    """The values `kind` may take at `path` of a run; empty where the place has no `kind`."""
    annotation = annotation_at(path, data)
    out = []
    for member in _members(annotation) if annotation is not None else ():
        if isinstance(member, type) and issubclass(member, BaseModel) and "kind" in member.model_fields:
            out.extend(_literals(member.model_fields["kind"].annotation))
    return tuple(out)


def _child(node, element):
    try:
        return node[element]
    except (KeyError, IndexError, TypeError):
        return None


def _unwrap(annotation):
    while True:
        origin = get_origin(annotation)
        if origin is Annotated:
            annotation = get_args(annotation)[0]
            continue
        if origin in (Union, UnionType):
            members = [a for a in get_args(annotation) if a is not type(None)]
            if len(members) == 1:
                annotation = members[0]
                continue
        return annotation


def _members(annotation):
    annotation = _unwrap(annotation)
    if get_origin(annotation) in (Union, UnionType):
        out = []
        for a in get_args(annotation):
            out.extend(_members(a))
        return out
    return [annotation]


def _model(annotation, node):
    """The model the data `node` is validated against under `annotation`, if it is a mapping."""
    members = [m for m in _members(annotation) if isinstance(m, type) and issubclass(m, BaseModel)]
    if not members:
        return None
    if len(members) == 1:
        return members[0]
    kind = node.get("kind") if isinstance(node, dict) else None
    for member in members:
        field = member.model_fields.get("kind")
        if field is not None and kind in _literals(field.annotation):
            return member
    return None


def _literals(annotation):
    return get_args(_unwrap(annotation))


def _item(annotation, element):
    for member in _members(annotation):
        origin = get_origin(member)
        if origin is list and isinstance(element, int):
            return get_args(member)[0]
        if origin is dict and isinstance(element, str):
            return get_args(member)[1]
    return None
