"""Orchestration: a configuration of a run to its objects, its check and its maps.

The command-line interface and Python users call the same functions here; `muoscene.cli` only
parses arguments and turns exceptions into messages and exit codes.

    load(path)        the configuration, checked against the schema (`muoscene.config.loader`)
    build(config)     the site, the scene and the detectors in it, without flux tables
    check(config)     `build`, then what can be checked without Mulder computing a flux
    compute(config)   the flux tables and an `ExpectedMap` for every threshold
    plan(config)      `compute`, then a run folder: the configuration, the maps, their figures,
                      a report (`muoscene.provenance`, `muoscene.io.maps`, `muoscene.report`)
    scene_figures     the scene in plan and in section with the detectors (`muoscene.viz.scene`)

Every refusal while building is a `ConfigError` that names the file, the line and the field: the
objects are built by their `from_config` inside `muoscene.config.at`, and a `ValueError` of a
constructor reaches the user with its own text (decided on 28 November 2026, roadmap 0.1-11).
A run the check against Mulder refuses raises `RuntimeError`, as `expected_map` does.

What is done here and not by the objects:
- the place of a detector. In ENU by `x_m`, `y_m`, `z_m`; in a canyon by its bank, the distance
  along the canyon and the depth below the brow, with a niche cut there (`Canyon.niche`) or on
  pins in front of the wall (`Canyon.mount`), turned into ENU by `Site.enu_from_scene`. The
  niches are cut in the order of the detectors and the anomalies of a canyon follow them, as in
  `examples/canyon_demo` before 0.1-11, so that the scene and its numbers are the same;
- one flux table per altitude of a detector (`site altitude + z`), of the reference material:
  `flux.reference_material`, else the material of the first ground, else the soil of a canyon;
- the length of an exposure from its dates (`muoscene.io.tracks` has the rule);
- for every detector, before any flux: its lines of sight through the grid traced as Mulder
  will be given them (`Scene.traced_lines`). That refuses a point outside the scene or on a
  boundary, a line cut by the limits of the model or grazing a face at an edge, and names the
  detector; it also counts the lines moved off an edge of a mesh, which every map records;
- for every detector, what it looks through: its lines of sight scanned once through the scene
  as built, and for every solid body the number of its accepted bins with a line through that
  body, and the number of bins with no line through any — the open sky. Every map records the
  first as `bodies_in_view` (conventions, revision 8; decided on 30 November 2026, roadmap
  0.1-12); `describe` and the report say it in words;
- the attributes of a map that need the configuration: its hash and its name.

Layer 5: may import only `muoscene` modules of layer <= 5 (see `muoscene._layers`).
"""

from __future__ import annotations

import datetime
import json
import math
import pathlib
import re
import time
from dataclasses import dataclass, field

import numpy as np

from . import geometry as G
from . import materials as M
from .config import at
from .config.loader import ConfigError, Loaded, load
from .detectors import DirectionGrid, EmulsionStack, Pose
from .flux import EnergyResponse, MulderTable
from .geometry.pathtable import SOLID as SOLID_KINDS
from .geometry.pathtable import PathTable
from .geometry.primitives import BODIES_FROM_CONFIG
from .io.tracks import _days as exposure_from_dates
from .materials.library import from_config as material_from_config
from .model import Hypothesis, HypothesisSet, Station, expected_map

__all__ = [
    "Built",
    "Checked",
    "Computed",
    "Placed",
    "Planned",
    "build",
    "check",
    "compute",
    "describe",
    "figures",
    "load",
    "plan",
    "scene_figures",
]

CANYON_ROOM = (
    "In a canyon: lower tilt_deg of this detector, or give the model more room (behind_m, half_length_m,"
    " z_bottom_m of the scene)"
)
"""Advice added to a refusal of the limits of the model for a detector on a wall of a canyon."""
UNDEFINED_ADVICE = (
    "In the configuration: raise thresholds_gev, narrow tan_max, or write `undefined: mask` to compute the"
    " rest and mark these bins"
)


@dataclass(frozen=True)
class Placed:
    """A detector of a run in its scene.

    index          its line in `detectors`, from 0
    name           its name
    row            its line of the configuration (`muoscene.config.schema.Detector`)
    kind           its type (`muoscene.config.schema.Emulsion`)
    position_m     its point in ENU, m
    scene_point_m  its point along the axes of the scene, m, when it stands on a wall of a canyon
    pose           its `Pose`
    exposure_days  length of its exposure, days
    exposure       the dates of the exposure as given, or None
    """

    index: int
    name: str
    row: object
    kind: object
    position_m: tuple[float, float, float]
    scene_point_m: tuple[float, float, float] | None
    pose: Pose
    exposure_days: float
    exposure: dict | None

    @property
    def path(self) -> tuple:
        """Its place in the configuration."""
        return ("detectors", self.index)

    def detector(self, threshold_gev: float) -> EmulsionStack:
        """The detector with a threshold of `threshold_gev`, GeV."""
        return EmulsionStack.from_config(self.kind, EnergyResponse.threshold(threshold_gev))


@dataclass(frozen=True)
class Built:
    """The objects of a run, before any flux: the site, the scene and the detectors in it."""

    loaded: Loaded
    site: object
    scene: G.Scene
    canyon: G.Canyon | None
    reference_material: object
    detectors: tuple[Placed, ...]
    hypotheses: HypothesisSet
    grid: DirectionGrid

    @property
    def run(self):
        """The configuration of the run (`muoscene.config.schema.Run`)."""
        return self.loaded.run

    def placed(self, name: str) -> Placed:
        """The detector of that name."""
        for detector in self.detectors:
            if detector.name == name:
                return detector
        raise KeyError(name)

    def altitude_m(self, detector: Placed) -> float:
        """Altitude of a detector above sea level, m: that of its flux table."""
        return self.site.altitude_m + detector.position_m[2]


@dataclass(frozen=True)
class Traced:
    """The lines of sight of one detector as Mulder is given them, and what they look through.

    n_lines    lines of sight
    moved      of them, moved off an edge of a mesh
    inside     the body the detector stands in
    bins       accepted bins
    open_sky   of them, bins with no line of sight through a solid body
    in_view    for every solid body of the scene, the accepted bins with a line through it
    """

    n_lines: int
    moved: int
    inside: str
    bins: int = 0
    open_sky: int = 0
    in_view: dict = field(default_factory=dict)


@dataclass(frozen=True)
class Checked:
    """What `check` found: the objects and, for every detector, its traced lines of sight."""

    built: Built
    traced: dict
    seconds: float
    computed: Computed | None = None


@dataclass(frozen=True)
class Computed:
    """What `compute` gives: the flux tables by altitude and an `ExpectedMap` per threshold, GeV."""

    built: Built
    traced: dict
    tables: dict
    maps: dict
    seconds: float
    check_directions: int = field(default=0)


def _configured(config) -> Loaded:
    return config if isinstance(config, Loaded) else load(config)


def build(config) -> Built:
    """The site, the scene and the detectors of a configuration: a path, or what `load` returned.

    Raises `ConfigError` for anything the objects refuse, at the place of the configuration it
    comes from.
    """
    loaded = _configured(config)
    try:
        return _build(loaded)
    except ValueError as error:
        raise loaded.error_from(error) from None


def _build(loaded: Loaded) -> Built:
    from .site import Site

    run = loaded.run
    with at("site"):
        site = Site.from_config(run.site)
    for name, kind in run.detector_types.items():
        with at("detector_types", name):
            EmulsionStack.from_config(kind, EnergyResponse.threshold(run.thresholds_gev[0]))
    canyon, points, extra = None, {}, []
    if run.scene.kind == "canyon":
        with at("scene"):
            canyon = G.Canyon.from_config(run.scene)
        for i, row in enumerate(run.detectors):
            if not row.on_a_wall:
                continue
            with at("detectors", i):
                try:
                    if row.mount == "niche":
                        cut, points[i] = canyon.niche(f"niche {row.name}", row.bank, row.along_m, row.depth_m)
                        extra.append(cut)
                    else:
                        points[i] = canyon.mount(row.bank, row.along_m, row.depth_m, run.scene.standoff_m)
                except ValueError as error:  # the place names the detector: no "niche A: " or "mount: "
                    text = str(error).removeprefix(f"niche {row.name}: ").removeprefix("mount: ")
                    raise ValueError(text) from None
        for k, anomaly in enumerate(run.scene.anomalies):
            with at("scene", "anomalies", k):
                if not anomaly.diameter_m > 0:
                    with at("diameter_m"):
                        raise ValueError("diameter_m must be positive")
                centre = canyon.point(anomaly.bank, anomaly.along_m, anomaly.depth_m, anomaly.behind_m)
                extra.append(
                    G.Anomaly(anomaly.name, G.Sphere(centre, anomaly.diameter_m / 2), anomaly.drho_rel)
                )
        bodies = canyon.bodies(extra)
    else:
        bodies = []
        for k, body in enumerate(run.scene.bodies):
            with at("scene", "bodies", k):
                bodies.append(BODIES_FROM_CONFIG[body.kind].from_config(body))
    with at("scene"):
        scene = site.scene(bodies)

    placed = []
    for i, row in enumerate(run.detectors):
        with at("detectors", i):
            if row.on_a_wall:
                point = points[i]
                position = tuple(float(v) for v in site.enu_from_scene(point))
            else:
                point, position = None, (float(row.x_m), float(row.y_m), float(row.z_m))
            pose = Pose(position, row.azimuth_deg, row.tilt_deg, row.roll_deg)
            days, dates = exposure_from_dates(row.exposure_start, row.exposure_end, row.exposure_days)
        placed.append(
            Placed(i, row.name, row, run.detector_types[row.type], position, point, pose, float(days), dates)
        )

    if run.hypotheses is None:
        hypotheses = HypothesisSet([Hypothesis.as_built()])
    else:
        items = []
        for j, hypothesis in enumerate(run.hypotheses):
            with at("hypotheses", j):
                items.append(Hypothesis.from_config(hypothesis))
        with at("hypotheses"):
            hypotheses = HypothesisSet(items)
    with at("grid"):
        grid = DirectionGrid.from_config(run.grid)
    reference = _reference_material(run, canyon, bodies, loaded)
    return Built(loaded, site, scene, canyon, reference, tuple(placed), hypotheses, grid)


def _reference_material(run, canyon, bodies, loaded: Loaded):
    if run.flux.reference_material is not None:
        with at("flux", "reference_material"):
            material = material_from_config(run.flux.reference_material)
    elif canyon is not None:
        material = canyon.soil
    else:
        grounds = [body for body in bodies if isinstance(body, G.Ground)]
        if not grounds:
            raise loaded.error(
                ("flux",),
                "a scene without a ground needs flux.reference_material: the material whose opacity the flux"
                " tables are entered with, such as {kind: concrete}",
            )
        material = grounds[0].material
    return material.material if isinstance(material, M.Soil) else material


def trace(built: Built) -> dict:
    """The lines of sight of every detector through the grid as Mulder will be given them.

    Returns a `Traced` by name: the number of lines, how many are moved off an edge of a mesh,
    the body the detector stands in, and what its bins look through — one scan of its lines
    through the scene as built, 0.1 s for 20 000 lines. Raises `ConfigError` at the detector whose
    lines the scene refuses (`Scene.traced_lines`), and at the hypothesis that names a body the scene has not.
    """
    run, site, scene = built.run, built.site, built.scene
    out = {}
    for placed in built.detectors:
        lines = placed.detector(run.thresholds_gev[0]).lines_of_sight(
            placed.pose, built.grid, run.supersample
        )
        if len(lines) == 0:
            raise built.loaded.error(
                placed.path, "no line of sight of the grid is accepted and above the horizon"
            )
        try:
            point = site.scene_from_enu(np.array(placed.position_m))
            _, _, moved = scene.traced_lines(point, site.scene_from_enu(lines.direction))
            inside = str(scene.locate(point))
        except ValueError as error:
            text = str(error)
            if built.canyon is not None and "cross a limit of the model" in text:
                text += f".\n{CANYON_ROOM}"
            if "outside the box of the scene" in text:  # the margin of a scene is not in the configuration
                text = text.split(" m:")[0] + " m, the bodies and 1 m around them: move the detector inside,"
                text += " or extend a body"
            raise built.loaded.error_from(ValueError(text), placed.path) from None
        bins, open_sky, in_view = _in_view(site.scan(scene, placed.position_m, lines.direction), lines)
        out[placed.name] = Traced(len(lines), int(np.count_nonzero(moved)), inside, bins, open_sky, in_view)
    paths = PathTable(
        scene.table_bodies, np.zeros(3), np.array([0.0, 0.0, 1.0]), np.zeros(len(scene.table_bodies))
    )
    try:
        built.hypotheses.check(paths)
    except ValueError as error:
        raise _named_error(built, error) from None
    return out


def _in_view(paths, lines) -> tuple[int, int, dict]:
    """Accepted bins, those that see the open sky, and for every solid body those that look through it."""
    solid = [i for i, body in enumerate(paths.bodies) if body.kind in SOLID_KINDS]
    through = paths.length_m[:, solid] > 0
    bins = np.unique(lines.bin)
    hit = {paths.bodies[i].name: int(np.unique(lines.bin[through[:, k]]).size) for k, i in enumerate(solid)}
    matter = np.unique(lines.bin[through.any(axis=1)]).size if solid else 0
    return int(bins.size), int(bins.size - matter), hit


def check(config, *, flux: bool = False) -> Checked:
    """Check a configuration as far as it can be checked without a run.

    Without `flux`: the schema, every object, the scene through Calzone, where every detector
    stands and its lines of sight (`trace`), the hypotheses against the bodies. Seconds.
    With `flux`: also the flux tables (built and cached, up to a minute or two the first time)
    and the maps without the check against Mulder, which say which bins have no number.
    """
    start = time.perf_counter()
    built = build(config)
    traced = trace(built)
    computed = compute(built, check_directions=0, traced=traced) if flux else None
    return Checked(built, traced, time.perf_counter() - start, computed)


def tables(built: Built) -> dict:
    """The flux table of every altitude of a detector, by altitude in m (`MulderTable`, cached)."""
    out = {}
    for placed in built.detectors:
        altitude = built.altitude_m(placed)
        if altitude not in out:
            try:
                out[altitude] = MulderTable(altitude, built.reference_material)
            except ValueError as error:
                raise built.loaded.error_from(error, placed.path) from None
    return out


def compute(config, *, check_directions: int | None = None, traced: dict | None = None) -> Computed:
    """The maps of a run: a flux table per altitude, an `ExpectedMap` per threshold.

    config             a path, what `load` returned, or what `build` returned
    check_directions   lines of sight per detector of the check against Mulder; by default that of
                       the configuration
    traced             what `trace` returned for this run, to spare tracing again

    The maps carry, besides what `expected_map` writes, the attributes `run_name`,
    `configuration_sha256` (conventions, "Expected map") and `moved_off_edges`, the number of
    lines of sight of every detector moved off an edge of a mesh, as JSON. Raises `ConfigError`
    for what the configuration gets wrong and `RuntimeError` when the check against Mulder
    refuses the run.
    """
    start = time.perf_counter()
    built = config if isinstance(config, Built) else build(config)
    run = built.run
    traced = trace(built) if traced is None else traced
    n_check = run.check_directions if check_directions is None else check_directions
    found = {}
    maps = {}
    for threshold in run.thresholds_gev:
        stations = []
        for placed in built.detectors:
            altitude = built.altitude_m(placed)
            if altitude not in found:  # the flux table of the altitude of the detector
                found.update(_table(built, placed, altitude))
            stations.append(
                Station(
                    placed.name,
                    placed.detector(threshold),
                    placed.pose,
                    found[altitude],
                    placed.exposure_days,
                )
            )
        try:
            expected = expected_map(
                built.site,
                built.scene,
                stations,
                built.grid,
                built.hypotheses,
                rng=np.random.default_rng(run.seed),
                undefined=run.undefined,
                supersample=run.supersample,
                check_directions=n_check,
                check_limit=run.check_limit,
                reference_opacity_g_cm2=run.reference_opacity_g_cm2,
            )
        except ValueError as error:
            raise _named_error(built, error) from None
        expected.attrs["run_name"] = run.name
        expected.attrs["configuration_sha256"] = built.loaded.sha256
        expected.attrs["moved_off_edges"] = json.dumps({name: t.moved for name, t in traced.items()})
        expected.attrs["bodies_in_view"] = json.dumps({name: t.in_view for name, t in traced.items()})
        maps[threshold] = expected
    return Computed(built, traced, found, maps, time.perf_counter() - start, n_check)


STRINGS_FILE = "report_strings.yaml"
"""The name of the copy of a file of strings in `config/` of a run folder."""


@dataclass(frozen=True)
class Planned:
    """What `plan` made: the run folder, what was computed, the files written and the time, s."""

    folder: pathlib.Path
    computed: Computed
    files: tuple
    seconds: float


def plan(config, *, output=None, figures_too: bool = True, echo=None, command=None, strings=None) -> Planned:
    """The maps of a run, their figures and a report, in a new run folder (`muoscene.provenance`).

    config        a path, or what `load` returned
    strings       a file of the texts of the report in another language (`muoscene.report.strings`),
                  or None for English; read before anything is computed
    output        the folder the run folder is made in; by default `runs` of the current folder
    figures_too   whether to draw the figures
    echo          a function given every line to print, such as `print`; the lines also go to
                  `log.txt` of the folder
    command       the command line, for `run.json`

    The folder is made only when the maps are computed: a configuration that is wrong or a run
    that the check against Mulder refuses leaves none. Raises what `compute` raises, and
    `report.strings.StringsError` for a file of strings the report cannot use.

    The report is written twice from one content (`muoscene.report.content`): `report.html`, one
    file with its figures inside that opens in a browser, and `report.md`; the last line printed
    names the first (roadmap 0.1-12).
    """
    from . import provenance
    from .io.maps import write_map
    from .report import content, html, markdown
    from .report.strings import Strings

    started = _now()
    lines: list[str] = []

    def say(*texts: str) -> None:
        for text in texts:
            lines.append(text)
            if echo is not None:
                echo(text)

    texts = strings if isinstance(strings, Strings) else Strings(strings)
    loaded = _configured(config)
    if loaded.private:
        say("This configuration is marked # PRIVATE-SITE: its run folder holds data of a real object.")
    if texts.path is not None and texts.missing:
        say(f"{len(texts.missing)} texts of the report are not in {texts.path.name}: they stay in English.")
    built = build(loaded)
    traced = trace(built)
    checked = Checked(built, traced, 0.0)
    say(
        *describe(checked),
        "",
        "Computing; the first run builds the flux tables and compiles Mulder's tables.",
    )
    computed = compute(built, traced=traced)
    say(*bins_without_a_number(computed))

    base = pathlib.Path.cwd() / "runs" if output is None else pathlib.Path(output)
    folder = provenance.make_folder(base, built.run.name, loaded.sha256, started)
    written = provenance.write_inputs(folder, loaded)
    for threshold, expected in computed.maps.items():
        written.append(write_map(expected, folder / "maps" / f"expected_{threshold:g}GeV.nc"))
    drawn = (
        figures(built.run.name, computed.tables, computed.maps, folder / "figures", built=built)
        if figures_too
        else []
    )
    written += drawn
    if texts.path is not None:  # the texts of the report go with the run, to make it again as it was
        copy = folder / "config" / STRINGS_FILE
        copy.write_bytes(texts.data)
        written.append(copy)
    maps = f"{len(computed.maps)} map{'s' if len(computed.maps) > 1 else ''}"
    say(f"Run folder: {folder}", f"  {maps}, {len(drawn)} figures, report.html, report.md, run.json, log.txt")
    finished = _now()
    record = provenance.record(
        loaded,
        command=command,
        started=started,
        finished=finished,
        tables=computed.tables,
        written=written,
        folder=folder,
    )
    names = sorted(p.relative_to(folder).as_posix() for p in written)
    shown = [n for n in names if not n.startswith("figures/")] + [
        "report.html",
        "report.md",
        "run.json",
        "log.txt",
    ]
    made = content.build(
        computed,
        folder=folder.name,
        record=record,
        files=shown,
        figures=[n for n in names if n.startswith("figures/")],
        strings=texts,
    )
    for name, text in (("report.md", markdown.render(made)), ("report.html", html.render(made, folder))):
        (folder / name).write_text(text, encoding="utf-8", newline="\n")
        written.append(folder / name)
    record = provenance.record(
        loaded,
        command=command,
        started=started,
        finished=_now(),
        tables=computed.tables,
        written=written,
        folder=folder,
    )
    written.append(provenance.write_record(folder, record))
    say(f"Done in {record['seconds']:.1f} s.", f"Open the report: {folder / 'report.html'}")
    log = folder / "log.txt"
    log.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    written.append(log)
    return Planned(folder, computed, tuple(written), record["seconds"])


def _now() -> datetime.datetime:
    return datetime.datetime.now().astimezone()


def _table(built: Built, placed: Placed, altitude: float) -> dict:
    try:
        return {altitude: MulderTable(altitude, built.reference_material)}
    except ValueError as error:
        raise built.loaded.error_from(error, placed.path) from None


def _named_error(built: Built, error: ValueError) -> ConfigError:
    """The place of an error of a map or a hypothesis set: the detector or the hypothesis it names."""
    text = str(error)
    run = built.run
    named = re.match(r"hypothesis '(.+?)': ", text)
    if named and run.hypotheses is not None:
        for j, hypothesis in enumerate(run.hypotheses):
            if hypothesis.name == named.group(1):
                return built.loaded.error_from(error, ("hypotheses", j))
    if "the flux table has no flux" in text and run.undefined == "refuse":
        return built.loaded.error(("undefined",), f"{text}.\n{UNDEFINED_ADVICE}", value=run.undefined)
    for placed in built.detectors:
        if text.startswith(f"{placed.name}: ") or text.startswith(f"{placed.name}, "):
            return built.loaded.error_from(error, placed.path)
    return built.loaded.error_from(error)


def figures(name: str, tables: dict, maps: dict, folder, names=None, *, built: Built | None = None) -> list:
    """Write the figures of a run into `folder` and return their paths.

    name     the name of the run, the start of the name of every file
    tables   the flux tables by altitude, maps the `ExpectedMap` by threshold (`Computed`)
    names    the detectors to draw; by default all of them, and then also the flux of every table
    built    the objects of the run: when given, the plan and the section of its scene come first
             (`scene_figures`)

    For every threshold and detector a sheet of `muoscene.viz.maps.sheet_figure` — counts,
    opacity and transmission under the first hypothesis, the ratio of the counts under each other
    one to it — as `<name>_<detector>_<threshold>GeV.png`, the spaces of the name of the detector
    left out; for every table the flux above the thresholds against the zenith angle
    (`muoscene.viz.curves.flux_figure`), `<name>_flux.png` when there is one table and
    `<name>_flux_<altitude>m.png` otherwise.
    """
    from .viz import curves, style
    from .viz import maps as figure_maps

    folder = pathlib.Path(folder)
    out = [] if built is None else scene_figures(built, folder)
    for threshold, expected in maps.items():
        drawn = [str(d) for d in expected["detector"].values] if names is None else list(names)
        for detector in drawn:
            figure = figure_maps.sheet_figure(expected, detector)
            stem = detector.replace(" ", "")
            out.append(style.save(figure, folder / f"{name}_{stem}_{threshold:g}GeV.png"))
    if names is None:
        responses = [EnergyResponse.threshold(threshold) for threshold in maps]
        for altitude, table in tables.items():
            file = f"{name}_flux.png" if len(tables) == 1 else f"{name}_flux_{altitude:g}m.png"
            out.append(style.save(curves.flux_figure(table, responses), folder / file))
    return out


def markers(built: Built) -> tuple:
    """The detectors of a run as `muoscene.viz.scene` draws them: name, pose and acceptance."""
    from .viz.scene import Marker

    return tuple(Marker(placed.name, placed.pose, placed.kind.tan_max) for placed in built.detectors)


SCENE_VIEWS = ("plan", "section")
"""The drawings of a scene, `<name of the run>_scene_<view>.png`."""
VIEW = "{run}_{detector}_view.png"
"""The drawing of one detector of a run."""


def stem(detector: str) -> str:
    """The name of a detector as the names of its files have it: without its spaces."""
    return detector.replace(" ", "")


def scene_figures(built: Built, folder) -> list:
    """Draw the scene of a run in plan and in section with its detectors into `folder`; returns the paths.

    The files are `<name>_scene_plan.png` and `<name>_scene_section.png`, the whole scene with the
    detectors and their normals, and for every detector `<name>_<detector>_view.png`, the section and
    the plan around it with its cone (`VIEW`; the spaces of the name of the detector left out). They
    are drawn from the scene as built and the poses of the detectors (`muoscene.viz.scene`), and their
    footer names the configuration and, for one marked `# PRIVATE-SITE`, says so. In a canyon the ends
    of the x axis are named by its banks: the left wall is the one at x = 0 (`geometry.canyon`).
    """
    from .provenance import PRIVATE_MARKER
    from .viz import scene, style

    folder = pathlib.Path(folder)
    loaded = built.loaded
    footer = [f"run {built.run.name} · configuration {loaded.sha256[:12]}"]
    if loaded.private:
        footer.insert(0, f"{PRIVATE_MARKER}: a scene of a real object, keep it out of the repository")
    drawn = markers(built)
    out = []
    ends = ("left bank", "right bank") if built.canyon is not None else None
    common = {"title": built.run.name, "footer": footer, "x_ends": ends}
    for view, draw in zip(SCENE_VIEWS, (scene.plan_figure, scene.section_figure), strict=True):
        figure = draw(built.site, built.scene, drawn, **common)
        out.append(style.save(figure, folder / f"{built.run.name}_scene_{view}.png"))
    for placed in built.detectors:
        figure = scene.detector_figure(built.site, built.scene, drawn, placed.name, **common)
        out.append(style.save(figure, folder / VIEW.format(run=built.run.name, detector=stem(placed.name))))
    return out


WITHOUT = {
    2: "below the cut-off of the reference flux",
    3: "below the lowest elevation of the flux table",
    4: "behind more matter than the flux table holds",
}
"""Why a bin has no number, by its `status` (conventions, "Expected map")."""


def bins_without_a_number(computed: Computed) -> list[str]:
    """For every threshold and detector, how many accepted bins have a number and why the others have none."""
    lines = []
    for altitude, table in computed.tables.items():
        cutoff = float(table.cutoff(1.0, 0.0))
        lines.append(
            f"Flux table at {altitude:g} m: cut-off of the reference {cutoff:.3f} GeV at the vertical"
        )
    for threshold, expected in computed.maps.items():
        first = str(expected["hypothesis"].values[0])
        lines.append(f"Above {threshold:g} GeV, hypothesis {first}:")
        for name in expected["detector"].values:
            status = expected["status"].sel(detector=name, hypothesis=first).values
            counts = np.bincount(status.ravel(), minlength=5)
            accepted = int(status.size - counts[1])
            missing = [f"{counts[code]} {why}" for code, why in WITHOUT.items() if counts[code]]
            text = f"; without: {', '.join(missing)}" if missing else ""
            lines.append(f"  {str(name):10} {int(counts[0])} of {accepted} accepted bins have a number{text}")
    return lines


def lowest_elevation_deg(placed: Placed) -> float:
    """Lowest elevation in the cone of a detector, degrees; negative below the horizon."""
    return 90.0 - placed.row.tilt_deg - math.degrees(math.atan(placed.kind.tan_max))


def describe(checked: Checked | Computed) -> list[str]:
    """What was read: the run, the scene and every detector where it stands, as lines of text."""
    built = checked.built
    run, site, loaded = built.run, built.site, built.loaded
    files = ", ".join(source.shown for source in loaded.sources)
    lines = [
        f"Run {run.name}: {files}; configuration {loaded.sha256[:12]}",
        f"Site: {site.latitude_deg:g} N, {site.longitude_deg:g} E, {site.altitude_m:g} m; axes of the scene"
        f" turned {site.scene_azimuth_deg:g} deg from true north",
        f"Scene: {_bodies(built)}",
        "Detectors as read (ENU: x east, y north, z up from the site, m):",
        f"  {'name':10} {'x':>8} {'y':>8} {'z':>8} {'altitude':>9}  {'azimuth':>7} {'tilt':>5}  {'lowest':>7}"
        f"  {'days':>5}  {'in':12} {'lines':>6} {'moved':>5}",
    ]
    for placed in built.detectors:
        x, y, z = placed.position_m
        traced = checked.traced.get(placed.name)
        lowest = lowest_elevation_deg(placed)
        low = f"{lowest:5.0f} deg" if lowest > 0 else "  below 0"
        lines.append(
            f"  {placed.name:10} {x:8.2f} {y:8.2f} {z:8.2f} {built.altitude_m(placed):8.1f}m"
            f"  {placed.row.azimuth_deg:7.1f} {placed.row.tilt_deg:5.1f}  {low}"
            f"  {placed.exposure_days:5.0f}  {traced.inside:12} {traced.n_lines:6d} {traced.moved:5d}"
        )
    lines.append(
        "  (azimuth and tilt of the normal, degrees; lowest: lowest elevation of the cone; moved: lines of"
        " sight moved off an edge of a mesh by a few nanometres)"
    )
    lines.append(
        "What every detector looks through, in bins of its map (a bin may look through several bodies):"
    )
    for placed in built.detectors:
        traced = checked.traced.get(placed.name)
        bodies = sorted(((n, body) for body, n in traced.in_view.items() if n), key=lambda item: -item[0])
        through = ", ".join(f"{body} {n}" for n, body in bodies) or "nothing"
        lines.append(f"  {placed.name:10} {traced.bins} bins: open sky {traced.open_sky}; {through}")
    lines.append(
        f"Hypotheses: {', '.join(built.hypotheses.names)}. Thresholds: "
        f"{', '.join(f'{t:g}' for t in run.thresholds_gev)} GeV; bins without a flux: {run.undefined}"
    )
    return lines


def _bodies(built: Built) -> str:
    names = [body.name for body in built.scene.table_bodies if body.kind != "air"]
    shown = ", ".join(names[:8]) + (f" and {len(names) - 8} more" if len(names) > 8 else "")
    kind = "synthetic canyon" if built.canyon is not None else "bodies"
    return f"{kind}, {len(names)} bod{'y' if len(names) == 1 else 'ies'}: {shown}"
