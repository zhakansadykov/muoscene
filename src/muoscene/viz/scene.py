"""viz.scene — the scene in plan and in section, with the detectors and their fields of view.

What is drawn, decided in roadmap 0.1-12 (`docs/notes/figures.md`, "Scene drawings"):

- Two figures, the plan (x–y) and the section (x–z), in the axes of the scene: the axes the bodies
  are described in, turned about the vertical from ENU by `Site.scene_azimuth_deg`. One metre is
  the same length on both axes of a panel; every panel has a scale bar, and the plan an arrow to
  true north. The section shares its x axis with the plan and is seen looking along +y.
- What is drawn is what Mulder is given: the bodies of the `Scene`, its niches cut and its
  anomalies in place; nothing comes from the configuration. A ground is a profile in the x–z
  plane extruded along y, so its section is the same at every y and is drawn with its layers;
  structures, cuts, anomalies and detectors lie at their own y and are drawn where they are,
  seen along y. The plan shows a ground by its extent, its walls (the vertical steps of its
  profile) and the elevation of its level stretches.
- A model hundreds of metres across and detectors a few metres apart do not fit one panel: a
  figure has an overview of the whole model, with its limits and the frame of the close-up, and a
  close-up of the detectors and of every body but the grounds — unless the close-up would cover
  most of the overview anyway (`CLOSE_UP_SHARE`), and then it has one panel.
- A detector is a marker at its point — a square in a cut, a circle in the air, a diamond inside a
  solid body —, an arrow along its normal and its cone of accepted lines of sight, all computed
  from its `Pose` and the `Site`, never placed by eye. On the plan the cone is drawn where its
  lines of sight cross one horizontal plane, the same for every detector of the figure and named
  on it (`cone_plane_z_m`). In the section the cone is its projection onto the plane of the
  section, and the part of it below the horizon, which a map does not count, is hatched; a cone
  that holds the y axis covers every angle of the section and is left to the plan. The arrows are
  the normal projected onto the panel: as long as `ARROW_SHARE` of its width for a normal in its
  plane, shorter for one out of it.
- Sizes and type are those of `muoscene.viz.style`; labels in English.

The drawn artists carry gids, so that a test reads back what was drawn: "muoscene-detector-<name>",
"muoscene-normal-<name>", "muoscene-cone-<name>", "muoscene-hidden-<name>", "muoscene-body-<name>",
"muoscene-wall", "muoscene-limit", "muoscene-close-up", "muoscene-north", "muoscene-scale".

matplotlib is imported inside the functions.

Layer 5.
"""

from __future__ import annotations

import math
import textwrap
from dataclasses import dataclass

import numpy as np

from .. import __version__
from ..detectors import Pose
from ..geometry import Anomaly, Box, Cut, Ground, Scene, Structure
from ..site import Site
from . import style

CONE_SAMPLES = 720
"""Directions along the edge of a cone that its drawing is made of."""
FAR = 1.0e3
"""A cone that reaches the horizon is drawn out to this many times the size of the view."""
CLOSE_UP_SHARE = 0.6
"""A figure has one panel when its close-up would cover at least this share of the overview."""
PAD_SHARE = 0.2
"""Room around what a close-up holds, as a share of its size on each axis."""
PAD_MIN_M = 2.0
"""... and at least this much, m."""
PLANE_ABOVE_M = 1.0
"""The plane of the cones of a plan lies at least this much above the highest detector, m."""
PLAN_ASPECT = 1.0
SECTION_ASPECT = 0.55
OVERVIEW_ASPECT = (0.12, 1.0)
"""Height over width of the panels: a plan, the close-up of a section, the overview of a section."""
CLUSTER_SHARE = 0.03
"""Detectors closer than this share of the width of a panel get one label."""
GROUND_COLOURS = ("#ece2c9", "#dbc9a3", "#c8af83", "#b39565", "#9d7d4a", "#86693b")
STRUCTURE_COLOUR = "#a3a3a3"
ANOMALY_COLOUR = "#b2182b"
CONE_COLOURS = ("#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#17becf", "#8c564b", "#e377c2")
WHERE = {
    "cut": ("s", "detector in a cut (niche)"),
    "air": ("o", "detector in the air"),
    "solid": ("D", "detector inside a solid body"),
}
"""Marker and legend of a detector by the body its point lies in."""
SOLID_KINDS = ("ground", "layer", "structure", "anomaly")


@dataclass(frozen=True)
class Marker:
    """A detector to draw.

    name      its name, as in a map
    pose      its pose in ENU (`muoscene.detectors.Pose`)
    tan_max   radius of its acceptance in the slopes: the cone of half-angle atan(tan_max)
    """

    name: str
    pose: Pose
    tan_max: float

    def __post_init__(self) -> None:
        if not isinstance(self.name, str) or not self.name.strip():
            raise ValueError("a detector to draw needs a name")
        if not isinstance(self.pose, Pose):
            raise TypeError(f"{self.name}: pose must be a Pose")
        tan_max = self.tan_max
        if (
            isinstance(tan_max, bool)
            or not isinstance(tan_max, int | float)
            or not (math.isfinite(tan_max) and tan_max > 0)
        ):
            raise ValueError(f"{self.name}: tan_max must be a positive number")
        object.__setattr__(self, "tan_max", float(tan_max))


@dataclass(frozen=True)
class Extent:
    """A rectangle of a panel in the axes of the scene, m: `a` along its horizontal axis (x), `b` along
    its vertical one (y on a plan, z in a section)."""

    a: tuple[float, float]
    b: tuple[float, float]

    @property
    def width(self) -> float:
        return self.a[1] - self.a[0]

    @property
    def height(self) -> float:
        return self.b[1] - self.b[0]

    @property
    def area(self) -> float:
        return self.width * self.height

    def padded(self, share: float, least: float) -> Extent:
        """The rectangle grown on every side by `share` of its size on that axis, and at least `least`."""
        da, db = max(share * self.width, least), max(share * self.height, least)
        return Extent((self.a[0] - da, self.a[1] + da), (self.b[0] - db, self.b[1] + db))

    def shaped(self, aspect: float) -> Extent:
        """The rectangle grown about its centre along one axis to a height of `aspect` times its width."""
        if self.height < aspect * self.width:
            mid, half = sum(self.b) / 2, aspect * self.width / 2
            return Extent(self.a, (mid - half, mid + half))
        mid, half = sum(self.a) / 2, self.height / aspect / 2
        return Extent((mid - half, mid + half), self.b)


@dataclass(frozen=True)
class Seen:
    """A detector in the axes of the scene: what its drawing is computed from.

    point_m    its point, m; shape (3,)
    normal     its normal, a unit vector; shape (3,)
    edge       unit directions along the edge of its cone; shape (CONE_SAMPLES, 3)
    where      "cut", "air" or "solid": the kind of body its point lies in
    """

    name: str
    point_m: np.ndarray
    normal: np.ndarray
    edge: np.ndarray
    tan_max: float
    where: str
    colour: str


def seen(site: Site, scene: Scene, markers) -> tuple[Seen, ...]:
    """The detectors to draw in the axes of the scene (`Site.scene_from_enu`), with the body each is in."""
    if not isinstance(site, Site) or not isinstance(scene, Scene):
        raise TypeError("a scene is drawn from a Site and a Scene of it")
    markers = tuple(markers)
    if not all(isinstance(m, Marker) for m in markers):
        raise TypeError("the detectors to draw are Marker objects")
    names = [m.name for m in markers]
    if len(set(names)) != len(names):
        raise ValueError("the detectors to draw have different names")
    kinds = {body.name: body.kind for body in scene.table_bodies}
    t = np.linspace(0.0, 2.0 * np.pi, CONE_SAMPLES, endpoint=False)
    out = []
    for k, m in enumerate(markers):
        point = site.scene_from_enu(np.array(m.pose.position_m, dtype=float))
        normal = site.scene_from_enu(m.pose.normal)
        edge = site.scene_from_enu(m.pose.direction(m.tan_max * np.cos(t), m.tan_max * np.sin(t)))
        kind = kinds[str(scene.locate(point))]
        where = kind if kind in ("cut", "air") else "solid"
        out.append(Seen(m.name, point, normal, edge, m.tan_max, where, CONE_COLOURS[k % len(CONE_COLOURS)]))
    return tuple(out)


# ------------------------------------------------------------------ extents


def _boxes(body) -> list[tuple[np.ndarray, np.ndarray]]:
    """Corners of the boxes that hold a body, m."""
    if isinstance(body, Ground):
        lo = (body.x_min_m, body.y_min_m, body.z_bottom_m)
        hi = (body.x_max_m, body.y_max_m, body.z_max_m)
        return [(np.array(lo), np.array(hi))]
    shapes = body.shapes if isinstance(body, Structure) else (body.shape,)
    return [tuple(np.array(c, dtype=float) for c in shape.aabb()) for shape in shapes]


def _span(boxes, points, axes) -> Extent | None:
    if not boxes and not len(points):
        return None
    los = [lo for lo, _ in boxes] + list(points)
    his = [hi for _, hi in boxes] + list(points)
    lo, hi = np.min(los, axis=0), np.max(his, axis=0)
    i, j = axes
    return Extent((float(lo[i]), float(hi[i])), (float(lo[j]), float(hi[j])))


def extents(scene: Scene, detectors, view: str) -> tuple[Extent, Extent | None]:
    """The overview and the close-up of a figure, in m; the close-up is None when one panel will do.

    scene      the `Scene`
    detectors  what `seen` returned
    view       "plan" or "section"
    """
    if view not in ("plan", "section"):
        raise ValueError('view is "plan" or "section"')
    axes = (0, 1) if view == "plan" else (0, 2)
    points = [d.point_m for d in detectors]
    every = [box for body in scene.bodies for box in _boxes(body)]
    overview = _span(every, points, axes)
    if overview is None:
        raise ValueError("a scene to draw needs a body or a detector")
    overview = overview.padded(0.03, 0.5)
    if view == "plan":
        overview = overview.shaped(PLAN_ASPECT)
    else:
        low, high = OVERVIEW_ASPECT
        aspect = min(max(overview.height / overview.width, low), high)
        overview = overview.shaped(aspect)
    inner = [box for body in scene.bodies if not isinstance(body, Ground) for box in _boxes(body)]
    close = _span(inner, points, axes)
    if close is None:
        return overview, None
    if view == "section":  # the surface of the ground over the close-up: the floor of a canyon, a brow
        heights = [*close.b]
        for ground in (b for b in scene.bodies if isinstance(b, Ground)):
            x = np.linspace(*close.a, 201)
            heights += [h for h in ground.surface_m(x) if np.isfinite(h)]
            heights += [z for px, z in ground.profile_xz_m if close.a[0] <= px <= close.a[1]]
        close = Extent(close.a, (min(heights), max(heights)))
    close = close.padded(PAD_SHARE, PAD_MIN_M).shaped(PLAN_ASPECT if view == "plan" else SECTION_ASPECT)
    if close.area >= CLOSE_UP_SHARE * overview.area:
        return overview, None
    return overview, close


def cone_plane_z_m(scene: Scene, detectors) -> float:
    """Elevation (m) of the plane where a plan draws the cones: the top of the highest solid body, and at
    least `PLANE_ABOVE_M` above the highest detector."""
    tops = [hi[2] for body in scene.bodies if not isinstance(body, Cut) for _, hi in _boxes(body)]
    highest = max((d.point_m[2] for d in detectors), default=-math.inf)
    return float(max([*tops, highest + PLANE_ABOVE_M]))


# ------------------------------------------------------------------ cones


def plan_cone(detector: Seen, plane_z_m: float, far_m: float) -> np.ndarray:
    """Where the edge of the cone of a detector crosses the plane z = `plane_z_m`, m; shape (n, 2).

    A line of sight that never reaches the plane — at or below the horizon — or reaches it farther
    than `far_m` is put `far_m` away along its horizontal direction: the polygon then closes far
    outside the panel, and inside it the drawing is exact.
    """
    p, u = detector.point_m, detector.edge
    rise = plane_z_m - p[2]
    up = u[:, 2] > 1e-12
    with np.errstate(divide="ignore", invalid="ignore"):
        s = np.where(up, rise / np.where(up, u[:, 2], 1.0), np.inf)
        q = p[:2] + s[:, None] * u[:, :2]
    level = np.hypot(u[:, 0], u[:, 1])
    away = p[:2] + far_m * u[:, :2] / np.maximum(level, 1e-300)[:, None]
    distance = np.where(up, s * level, np.inf)
    return np.where((distance > far_m)[:, None], away, q)


def section_angles(detector: Seen) -> tuple[float, float] | None:
    """The angles (radians, from +x towards +z) between which the cone of a detector lies when it is seen
    along y; None when it holds the y axis, and then it covers every angle."""
    n, u = detector.normal, detector.edge
    if abs(n[1]) >= 1.0 / math.sqrt(1.0 + detector.tan_max**2) - 1e-12:
        return None
    centre = math.atan2(n[2], n[0])
    offset = (np.arctan2(u[:, 2], u[:, 0]) - centre + np.pi) % (2.0 * np.pi) - np.pi
    return centre + float(offset.min()), centre + float(offset.max())


def _split(lo: float, hi: float) -> tuple[list, list]:
    """The parts of the angles lo to hi above the horizon (0 to π) and below it."""
    counted = [(max(lo, 0.0), min(hi, np.pi))] if min(hi, np.pi) > max(lo, 0.0) else []
    hidden = []
    if lo < 0.0:
        hidden.append((lo, min(hi, 0.0)))
    if hi > np.pi:
        hidden.append((max(lo, np.pi), hi))
    return counted, hidden


def _wedge(apex, lo: float, hi: float, radius: float) -> np.ndarray:
    angles = np.linspace(lo, hi, max(3, int(math.degrees(hi - lo)) + 2))
    arc = np.column_stack([apex[0] + radius * np.cos(angles), apex[1] + radius * np.sin(angles)])
    return np.vstack([apex, arc])


# ------------------------------------------------------------------ figures


@style.styled
def plan_figure(site: Site, scene: Scene, markers=(), *, title: str = "", footer=(), width="report"):
    """The scene seen from above, with the detectors and where their cones cross one horizontal plane.

    site, scene  the site and its scene (`Site.scene`)
    markers      the detectors, `Marker` objects
    title        the first line above the panels, such as the name of the run
    footer       lines under the panels
    """
    detectors = seen(site, scene, markers)
    overview, close = extents(scene, detectors, "plan")
    plane = cone_plane_z_m(scene, detectors)
    psi = site.scene_azimuth_deg
    header = [
        f"{title} — plan" if title else "Plan",
        f"Axes of the scene, m: +y towards azimuth {psi:g}° from true north, +x towards {(psi + 90) % 360:g}°"
        " · one metre the same length on both axes",
    ]
    if detectors:
        header.append(
            f"Cones: where the lines of sight a detector accepts cross the plane z = {_signed(plane)} m"
            " · arrows: the horizontal part of the normals"
        )
    panels = [overview] if close is None else [overview, close]
    w = style.width_mm(width)
    panel = (w - 8.0) / len(panels)
    handles = _legend(scene, detectors, "plan", plane)
    figure, axes, room = _layout(w, [panel * PLAN_ASPECT], len(panels), handles, header, footer)
    if close is None:
        draw_plan(axes[0], site, scene, detectors, overview, plane_z_m=plane)
    else:
        draw_plan(axes[0], site, scene, detectors, overview, details=False, frame=close)
        axes[0].set_title("the whole model", fontsize=style.FONT_PT)
        draw_plan(axes[1], site, scene, detectors, close, plane_z_m=plane)
        axes[1].set_title("around the detectors", fontsize=style.FONT_PT)
        axes[1].set_ylabel("")
    _finish(figure, room, handles, header, footer)
    return figure


@style.styled
def section_figure(site: Site, scene: Scene, markers=(), *, title: str = "", footer=(), width="report"):
    """The scene cut across y and seen along +y, with the detectors and their cones projected onto the cut.

    Arguments as `plan_figure`.
    """
    detectors = seen(site, scene, markers)
    overview, close = extents(scene, detectors, "section")
    psi = site.scene_azimuth_deg
    header = [
        f"{title} — section" if title else "Section",
        f"Across y of the scene, looking towards azimuth {psi:g}°: +x towards {(psi + 90) % 360:g}°,"
        f" −x towards {(psi + 270) % 360:g}° · z = 0 at {site.altitude_m:g} m above sea level"
        " · one metre the same length on both axes",
        "The ground is the same at every y; structures, cuts, anomalies and detectors are drawn where they"
        " are, seen along y",
    ]
    if detectors:
        header.append(
            "Cones: the lines of sight a detector accepts, seen along y · arrows: the normals, seen along y"
        )
    panels = [overview] if close is None else [overview, close]
    w = style.width_mm(width) - 14.0
    heights = [w * p.height / p.width for p in panels]
    handles = _legend(scene, detectors, "section", None)
    figure, axes, room = _layout(style.width_mm(width), heights, 1, handles, header, footer)
    if close is None:
        draw_section(axes[0], site, scene, detectors, overview)
    else:
        draw_section(axes[0], site, scene, detectors, overview, details=False, frame=close)
        axes[0].set_title("the whole model", fontsize=style.FONT_PT)
        axes[0].set_xlabel("")
        draw_section(axes[1], site, scene, detectors, close)
        axes[1].set_title("around the detectors", fontsize=style.FONT_PT)
    _finish(figure, room, handles, header, footer)
    return figure


def _layout(width_mm: float, heights_mm, columns: int, handles, header, footer):
    """A figure of panels, in a row (`columns` > 1) or in a column, and a row for the legend under them."""
    from .maps import _wrap

    text_mm = 3.6 * sum(len(_wrap(h, width_mm * 0.96, style.FONT_PT)) for h in header)
    text_mm += 2.8 * (len(footer) + 1)
    legend_mm = _legend_mm(handles)
    rows = list(heights_mm) if columns == 1 else [heights_mm[0]]
    ticks_mm = 14.0 * len(rows)
    figure = style.new_figure(width_mm, height_mm=sum(rows) + legend_mm + text_mm + ticks_mm + 6.0)
    grid = figure.add_gridspec(len(rows) + 1, columns, height_ratios=[*rows, legend_mm])
    if columns == 1:
        axes = [figure.add_subplot(grid[k, 0]) for k in range(len(rows))]
    else:
        axes = [figure.add_subplot(grid[0, k]) for k in range(columns)]
    room = figure.add_subplot(grid[len(rows), :])
    room.set_axis_off()
    return figure, axes, room


def _legend_mm(handles) -> float:
    """Height of a legend of two columns, mm."""
    if not handles:
        return 4.0
    half = math.ceil(len(handles) / 2)
    lines = [h.get_label().count("\n") + 1 for h in handles]
    tallest = max(sum(lines[:half]), sum(lines[half:]))
    return 2.6 * tallest + 0.8 * half + 2.0


def _finish(figure, room, handles, header, footer) -> None:
    from .maps import _texts

    if handles:
        room.legend(handles=handles, loc="upper center", ncols=2, fontsize=style.TICK_PT, frameon=False)
    _texts(figure, header, [*footer, f"muoscene {__version__} · the scene as built for Mulder"])


def draw_plan(ax, site, scene, detectors, extent, *, details=True, frame=None, plane_z_m=None):
    """Draw the plan of a scene on an Axes, within `extent`.

    detectors   what `seen` returned
    details     whether to draw the names, the normals, the cones and the elevations of the surface
    frame       an `Extent` to outline, the close-up of an overview
    plane_z_m   the plane of the cones, by default `cone_plane_z_m`
    """
    _frame(ax, extent, "x of the scene, m", "y of the scene, m")
    colours = _colours(scene)
    for body in scene.bodies:
        _plan_body(ax, body, extent, details, colours)
    if frame is not None:
        _outline(ax, frame)
    far = FAR * max(extent.width, extent.height)
    plane = cone_plane_z_m(scene, detectors) if plane_z_m is None else plane_z_m
    for d in detectors:
        if details:
            _cone(ax, plan_cone(d, plane, far), d, f"muoscene-cone-{d.name}")
            horizontal = d.normal[:2]
            if np.hypot(*horizontal) > 0.02:
                _arrow(ax, d.point_m[:2], horizontal, ARROW_SHARE * extent.width, d)
        _marker(ax, d.point_m[:2], d, small=not details)
    if details:
        _labels(ax, [(d, d.point_m[:2], "") for d in detectors], extent)
    _north(ax, extent, site.scene_from_enu(np.array([0.0, 1.0, 0.0]))[:2])
    _scale(ax, extent)


def draw_section(ax, site, scene, detectors, extent, *, details=True, frame=None):
    """Draw the section of a scene across y on an Axes, within `extent`; arguments as `draw_plan`.

    A detector whose cone holds the y axis is drawn without its cone, and its label says to look at the
    plan: seen along y such a cone covers every angle of the section.
    """
    _frame(ax, extent, "x of the scene, m", "z, m")
    colours = _colours(scene)
    for body in scene.bodies:
        _section_body(ax, body, details, colours)
    if frame is not None:
        _outline(ax, frame)
    radius = FAR * max(extent.width, extent.height)
    notes = {}
    for d in detectors:
        apex = d.point_m[[0, 2]]
        if details:
            angles = section_angles(d)
            if angles is None:
                notes[d.name] = " (looks along y: see the plan)"
            else:
                counted, hidden = _split(*angles)
                for k, (a, b) in enumerate(counted):
                    _cone(
                        ax, _wedge(apex, a, b, radius), d, f"muoscene-cone-{d.name}" + (f"-{k}" if k else "")
                    )
                for k, (a, b) in enumerate(hidden):
                    _hidden(
                        ax,
                        _wedge(apex, a, b, radius),
                        d,
                        f"muoscene-hidden-{d.name}" + (f"-{k}" if k else ""),
                    )
            projected = d.normal[[0, 2]]
            if np.hypot(*projected) > 0.02:
                _arrow(ax, apex, projected, ARROW_SHARE * extent.width, d)
        _marker(ax, apex, d, small=not details)
    if details:
        _labels(ax, [(d, d.point_m[[0, 2]], notes.get(d.name, "")) for d in detectors], extent)
    _scale(ax, extent)


# ------------------------------------------------------------------ pieces

ARROW_SHARE = 0.08
"""A normal along the plane of a panel is an arrow this share of its width long; a tilted one, shorter."""


def _colours(scene: Scene) -> dict:
    """The colour of every ground and layer, by name: lighter above."""
    owners = [n for b in scene.bodies if isinstance(b, Ground) for n in (b.name, *(x.name for x in b.layers))]
    return {name: GROUND_COLOURS[k % len(GROUND_COLOURS)] for k, name in enumerate(owners)}


def _walls(ground: Ground) -> list[float]:
    px = [p[0] for p in ground.profile_xz_m]
    return [px[i] for i in range(len(px) - 1) if px[i + 1] == px[i]]


def _material(scene: Scene, part, name: str) -> str:
    info = {b.name: b for b in scene.table_bodies}[name]
    what = getattr(getattr(part, "composition", None), "name", info.material)
    return f"{what}, {info.density_g_cm3:.2f} g/cm³"


def _legend(scene: Scene, detectors, view: str, plane_z_m) -> list:
    """The lines of the legend of a figure: what every colour, line and marker means."""
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    out = []
    grounds = [b for b in scene.bodies if isinstance(b, Ground)]
    colours = _colours(scene)
    for ground in grounds:
        if view == "plan":
            label = f"{ground.name}, seen from above: {_material(scene, ground, ground.name)}"
            out.append(Patch(fc=colours[ground.name], ec="none", label=_wrap(label)))
            continue
        for part in (ground, *ground.layers):
            label = f"{part.name}: {_material(scene, part, part.name)}"
            out.append(Patch(fc=colours[part.name], ec="none", label=_wrap(label)))
    if grounds:
        out.append(Line2D([], [], color="0.2", lw=0.8, ls="-.", label="limit of the model"))
    if view == "plan" and any(_walls(g) for g in grounds):
        out.append(Line2D([], [], color="0.15", lw=1.4, label="wall: a vertical step of the ground"))
    groups: dict = {}
    for body in (b for b in scene.bodies if isinstance(b, Structure)):
        lo = min(box[0][1] for box in _boxes(body))
        hi = max(box[1][1] for box in _boxes(body))
        where = "" if view == "plan" else f" (y {_signed(lo)} to {_signed(hi)} m)"
        groups.setdefault(_material(scene, body, body.name), []).append(body.name + where)
    for material, names in groups.items():
        out.append(
            Patch(fc=STRUCTURE_COLOUR, ec="0.25", lw=0.4, label=_wrap(f"{', '.join(names)}: {material}"))
        )
    if any(isinstance(b, Cut) for b in scene.bodies):
        out.append(Patch(fc="white", ec="0.3", lw=0.4, label="cut, a niche: air"))
    anomalies = [b for b in scene.bodies if isinstance(b, Anomaly)]
    if anomalies:
        parts = ", ".join(f"{a.name} {_percent(a.drho_rel)}" for a in anomalies)
        out.append(
            Line2D(
                [],
                [],
                color=ANOMALY_COLOUR,
                lw=0.9,
                ls="--",
                label=_wrap(f"anomaly, change of density: {parts}"),
            )
        )
    for where in WHERE:
        if any(d.where == where for d in detectors):
            shape, label = WHERE[where]
            out.append(
                Line2D(
                    [], [], ls="none", marker=shape, ms=4.5, mfc="white", mec="black", mew=0.5, label=label
                )
            )
    if detectors:
        cone = (
            f"cone: where the lines of sight of a detector cross z = {_signed(plane_z_m)} m"
            if view == "plan"
            else "cone: the lines of sight a detector accepts, seen along y"
        )
        out.append(Patch(fc="0.5", alpha=0.3, ec="0.3", lw=0.6, label=_wrap(cone)))
    if view == "section" and any(
        (angles := section_angles(d)) is not None and _split(*angles)[1] for d in detectors
    ):
        out.append(
            Patch(fc="none", ec="0.3", lw=0.4, hatch="////", label="cone below the horizon: not counted")
        )
    return out


def _wrap(text: str) -> str:
    return "\n".join(textwrap.wrap(text, 52))


def _signed(z: float) -> str:
    text = f"{z:+.1f}".replace("-", "−")
    return "0" if text in ("+0.0", "−0.0") else text.removesuffix(".0")


def _percent(value: float) -> str:
    return f"{value * 100:+.0f} %".replace("-", "−")


def _frame(ax, extent: Extent, xlabel: str, ylabel: str) -> None:
    ax.set_xlim(*extent.a)
    ax.set_ylim(*extent.b)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_facecolor("white")


def _plan_body(ax, body, extent: Extent, details: bool, colours: dict) -> None:
    from matplotlib.patches import Circle, Rectangle

    gid = f"muoscene-body-{body.name}"
    if isinstance(body, Ground):
        lo, hi = (body.x_min_m, body.y_min_m), (body.x_max_m, body.y_max_m)
        size = (hi[0] - lo[0], hi[1] - lo[1])
        ax.add_patch(Rectangle(lo, *size, fc=colours[body.name], ec="none", zorder=1, gid=gid))
        ax.add_patch(
            Rectangle(lo, *size, fc="none", ec="0.2", lw=0.8, ls="-.", zorder=2, gid="muoscene-limit")
        )
        for x in _walls(body):
            ax.plot([x, x], [lo[1], hi[1]], color="0.15", lw=1.4, zorder=2, gid="muoscene-wall")
        if details:
            _surface_labels(ax, body, extent)
        return
    if isinstance(body, Structure):
        for shape in body.shapes:
            if isinstance(shape, Box):
                (x0, y0, _), (x1, y1, _) = shape.lo_m, shape.hi_m
                patch = Rectangle((x0, y0), x1 - x0, y1 - y0)
            else:
                patch = Circle(shape.centre_xy_m, shape.radius_m)
            patch.set(fc=STRUCTURE_COLOUR, ec="0.25", lw=0.4, zorder=3, gid=gid)
            ax.add_patch(patch)
    elif isinstance(body, Cut):
        (x0, y0, _), (x1, y1, _) = body.shape.lo_m, body.shape.hi_m
        ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fc="white", ec="0.3", lw=0.4, zorder=4, gid=gid))
    elif isinstance(body, Anomaly):
        _anomaly(ax, body, body.shape.centre_m[:2], details)


def _surface_labels(ax, ground: Ground, extent: Extent) -> None:
    """The elevation of every stretch of the surface wider than 12 % of the panel, at its top."""
    px = [p[0] for p in ground.profile_xz_m]
    pz = [p[1] for p in ground.profile_xz_m]
    for i in range(len(px) - 1):
        if px[i + 1] == px[i]:
            continue
        a, b = max(px[i], extent.a[0]), min(px[i + 1], extent.a[1])
        if b - a <= 0.12 * extent.width:
            continue
        slope = (pz[i + 1] - pz[i]) / (px[i + 1] - px[i])
        za, zb = pz[i] + slope * (a - px[i]), pz[i] + slope * (b - px[i])
        text = (
            f"surface {_signed(za)} m" if abs(zb - za) < 1e-9 else f"surface {_signed(za)} to {_signed(zb)} m"
        )
        ax.text(
            (a + b) / 2,
            extent.b[1] - 0.04 * extent.height,
            text,
            ha="center",
            va="top",
            fontsize=style.TICK_PT,
            color="0.25",
            zorder=11,
            gid="muoscene-surface-label",
            clip_on=True,
        )


def _section_body(ax, body, details: bool, colours: dict) -> None:
    from matplotlib.patches import Polygon, Rectangle

    gid = f"muoscene-body-{body.name}"
    if isinstance(body, Ground):
        for piece in body.pieces():
            ax.add_patch(
                Polygon(
                    np.array(piece.shape.polygon_xz_m),
                    closed=True,
                    fc=colours[piece.owner],
                    ec="none",
                    zorder=1,
                    gid=f"muoscene-body-{piece.owner}",
                )
            )
        x0, x1 = body.x_min_m, body.x_max_m
        z0, z1 = float(body.surface_m(np.array([x0]))[0]), float(body.surface_m(np.array([x1]))[0])
        bottom = body.z_bottom_m
        ax.plot(
            [x0, x0, x1, x1],
            [z0, bottom, bottom, z1],
            color="0.2",
            lw=0.8,
            ls="-.",
            zorder=2,
            gid="muoscene-limit",
        )
        profile = np.array(body.profile_xz_m)
        ax.plot(
            profile[:, 0], profile[:, 1], color="0.15", lw=0.8, zorder=2, gid=f"muoscene-surface-{body.name}"
        )
        return
    if isinstance(body, Structure):
        for shape in body.shapes:
            if isinstance(shape, Box):
                (x0, _, z0), (x1, _, z1) = shape.lo_m, shape.hi_m
            else:
                (cx, _), r = shape.centre_xy_m, shape.radius_m
                x0, x1, z0, z1 = cx - r, cx + r, shape.z_bottom_m, shape.z_top_m
            ax.add_patch(
                Rectangle(
                    (x0, z0), x1 - x0, z1 - z0, fc=STRUCTURE_COLOUR, ec="0.25", lw=0.4, zorder=3, gid=gid
                )
            )
    elif isinstance(body, Cut):
        (x0, _, z0), (x1, _, z1) = body.shape.lo_m, body.shape.hi_m
        ax.add_patch(Rectangle((x0, z0), x1 - x0, z1 - z0, fc="white", ec="0.3", lw=0.4, zorder=4, gid=gid))
    elif isinstance(body, Anomaly):
        c = body.shape.centre_m
        _anomaly(ax, body, (c[0], c[2]), details)


def _anomaly(ax, body, centre, details: bool) -> None:
    from matplotlib.patches import Circle

    r = body.shape.radius_m
    ax.add_patch(
        Circle(
            centre,
            r,
            fc="none",
            ec=ANOMALY_COLOUR,
            lw=0.9,
            ls="--",
            zorder=5,
            gid=f"muoscene-body-{body.name}",
        )
    )
    if details:
        ax.annotate(
            body.name,
            (centre[0], centre[1] + r),
            xytext=(0, 2),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=style.TICK_PT,
            color=ANOMALY_COLOUR,
            zorder=11,
        )


def _cone(ax, polygon, d: Seen, gid: str) -> None:
    from matplotlib.patches import Polygon

    ax.add_patch(Polygon(polygon, closed=True, fc=d.colour, alpha=0.10, ec="none", zorder=6, gid=gid))
    ax.add_patch(Polygon(polygon, closed=True, fc="none", ec=d.colour, lw=0.6, zorder=6, gid=gid + "-edge"))


def _hidden(ax, polygon, d: Seen, gid: str) -> None:
    from matplotlib.patches import Polygon

    ax.add_patch(
        Polygon(polygon, closed=True, fc="none", ec=d.colour, lw=0.4, hatch="////", zorder=6, gid=gid)
    )


def _arrow(ax, base, projected, length: float, d: Seen) -> None:
    """An arrow along the projection of a normal: as long as `length` for a normal in the plane."""
    tip = np.asarray(base, dtype=float) + length * np.asarray(projected, dtype=float)
    ax.annotate(
        "",
        xy=tuple(tip),
        xytext=tuple(base),
        zorder=8,
        gid=f"muoscene-normal-{d.name}",
        arrowprops={"arrowstyle": "-|>", "color": d.colour, "lw": 1.0, "shrinkA": 0, "shrinkB": 0},
    )


def _marker(ax, point, d: Seen, small: bool) -> None:
    shape, _ = WHERE[d.where]
    ax.plot(
        [point[0]],
        [point[1]],
        shape,
        ms=2.5 if small else 4.5,
        mfc=d.colour,
        mec="black",
        mew=0.5,
        zorder=9,
        gid=f"muoscene-detector-{d.name}",
    )


def _labels(ax, placed, extent: Extent) -> None:
    """One label for every group of detectors closer than `CLUSTER_SHARE` of the width of the panel."""
    groups: list[list] = []
    for d, point, note in placed:
        for group in groups:
            if np.hypot(*(np.asarray(point) - group[0][1])) < CLUSTER_SHARE * extent.width:
                group.append((d, np.asarray(point), note))
                break
        else:
            groups.append([(d, np.asarray(point), note)])
    groups.sort(key=lambda group: (group[0][1][0], group[0][1][1]))
    for k, group in enumerate(groups):  # below and above in turn, from left to right: no two collide
        names = [d.name for d, _, _ in group]
        colour = group[0][0].colour if len(group) == 1 else "black"
        ax.annotate(
            ", ".join(d.name + note for d, _, note in group),
            tuple(group[0][1]),
            xytext=(5, -9) if k % 2 == 0 else (5, 4),
            textcoords="offset points",
            fontsize=style.TICK_PT,
            fontweight="bold",
            color=colour,
            zorder=10,
            gid="muoscene-label-" + ",".join(names),
            bbox={"boxstyle": "round,pad=0.1", "fc": "white", "ec": "none", "alpha": 0.7},
        )


def _outline(ax, frame: Extent) -> None:
    from matplotlib.patches import Rectangle

    corner = (frame.a[0], frame.b[0])
    ax.add_patch(
        Rectangle(
            corner,
            frame.width,
            frame.height,
            fc="none",
            ec="black",
            lw=0.8,
            ls="--",
            zorder=12,
            gid="muoscene-close-up",
        )
    )


def nice_length(span: float) -> float:
    """A round length (1, 2 or 5 times a power of ten) at most a fifth of `span`, m."""
    target = span / 5.0
    power = 10.0 ** math.floor(math.log10(target))
    return max(f * power for f in (1.0, 2.0, 5.0) if f * power <= target)


def _scale(ax, extent: Extent) -> None:
    length = nice_length(extent.width)
    x0, y0 = extent.a[0] + 0.04 * extent.width, extent.b[0] + 0.05 * extent.height
    ax.plot(
        [x0, x0 + length],
        [y0, y0],
        color="black",
        lw=2.0,
        solid_capstyle="butt",
        zorder=12,
        gid="muoscene-scale",
    )
    ax.text(
        x0 + length / 2,
        y0 + 0.015 * extent.height,
        f"{length:g} m",
        ha="center",
        va="bottom",
        fontsize=style.TICK_PT,
        zorder=12,
        gid="muoscene-scale-text",
        bbox={"boxstyle": "round,pad=0.1", "fc": "white", "ec": "none"},
    )


def _north(ax, extent: Extent, north) -> None:
    """An arrow to true north in the lower right corner of a plan."""
    north = np.asarray(north, dtype=float) / np.hypot(*north)
    length = 0.1 * min(extent.width, extent.height)
    centre = np.array([extent.a[1] - 0.09 * extent.width, extent.b[0] + 0.12 * extent.height])
    base, tip = centre - north * length / 2, centre + north * length / 2
    ax.annotate(
        "",
        xy=tuple(tip),
        xytext=tuple(base),
        zorder=12,
        gid="muoscene-north",
        arrowprops={"arrowstyle": "-|>", "color": "black", "lw": 1.0, "shrinkA": 0, "shrinkB": 0},
    )
    ax.annotate(
        "N",
        tuple(tip),
        xytext=tuple(6 * north),
        textcoords="offset points",
        ha="center",
        va="center",
        fontsize=style.FONT_PT,
        fontweight="bold",
        zorder=12,
    )
