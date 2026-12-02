"""report.content — what the report of a run says, as a structure that is written out in Markdown and in HTML.

Decided on 30 November 2026 (roadmap 0.1-12): the content of a report is built once, here, from
what the run computed — the maps, `run.json`, the configuration — and `report.markdown` and
`report.html` only write it out, so that the two files say the same thing with the same numbers.
Nothing here computes a number the maps, `run.json` or the configuration do not hold; every
number has its unit; where a number is missing the text says why, in words for a reader who does
not know the code. The texts are those of `report.strings`.

A report is a title, a lead and sections in the order of `SECTIONS`; a section is a title and
blocks — paragraphs, lists, tables, figures, code. A task that adds to the report adds a function
to `SECTIONS` and changes no other section: the comparison of data with a model (roadmap 0.1-16)
and the significance (0.1-09) come that way. Inline, a text may hold `code` and **bold**.

Layer 5: may import only `muoscene` modules of layer <= 5 (see `muoscene._layers`).
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, field

import numpy as np

from ..flux.base import OPACITY_MAX_G_CM2
from ..flux.tables import SIN_ELEVATION
from ..viz.maps import RATIO_LIMITS
from ..viz.style import number
from .strings import Strings


@dataclass(frozen=True)
class Paragraph:
    text: str


@dataclass(frozen=True)
class Items:
    items: tuple[str, ...]


@dataclass(frozen=True)
class Table:
    head: tuple[str, ...]
    rows: tuple[tuple[str, ...], ...]


@dataclass(frozen=True)
class Figure:
    """A figure of the run folder: its path relative to the folder and its caption."""

    path: str
    caption: str


@dataclass(frozen=True)
class Code:
    text: str


@dataclass(frozen=True)
class Note:
    """A remark set apart from the text; `strong` for the mark of a private configuration."""

    text: str
    strong: bool = False


@dataclass(frozen=True)
class Section:
    """A section: its key (its anchor in HTML), its title, its blocks, its level (2, or 3 under another)."""

    key: str
    title: str
    blocks: tuple
    level: int = 2


@dataclass(frozen=True)
class Report:
    title: str
    lead: tuple
    sections: tuple[Section, ...]
    private: bool = False
    language: str = "en"
    contents: str = "Contents"


@dataclass(frozen=True)
class Run:
    """What a section is made from.

    computed  what `muoscene.pipeline.compute` returned
    record    the content of `run.json`
    folder    the name of the run folder
    files     the other files of the folder, relative to it
    figures   the figures written, relative to the folder
    t         the texts (`Strings`)
    """

    computed: object
    record: dict
    folder: str
    files: tuple[str, ...]
    figures: tuple[str, ...]
    t: Strings = field(default_factory=Strings)

    @property
    def built(self):
        return self.computed.built

    @property
    def name(self) -> str:
        return self.built.run.name

    @property
    def maps(self) -> dict:
        return self.computed.maps

    @property
    def first(self) -> str:
        return str(next(iter(self.maps.values()))["hypothesis"].values[0])

    def figure(self, path: str) -> str | None:
        """`path` when that figure was written, else None."""
        return path if path in self.figures else None


def build(computed, *, folder: str, record: dict, files, figures, strings: Strings | None = None) -> Report:
    """The content of the report of a run: what `report.markdown` and `report.html` write out."""
    run = Run(computed, record, folder, tuple(files), tuple(figures), strings or Strings())
    t = run.t
    loaded = run.built.loaded
    lead = []
    if loaded.private:
        lead.append(Note(t("private"), strong=True))
    lead.append(Paragraph(_lead(run)))
    lead.append(Note(t("how_to_read")))
    sections = []
    for function in SECTIONS:
        sections += function(run)
    title = t("title", name=run.name)
    return Report(title, tuple(lead), tuple(sections), loaded.private, t.language, t("contents"))


# ------------------------------------------------------------------ sections


def _lead(run: Run) -> str:
    t = run.t
    n = len(run.built.detectors)
    detectors = t("lead.detectors.one") if n == 1 else t("lead.detectors.many", n=n)
    thresholds = t("lead.thresholds", values=_listed(t, [f"{x:g}" for x in run.maps]))
    names = list(run.built.hypotheses.names)
    hypotheses = (
        t("lead.hypotheses.one")
        if len(names) == 1
        else t("lead.hypotheses.many", n=len(names), names=", ".join(names))
    )
    return t("lead", detectors=detectors, run=run.name, thresholds=thresholds, hypotheses=hypotheses)


def _scene(run: Run) -> list[Section]:
    t, site = run.t, run.built.site
    psi = site.scene_azimuth_deg
    blocks = [
        Paragraph(
            t(
                "scene.site",
                latitude=f"{site.latitude_deg:g}",
                longitude=f"{site.longitude_deg:g}",
                altitude=f"{site.altitude_m:g}",
                psi=f"{psi:g}",
                psi_x=f"{(psi + 90) % 360:g}",
            )
        ),
        Paragraph(t("scene.bodies", bodies=_bodies(run))),
    ]
    drawn = False
    for view in ("plan", "section"):
        path = run.figure(f"figures/{run.name}_scene_{view}.png")
        if path:
            blocks.append(Figure(path, t(f"scene.{view}")))
            drawn = True
    if not drawn:
        blocks.append(Paragraph(t("scene.none")))
    return [Section("scene", t("scene.title"), tuple(blocks))]


def _bodies(run: Run) -> str:
    t = run.t
    out = []
    for body in run.built.scene.table_bodies:
        if body.kind == "air":
            continue
        if body.kind == "anomaly":
            out.append(t("body.anomaly", name=body.name, change=_percent(body.drho_rel, 0), host=body.host))
        elif body.kind == "cut":
            out.append(t("body.cut", name=body.name))
        else:
            kind = t(f"kind.{body.kind}")
            out.append(t("body.solid", name=body.name, kind=kind, density=f"{body.density_g_cm3:.2f}"))
    return ", ".join(out)


def _summary(run: Run) -> list[Section]:
    t = run.t
    threshold, expected = next(iter(run.maps.items()))
    names = [str(h) for h in expected["hypothesis"].values]
    head = [
        t("summary.head.detector"),
        t("summary.head.where"),
        t("summary.head.looks"),
        t("summary.head.days"),
        t("summary.head.tracks", threshold=f"{threshold:g}"),
        t("summary.head.open"),
        *(t("summary.head.change", hypothesis=h) for h in names[1:]),
    ]
    rows = []
    for placed in run.built.detectors:
        seen = _seen(expected, placed.name, run.first)
        cells = [
            placed.name,
            _where_short(run, placed),
            _looks_short(run, placed),
            f"{placed.exposure_days:g}",
            t("summary.tracks", n=number(seen.tracks), defined=seen.defined, accepted=seen.accepted),
            t("summary.open", open=seen.open, accepted=seen.accepted),
        ]
        for h in names[1:]:
            change = _change(expected, placed.name, run.first, h)
            cells.append(_percent(change.largest, 1) if change.largest else "0 %")
        rows.append(tuple(cells))
    blocks = (Paragraph(t("summary.lead", first=run.first)), Table(tuple(head), tuple(rows)))
    return [Section("summary", t("summary.title"), blocks)]


def _detectors(run: Run) -> list[Section]:
    return [_detector(run, placed) for placed in run.built.detectors]


def _detector(run: Run, placed) -> Section:
    t = run.t
    blocks = [Paragraph(t("detector.kind", type=placed.row.type, days=f"{placed.exposure_days:g}"))]
    blocks.append(Paragraph(f"**{t('where.title')}.** " + " ".join(_where(run, placed))))
    blocks.append(Paragraph(f"**{t('looks.title')}.** " + " ".join(_looks(run, placed))))
    stem = placed.name.replace(" ", "")
    view = run.figure(f"figures/{run.name}_{stem}_view.png")
    if view:
        blocks.append(Figure(view, t("looks.view", name=placed.name)))
    blocks.append(Paragraph(f"**{t('sees.title')}.** " + " ".join(_sees(run, placed))))
    sheets = 0
    low, high = RATIO_LIMITS
    for threshold in run.maps:
        path = run.figure(f"figures/{run.name}_{stem}_{threshold:g}GeV.png")
        if path:
            caption = t(
                "sees.sheet",
                name=placed.name,
                threshold=f"{threshold:g}",
                first=run.first,
                low=f"{low:g}",
                high=f"{high:g}",
            )
            blocks.append(Figure(path, caption))
            sheets += 1
    if not sheets:
        blocks.append(Paragraph(t("sees.no_sheet")))
    blocks.append(Paragraph(f"**{t('check.title')}.** {_checked(run, placed)}"))
    return Section(
        f"detector-{_anchor(placed.name)}", t("detector.title", name=placed.name), tuple(blocks), 3
    )


def _where(run: Run, placed) -> list[str]:
    t, row, built = run.t, placed.row, run.built
    out = []
    if row.on_a_wall:
        scene = built.run.scene
        along = "0" if row.along_m == 0 else f"{row.along_m:+g}"
        values = {"bank": t(f"bank.{row.bank}"), "depth": _len(row.depth_m), "along": along}
        if row.mount == "niche":
            niche = scene.niche_m[0]
            out.append(t("where.niche", niche=_len(niche), behind=_len(niche / 2), **values))
        else:
            out.append(t("where.wall", standoff=_len(scene.standoff_m), **values))
    x, y, z = placed.position_m
    out.append(
        t(
            "where.enu",
            east=t("where.east" if x >= 0 else "where.west", d=f"{abs(x):.2f}"),
            north=t("where.north" if y >= 0 else "where.south", d=f"{abs(y):.2f}"),
            up=t("where.up" if z >= 0 else "where.down", d=f"{abs(z):.2f}"),
            x=f"{x:.2f}",
            y=f"{y:.2f}",
            z=f"{z:.2f}",
            altitude=f"{built.altitude_m(placed):.1f}",
            body=run.computed.traced[placed.name].inside,
        )
    )
    surface = _surface(run, placed)
    if surface is not None:
        point = built.site.scene_from_enu(np.array(placed.position_m))
        d = surface - point[2]
        if d > 0:
            out.append(t("where.under", d=_len(d)))
        elif d < 0:
            out.append(t("where.over", d=_len(-d)))
    return out


def _surface(run: Run, placed) -> float | None:
    """Elevation of the surface of a ground above or below a detector, m, in the axes of the scene."""
    from ..geometry import Ground

    point = run.built.site.scene_from_enu(np.array(placed.position_m))
    for ground in (b for b in run.built.scene.bodies if isinstance(b, Ground)):
        inside = ground.x_min_m <= point[0] <= ground.x_max_m and ground.y_min_m <= point[1] <= ground.y_max_m
        if inside:
            value = float(ground.surface_m(np.array([point[0]]))[0])
            if math.isfinite(value):
                return value
    return None


def _where_short(run: Run, placed) -> str:
    t, row = run.t, placed.row
    if row.on_a_wall:
        key = "where.summary.niche" if row.mount == "niche" else "where.summary.wall"
        return t(key, bank=t(f"bank.{row.bank}"), depth=_len(row.depth_m))
    x, y, z = placed.position_m
    return t("where.summary.point", x=f"{x:.2f}", y=f"{y:.2f}", z=f"{z:.2f}")


def _cone(placed) -> tuple[float, float, float]:
    """Half-angle of the cone, its lowest and its highest elevation in the plane of the normal, degrees."""
    half = math.degrees(math.atan(placed.kind.tan_max))
    tilt = placed.row.tilt_deg
    return half, 90.0 - tilt - half, 90.0 - abs(half - tilt)


def _looks(run: Run, placed) -> list[str]:
    t, row = run.t, placed.row
    half, lowest, highest = _cone(placed)
    azimuth = row.azimuth_deg
    out = []
    if row.tilt_deg == 0:
        out.append(t("looks.flat"))
        out.append(t("looks.cone.flat", half=f"{half:.0f}", lowest=f"{max(lowest, 0.0):.0f}"))
    else:
        towards = ""
        if row.on_a_wall:
            normal = run.built.site.scene_from_enu(placed.pose.normal)
            into = normal[0] < 0 if row.bank == "left" else normal[0] > 0
            towards = t("looks.into" if into else "looks.across")
        out.append(
            t(
                "looks.tilted",
                tilt=f"{row.tilt_deg:g}",
                azimuth=f"{azimuth:g}",
                compass=_compass(t, azimuth),
                towards=towards,
            )
        )
        key = "looks.cone.zenith" if half > row.tilt_deg else "looks.cone.side"
        out.append(
            t(
                key,
                half=f"{half:.0f}",
                lowest=f"{max(lowest, 0.0):.0f}",
                highest=f"{highest:.0f}",
                azimuth=f"{azimuth:g}",
            )
        )
    if lowest < 0:
        out.append(t("looks.below", depth=f"{-lowest:.0f}"))
    expected = next(iter(run.maps.values()))
    seen = _seen(expected, placed.name, run.first)
    if seen.open == 0:
        sky = t("looks.open.none")
    elif seen.open == seen.accepted:
        sky = t("looks.open.all")
    else:
        sky = t("looks.open.some", open=seen.open)
    out.append(t("looks.bins", accepted=seen.accepted, open=sky))
    bodies = sorted(((n, body) for body, n in seen.in_view.items() if n), key=lambda item: -item[0])
    if bodies:
        parts = [t("looks.body", body=body, n=n) for n, body in bodies]
        out.append(t("looks.through", bodies=_listed(t, parts)))
    return out


def _looks_short(run: Run, placed) -> str:
    t, row = run.t, placed.row
    if row.tilt_deg == 0:
        return t("looks.summary.flat")
    azimuth = row.azimuth_deg
    return t(
        "looks.summary.tilted", tilt=f"{row.tilt_deg:g}", azimuth=f"{azimuth:g}", compass=_compass(t, azimuth)
    )


def _sees(run: Run, placed) -> list[str]:
    t = run.t
    tracks = []
    for threshold, expected in run.maps.items():
        seen = _seen(expected, placed.name, run.first)
        tracks.append(
            t(
                "sees.tracks.one",
                n=number(seen.tracks),
                threshold=f"{threshold:g}",
                defined=seen.defined,
                accepted=seen.accepted,
            )
        )
    out = [t("sees.tracks", first=run.first, days=f"{placed.exposure_days:g}", tracks=_listed(t, tracks))]
    common = common_directions(run.maps, placed.name, run.first)
    if common is not None:
        n, sums = common
        if n:
            parts = [
                t("sees.common.one", n=number(s), threshold=f"{threshold:g}")
                for threshold, s in zip(run.maps, sums, strict=True)
            ]
            out.append(t("sees.common", n=n, tracks=_listed(t, parts)))
        else:
            out.append(t("sees.common.none"))
    for threshold, expected in run.maps.items():
        for h in [str(x) for x in expected["hypothesis"].values][1:]:
            change = _change(expected, placed.name, run.first, h)
            if change.added == 0 and change.largest == 0:
                out.append(t("sees.nothing", hypothesis=h, threshold=f"{threshold:g}"))
                continue
            out.append(
                t(
                    "sees.change",
                    hypothesis=h,
                    added=f"{change.added:+.0f}",
                    threshold=f"{threshold:g}",
                    share=change.share,
                    largest=_percent(change.largest, 1),
                    azimuth=f"{change.azimuth:.0f}",
                    elevation=f"{change.elevation:.0f}",
                )
            )
    if len(run.built.hypotheses.names) > 1:
        out.append(t("sees.chance"))
    for threshold, expected in run.maps.items():
        seen = _seen(expected, placed.name, run.first)
        if not any(seen.without.values()):
            out.append(t("sees.all", threshold=f"{threshold:g}"))
            continue
        words = {"elevation": f"{_lowest_table_elevation():.1f}", "opacity": number(OPACITY_MAX_G_CM2, 1)}
        given = [(n, t(f"reason.{code}", **words)) for code, n in seen.without.items() if n]
        if len(given) == 1:
            reasons = [given[0][1]]
        else:
            reasons = [t("reason.count", n=n, reason=reason) for n, reason in given]
        out.append(
            t(
                "sees.without",
                threshold=f"{threshold:g}",
                n=sum(seen.without.values()),
                accepted=seen.accepted,
                reasons="; ".join(reasons),
            )
        )
    return out


def _checked(run: Run, placed) -> str:
    t = run.t
    parts, limits, n = [], set(), 0
    for threshold, expected in run.maps.items():
        check = json.loads(expected.attrs["fast_vs_direct"])[placed.name]
        if check.get("compared"):
            n = check["n_directions"]
            parts.append(
                t(
                    "check.one",
                    threshold=f"{threshold:g}",
                    largest=f"{check['max'] * 100:.3f} %",
                    mean=_percent(check["mean"], 3),
                )
            )
            if check.get("limit") is not None:
                limits.add(check["limit"])
        else:
            parts.append(t("check.not", threshold=f"{threshold:g}", why=check.get("why", "")))
    limit = ", ".join(f"{x * 100:g} %" for x in sorted(limits)) or t("tables.no_limit")
    return t("check.done", n=n, results=". ".join(parts), limit=limit) if n else ". ".join(parts) + "."


def _domain(run: Run) -> list[Section]:
    t = run.t
    built = run.built
    items = [
        t("domain.transport"),
        t("domain.reference"),
        t("domain.detector"),
        t(
            "domain.tables",
            elevation=f"{_lowest_table_elevation():.1f}",
            opacity=number(OPACITY_MAX_G_CM2, 1),
        ),
        t("domain.undefined.mask" if built.run.undefined == "mask" else "domain.undefined.refuse"),
    ]
    rows = []
    for altitude, table in run.computed.tables.items():
        key = getattr(table, "key", "")
        rows.append((f"{altitude:g}", f"{float(table.cutoff(1.0, 0.0)):.3f}", f"`{key[:16]}`"))
    head = (t("domain.head.altitude"), t("domain.head.cutoff"), t("domain.head.key"))
    blocks = [Paragraph(t("domain.lead")), Items(tuple(items)), Table(head, tuple(rows))]
    tables = run.computed.tables
    for altitude in tables:
        file = f"{run.name}_flux.png" if len(tables) == 1 else f"{run.name}_flux_{altitude:g}m.png"
        path = run.figure(f"figures/{file}")
        if path:
            blocks.append(Figure(path, t("domain.flux", altitude=f"{altitude:g}")))
    return [Section("domain", t("domain.title"), tuple(blocks))]


def _tables(run: Run) -> list[Section]:
    t, built = run.t, run.built
    head = (
        t("tables.head.detector"),
        t("tables.head.type"),
        "x",
        "y",
        "z",
        t("tables.head.altitude"),
        t("tables.head.azimuth"),
        t("tables.head.tilt"),
        t("tables.head.roll"),
        t("tables.head.days"),
        t("tables.head.in"),
        t("tables.head.lines"),
        t("tables.head.moved"),
    )
    rows = []
    for placed in built.detectors:
        x, y, z = placed.position_m
        row, traced = placed.row, run.computed.traced[placed.name]
        days = f"{placed.exposure_days:g}"
        if placed.exposure:
            days += f" ({placed.exposure['start']} to {placed.exposure['end']})"
        rows.append(
            (
                placed.name,
                row.type,
                f"{x:.2f}",
                f"{y:.2f}",
                f"{z:.2f}",
                f"{built.altitude_m(placed):.1f}",
                f"{row.azimuth_deg:g}",
                f"{row.tilt_deg:g}",
                f"{row.roll_deg:g}",
                days,
                traced.inside,
                f"{traced.n_lines}",
                f"{traced.moved}",
            )
        )
    blocks = [Paragraph(t("tables.detectors")), Table(head, tuple(rows))]
    for threshold, expected in run.maps.items():
        blocks += _map_table(run, threshold, expected)
    for threshold, expected in run.maps.items():
        blocks += _hypotheses_table(run, threshold, expected)
    return [Section("tables", t("tables.title"), tuple(blocks))]


def _map_table(run: Run, threshold: float, expected) -> list:
    t = run.t
    checks = json.loads(expected.attrs["fast_vs_direct"])
    limits = sorted({c["limit"] for c in checks.values() if c.get("compared") and c.get("limit") is not None})
    limit = ", ".join(f"{x * 100:g} %" for x in limits) or t("tables.no_limit")
    lead = t(
        "tables.maps",
        threshold=f"{threshold:g}",
        file=f"maps/expected_{threshold:g}GeV.nc",
        first=run.first,
        n=expected.attrs["check_directions"],
        seed=expected.attrs["check_seed"],
        limit=limit,
    )
    head = (
        t("tables.head.detector"),
        t("tables.head.with"),
        t("tables.head.without"),
        t("tables.head.tracks"),
        t("tables.head.check"),
    )
    rows = []
    for name in (str(n) for n in expected["detector"].values):
        seen = _seen(expected, name, run.first)
        why = "; ".join(f"{n} {t(f'tables.why.{code}')}" for code, n in seen.without.items() if n) or "—"
        check = checks[name]
        if check["compared"]:
            against = t(
                "tables.check",
                mean=_percent(check["mean"], 3),
                rms=f"{check['rms'] * 100:.3f} %",
                largest=f"{check['max'] * 100:.3f} %",
                n=check["n_directions"],
            )
        else:
            against = t("tables.not", why=check["why"])
        rows.append(
            (
                name,
                t("tables.with", n=seen.defined, accepted=seen.accepted),
                why,
                f"{seen.tracks:.4g}",
                against,
            )
        )
    return [Paragraph(lead), Table(head, tuple(rows))]


def _hypotheses_table(run: Run, threshold: float, expected) -> list:
    t = run.t
    names = [str(h) for h in expected["hypothesis"].values]
    if len(names) < 2:
        return []
    first, *others = names
    rows = []
    for name in (str(n) for n in expected["detector"].values):
        cells = [name]
        for other in others:
            change = _change(expected, name, first, other)
            cells.append(
                t(
                    "tables.change",
                    added=f"{change.added:+.0f}",
                    share=change.share,
                    largest=f"{abs(change.largest) * 100:.1f} %",
                )
            )
        rows.append(tuple(cells))
    head = (t("tables.head.detector"), *others)
    return [
        Paragraph(t("tables.hypotheses", threshold=f"{threshold:g}", first=first)),
        Table(head, tuple(rows)),
    ]


def _files(run: Run) -> list[Section]:
    t, record = run.t, run.record
    loaded = run.built.loaded
    packages = record.get("packages", {})
    git = record.get("git")
    if not git:
        commit = t("files.no_clone")
    elif git.get("dirty"):
        commit = t("files.dirty", commit=git.get("commit"))
    else:
        commit = f"{git.get('commit')}"
    command = " ".join(record["command"]) if record.get("command") else t("files.from_python")
    blocks = [
        Paragraph(
            t(
                "files.made",
                folder=run.folder,
                finished=record["finished"],
                seconds=record["seconds"],
                sha=loaded.sha256,
                files=", ".join(f"`{s.shown}`" for s in loaded.sources),
            )
        ),
        Paragraph(
            t(
                "files.versions",
                muoscene=record["muoscene"],
                install=record["install"]["how"],
                git=commit,
                mulder=packages.get("mulder"),
                calzone=packages.get("calzone"),
                python=record["python"],
                command=command,
            )
        ),
        Paragraph(t("files.list")),
        Items(tuple(f"`{name}`" for name in run.files)),
        Paragraph(t("files.figures")),
        Items(tuple(f"`{name}`" for name in run.figures) or (t("files.no_figures"),)),
    ]
    again = (Code("muoscene plan config/resolved.yaml"), Paragraph(t("again.text")))
    return [Section("files", t("files.title"), tuple(blocks)), Section("again", t("again.title"), again)]


SECTIONS = (_scene, _summary, _detectors, _domain, _tables, _files)
"""The sections of a report, in order: each a function of a `Run` that returns a list of `Section`."""


# ------------------------------------------------------------------ numbers of the maps


@dataclass(frozen=True)
class _Map:
    """What the map of one threshold says of one detector under one hypothesis."""

    accepted: int
    defined: int
    without: dict
    tracks: float
    open: int
    in_view: dict


def _seen(expected, name: str, hypothesis: str) -> _Map:
    status = expected["status"].sel(detector=name, hypothesis=hypothesis).values
    counts = np.bincount(status.ravel(), minlength=5)
    return _Map(
        accepted=int(status.size - counts[1]),
        defined=int(counts[0]),
        without={code: int(counts[code]) for code in (2, 3, 4)},
        tracks=float(np.nansum(expected["counts"].sel(detector=name, hypothesis=hypothesis).values)),
        open=int(expected["reference"].sel(detector=name).values.sum()),
        in_view=json.loads(expected.attrs.get("bodies_in_view", "{}")).get(name, {}),
    )


def common_directions(maps: dict, name: str, hypothesis: str) -> tuple[int, list[float]] | None:
    """The directions of a detector with a number above every threshold, and the tracks in them.

    maps   the `ExpectedMap` of every threshold, as `Computed.maps`
    Returns the number of such directions and the sum of the counts in them above each threshold, in
    the order of `maps`; None when every threshold has its numbers in the same directions, and the
    sums of the maps themselves compare. A sum over the directions of one threshold alone does not:
    above a lower threshold a direction can lose its number, and the sum its tracks (0.1-12, review
    of 1 December 2026).
    """
    held = [e["status"].sel(detector=name, hypothesis=hypothesis).values == 0 for e in maps.values()]
    common = np.logical_and.reduce(held)
    if all(np.array_equal(one, common) for one in held):
        return None
    sums = [
        float(np.sum(e["counts"].sel(detector=name, hypothesis=hypothesis).values[common]))
        for e in maps.values()
    ]
    return int(common.sum()), sums


@dataclass(frozen=True)
class _Change:
    added: float
    share: str
    largest: float
    azimuth: float
    elevation: float


def _counts(expected, name: str, hypothesis: str) -> np.ndarray:
    status = expected["status"].sel(detector=name, hypothesis=hypothesis).values
    counts = expected["counts"].sel(detector=name, hypothesis=hypothesis).values
    return np.where(status > 1, np.nan, np.where(status == 1, 0.0, counts))


def _change(expected, name: str, first: str, other: str) -> _Change:
    """What `other` adds to `first` in the bins with a number under both, and its largest change of a bin."""
    base, counts = _counts(expected, name, first), _counts(expected, name, other)
    both = np.isfinite(base) & np.isfinite(counts)
    added = float(np.sum(counts[both] - base[both]))
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(both & (base > 0), counts / base - 1.0, 0.0)
    total = float(np.sum(base[both]))
    share = f"{added / total * 100:+.2f} %" if total > 0 else "—"
    j, i = np.unravel_index(int(np.argmax(np.abs(ratio))), ratio.shape)
    largest = float(ratio[j, i])
    zenith = float(expected["zenith_deg"].sel(detector=name).values[j, i])
    azimuth = float(expected["azimuth_deg"].sel(detector=name).values[j, i])
    return _Change(added, share, largest, azimuth, 90.0 - zenith)


# ------------------------------------------------------------------ words


def _lowest_table_elevation() -> float:
    return math.degrees(math.asin(SIN_ELEVATION[0]))


def _compass(t: Strings, azimuth_deg: float) -> str:
    return t(f"compass.{int(round(azimuth_deg % 360 / 22.5)) % 16}")


def _listed(t: Strings, parts) -> str:
    parts = list(parts)
    if len(parts) <= 1:
        return "".join(parts)
    return t("and", a=", ".join(parts[:-1]), b=parts[-1])


def _len(d: float) -> str:
    return f"{round(d, 2):g}"


def _percent(x: float, digits: int = 2) -> str:
    return f"{x * 100:+.{digits}f} %"


def _anchor(name: str) -> str:
    return "".join(c if c.isalnum() else "-" for c in name).strip("-") or "detector"
