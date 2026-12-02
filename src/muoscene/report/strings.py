"""report.strings — every text of the report of a run, by key, and a file that gives them in another language.

The report says in words what a run computed; its texts are part of the program, checked by the
tests like its messages (roadmap 0.1-12, decided on 30 November 2026). They are in English, as the
rest of the program, and all of them live here, in `ENGLISH`, so that a file can give them in
another language without a change of the code:

    muoscene plan run.yaml --strings report_ru.yaml

A file of strings is YAML: a mapping of keys of `ENGLISH` to texts with the same `{fields}`. A
key it does not know, a field it adds or loses, a value that is not text are refused with the
file and the key; a key it leaves out stays in English, and `plan` says how many. The numbers
are written as the English texts write them, with a point; the labels of the figures stay in
English (decided on 28 November 2026), and so do the names of files, of detectors, of bodies and
of hypotheses, which come from the configuration. The Russian file is kept outside the
repository (decided on 30 November 2026).

Layer 5: may import only `muoscene` modules of layer <= 5 (see `muoscene._layers`).
"""

from __future__ import annotations

import pathlib
import string

ENGLISH = {
    # the head of the report
    "title": "Run {name}",
    "private": "PRIVATE-SITE: a run of a configuration of a real object. Keep this report out of the"
    " repository and send it only to those who may see the object.",
    "lead": "Expected counts of muon tracks for {detectors} in the scene of the configuration `{run}`,"
    " computed by muoscene for {thresholds} and {hypotheses}. These are the numbers of a model, not of a"
    " measurement.",
    "lead.detectors.one": "one detector",
    "lead.detectors.many": "{n} detectors",
    "lead.thresholds": "muons above {values} GeV of kinetic energy at the detector",
    "lead.hypotheses.one": "the scene as built",
    "lead.hypotheses.many": "{n} hypotheses on the densities — {names}; the first is the one the others"
    " are compared with",
    "how_to_read": "Start with the drawings of the scene and the table under them; then every detector"
    " has a section of its own: where it is, where it looks, what it is expected to see and how the"
    " calculation was checked. “How far the numbers hold” says what the model leaves out.",
    "contents": "Contents",
    # the scene
    "scene.title": "The scene",
    "scene.site": "Site: {latitude}° N, {longitude}° E, {altitude} m above sea level. The scene is"
    " described along its own axes: +y points to azimuth {psi}° from true north, +x to azimuth {psi_x}°;"
    " points of detectors are given in ENU — x east, y north, z up from the origin of the site.",
    "body.solid": "{name} ({kind}, {density} g/cm³)",
    "body.cut": "{name} (a cut, air)",
    "body.anomaly": "{name} (a hypothesis: {change} of the density of {host})",
    "kind.ground": "ground",
    "kind.layer": "a layer of the ground",
    "kind.structure": "a structure",
    "scene.bodies": "Bodies: {bodies}.",
    "scene.plan": "The scene from above, with the detectors; the arrows are the horizontal part of their"
    " normals, and the ends of the x axis are named by their azimuth. Detectors that would lie on one"
    " another are drawn aside, each joined to its point by a line. The cone of a detector is on the"
    " drawing of that detector, below.",
    "scene.section": "The scene cut across y and seen along it. The ground is the same at every y; the"
    " other bodies and the detectors are drawn where they are, the normals as seen along y. A dashed grey"
    " circle is a hypothesis of the configuration, not something found.",
    "scene.none": "The scene was not drawn: the run was made with --no-figures.",
    # the summary
    "summary.title": "The detectors at a glance",
    "summary.lead": "Counts under the hypothesis {first}; a direction is a bin of the map of a detector.",
    "summary.head.detector": "Detector",
    "summary.head.where": "Where",
    "summary.head.looks": "Normal",
    "summary.head.days": "Days",
    "summary.head.tracks": "Tracks above {threshold} GeV, in the directions with a number",
    "summary.tracks": "{n} in {defined} of {accepted}",
    "summary.head.open": "Directions of open sky",
    "summary.head.change": "{hypothesis}: largest change of a direction",
    "summary.open": "{open} of {accepted}",
    # where a detector is
    "detector.title": "{name}",
    "detector.kind": "{type}, {days} days",
    "where.title": "Where it is",
    "where.niche": "On the {bank} wall of the canyon, {depth} m below the edge of its brow, at {along} m"
    " along the canyon, in a niche cut {niche} m into the wall: the detector lies {behind} m behind the"
    " face of the wall.",
    "where.wall": "On the {bank} wall of the canyon, {depth} m below the edge of its brow, at {along} m"
    " along the canyon, on pins in front of the wall: the detector hangs {standoff} m in front of it, in"
    " the air of the canyon.",
    "where.enu": "From the origin of the site: {east}, {north}, {up} (x {x} m, y {y} m, z {z} m);"
    " {altitude} m above sea level. It stands in: {body}.",
    "where.east": "{d} m to the east",
    "where.west": "{d} m to the west",
    "where.north": "{d} m to the north",
    "where.south": "{d} m to the south",
    "where.up": "{d} m up",
    "where.down": "{d} m down",
    "where.under": "The surface of the ground is {d} m above it.",
    "where.over": "The ground under it is {d} m below it.",
    "where.summary.niche": "{bank} wall, {depth} m down, niche",
    "where.summary.wall": "{bank} wall, {depth} m down, on pins",
    "where.summary.point": "x {x}, y {y}, z {z} m",
    "bank.left": "left",
    "bank.right": "right",
    # where it looks
    "looks.title": "Where it looks",
    "looks.flat": "The detector is horizontal: its normal points straight up.",
    "looks.tilted": "The detector is tilted by {tilt}°: its normal points {tilt}° away from the vertical"
    " towards azimuth {azimuth}° ({compass}){towards}.",
    "looks.into": ", into the wall it stands on",
    "looks.across": ", away from its wall, across the canyon",
    "looks.cone.flat": "It records muons that arrive within {half}° of the normal: from {lowest}° above"
    " the horizon in every direction up to the zenith.",
    "looks.cone.zenith": "It records muons that arrive within {half}° of the normal: from {lowest}° above"
    " the horizon on the side of azimuth {azimuth}°, over the zenith, to {highest}° above the horizon on"
    " the opposite side.",
    "looks.cone.side": "It records muons that arrive within {half}° of the normal: from {lowest}° to"
    " {highest}° above the horizon on the side of azimuth {azimuth}°; the zenith is outside its cone.",
    "looks.below": "Part of its cone lies below the horizon, down to {depth}°: muons do not come from"
    " there, and those directions are not counted.",
    "looks.bins": "The map divides this cone into {accepted} directions. {open}",
    "looks.open.none": "None of them sees open sky.",
    "looks.open.all": "All of them see open sky: nothing of the scene is in front of the detector.",
    "looks.open.some": "{open} of them see open sky.",
    "looks.through": "Their lines of sight pass through {bodies}.",
    "looks.body": "{body} in {n}",
    "looks.summary.flat": "up",
    "looks.summary.tilted": "{tilt}° towards {azimuth}° ({compass})",
    # what it is expected to see
    "looks.view": "{name}: the section and the plan around it. The cone is the lines of sight it"
    " accepts — in the section seen along y, on the plan where they cross the horizontal plane named"
    " on the drawing; the arrow is its normal. A dashed grey circle is a hypothesis of the configuration.",
    "sees.title": "What it is expected to see",
    "sees.tracks": "Under the hypothesis {first}, in {days} days: {tracks}.",
    "sees.tracks.one": "{n} muon tracks above {threshold} GeV in {defined} of the {accepted} directions",
    "sees.common": "The thresholds do not have a number in the same directions, so these sums are not to be"
    " compared with one another. In the {n} directions with a number above every threshold: {tracks}.",
    "sees.common.one": "{n} above {threshold} GeV",
    "sees.common.none": "The thresholds do not have a number in the same directions, and no direction has"
    " one above every threshold: these sums are not to be compared with one another.",
    "sees.change": "Under the hypothesis {hypothesis}: {added} tracks above {threshold} GeV ({share}), up"
    " to {largest} in one direction, at azimuth {azimuth}°, {elevation}° above the horizon.",
    "sees.nothing": "The hypothesis {hypothesis} changes nothing here above {threshold} GeV.",
    "sees.chance": "This report does not say whether such a change can be told from chance: significance"
    " is not computed in this version.",
    "sees.without": "Above {threshold} GeV {n} of the {accepted} directions have no number: {reasons}."
    " They are left out of the sums, never counted as zero; on the maps they are hatched.",
    "reason.count": "{n} because {reason}",
    "sees.all": "Above {threshold} GeV every direction has a number.",
    "reason.2": "the reference flux of this version holds no muons of that energy there (see “How far the"
    " numbers hold”)",
    "reason.3": "they look lower than {elevation}° above the horizon, where the flux tables end",
    "reason.4": "they look through more than {opacity} g/cm² of matter, beyond the flux tables",
    "sees.sheet": "{name} above {threshold} GeV: expected tracks, opacity and transmission under {first},"
    " and the ratio of the counts under every other hypothesis to them. Each square is one direction,"
    " seen from the sky; the cross is the normal, the circle the zenith, N, E, S, W the compass, the"
    " thick line the horizon. Every ratio of this run is drawn on one scale, {low} to {high}; an arrow"
    " at an end of a colour bar means values beyond it.",
    "sees.no_sheet": "No maps were drawn: the run was made with --no-figures.",
    # the check against Mulder
    "check.title": "How the calculation was checked",
    "check.done": "On {n} directions drawn at random the program repeated the calculation with Mulder,"
    " the muon transport code it is built on. {results}. A run that differs by more than {limit} is"
    " refused.",
    "check.one": "Above {threshold} GeV the fast calculation differs by {largest} at most ({mean} on"
    " average)",
    "check.not": "Above {threshold} GeV the calculation was not compared with Mulder: {why}",
    # how far the numbers hold
    "domain.title": "How far the numbers hold",
    "domain.lead": "The counts are those of a model with these simplifications:",
    "domain.transport": "Muons go along straight lines and lose their energy continuously (Mulder,"
    " continuous mode). Scattering is not applied: it moves a part of the signal of a target of a few"
    " metres out of its direction.",
    "domain.reference": "The flux at the site is the flux at sea level (GCCLY15) carried up through the"
    " atmosphere of the site. At the altitude of a detector it has no muons below a few tenths of a GeV —"
    " the cut-off in the table below. Where a detector would count such muons, that direction has no"
    " number. The flux at the altitude of the site, with electrons and positrons, comes with a later"
    " version.",
    "domain.detector": "A detector counts every muon above its threshold of kinetic energy and none"
    " below, with a constant efficiency; how a real emulsion answers to energy is not known yet.",
    "domain.tables": "The flux tables end at {elevation}° above the horizon and at {opacity} g/cm² of"
    " matter, about 100 m of rock; directions beyond either have no number.",
    "domain.undefined.mask": "Directions without a number are marked in this run and left out of every sum.",
    "domain.undefined.refuse": "This run refuses directions without a number: it would have stopped at one.",
    "domain.head.altitude": "Flux table at, m",
    "domain.head.cutoff": "Cut-off of the reference at the vertical, GeV",
    "domain.head.key": "Key",
    "domain.flux": "The flux above each threshold against the zenith angle at {altitude} m; where it"
    " stops, the table has no number.",
    # the tables
    "tables.title": "All the numbers",
    "tables.detectors": "Detectors as read. Points in ENU — x east, y north, z up from the origin of the"
    " site, m; azimuths from true north, clockwise; tilt of the normal from the vertical.",
    "tables.head.detector": "Detector",
    "tables.head.type": "Type",
    "tables.head.altitude": "Altitude, m",
    "tables.head.azimuth": "Azimuth",
    "tables.head.tilt": "Tilt",
    "tables.head.roll": "Roll",
    "tables.head.days": "Days",
    "tables.head.in": "Stands in",
    "tables.head.lines": "Lines of sight",
    "tables.head.moved": "Moved off an edge",
    "tables.maps": "Above {threshold} GeV: map `{file}`; counts under the hypothesis {first}. The fast"
    " path is compared with Mulder on {n} random lines of sight per detector, seed {seed}; the run is"
    " refused above {limit}.",
    "tables.head.with": "Bins with a number",
    "tables.head.without": "Without one, and why",
    "tables.head.tracks": "Expected tracks",
    "tables.head.check": "Fast path against Mulder",
    "tables.with": "{n} of {accepted}",
    "tables.check": "mean {mean}, rms {rms}, largest {largest} ({n} lines)",
    "tables.not": "not compared: {why}",
    "tables.why.2": "below the cut-off of the reference flux",
    "tables.why.3": "below the lowest elevation of the flux table",
    "tables.why.4": "behind more matter than the flux table holds",
    "tables.hypotheses": "Above {threshold} GeV, against {first}: the tracks each hypothesis adds in the"
    " bins with a number under both, and the largest change of a bin.",
    "tables.change": "{added} ({share}), largest {largest}",
    "tables.no_limit": "a limit not set",
    # files and provenance
    "files.title": "Files and versions",
    "files.made": "Folder `{folder}`, made {finished} in {seconds} s. Configuration `{sha}`: files {files}.",
    "files.versions": "muoscene {muoscene} ({install}; git: {git}); Mulder {mulder}, Calzone {calzone},"
    " Python {python}. Command: `{command}`.",
    "files.no_clone": "no clone",
    "files.dirty": "{commit} with changes",
    "files.from_python": "(from Python)",
    "files.list": "Files of the folder:",
    "files.figures": "Figures:",
    "files.no_figures": "None were drawn.",
    "again.title": "Make it again",
    "again.text": "gives the same maps, with the same hash of the configuration and another time of"
    " creation; `config/` holds the files as they were given. `run.json` has the versions of every"
    " package.",
    # compass
    "compass.0": "north",
    "compass.1": "north-north-east",
    "compass.2": "north-east",
    "compass.3": "east-north-east",
    "compass.4": "east",
    "compass.5": "east-south-east",
    "compass.6": "south-east",
    "compass.7": "south-south-east",
    "compass.8": "south",
    "compass.9": "south-south-west",
    "compass.10": "south-west",
    "compass.11": "west-south-west",
    "compass.12": "west",
    "compass.13": "west-north-west",
    "compass.14": "north-west",
    "compass.15": "north-north-west",
    "and": "{a} and {b}",
}
"""Every text of the report, in English, by its key."""


class StringsError(ValueError):
    """A file of strings the report cannot use."""


def fields(text: str) -> set[str]:
    """The names of the `{fields}` of a text."""
    return {name for _, name, _, _ in string.Formatter().parse(text) if name}


class Strings:
    """The texts of a report: English, or those of a file of strings where it gives them.

    path   a file of strings (YAML), or None for English
    Attributes: `path`, `data` (the bytes of the file), `language` (its key `language`, or "en"),
    `missing` (keys the file leaves out, in English).
    """

    def __init__(self, path=None) -> None:
        self.path = None if path is None else pathlib.Path(path)
        self.texts = dict(ENGLISH)
        self.language = "en"
        self.data = b""
        self.missing: tuple[str, ...] = ()
        if self.path is None:
            return
        import yaml

        try:
            self.data = self.path.read_bytes()
            given = yaml.safe_load(self.data.decode("utf-8-sig"))
        except OSError as error:
            raise StringsError(f"{self.path}: cannot be read: {error.strerror or error}") from None
        except (UnicodeDecodeError, yaml.YAMLError) as error:
            raise StringsError(f"{self.path}: not a YAML file in UTF-8: {error}") from None
        if not isinstance(given, dict):
            raise StringsError(f"{self.path}: a file of strings is a mapping of keys to texts")
        language = given.pop("language", "xx")
        if not isinstance(language, str) or not language.strip():
            raise StringsError(f'{self.path}: "language" is the code of the language, such as ru')
        problems = []
        for key, text in given.items():
            if key not in ENGLISH:
                problems.append(f'"{key}": no such text in the report')
            elif not isinstance(text, str):
                problems.append(f'"{key}": the text must be a string')
            elif fields(text) != fields(ENGLISH[key]):
                want = ", ".join(sorted(f"{{{f}}}" for f in fields(ENGLISH[key]))) or "none"
                problems.append(f'"{key}": the fields of the text must be those of the English one: {want}')
        if problems:
            raise StringsError(f"{self.path}:\n  " + "\n  ".join(problems[:10]))
        self.texts.update(given)
        self.language = language
        self.missing = tuple(key for key in ENGLISH if key not in given)

    def __call__(self, key: str, **values) -> str:
        """The text of `key` with its fields filled in."""
        return self.texts[key].format(**values)
