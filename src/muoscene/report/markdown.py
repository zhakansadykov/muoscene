"""report.markdown — the report of a run folder, in Markdown.

What it holds (decided on 28 November 2026, roadmap 0.1-11): the run — its name, its hash, the
versions and the command; where it stands — the reference flux, the cut-off of every flux table,
the transport, what a bin without a number means; the detectors as read — where each is in ENU,
where it looks, how long it was exposed, the body it stands in, its lines of sight and how many
were moved off an edge of a mesh; for every threshold and detector the bins with a number and
why the others have none, the expected tracks and the check of the fast path against Mulder;
what every other hypothesis changes against the first; the figures and the other files of the
folder; how to make the run again.

Not here: the significance (roadmap 0.1-09), the drawings of the scene in plan and in section and
a report in HTML that opens in a browser (0.1-12), which take what is here and add to it.

Layer 5: may import only `muoscene` modules of layer <= 5 (see `muoscene._layers`).
"""

from __future__ import annotations

import json

import numpy as np

WITHOUT = {
    2: "below the cut-off of the reference flux",
    3: "below the lowest elevation of the flux table",
    4: "behind more matter than the flux table holds",
}
"""Why a bin has no number, by its `status` (conventions, "Expected map")."""


def report(computed, *, folder: str, record: dict, files: list[str], figures: list[str]) -> str:
    """The text of `report.md` of a run folder.

    computed   what `muoscene.pipeline.compute` returned
    folder     the name of the run folder
    record     the content of `run.json` (`muoscene.provenance.record`)
    files      the other files of the folder, relative to it
    figures    the figures, relative to the folder
    """
    built = computed.built
    loaded, run = built.loaded, built.run
    lines = []
    if loaded.private:
        lines += [
            "# PRIVATE-SITE",
            "",
            "A run of a configuration of a real object: keep it out of the repository.",
            "",
        ]
    lines += [f"# Run {run.name}", ""]
    packages = record.get("packages", {})
    git = record.get("git")
    commit = "no clone" if not git else f"{git.get('commit')}{' with changes' if git.get('dirty') else ''}"
    lines += [
        f"- folder: `{folder}`",
        f"- made: {record['finished']}, in {record['seconds']} s",
        f"- configuration: `{loaded.sha256}` — files {', '.join(f'`{s.shown}`' for s in loaded.sources)}",
        f"- muoscene {record['muoscene']} ({record['install']['how']}; git: {commit}); Mulder"
        f" {packages.get('mulder')}, Calzone {packages.get('calzone')}, Python {record['python']}",
        f"- command: `{' '.join(record['command'] or ['(from Python)'])}`",
        "",
    ]
    lines += _domain(computed)
    lines += _detectors(computed)
    lines += _maps(computed)
    lines += _hypotheses(computed)
    lines += ["## Figures", ""]
    lines += [f"- [{name.split('/')[-1]}]({name})" for name in figures] or ["None were written."]
    lines += ["", "## Files", ""]
    lines += [f"- `{name}`" for name in files]
    lines += [
        "",
        "## Make it again",
        "",
        "```bash",
        "muoscene plan config/resolved.yaml",
        "```",
        "",
        "gives the same maps, with the same hash of the configuration and another time of creation; "
        "`config/` holds the files as they were given. `run.json` has the versions of every package.",
        "",
    ]
    return "\n".join(lines)


def _domain(computed) -> list[str]:
    run = computed.built.run
    out = [
        "## Where the run stands",
        "",
        "Continuous transport along straight lines of sight (Mulder), scattering not applied; the sea-level"
        " reference flux (GCCLY15) carried up through the atmosphere of the site, which has no muons"
        " below its cut-off. A bin with a line of sight the flux table has no flux for has no number — the"
        " counts are"
        f" missing, never zero; this run {'marks such bins' if run.undefined == 'mask' else 'refuses them'}"
        " (`undefined`). Opacity is that of the matter, weighted to the reference material of the tables;"
        " the tables end at 3e4 g/cm2 and at 14.5 degrees of elevation.",
        "",
        "| Flux table at, m | Cut-off of the reference at the vertical, GeV | Key |",
        "|---|---|---|",
    ]
    for altitude, table in computed.tables.items():
        key = getattr(table, "key", "")
        out.append(f"| {altitude:g} | {float(table.cutoff(1.0, 0.0)):.3f} | `{key[:16]}` |")
    return [*out, ""]


def _detectors(computed) -> list[str]:
    built = computed.built
    out = [
        "## Detectors",
        "",
        "Points in ENU — x east, y north, z up from the origin of the site, m; azimuths from true north,"
        " clockwise; tilt of the normal from the vertical.",
        "",
        "| Detector | Type | x | y | z | Altitude, m | Azimuth | Tilt | Roll | Days | Stands in | Lines of"
        " sight |"
        " Moved off an edge |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for placed in built.detectors:
        x, y, z = placed.position_m
        row, traced = placed.row, computed.traced[placed.name]
        days = f"{placed.exposure_days:g}"
        if placed.exposure:
            days += f" ({placed.exposure['start']} to {placed.exposure['end']})"
        out.append(
            f"| {placed.name} | {row.type} | {x:.2f} | {y:.2f} | {z:.2f} | {built.altitude_m(placed):.1f} |"
            f" {row.azimuth_deg:g} | {row.tilt_deg:g} | {row.roll_deg:g} | {days} | {traced.inside} |"
            f" {traced.n_lines} | {traced.moved} |"
        )
    return [*out, ""]


def _maps(computed) -> list[str]:
    out = ["## Maps", ""]
    for threshold, expected in computed.maps.items():
        first = str(expected["hypothesis"].values[0])
        checks = json.loads(expected.attrs["fast_vs_direct"])
        out += [
            f"### Above {threshold:g} GeV",
            "",
            f"Map `maps/expected_{threshold:g}GeV.nc`; counts under the hypothesis {first}. The fast path is"
            f" compared with Mulder on {expected.attrs['check_directions']} random lines of sight per"
            " detector,"
            f" seed {expected.attrs['check_seed']}; the run is refused above"
            f" {_limit(checks)}.",
            "",
            "| Detector | Bins with a number | Without one, and why | Expected tracks | Fast path against"
            " Mulder |",
            "|---|---|---|---|---|",
        ]
        for name in (str(n) for n in expected["detector"].values):
            status = expected["status"].sel(detector=name, hypothesis=first).values
            counts = np.bincount(status.ravel(), minlength=5)
            accepted = int(status.size - counts[1])
            why = "; ".join(f"{counts[c]} {text}" for c, text in WITHOUT.items() if counts[c]) or "—"
            tracks = float(np.nansum(expected["counts"].sel(detector=name, hypothesis=first).values))
            check = checks[name]
            if check["compared"]:
                against = (
                    f"mean {check['mean'] * 100:+.3f} %, rms {check['rms'] * 100:.3f} %,"
                    f" largest {check['max'] * 100:.3f} % ({check['n_directions']} lines)"
                )
            else:
                against = f"not compared: {check['why']}"
            out.append(f"| {name} | {int(counts[0])} of {accepted} | {why} | {tracks:.4g} | {against} |")
        out.append("")
    return out


def _limit(checks: dict) -> str:
    limits = {c.get("limit") for c in checks.values() if c.get("compared")}
    limits.discard(None)
    return ", ".join(f"{limit * 100:g} %" for limit in sorted(limits)) or "a limit not set"


def _hypotheses(computed) -> list[str]:
    out = []
    for threshold, expected in computed.maps.items():
        names = [str(h) for h in expected["hypothesis"].values]
        if len(names) < 2:
            continue
        if not out:
            out = ["## Hypotheses", ""]
        first, *others = names
        out += [
            f"Above {threshold:g} GeV, against {first}: the tracks each hypothesis adds in the bins with a"
            " number"
            " under both, and the largest change of a bin.",
            "",
            "| Detector | " + " | ".join(others) + " |",
            "|---|" + "---|" * len(others),
        ]
        for name in (str(n) for n in expected["detector"].values):
            cells = []
            base = _counts(expected, name, first)
            for other in others:
                counts = _counts(expected, name, other)
                both = np.isfinite(base) & np.isfinite(counts)
                added = float(np.sum(counts[both] - base[both]))
                with np.errstate(divide="ignore", invalid="ignore"):
                    ratio = np.where(both & (base > 0), counts / base - 1.0, 0.0)
                total = float(np.sum(base[both]))
                share = f"{added / total * 100:+.2f} %" if total > 0 else "—"
                cells.append(f"{added:+.0f} ({share}), largest {float(np.max(np.abs(ratio))) * 100:.1f} %")
            out.append(f"| {name} | " + " | ".join(cells) + " |")
        out.append("")
    return out


def _counts(expected, name: str, hypothesis: str) -> np.ndarray:
    status = expected["status"].sel(detector=name, hypothesis=hypothesis).values
    counts = expected["counts"].sel(detector=name, hypothesis=hypothesis).values
    return np.where(status > 1, np.nan, np.where(status == 1, 0.0, counts))
