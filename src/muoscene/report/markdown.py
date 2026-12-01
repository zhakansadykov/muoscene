"""report.markdown — the report of a run folder, in Markdown: `report.md`.

The content is built by `report.content` (decided on 30 November 2026, roadmap 0.1-12) and written
out here; `report.html` writes the same content for a browser, so that the two files hold the same
numbers. `report.md` stays in the run folder beside it: it reads in a terminal and in an editor,
and two runs are compared with `diff`.

What a report holds (roadmap 0.1-11, 0.1-12): the run and what was computed; the scene in plan and
in section; the detectors at a glance; for every detector where it is, where it looks, what it
looks through, what it is expected to see above every threshold and under every hypothesis, which
directions have no number and why, and the check against Mulder; how far the numbers hold; all
the numbers in tables; the files and versions; how to make the run again. Not here: the
significance (roadmap 0.1-09) and the comparison with data (0.1-16), which add their sections to
`report.content.SECTIONS`.

A configuration marked `# PRIVATE-SITE` gives a report whose first line is that marker.

Layer 5: may import only `muoscene` modules of layer <= 5 (see `muoscene._layers`).
"""

from __future__ import annotations

from . import content as C

PRIVATE_MARKER = "# PRIVATE-SITE"


def report(computed, *, folder: str, record: dict, files, figures, strings=None) -> str:
    """The text of `report.md` of a run folder.

    computed   what `muoscene.pipeline.compute` returned
    folder     the name of the run folder
    record     the content of `run.json` (`muoscene.provenance.record`)
    files      the other files of the folder, relative to it
    figures    the figures, relative to the folder
    strings    the texts (`report.strings.Strings`); English by default
    """
    built = C.build(computed, folder=folder, record=record, files=files, figures=figures, strings=strings)
    return render(built)


def render(report: C.Report) -> str:
    """A report in Markdown."""
    lines = [PRIVATE_MARKER, ""] if report.private else []
    lines += [f"# {report.title}", ""]
    for block in report.lead:
        lines += _block(block)
    for section in report.sections:
        lines += [f"{'#' * section.level} {section.title}", ""]
        for block in section.blocks:
            lines += _block(block)
    return "\n".join(lines)


def _cell(text: str) -> str:
    return text.replace("|", "\\|").replace("\n", " ")


def _block(block) -> list[str]:
    if isinstance(block, C.Paragraph):
        return [block.text, ""]
    if isinstance(block, C.Note):
        return [f"> {'**' + block.text + '**' if block.strong else block.text}", ""]
    if isinstance(block, C.Items):
        return [*(f"- {item}" for item in block.items), ""]
    if isinstance(block, C.Table):
        out = ["| " + " | ".join(_cell(h) for h in block.head) + " |", "|" + "---|" * len(block.head)]
        out += ["| " + " | ".join(_cell(c) for c in row) + " |" for row in block.rows]
        return [*out, ""]
    if isinstance(block, C.Figure):
        return [f"![{block.path.split('/')[-1]}]({block.path})", "", block.caption, ""]
    if isinstance(block, C.Code):
        return ["```bash", block.text, "```", ""]
    raise TypeError(f"a report has no block of the kind {type(block).__name__}")
