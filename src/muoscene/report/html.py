"""report.html — the report of a run folder as one HTML file that opens in a browser: `report.html`.

Decided on 30 November 2026 (roadmap 0.1-12). The report is opened with a double click, most often
on Windows, from a folder whose path may hold spaces and Cyrillic, with no network: so it is one
file, written with the standard library, its styles inside it, no script, no font, no style and no
picture from the network. The figures are inside it too, as PNG in base64: the file opens where it
is sent without its folder, at the price of its size — about 5 MB for `examples/canyon_demo`
against 60 kB with links. It prints to PDF from the browser: figures and tables are not split
across pages, and the contents are left out of the print.

The content is that of `report.content`, the same as `report.md`; inline `code` and **bold** of
its texts become <code> and <strong>, everything else is escaped. A configuration marked
`# PRIVATE-SITE` gives a file whose second line is that marker alone, inside a comment, so that
`scripts/check_private.py` refuses it by the line as well as by its type, and whose reader sees a
red frame at the top saying what it is.

Layer 5: may import only `muoscene` modules of layer <= 5 (see `muoscene._layers`).
"""

from __future__ import annotations

import base64
import html
import pathlib
import re

from . import content as C
from .markdown import PRIVATE_MARKER

STYLE = """
body { font-family: system-ui, -apple-system, "Segoe UI", Roboto, "Helvetica Neue", Arial, sans-serif;
  max-width: 62em; margin: 0 auto; padding: 1em 1.5em 3em; line-height: 1.45; color: #111; background: #fff; }
h1 { font-size: 1.6em; margin-bottom: 0.3em; }
h2 { font-size: 1.3em; border-bottom: 1px solid #bbb; margin-top: 2em; }
h3 { font-size: 1.12em; margin-top: 1.8em; }
table { border-collapse: collapse; margin: 0.6em 0 1em; font-size: 0.9em; }
th, td { border: 1px solid #bbb; padding: 0.2em 0.45em; text-align: left; vertical-align: top; }
th { background: #f2f2f2; }
figure { margin: 1em 0; }
figure img { max-width: 100%; height: auto; display: block; border: 1px solid #ddd; }
figcaption { font-size: 0.9em; color: #333; margin-top: 0.3em; }
figcaption .file { color: #666; }
.note { border-left: 4px solid #888; background: #f6f6f6; padding: 0.5em 0.8em; }
.private { border: 2px solid #b2182b; background: #fdecea; padding: 0.6em 0.8em; font-weight: bold; }
code { font-family: ui-monospace, Menlo, Consolas, "Liberation Mono", monospace; font-size: 0.92em; }
pre { background: #f6f6f6; padding: 0.5em 0.8em; overflow-x: auto; }
nav ul { columns: 2; padding-left: 1.2em; }
@media print {
  body { max-width: none; padding: 0; }
  figure, table, .note { page-break-inside: avoid; break-inside: avoid; }
  h2, h3 { page-break-after: avoid; break-after: avoid; }
  nav { display: none; }
}
@page { margin: 15mm; }
""".strip()


def render(report: C.Report, folder) -> str:
    """A report as one HTML file; the figures are read from `folder`, the run folder, and put inside."""
    folder = pathlib.Path(folder)
    out = ["<!DOCTYPE html>"]
    if report.private:
        out += ["<!--", PRIVATE_MARKER, "-->"]
    title = html.escape(report.title)
    out += [
        f'<html lang="{html.escape(report.language)}">',
        "<head>",
        '<meta charset="utf-8">',
        '<meta name="viewport" content="width=device-width, initial-scale=1">',
        f"<title>{'PRIVATE-SITE · ' if report.private else ''}{title}</title>",
        f"<style>\n{STYLE}\n</style>",
        "</head>",
        "<body>",
        f"<h1>{title}</h1>",
    ]
    for block in report.lead:
        out.append(_block(block, folder))
    out.append(_contents(report))
    for section in report.sections:
        key = html.escape(section.key, quote=True)
        out.append(f'<h{section.level} id="{key}">{_inline(section.title)}</h{section.level}>')
        out += [_block(block, folder) for block in section.blocks]
    out += ["</body>", "</html>", ""]
    return "\n".join(out)


def _contents(report: C.Report) -> str:
    items = []
    for section in report.sections:
        link = f'<a href="#{html.escape(section.key, quote=True)}">{_inline(section.title)}</a>'
        items.append(f"<li>{link}</li>" if section.level == 2 else f'<li style="margin-left:1em">{link}</li>')
    return f"<nav><strong>{_inline(report.contents)}</strong><ul>{''.join(items)}</ul></nav>"


CODE = re.compile(r"`([^`]+)`")
BOLD = re.compile(r"\*\*(.+?)\*\*")


def _inline(text: str) -> str:
    escaped = html.escape(text, quote=False)
    escaped = CODE.sub(lambda m: f"<code>{m.group(1)}</code>", escaped)
    return BOLD.sub(lambda m: f"<strong>{m.group(1)}</strong>", escaped).replace("\n", "<br>")


def _block(block, folder: pathlib.Path) -> str:
    if isinstance(block, C.Paragraph):
        return f"<p>{_inline(block.text)}</p>"
    if isinstance(block, C.Note):
        return f'<p class="{"private" if block.strong else "note"}">{_inline(block.text)}</p>'
    if isinstance(block, C.Items):
        return "<ul>" + "".join(f"<li>{_inline(item)}</li>" for item in block.items) + "</ul>"
    if isinstance(block, C.Table):
        head = "".join(f"<th>{_inline(h)}</th>" for h in block.head)
        rows = "".join(
            "<tr>" + "".join(f"<td>{_inline(c)}</td>" for c in row) + "</tr>" for row in block.rows
        )
        return f"<table><thead><tr>{head}</tr></thead><tbody>{rows}</tbody></table>"
    if isinstance(block, C.Figure):
        data = base64.b64encode((folder / block.path).read_bytes()).decode("ascii")
        alt = html.escape(block.path.split("/")[-1], quote=True)
        caption = f'{_inline(block.caption)} <span class="file">({html.escape(block.path)})</span>'
        image = f'<img src="data:image/png;base64,{data}" alt="{alt}">'
        return f"<figure>{image}<figcaption>{caption}</figcaption></figure>"
    if isinstance(block, C.Code):
        return f"<pre><code>{html.escape(block.text)}</code></pre>"
    raise TypeError(f"a report has no block of the kind {type(block).__name__}")
