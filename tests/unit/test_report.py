"""The report of a run folder: `report.html`, one file that opens in a browser, and `report.md`.

Roadmap 0.1-12. The small run of `conftest.py`, its flux tables cached for the session
(`flux_cache`), planned into a folder whose path has a space and Cyrillic, as a user on Windows
has it. The HTML is read back with the parser of the standard library: what it holds, that it
needs nothing outside itself — no script, no style, font or picture from the network —, that
every figure inside it is the figure of the folder byte for byte, that every link leads to a
part of it, and that it says what `report.md` says with the same numbers, which are those of the
map. A file of strings gives the report in another language. The text of one detector of
`examples/canyon_demo` is checked in `test_example_canyon_demo.py`.
"""

import base64
import hashlib
import html.parser
import json
import re
import sys

import numpy as np
import pytest
import yaml
from conftest import DETECTORS, RUN

from muoscene import pipeline
from muoscene.cli import main
from muoscene.report import content, markdown
from muoscene.report.strings import ENGLISH, Strings, StringsError, fields
from muoscene.viz.style import number

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[2] / "scripts"))
import check_private  # noqa: E402

TWO = RUN.replace(
    "  - name: as built\n", "  - name: as built\n  - {name: dense, densities_g_cm3: {ground: 2.0}}\n"
)


class Parsed(html.parser.HTMLParser):
    """The tags, the ids, the links, the pictures and the text of an HTML file."""

    def __init__(self, text: str) -> None:
        super().__init__(convert_charrefs=True)
        self.tags, self.ids, self.links, self.images, self.texts = [], set(), [], [], []
        self.skip = 0  # inside <nav>, <style> or a <span class="file">: not the text of the report
        self.feed(text)

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        self.tags.append(tag)
        if "id" in attrs:
            self.ids.add(attrs["id"])
        if tag == "a":
            self.links.append(attrs.get("href", ""))
        if tag == "img":
            self.images.append((attrs.get("src", ""), attrs.get("alt", "")))
        if tag in ("nav", "style") or (tag == "span" and attrs.get("class") == "file"):
            self.skip += 1

    def handle_endtag(self, tag):
        if tag in ("nav", "style", "span") and self.skip:
            self.skip -= 1

    def handle_data(self, data):
        if not self.skip:
            self.texts.append(data)

    @property
    def text(self) -> str:
        return " ".join(self.texts)


NUMBER = re.compile(r"[-+]?\d+(?:\.\d+)?(?:·10[⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+)?")


def numbers_of_markdown(text: str) -> list[str]:
    kept = [line for line in text.splitlines() if not line.startswith("![")]
    return NUMBER.findall("\n".join(kept))


@pytest.fixture(scope="module")
def planned(flux_cache, tmp_path_factory):
    folder = tmp_path_factory.mktemp("report") / "Катя muoscene" / "пример запуска"
    folder.mkdir(parents=True)
    from conftest import SITE

    for name, text in (("run.yaml", TWO), ("site.yaml", SITE), ("detectors.yaml", DETECTORS)):
        (folder / name).write_text(text, encoding="utf-8")
    with pytest.MonkeyPatch.context() as patch:
        patch.setenv("MUOSCENE_CACHE", flux_cache)
        return pipeline.plan(folder / "run.yaml", output=folder / "runs")


def test_one_file_that_needs_nothing_else(planned):
    page = (planned.folder / "report.html").read_text(encoding="utf-8")
    parsed = Parsed(page)
    assert page.startswith('<!DOCTYPE html>\n<html lang="en">') and '<meta charset="utf-8">' in page
    assert not {"script", "link", "iframe", "object", "embed", "base"} & set(parsed.tags)
    assert "http://" not in page and "https://" not in page and "url(" not in page
    # every link leads to a part of the page
    assert parsed.links and all(link.startswith("#") and link[1:] in parsed.ids for link in parsed.links)
    assert {
        "scene",
        "summary",
        "detector-sky",
        "detector-low",
        "domain",
        "tables",
        "files",
        "again",
    } <= parsed.ids
    # every picture is a figure of the folder, byte for byte; every figure of the folder is a picture
    figures = sorted(p.name for p in (planned.folder / "figures").iterdir())
    assert sorted(alt for _, alt in parsed.images) == figures
    for src, alt in parsed.images:
        head, data = src.split(",", 1)
        assert head == "data:image/png;base64"
        drawn = (planned.folder / "figures" / alt).read_bytes()
        assert hashlib.sha256(base64.b64decode(data)).digest() == hashlib.sha256(drawn).digest()
    assert planned.folder.parent.parent.name == "пример запуска"  # a path with a space and Cyrillic


def test_the_same_numbers_as_report_md(planned):
    page = Parsed((planned.folder / "report.html").read_text(encoding="utf-8"))
    text = (planned.folder / "report.md").read_text(encoding="utf-8")
    assert NUMBER.findall(page.text) == numbers_of_markdown(text)
    for head in (
        "## The scene",
        "## The detectors at a glance",
        "### sky",
        "### low",
        "## How far the numbers hold",
    ):
        assert head in text, head


def test_the_numbers_are_those_of_the_map(planned):
    """Tracks, directions, open sky, what a film looks through, the change of the second hypothesis."""
    (expected,) = planned.computed.maps.values()
    text = (planned.folder / "report.md").read_text(encoding="utf-8")
    view = json.loads(expected.attrs["bodies_in_view"])
    for name in ("sky", "low"):
        section = text[text.index(f"### {name}") :]
        counts = expected["counts"].sel(detector=name, hypothesis="as built").values
        accepted = int((expected["status"].sel(detector=name, hypothesis="as built").values != 1).sum())
        defined = int((expected["status"].sel(detector=name, hypothesis="as built").values == 0).sum())
        total = number(float(np.nansum(counts)))
        assert (accepted, defined) == (16, 16)
        # a sum says in how many directions it was taken (review of 1 December 2026), in the table as well
        assert f"in 30 days: {total} muon tracks above 1 GeV in 16 of the 16 directions." in section
        assert f"| 30 | {total} in 16 of 16 |" in text[text.index(f"| {name} |") :].splitlines()[0]
        assert (
            "do not have a number in the same directions" not in section
        )  # one threshold: nothing to compare
        # the drawing of the detector stands between where it looks and what it is expected to see
        drawing = f"figures/small_{name}_view.png"
        assert (
            section.index("**Where it looks.**")
            < section.index(drawing)
            < section.index("**What it is expected")
        )
        assert f"The map divides this cone into {accepted} directions." in section
        assert int(expected["reference"].sel(detector=name).sum()) == (16 if name == "sky" else 0)
    sky = text[text.index("### sky") : text.index("### low")]
    low = text[text.index("### low") : text.index("## How far")]
    assert "All of them see open sky: nothing of the scene is in front of the detector." in sky
    assert "None of them sees open sky. Their lines of sight pass through ground in 16." in low
    assert view == {"sky": {"ground": 0}, "low": {"ground": 16}}
    dense = expected["counts"].sel(detector="low", hypothesis="dense").values
    base = expected["counts"].sel(detector="low", hypothesis="as built").values
    assert f"Under the hypothesis dense: {np.sum(dense - base):+.0f} tracks above 1 GeV" in low
    assert "The hypothesis dense changes nothing here above 1 GeV." in sky
    assert "The detector is horizontal: its normal points straight up." in sky
    assert "from 63° above the horizon in every direction up to the zenith" in sky  # tan_max 0.5
    assert (
        "The surface of the ground is 2 m above it." in low
        and "The ground under it is 0.5 m below it." in sky
    )


def test_the_end_of_plan_names_the_report(planned):
    log = (planned.folder / "log.txt").read_text(encoding="utf-8").splitlines()
    assert log[-1] == f"Open the report: {planned.folder / 'report.html'}"
    record = json.loads((planned.folder / "run.json").read_text(encoding="utf-8"))
    outputs = {o["path"]: o["sha256"] for o in record["outputs"]}
    page = (planned.folder / "report.html").read_bytes()
    assert outputs["report.html"] == hashlib.sha256(page).hexdigest() and "report.md" in outputs


def test_without_figures_and_private(small_run, flux_cache, monkeypatch, tmp_path):
    path = small_run(run="# PRIVATE-SITE\n" + RUN)
    monkeypatch.setenv("MUOSCENE_CACHE", flux_cache)
    planned = pipeline.plan(path, output=tmp_path / "runs", figures_too=False)
    page = (planned.folder / "report.html").read_text(encoding="utf-8")
    assert page.splitlines()[:4] == ["<!DOCTYPE html>", "<!--", "# PRIVATE-SITE", "-->"]
    parsed = Parsed(page)
    assert not parsed.images and "<title>PRIVATE-SITE · Run small</title>" in page
    assert '<p class="private">PRIVATE-SITE: a run of a configuration of a real object.' in page
    assert "The scene was not drawn: the run was made with --no-figures." in parsed.text
    assert "No maps were drawn: the run was made with --no-figures." in parsed.text
    assert "contains the PRIVATE-SITE marker" in check_private.problems(planned.folder / "report.html")
    assert (planned.folder / "report.md").read_text(encoding="utf-8").startswith("# PRIVATE-SITE\n")


def test_two_thresholds_are_compared_in_the_directions_both_have(small_run, flux_cache, monkeypatch):
    """Review of 1 December 2026: above 0.2 GeV the reference flux has no muons for the open sky, the film
    above the ground loses every number there and its sum is zero — fewer tracks above a lower threshold.
    The report says in how many directions each sum was taken and that these sums do not compare; the film
    under 2 m of loam has a number in every direction above both thresholds, and its sums are left alone."""
    from conftest import RUN

    monkeypatch.setenv("MUOSCENE_CACHE", flux_cache)
    path = small_run(run=RUN.replace("thresholds_gev: [1.0]", "thresholds_gev: [1.0, 0.2]"))
    computed = pipeline.compute(path)
    assert list(computed.maps) == [1.0, 0.2]
    defined = {
        name: [
            int((e["status"].sel(detector=name, hypothesis="as built").values == 0).sum())
            for e in computed.maps.values()
        ]
        for name in ("sky", "low")
    }
    assert defined == {"sky": [16, 0], "low": [16, 16]}
    assert content.common_directions(computed.maps, "low", "as built") is None
    assert content.common_directions(computed.maps, "sky", "as built") == (0, [0.0, 0.0])
    record = {
        "finished": "2026-12-02T12:00:00+05:00",
        "seconds": 1.0,
        "muoscene": "0",
        "install": {"how": "a test"},
        "git": None,
        "python": "3",
        "packages": {},
        "command": None,
    }  # the part of `run.json` a report reads
    text = markdown.render(content.build(computed, folder="run", record=record, files=(), figures=()))
    sky = text[text.index("### sky") : text.index("### low")]
    low = text[text.index("### low") : text.index("## How far")]
    assert (
        "above 1 GeV in 16 of the 16 directions and 0 muon tracks above 0.2 GeV in 0 of the 16 directions."
        in sky
    )
    assert (
        "The thresholds do not have a number in the same directions, and no direction has one above every"
        " threshold: these sums are not to be compared with one another."
    ) in sky
    assert "above 0.2 GeV in 16 of the 16 directions." in low and "not to be compared" not in low
    sums = [
        float(np.nansum(e["counts"].sel(detector="low", hypothesis="as built").values))
        for e in computed.maps.values()
    ]
    assert sums[1] > sums[0] > 0  # the same directions: a lower threshold counts more


def test_a_file_of_strings(small_run, flux_cache, monkeypatch, tmp_path, capsys):
    path = small_run()
    monkeypatch.setenv("MUOSCENE_CACHE", flux_cache)
    texts = tmp_path / "строки отчёта.yaml"
    texts.write_text(
        "language: ru\ntitle: 'Запуск {name}'\nscene.title: Сцена\n"
        "sees.tracks.one: '{n} треков выше {threshold} ГэВ в {defined} направлениях из {accepted}'\n",
        encoding="utf-8",
    )
    assert (
        main(["plan", str(path), "--output", str(tmp_path / "out"), "--no-figures", "--strings", str(texts)])
        == 0
    )
    out = capsys.readouterr().out.splitlines()
    assert f"{len(ENGLISH) - 3} texts of the report are not in {texts.name}: they stay in English." in out
    (folder,) = (tmp_path / "out").iterdir()
    assert out[-1] == f"Open the report: {folder / 'report.html'}"
    page = (folder / "report.html").read_text(encoding="utf-8")
    assert (
        '<html lang="ru">' in page and "<h1>Запуск small</h1>" in page and '<h2 id="scene">Сцена</h2>' in page
    )
    assert re.search(r"[0-9.·⁰¹²³⁴⁵⁶⁷⁸⁹]+ треков выше 1 ГэВ в 16 направлениях из 16", page)
    assert (folder / "config" / "report_strings.yaml").read_bytes() == texts.read_bytes()
    record = json.loads((folder / "run.json").read_text(encoding="utf-8"))
    assert "config/report_strings.yaml" in [o["path"] for o in record["outputs"]]


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("titel: 'Запуск {name}'\n", '"titel": no such text in the report'),
        ("title: 'Запуск'\n", '"title": the fields of the text must be those of the English one: {name}'),
        ("title: 3\n", '"title": the text must be a string'),
        ("- title\n", "a file of strings is a mapping of keys to texts"),
    ],
)
def test_a_wrong_file_of_strings(text, message, small_run, tmp_path, capsys):
    texts = tmp_path / "strings.yaml"
    texts.write_text(text, encoding="utf-8")
    with pytest.raises(StringsError, match=re.escape(message)):
        Strings(texts)
    assert main(["plan", str(small_run()), "--output", str(tmp_path / "out"), "--strings", str(texts)]) == 2
    assert message in capsys.readouterr().err and not (tmp_path / "out").exists()


def test_every_text_has_fields_that_format():
    for key, text in ENGLISH.items():
        text.format(**dict.fromkeys(fields(text), "x"))  # no stray brace
        assert text == text.strip() and "  " not in text, key
    assert yaml.safe_load(yaml.safe_dump(ENGLISH, allow_unicode=True)) == ENGLISH


def test_a_report_without_a_folder(planned):
    """`report.content` and `report.markdown` from Python, as `report.md` of the folder."""
    names = sorted(p.relative_to(planned.folder).as_posix() for p in planned.folder.rglob("*.png"))
    record = json.loads((planned.folder / "run.json").read_text(encoding="utf-8"))
    made = content.build(planned.computed, folder=planned.folder.name, record=record, files=(), figures=names)
    assert [s.key for s in made.sections][:3] == ["scene", "summary", "detector-sky"]
    text = markdown.render(made)
    assert text.startswith("# Run small\n") and "### low" in text
