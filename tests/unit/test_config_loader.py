"""`muoscene.config.loader`: files, includes, what YAML would get wrong, the resolved configuration.

Roadmap 0.1-11. Every file is written by the test into its temporary folder; nothing is computed
by Mulder, and nothing here takes more than a few milliseconds.
"""

import json

import pytest
from conftest import DETECTORS, RUN, SITE

from muoscene.config import loader
from muoscene.config.loader import ConfigError, configuration_sha256, load


def problem(error: ConfigError) -> str:
    return str(error)


def test_the_small_run_reads(small_run):
    loaded = load(small_run())
    assert [s.shown for s in loaded.sources] == ["run.yaml", "site.yaml", "detectors.yaml"]
    assert loaded.run.name == "small" and loaded.run.thresholds_gev == [1.0]
    assert not loaded.private and len(loaded.sha256) == 64
    assert loaded.locate(("detectors", 1, "z_m")).line == 5
    assert loaded.locate(("detectors", 1, "z_m")).file == "detectors.yaml"
    assert loaded.locate(("thresholds_gev",)).file == "run.yaml"


@pytest.mark.parametrize(
    ("encoding", "newline"), [("utf-8-sig", "\n"), ("utf-8", "\r\n"), ("utf-8-sig", "\r\n")]
)
def test_a_byte_order_mark_and_crlf_read_the_same(small_run, encoding, newline):
    """Notepad on Windows writes a byte order mark and CRLF: the same configuration, the same hash."""
    plain = load(small_run("plain"))
    other = load(small_run("windows", encoding=encoding, newline=newline))
    assert other.resolved == plain.resolved and other.sha256 == plain.sha256
    assert other.locate(("detectors", 1, "z_m")).line == 5


def test_a_folder_with_a_space_and_cyrillic(small_run):
    loaded = load(small_run("Катя muoscene/папка запуска"))
    assert loaded.run.name == "small" and "папка запуска" in str(loaded.path)


def test_a_file_not_in_utf8_is_refused(small_run):
    path = small_run(site=SITE.replace("ground", "грунт"), encoding="cp1251")
    with pytest.raises(
        ConfigError, match=r"error in site.yaml, line \d+:\n  the file is not in UTF-8: save it as UTF-8"
    ):
        load(path)


@pytest.mark.parametrize(
    ("old", "new", "message"),
    [
        ("undefined: mask", "undefined: yes", r'field "undefined":\n  yes: write true or false'),
        ("seed: 3", "seed: 03", r'field "seed":\n  03: write 3 without the leading zero'),
        (
            "seed: 3",
            "seed: 3\nseed: 4",
            r'field "seed":\n  seed is given twice in this mapping, first on line 6',
        ),
        ("seed: 3", "\tseed: 3", r"line 6:\n  a tab in the indentation: indent with spaces"),
        (
            "seed: 3",
            "seed: !!python/name:os.system 3",
            r"the tag tag:yaml.org,2002:python/name:os.system is not read",
        ),
        ("seed: 3", "seed: 3\n---\nseed: 4", r"more than one YAML document"),
        ("seed: 3", "seed: [3", r"line \d+:\n  this is not valid YAML"),
        ("seed: 3", "seed: 3.0", r'field "seed": 3.0\n  expected a whole number, not 3.0'),
        ("seed: 3", 'seed: "3"', r'field "seed": "3"\n  expected a whole number, not the text "3"'),
        ("seed: 3", "seed: true", r'field "seed": true\n  expected a whole number, not true'),
        (
            "name: small",
            "name: 2026-11-28",
            r'field "name": 2026-11-28\n  expected text, not the date 2026-11-28',
        ),
    ],
)
def test_what_yaml_would_read_in_silence_is_refused(small_run, old, new, message):
    with pytest.raises(ConfigError, match=message) as refused:
        load(small_run(run=RUN.replace(old, new)))
    assert problem(refused.value).startswith("error in run.yaml")


def test_numbers_as_yaml_1_2_reads_them(small_run):
    """3e4 is a number (PyYAML reads it as text); 1:30 is text (PyYAML reads it as 90)."""
    loaded = load(
        small_run(run=RUN.replace("check_directions: 8", "check_directions: 8\nreference_opacity_g_cm2: 3e4"))
    )
    assert loaded.run.reference_opacity_g_cm2 == 30000.0
    with pytest.raises(ConfigError, match=r'expected a whole number, not the text "1:30"'):
        load(small_run(run=RUN.replace("seed: 3", "seed: 1:30")))
    with pytest.raises(
        ConfigError, match=r'"1150,5"\n  expected a number, not the text "1150,5": write 1150.5'
    ):
        load(small_run(site=SITE.replace("altitude_m: 1150.0", "altitude_m: 1150,5")))
    with pytest.raises(ConfigError, match=r"a finite number is needed"):
        load(small_run(site=SITE.replace("altitude_m: 1150.0", "altitude_m: .inf")))


def test_dates_of_an_exposure(small_run):
    """A date without quotes is a date; with quotes it is text in ISO 8601: both give the same days."""
    rows = DETECTORS.replace("exposure_days: 30}", "exposure_start: 2026-10-01, exposure_end: '2026-10-31'}")
    loaded = load(small_run(detectors=rows))
    assert loaded.run.detectors[0].exposure_start == "2026-10-01"
    assert loaded.run.detectors[0].exposure_end == "2026-10-31"
    with pytest.raises(
        ConfigError, match=r'field "exposure_end": "31.10.2026"\n  a date or a time in ISO 8601'
    ):
        load(small_run(detectors=rows.replace("'2026-10-31'", "31.10.2026")))


def test_include_relative_to_the_including_file(small_run, tmp_path):
    """Includes nest; a path is relative to the file that names it, and a backslash is read as /."""
    path = small_run("top")
    common = tmp_path / "top" / "common"
    common.mkdir()
    (common / "site.yaml").write_text(SITE, encoding="utf-8")
    (common / "all.yaml").write_text("include: site.yaml\n", encoding="utf-8")
    path.write_text(
        RUN.replace("[site.yaml, detectors.yaml]", "['common\\\\all.yaml', detectors.yaml]"), encoding="utf-8"
    )
    loaded = load(path)
    shown = [s.shown for s in loaded.sources]
    assert shown[0] == "run.yaml" and shown[-1] == "detectors.yaml" and len(shown) == 4
    assert loaded.locate(("site", "altitude_m")).file.replace("\\", "/") == "common/site.yaml"


def test_include_refusals(small_run, tmp_path):
    path = small_run()
    folder = path.parent
    with pytest.raises(
        ConfigError,
        match=r'field "include": "detektors.yaml"\n  no such file: .*detektors.yaml\. In'
        r" that folder: detectors.yaml, run.yaml, site.yaml",
    ):
        load(small_run(run=RUN.replace("detectors.yaml]", "detektors.yaml]")))
    (folder / "loop.yaml").write_text("include: run.yaml\n", encoding="utf-8")
    path.write_text(
        RUN.replace("[site.yaml, detectors.yaml]", "[site.yaml, detectors.yaml, loop.yaml]"), encoding="utf-8"
    )
    with pytest.raises(ConfigError, match=r"a file includes itself: run.yaml -> loop.yaml -> run.yaml"):
        load(path)
    path.write_text(
        RUN.replace("[site.yaml, detectors.yaml]", "[site.yaml, detectors.yaml, site.yaml]"), encoding="utf-8"
    )
    with pytest.raises(ConfigError, match=r"this file is included twice"):
        load(path)
    (folder / "more.yaml").write_text("seed: 4\n", encoding="utf-8")
    path.write_text(
        RUN.replace("[site.yaml, detectors.yaml]", "[site.yaml, detectors.yaml, more.yaml]"), encoding="utf-8"
    )
    with pytest.raises(
        ConfigError,
        match=r"error in more.yaml, line 1, field \"seed\":\n  seed is given in two files;"
        r" it is also in run.yaml, line 6",
    ):
        load(path)
    with pytest.raises(ConfigError, match=r"no such file: .*nothing.yaml"):
        load(folder / "nothing.yaml")
    (folder / "empty.yaml").write_text("# nothing\n", encoding="utf-8")
    with pytest.raises(ConfigError, match=r"error in empty.yaml:\n  the file is empty"):
        load(folder / "empty.yaml")
    (folder / "list.yaml").write_text("- 1\n- 2\n", encoding="utf-8")
    with pytest.raises(ConfigError, match=r"a configuration file is a mapping of keys to values"):
        load(folder / "list.yaml")


def test_the_private_marker(small_run):
    """`# PRIVATE-SITE` in any file of the configuration marks the run as one of a real object."""
    assert not load(small_run("a")).private
    assert load(small_run("b", site="# PRIVATE-SITE\n" + SITE)).private


def test_the_hash_is_that_of_the_resolved_configuration(small_run, tmp_path):
    """Comments, the order of keys, defaults written out and the split into files do not change it."""
    base = load(small_run("a"))
    reordered = RUN.replace("seed: 3\n", "") + "seed: 3  # moved to the end\ncheck_limit: 0.005\n"
    other = load(small_run("b", run=reordered))
    assert other.sha256 == base.sha256
    single = tmp_path / "single.yaml"
    single.write_text(
        RUN.replace("include: [site.yaml, detectors.yaml]\n", "") + SITE + DETECTORS, encoding="utf-8"
    )
    assert load(single).sha256 == base.sha256
    changed = load(small_run("c", run=RUN.replace("seed: 3", "seed: 4")))
    assert changed.sha256 != base.sha256
    text = json.dumps(base.resolved, sort_keys=True, separators=(",", ":"), ensure_ascii=False)
    assert configuration_sha256(base.resolved) == base.sha256 and '"seed":3' in text
    assert "include" not in base.resolved and base.resolved["check_directions"] == 8


def test_the_resolved_configuration_reads_back(small_run, tmp_path):
    """Written as YAML, the resolved configuration is read to the same values and the same hash."""
    import yaml

    base = load(small_run(detectors=DETECTORS.replace("name: sky", "name: 'yes'")))
    path = tmp_path / "resolved.yaml"
    path.write_text(yaml.safe_dump(base.resolved, sort_keys=False, allow_unicode=True), encoding="utf-8")
    again = load(path)
    assert again.resolved == base.resolved and again.sha256 == base.sha256


def test_at_most_ten_problems_are_shown(small_run):
    rows = "".join(
        f"  - {{name: d{i}, type: film, x_m: 0.0, y_m: 0.0, z_m: 0.5, azimuth_deg: 0.0, tilt_deg: 0.0,"
        f" exposure_days: -1}}\n"
        for i in range(12)
    )
    text = DETECTORS.split("detectors:\n")[0] + "detectors:\n" + rows
    with pytest.raises(ConfigError) as refused:
        load(small_run(detectors=text))
    assert len(refused.value.problems) == loader.MAX_PROBLEMS and refused.value.more == 2
    assert str(refused.value).endswith("and 2 more problems of the same files")
