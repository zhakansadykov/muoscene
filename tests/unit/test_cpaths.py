"""Short names for Mulder on Windows: folders with letters outside ASCII (roadmap 0.1-14)."""

import os
import subprocess
import sys

import pytest

from muoscene import _cpaths
from muoscene.flux.atmosphere import fluxmeter
from muoscene.materials import backend


def _refuse(path):
    raise AssertionError(f"no short name is needed for {path}")


def test_ascii_folders_are_left_alone():
    environ = {"HOME": os.sep.join(["", "home", "user"]), "TMP": os.sep.join(["", "tmp"])}
    assert _cpaths.ascii_paths(environ, _refuse) == ({}, None)


def test_folders_are_found_as_mulder_and_windows_find_them():
    home = os.sep.join(["", "Users", "Имя"])
    cache = os.path.join(home, ".cache", "mulder")
    assert _cpaths.folders({"HOME": home}) == {("MULDER_CACHE",): cache}
    assert _cpaths.folders({"HOME": home, "MULDER_CACHE": "c"}) == {("MULDER_CACHE",): "c"}
    assert _cpaths.folders({"USERPROFILE": "u", "TEMP": "e"})[("TMP", "TEMP")] == "e"
    assert _cpaths.folders({"USERPROFILE": "u", "TEMP": "e", "TMP": "t"})[("TMP", "TEMP")] == "t"
    assert _cpaths.folders({"USERPROFILE": "u"})[("TMP", "TEMP")] == "u"


def test_a_home_named_in_cyrillic_letters_gets_short_names(tmp_path):
    home, temporary = tmp_path / "Имя", tmp_path / "Имя" / "Temp"
    short = {str(home / ".cache" / "mulder"): "C:\\Users\\9A51~1\\CACHE~1\\mulder", str(temporary): "T~1"}
    values, problem = _cpaths.ascii_paths({"HOME": str(home), "TMP": str(temporary)}, short.__getitem__)
    assert problem is None
    assert values == {"MULDER_CACHE": "C:\\Users\\9A51~1\\CACHE~1\\mulder", "TMP": "T~1", "TEMP": "T~1"}
    assert (home / ".cache" / "mulder").is_dir()  # a short name is given only to what exists
    assert temporary.is_dir()


def test_without_short_names_the_calculation_is_refused(tmp_path, monkeypatch):
    environ = {"MULDER_CACHE": str(tmp_path / "кэш"), "TMP": str(tmp_path)}
    values, problem = _cpaths.ascii_paths(environ, lambda path: path)
    assert values == {}
    assert str(tmp_path / "кэш") in problem and "Set MULDER_CACHE and TMP" in problem
    monkeypatch.setattr(_cpaths, "PROBLEM", problem)
    with pytest.raises(RuntimeError, match="Mulder cannot open files"):
        fluxmeter(atmosphere="US-Standard")
    with pytest.raises(RuntimeError, match="Mulder cannot open files"):
        backend._compile.__wrapped__("any")
    monkeypatch.setattr(_cpaths, "PROBLEM", None)
    _cpaths.require()


@pytest.mark.skipif(os.name == "nt", reason="the variables are changed on Windows only")
def test_other_systems_are_left_alone(monkeypatch):
    environ = {"HOME": "Имя", "TMP": "Имя"}
    _cpaths.apply(environ)
    assert environ == {"HOME": "Имя", "TMP": "Имя"}


@pytest.mark.skipif(os.name != "nt", reason="short names exist on Windows only")
def test_windows_gives_a_short_name(tmp_path):
    folder = tmp_path / "Пользователь проба"
    folder.mkdir()
    short = _cpaths.short_name(str(folder))
    if not short.isascii():
        pytest.skip(f"the drive of {tmp_path} keeps no short names")
    assert os.path.samefile(short, folder)


def test_mulder_compiles_and_reads_tables_under_cyrillic_letters(tmp_path):
    """The case of the job `install` on Windows, 4 December 2026: the process died without a message.

    The cache of Mulder and the temporary folder in a folder named in Cyrillic letters, as under the
    home folder of a user named so. A first process compiles standard rock and writes its tables,
    a second reads them back; both end with the exit code 0 on every system.
    """
    base = tmp_path / "Пользователь проба"
    (base / "temp").mkdir(parents=True)
    environment = dict(
        os.environ, MULDER_CACHE=str(base / "кэш"), TMP=str(base / "temp"), TEMP=str(base / "temp")
    )
    code = (
        "import muoscene\n"
        "from muoscene.materials import STANDARD_ROCK\n"
        "from muoscene.materials.backend import compiled\n"
        "compiled(STANDARD_ROCK)\n"
        "print('compiled')\n"
    )
    for _ in range(2):  # a first compiles and writes the tables, a second reads them
        run = subprocess.run(
            [sys.executable, "-X", "faulthandler", "-c", code],
            env=environment,
            capture_output=True,
            text=True,
            timeout=300,
        )
        assert run.returncode == 0, (run.returncode, run.stdout, run.stderr)
        assert run.stdout.strip() == "compiled"
    assert any(path.is_file() for path in (base / "кэш").rglob("*"))
