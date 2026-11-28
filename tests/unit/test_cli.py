"""`muoscene.cli`: the commands of version 0.1, their help, their exit codes and their output.

Roadmap 0.1-11. In this process through `main`; once as a user starts it, `python -m muoscene` in a
new interpreter, on a configuration in a folder with a space and Cyrillic in its name, written with
a byte order mark and CRLF, and with a console in cp1251, as on Windows.
"""

import os
import subprocess
import sys

import pytest
from conftest import DETECTORS

from muoscene import __version__
from muoscene.cli import COMMANDS, LATER, main


def test_no_command_prints_help(capsys):
    assert main([]) == 0
    out = capsys.readouterr().out
    assert "{check,plan}" in out and "Exit codes: 0 done, 1 run refused, 2 mistake" in out
    for command in COMMANDS:
        assert command in out
    for command in LATER:
        assert f"    {command}" not in out and f",{command}" not in out


def test_version(capsys):
    with pytest.raises(SystemExit) as stop:
        main(["--version"])
    assert stop.value.code == 0
    assert __version__ in capsys.readouterr().out


@pytest.mark.parametrize("command", sorted(LATER))
def test_commands_of_later_versions(command, capsys):
    assert main([command, "run.yaml"]) == 2
    err = capsys.readouterr().err
    assert err.startswith(f"muoscene {command}: comes with {LATER[command]}") and "has check and plan" in err


def test_unknown_command():
    with pytest.raises(SystemExit) as stop:
        main(["no-such-command"])
    assert stop.value.code == 2


def test_check(small_run, capsys):
    assert main(["check", str(small_run())]) == 0
    out = capsys.readouterr().out
    assert "Run small: run.yaml, site.yaml, detectors.yaml; configuration " in out
    assert "Detectors as read" in out and "check passed in" in out


def test_an_error_of_the_program_is_code_3(small_run, capsys, monkeypatch):
    from muoscene import pipeline

    def broken(*_, **__):
        raise ZeroDivisionError("a bug")

    monkeypatch.setattr(pipeline, "check", broken)
    assert main(["check", str(small_run())]) == 3
    err = capsys.readouterr().err
    assert "an error of the program: ZeroDivisionError: a bug" in err and "--debug" in err
    assert "Traceback" not in err


def test_as_a_user_on_windows_starts_it(small_run):
    """`python -m muoscene check` in a new interpreter, from another folder; a name the console cannot
    show comes out as an escape and the exit code is 0."""
    rows = DETECTORS.replace("name: low", "name: Жёлоб井")
    path = small_run("Катя muoscene/пример", detectors=rows, encoding="utf-8-sig", newline="\r\n")
    environment = dict(os.environ, PYTHONIOENCODING="cp1251")
    run = subprocess.run(
        [sys.executable, "-m", "muoscene", "check", str(path)],
        capture_output=True,
        env=environment,
        cwd=path.parent.parent,
        timeout=300,
    )
    out, err = run.stdout.decode("cp1251"), run.stderr.decode("cp1251")
    assert run.returncode == 0, out + err
    assert "Жёлоб\\u4e95" in out and "check passed" in out
    broken = path.read_bytes().replace(b"seed: 3", b"seed: 3,5")
    path.write_bytes(broken)
    run = subprocess.run(
        [sys.executable, "-m", "muoscene", "check", str(path)],
        capture_output=True,
        env=environment,
        timeout=300,
    )
    err = run.stderr.decode("cp1251")
    assert run.returncode == 2 and "Traceback" not in err
    assert 'error in run.yaml, line 6, field "seed": "3,5"' in err
