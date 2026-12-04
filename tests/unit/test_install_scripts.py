"""The checks of the installation job: what a wheel carries and what a run leaves (roadmap 0.1-14)."""

import importlib.util
import pathlib
import zipfile

import numpy as np
import pytest
import xarray as xr

ROOT = pathlib.Path(__file__).resolve().parents[2]


def _load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


check_wheel = _load("check_wheel")
check_install_run = _load("check_install_run")
ci_run = _load("ci_run")

PACKAGE = ("muoscene/__init__.py", "muoscene/__main__.py", "muoscene/cli.py", "muoscene/py.typed")
INFO = "muoscene-0.1.0.dist-info/"


def _wheel(folder, extra=(), entry="[console_scripts]\nmuoscene = muoscene.cli:main\n", name=None):
    path = folder / (name or "muoscene-0.1.0-py3-none-any.whl")
    with zipfile.ZipFile(path, "w") as archive:
        for member in (*PACKAGE, INFO + "METADATA", *extra):
            archive.writestr(member, "")
        archive.writestr(INFO + "entry_points.txt", entry)
    return path


def test_wheel_with_the_package_only_passes(tmp_path, capsys):
    wheel = _wheel(tmp_path)
    assert check_wheel.problems(wheel) == []
    assert check_wheel.main([str(wheel)]) == 0
    assert "6 files" in capsys.readouterr().out


@pytest.mark.parametrize(
    ("extra", "word"),
    [
        ("tests/unit/test_cli.py", "outside the package"),
        ("examples/open_sky/run.yaml", "outside the package"),
        ("paper/README.md", "outside the package"),
        ("muoscene/examples/run.yaml", "neither a module nor py.typed"),
        ("muoscene/__pycache__/cli.cpython-312.pyc", "neither a module nor py.typed"),
        ("muoscene/maps/expected.nc", "neither a module nor py.typed"),
    ],
)
def test_wheel_with_anything_else_is_refused(tmp_path, extra, word):
    wheel = _wheel(tmp_path, extra=(extra,))
    assert check_wheel.problems(wheel) == [f"{extra}: {word}"]
    assert check_wheel.main([str(wheel)]) == 1


def test_wheel_without_the_command_or_of_one_system_is_refused(tmp_path):
    assert "is missing" in check_wheel.problems(_wheel(tmp_path, entry=""))[0]
    built = _wheel(tmp_path, name="muoscene-0.1.0-cp312-cp312-win_amd64.whl")
    assert "not a pure-Python wheel" in check_wheel.problems(built)[0]
    assert check_wheel.main([]) == 2


def _run(folder, counts, name="20270101-000000_open_sky_0123abcd"):
    run = folder / "runs" / name
    for sub in ("config", "figures", "maps"):
        (run / sub).mkdir(parents=True)
    for member in (*check_install_run.FILES, "figures/open_sky_flat_1GeV.png"):
        (run / member).write_text("")
    xr.Dataset({"counts": (("ty", "tx"), counts)}).to_netcdf(
        run / "maps" / "expected_1GeV.nc", engine="h5netcdf"
    )
    return run


def test_run_with_a_map_passes_and_one_without_numbers_does_not(tmp_path):
    good, gaps = tmp_path / "good", tmp_path / "gaps"
    _run(good, np.array([[np.nan, 3.5]]))
    _run(gaps, np.array([[np.nan, 0.0]]))
    assert check_install_run.run_problems(good) == []
    assert "no map has a bin with finite positive counts" in check_install_run.run_problems(gaps)[0]


def test_run_folder_is_counted_and_its_files_are_looked_for(tmp_path):
    run = _run(tmp_path, np.ones((2, 2)))
    assert "1 run folders, expected 2" in check_install_run.run_problems(tmp_path, runs=2)[0]
    (run / "report.html").unlink()
    assert check_install_run.run_problems(tmp_path) == [f"{run / 'report.html'}: missing"]


def test_caches_are_looked_for_where_the_page_says(tmp_path, monkeypatch):
    ours, mulder = tmp_path / "кэш" / "muoscene", tmp_path / "кэш" / "mulder"
    monkeypatch.setenv("MUOSCENE_CACHE", str(ours))
    monkeypatch.setenv("MULDER_CACHE", str(mulder))
    assert check_install_run.cache_dirs() == {"muoscene": ours / "flux", "mulder": mulder}
    assert len(check_install_run.cache_problems()) == 2  # nothing computed yet
    (ours / "flux").mkdir(parents=True)
    (ours / "flux" / "0123.npz").write_text("")
    (mulder / "materials").mkdir(parents=True)
    (mulder / "materials" / "rock.pumas").write_text("")
    assert check_install_run.cache_problems() == []
    assert len(check_install_run.cache_problems(home=True)) == 2  # the variables are set


def test_caches_of_a_user_who_has_set_nothing_are_in_the_home_folder(monkeypatch):
    for name in ("MUOSCENE_CACHE", "MULDER_CACHE", "XDG_CACHE_HOME"):
        monkeypatch.delenv(name, raising=False)
    cache = pathlib.Path.home() / ".cache"
    assert check_install_run.cache_dirs() == {
        "muoscene": cache / "muoscene" / "flux",
        "mulder": cache / "mulder",
    }


def test_a_failed_step_leaves_its_last_lines_in_an_annotation(capsys):
    import sys

    code = "print('first'); print('100% done'); raise SystemExit(3)"
    assert ci_run.main([sys.executable, "-c", code]) == 1
    out = capsys.readouterr().out
    assert out.splitlines()[:2] == ["first", "100% done"]
    assert out.splitlines()[-1] == "::error title=exit code 3::first%0A100%25 done"
    assert ci_run.main([sys.executable, "-c", "print('fine')"]) == 0
    assert "::error" not in capsys.readouterr().out
    assert ci_run.main([]) == 2
