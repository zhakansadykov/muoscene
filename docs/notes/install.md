# Installation, decisions

Roadmap task 0.1-14, 3 December 2026. The pages are `docs/install.md` and `docs/install.ru.md`; the job is `.github/workflows/install.yml` with `scripts/check_wheel.py` and `scripts/check_install_run.py`, tested by `tests/unit/test_install_scripts.py`. The numbers below were measured on 3 December 2026 on a Linux virtual machine (aarch64, four cores, Python 3.12) by the command next to each; other systems give other times.

## The wheel

`python -m build` gives one wheel for every system, `muoscene-<version>-py3-none-any.whl`: 93 files, 239 kB, the package `muoscene` and its metadata and nothing else (`python scripts/check_wheel.py dist/*.whl` prints the two numbers and refuses a wheel with a test, an example, a document, the folder of the paper, a map or a compiled file). The source archive beside it, 1.76 MB, carries every tracked file, tests and documents included, and is not what a user installs. `pyproject.toml` needed no change. Attaching the wheel to a release is task 0.1-13.

## What the installation brings, and Windows

`pip install` of the wheel into a Python with nothing else takes 48 s and brings 26 packages beside muoscene, 577 MB with the environment. Mulder 0.3.7 and Calzone 1.3.1 are distributed as `abi3` wheels for Windows (x64 and ARM), macOS (Apple silicon and Intel) and Linux (x86_64 and aarch64), so one file serves Python 3.12 to 3.14; NumPy, SciPy, h5py, pyproj, matplotlib, pydantic-core, PyYAML, pandas, pillow, contourpy and kiwisolver have wheels for the same six systems and the three versions (the file lists of `https://pypi.org/pypi/<package>/json`). Nothing is compiled on the computer of the user, and Windows needs neither WSL nor a virtual machine. The one thing Windows lacked, a `HOME` for the cache of Mulder, is given by `muoscene/__init__.py`.

## Decisions

- **No environment on Windows and macOS, one on Linux.** The page installs into the Python the user has just installed for this purpose: one command, and nothing to activate before every run. The price is that muoscene shares that Python with whatever else is installed into it later. On Linux the Python belongs to the system and refuses `pip` (PEP 668), so the page makes `~/muoscene-env` and calls its Python by path, again with nothing to activate.
- **`py -m muoscene`, not `muoscene`.** The folder of scripts is often not on the path on Windows; the module is found wherever the package is.
- **The address of the branch, until the release.** `pip install https://github.com/zhakansadykov/muoscene/archive/refs/heads/main.zip` needs no git and builds the same wheel as CI: the two lists of files are equal. The page moves to the wheel of the release with task 0.1-13.
- **Update by removing and installing.** With muoscene installed, the same `pip install` of the address answers that the requirement is satisfied and installs nothing, because the number of the version has not changed.
- **The example comes from the archive of the repository.** The wheel has no examples; the page has the user download the same archive in the browser and copy `examples/open_sky`. A command that would write an example into the current folder was considered and left for later: it is a new command, not a part of installing.
- **The job does not pin Mulder and Calzone**, unlike `tests.yml`: it has to install what a user installs today. `upstream.yml` runs the tests without pins weekly, on Windows too since this task.
- **Cyrillic letters and a space.** The job runs the example in a folder named with them and, for a second run, moves both caches and the temporary folder into a folder named in Cyrillic letters inside the home folder: a user of the group may have a home folder named so, which a runner has not.

## The caches

By the code, not by documents. muoscene: `muoscene.flux.default_cache_dir` — `$MUOSCENE_CACHE`, else `$XDG_CACHE_HOME/muoscene`, else `.cache/muoscene` in the home folder; flux tables under `flux/`. Mulder 0.3.7: `$MULDER_CACHE`, else `$HOME/.cache/mulder` — the two names are in its compiled module, `mulder.config.CACHE` gives the folder, and `XDG_CACHE_HOME` is not read. After `muoscene plan` on `open_sky` they hold 0.8 MB and 12.0 MB (`python scripts/check_install_run.py` prints both). Calzone keeps data of Geant4 in `.local/share/calzone/data` or `$GEANT4_DATA_DIR` for its Monte Carlo; `muoscene check` and `muoscene plan` do not use them and write nothing there. The first `muoscene plan` on `open_sky` takes 55 s, the second 6 s.

## Letters outside ASCII on Windows

The first run of the job, `install` #1 on 4 December 2026, passed on the three systems up to the second run on Windows, with the caches under `кэш` in the temporary folder of the runner: the process ended after 20 s with the exit code 1 and without a line of output. Mulder 0.3.7 (`src/simulation/physics.rs` of its source) creates the file of its physics tables with Rust, which handles any name, and then opens it with `fopen` of the C runtime, giving it the path as UTF-8 bytes; Windows reads them in its ANSI code page, so a path with a letter outside ASCII names a folder that does not exist, `fopen` returns NULL and Mulder writes through it. PUMAS reads the description of the materials from the temporary folder in the same way. A user whose name is written in Cyrillic letters has both folders under `C:\Users\<name>`, so the first calculation would end so.

`muoscene._cpaths`, called by `import muoscene` on Windows, gives Mulder the short (8.3) names of its cache and of the temporary folder when they have letters outside ASCII: `MULDER_CACHE`, `TMP` and `TEMP` of the process. A short name is ASCII and names the same folder, so the cache stays where step 5 of the page says. Where a drive keeps no short names, a calculation with Mulder is refused (`RuntimeError`, exit code 1 of `muoscene plan`) with the two variables to set, which section 7 of the page repeats. Where Windows uses UTF-8 as its code page, nothing changes. `tests/unit/test_cpaths.py` compiles standard rock and reads its tables back with both folders named in Cyrillic letters, on the three systems; the job runs `muoscene plan` so with the folders inside the home folder of the runner. `scripts/ci_run.py` puts the exit code and the last lines of a failed step into a public annotation of the job, because its log is read only with rights to the repository.

Not covered: the geomagnetic field of a date, whose model file Mulder reads with C from its own folder in the Python of the user — under `C:\Users\<name>` for the Python install manager; and files of meshes given to Calzone from a folder named in letters outside ASCII. Neither is used by the examples; both wait for a report of the case or a fix in Mulder.

## What the job does not check

The installer of Python and the command `py`; the download and unpacking of the archive; Intel Macs and Windows on ARM; a home folder with Cyrillic letters as such — the moved caches stand for it. These are checked by people who follow the page: a member of the project for this task, a user of the scanning group before release 0.1.0.
