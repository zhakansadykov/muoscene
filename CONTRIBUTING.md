# Contributing to muoscene

For anyone who changes the code, the documents or the examples. To install and use the program, read [docs/install.md](docs/install.md); to report an error or ask a question, open an [issue](https://github.com/zhakansadykov/muoscene/issues).

What is planned and who the program is for: [docs/roadmap.md](docs/roadmap.md). Units, frames and names, which every change follows: [docs/conventions.md](docs/conventions.md).

## Set up

The commands are in the README, [Install (development)](README.md#install-development). On Windows run its `git config` line before cloning, and activate the environment with `.venv\Scripts\activate`. `pre-commit install` matters: formatting and site data are then checked at every commit, before anything leaves your computer.

## How a change gets in

1. Work in a branch of your own, not in `main`: `git switch -c <initials>/<what-it-does>`. Without write access, work in a fork.
2. Keep one purpose per branch. A commit message is one line that says what changed, with the task of the roadmap in brackets: `Significance and exposure (roadmap 0.1-09)`.
3. Open a pull request to `main` and say what changed, how it was checked and what was not checked.
4. It is merged after the checks are green on Linux, macOS and Windows and the maintainer has approved it.

Open an issue and wait for the answer before a change of the conventions, of the options of a configuration (`muoscene.config.schema`), of the dependencies or of a frozen number.

## Before you push

```bash
ruff check .
ruff format .
pytest
```

While you work, one file is enough: `pytest tests/unit/test_site_frames.py`. The slow comparisons are left out of the default run; start them with `pytest -m validation` after a change of the geometry, the flux or the transport ([tests/validation/README.md](tests/validation/README.md)).

Two files are written by scripts, never by hand. Run the script after a change of its source:

| Changed | Run | Writes |
|---|---|---|
| `src/muoscene/config/schema.py` | `python scripts/make_config_reference.py` | `docs/configuration.md` |
| `CITATION.cff` | `python scripts/make_zenodo_json.py` | `.zenodo.json` |

## Code

- Names carry units: `altitude_m`, `density_g_cm3`, `opacity_g_cm2`, `azimuth_deg`. Angles, axes and signs are those of the conventions.
- A module imports only modules of its own or a lower layer (`src/muoscene/_layers.py`). This and the other import rules are listed in the README, [Layout](README.md#layout), and checked by `tests/unit/test_layers.py`.
- Every public function and class has a docstring with units.
- Input is checked where an object is made. Outside its domain of validity a function raises `ValueError`; it does not return nan or zero and does not extrapolate.
- Texts of the program and labels of figures are in English.

## Tests

- A new behaviour comes with a test, and a repaired error with a test that fails without the repair.
- The expected number comes from somewhere else than the code under test: a formula worked out by hand, Mulder, a published table. A test that repeats the formula of the code cannot fail.
- Every tolerance has a comment that says where its size comes from.
- Warnings are errors: `pytest` stops on a deprecated call of a library. Replace the call; do not silence the warning.
- macOS runs the scans several times slower than Linux. Keep tests small, and mark a long one `validation`.

### Frozen numbers

`tests/regression/data/` holds numbers that must not move unless the physics is meant to change ([docs/legacy.md](docs/legacy.md), [docs/numbers.md](docs/numbers.md)). If your change moves one, do not write the file again to make the test pass: open an issue with the old number and the new one. New cases are added to `tests/regression/mulder_cases.py`; the earlier ones stay as they are. This compares a fresh run with the file:

```bash
python -m tests.regression.make_mulder_reference --check
```

## Data that must never be committed

This repository is public, and git keeps what was once pushed. Geometry, survey and drawings of a real object, its configurations and runs, and track files of real exposures stay outside it, and so do numbers taken from them. Examples and tests use invented sizes and invented tracks. `scripts/check_private.py` refuses what it can recognise ([README](README.md#site-data-stay-outside)); it cannot recognise a real size typed into an example, so that part is up to you. If something was committed by mistake, do not push; if it was pushed, write to the maintainer at once.

## A change is complete when

- it has code, tests and docstrings, and the checks above pass;
- `CHANGELOG.md` has a line about it;
- a choice that someone may question later is written down with its reason in `docs/notes/`, and a new page is listed in `mkdocs.yml`;
- every number in a document comes from a test or a command named next to it.
