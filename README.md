# muoscene

[![tests](https://github.com/zhakansadykov/muoscene/actions/workflows/tests.yml/badge.svg)](https://github.com/zhakansadykov/muoscene/actions/workflows/tests.yml)
[![install](https://github.com/zhakansadykov/muoscene/actions/workflows/install.yml/badge.svg)](https://github.com/zhakansadykov/muoscene/actions/workflows/install.yml)

**Muography scene** — plan and check absorption muography of engineering-scale objects.

A site model — terrain and a near-vertical canyon wall, soil layers, piles and pile caps, niches cut into the wall — with detectors placed in it (nuclear emulsion stacks; straw telescopes) gives expected angular maps, significance versus exposure days with the emulsion track-density ceiling and fading, and the volume of ground actually seen from all detectors together. Measured tracks are compared with the model by the same code.

Geometry navigation and muon physics are not reimplemented: scenes are built with [Calzone](https://github.com/niess/calzone) and scanned by [Mulder](https://github.com/niess/mulder) (V. Niess; PUMAS inside), which also provides the reference flux, the atmosphere and energy loss. muoscene adds the description of engineering scenes, a fast flux path through tables built by Mulder, detector responses, planning statistics and comparison with data. The reasons and the numbers are in `docs/notes/mulder.md`.

> Status: pre-alpha (0.0.1.dev0). Materials, flux tables, scenes, the site frame, the first detector — an emulsion stack — and the forward model, which gives expected counts per bin for density hypotheses and checks itself against Mulder in every run, are implemented (`muoscene.materials`, `muoscene.flux`, `muoscene.geometry`, `muoscene.site`, `muoscene.detectors`, `muoscene.transport`, `muoscene.model`); a run is described by YAML files — the site and the scene, the detectors one line each, what is computed — and two commands use them: `muoscene check run.yaml` says what it read and where every detector stands, `muoscene plan run.yaml` writes a run folder with the maps, their figures — counts, opacity, transmission, the ratio of two hypotheses, the flux of a table against the zenith angle — a report and everything needed to make the run again (`docs/configuration.md`, `docs/notes/configuration.md`, `docs/notes/figures.md`). Four examples — a synthetic canyon with detectors in niches and on its walls, the open sky, a uniform slab and a film on a window sill — are such folders (`examples/`). The tracks of a scanned emulsion detector are read from the text output of FEDRA, binned on the grid of the model with its cuts and drawn (`muoscene.io.tracks`, `muoscene.data`, `docs/formats.md`, `docs/notes/tracks.md`), and compared with an expected map around the normal of the film, ring by ring, with the roll of the film as a parameter (`muoscene.data.compare`, `examples/window_sill`, `docs/notes/compare.md`). `muoscene plan` ends by naming `report.html`, one file that opens in a browser: the scene in plan and in section with the detectors and their normals, and for every detector a drawing of it with its cone, where it is, where it looks, what it looks through and what it is expected to see (`docs/notes/report.md`); `muoscene check --draw` draws the scene before any flux. Significance and the comparison of tracks with the model are not yet. Roadmap — `docs/roadmap.md`; numbers and their conditions — `docs/numbers.md`.

![What examples/canyon_demo writes for one detector above 1 GeV: expected tracks, opacity, transmission and how a void and a decompaction change the counts, on the slopes of the detector seen from the sky](docs/img/canyon_demo_L12n_1GeV.png)

## Install

[docs/install.md](docs/install.md) is written for a user who has never used Python: installing Python, one command, the first run, where the results and the caches are. In Russian: [docs/install.ru.md](docs/install.ru.md). In short, with Python 3.12 to 3.14 on Windows, macOS or Linux:

```bash
python -m pip install https://github.com/zhakansadykov/muoscene/archive/refs/heads/main.zip
```

## Install (development)

On Windows, before cloning: `git config --global core.autocrlf false`. With CRLF line ends the format check and the comparisons of text files fail; `tests.yml` sets the same.

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
pre-commit install
pytest
```

Optional extras: `mesh`, `survey`, `viz3d`, `data`, `mceq`, `docs`. How to change something here, and what is checked: [CONTRIBUTING.md](CONTRIBUTING.md).

## Layout

| Package | Responsibility |
|---|---|
| `units`, `config` | units and constants; configuration schema, YAML loading, registry |
| `site`, `materials`, `geometry`, `flux` | site frame and north; materials and equivalent-opacity weights; scene description, Calzone builder and scan; flux tables built by Mulder |
| `transport`, `detectors` | fast path from paths to flux, direct Mulder flux for checks, scattering; detector responses |
| `model` | forward model: ExpectedMap |
| `plan`, `synth`, `data`, `invert` | significance and planning; synthetic tracks; comparison with data; inversion (v2) |
| `io`, `viz`, `report`, `provenance`, `pipeline`, `cli` | files in and out; 3D scene and figures; reports; run folders; orchestration of the stages; commands |

Four import rules are checked by `tests/unit/test_layers.py`: a module imports only modules of its own or a lower layer (`src/muoscene/_layers.py`); packages installed with extras are imported inside functions, so every module imports with the core dependencies alone; the computing core (layers 0–4) never imports graphics; Mulder and Calzone are imported only by the modules that wrap them.

## Site data stay outside

Geometry and survey of real objects, their configurations and runs live outside this repository. Refused at commit and checked again in CI (`scripts/check_private.py`): files with the marker line `# PRIVATE-SITE`, names `*.private.*`, anything under a `private/` directory, files over 500 kB, and, outside `examples/` and `tests/`, every file that is not source code, Markdown, YAML, TOML, JSON, plain text or a figure under `docs/` — drawings, scans, point clouds, terrain models and spreadsheets in any format. Put the marker line at the top of every configuration of a real object. Examples use a synthetic canyon (`examples/canyon_demo`).

## Citation

See `CITATION.cff`. `.zenodo.json` is generated from it by `scripts/make_zenodo_json.py`; a test and a pre-commit hook keep the two in step.

## License

BSD 3-Clause.
