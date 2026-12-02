# Report

Roadmap task 0.1-12, 30 November 2026. Modules `muoscene.report.content`, `muoscene.report.markdown`, `muoscene.report.html` and `muoscene.report.strings` (layer 5); the drawings of the scene — `docs/notes/figures.md`, "Scene drawings"; conventions, revision 8. Every number below comes from the named test of `tests/unit/test_report.py`, `test_provenance.py` or `test_example_canyon_demo.py`, or from the command next to it.

## What is there

`muoscene plan run.yaml` ends with the line

```
Open the report: runs/<date>-<time>_<name>_<hash>/report.html
```

and the file named there is the report: one HTML file that opens in a browser with a double click, its figures inside it. A person who did not write the configuration reads in it what was computed, where every detector is, where it looks and what it is expected to see. `report.md` beside it says the same in Markdown, for a terminal, an editor and `diff`.

| Part | What it says | Made from |
|---|---|---|
| the head | what was computed, for how many detectors, thresholds and hypotheses; that these are the numbers of a model; where to start | the configuration |
| The scene | the site, the axes of the scene, the bodies with their densities, the plan and the section | the scene as built, `figures/<name>_scene_*.png` |
| The detectors at a glance | a table: where every detector is, where its normal points, its days, its tracks above the first threshold, its directions of open sky, the largest change of a direction under every other hypothesis | the maps |
| a section per detector | where it is — on which wall, how deep, in a niche or on pins, in ENU, what it stands in, how much ground is above it; where it looks — the tilt and azimuth of the normal in words, the cone from its lowest to its highest elevation, how many directions see open sky and what the others look through; what it is expected to see — its tracks above every threshold, what every other hypothesis adds and in which direction most, which directions have no number and why; its sheets of maps; the check against Mulder | the maps (`counts`, `status`, `reference`, `zenith_deg`, `azimuth_deg`, `bodies_in_view`, `fast_vs_direct`), the configuration |
| How far the numbers hold | the simplifications of the model in words — straight lines and continuous loss, no scattering, the sea-level reference carried up and its cut-off, a sharp threshold of the detector, where the tables end; the cut-off of every table; the flux curves | the flux tables, `muoscene.flux` |
| All the numbers | the tables of `report.md` of 0.1-11: the detectors as read, the bins of every map with a number and why the others have none, the check against Mulder, what every hypothesis changes | the maps, the run |
| Files and versions, Make it again | the folder, the configuration and its hash, the versions, the command, the files, how to make the run again | `run.json` |

The section of L12n of `examples/canyon_demo`, as a reader sees it (`test_example_canyon_demo.py::test_what_the_report_says_of_a_detector`):

> **Where it is.** On the left wall of the canyon, 12 m below the edge of its brow, at -1 m along the canyon, in a niche cut 0.5 m into the wall: the detector lies 0.25 m behind the face of the wall. From the origin of the site: 0.72 m to the west, 0.74 m to the south, 12.00 m down (x -0.72 m, y -0.74 m, z -12.00 m); 1138.0 m above sea level. It stands in: niche L12n. The surface of the ground is 12 m above it.
>
> **Where it looks.** The detector is tilted by 20°: its normal points 20° away from the vertical towards azimuth 300° (west-north-west), into the wall it stands on. It records muons that arrive within 45° of the normal: from 25° above the horizon on the side of azimuth 300°, over the zenith, to 65° above the horizon on the opposite side. The map divides this cone into 1324 directions. None of them sees open sky. Their lines of sight pass through layer 1 in 1324, ground in 1018, left pier piles in 135, left pier cap in 86 and void in 32.
>
> **What it is expected to see.** Under the hypothesis none, in 60 days: 1.771·10⁶ muon tracks above 1 GeV in 1324 of the 1324 directions and 2.227·10⁶ muon tracks above 0.2 GeV in 1292 of the 1324 directions. The thresholds do not have a number in the same directions, so these sums are not to be compared with one another. In the 1292 directions with a number above every threshold: 1.720·10⁶ above 1 GeV and 2.227·10⁶ above 0.2 GeV. Under the hypothesis void: +1947 tracks above 1 GeV (+0.11 %), up to +12.6 % in one direction, at azimuth 310°, 47° above the horizon. […] Above 0.2 GeV 32 of the 1324 directions have no number: the reference flux of this version holds no muons of that energy there (see “How far the numbers hold”). They are left out of the sums, never counted as zero; on the maps they are hatched.

## Decisions of 30 November 2026

| Question | Decided | Alternatives and their price |
|---|---|---|
| One content, two files | the content of a report is a structure — a title, a lead, sections of paragraphs, lists, tables, figures and code — built once from the run by `report.content.build`; `report.markdown.render` and `report.html.render` only write it out, so that the numbers of the two files are the same strings (decided on 30 November 2026). The plan of 0.1-11 promised this and 0.1-11 wrote Markdown directly; `report.md` changed with it | the functions of `report.md` repeated for HTML: an hour and a half less now, every section of 0.1-16 and 0.1-09 written twice |
| `report.md` | stays beside `report.html` (decided on 30 November 2026) | one file: no report to read in a terminal or to compare with `diff` |
| The figures | inside `report.html`, PNG in base64: the file opens where it is sent without its folder (decided on 30 November 2026); 5.8 MB for `examples/canyon_demo` against about 60 kB with links, and a run folder of 12.3 MB instead of 6.5 MB — 7.9 and 15.9 MB with the drawings of the detectors, "Numbers" below | links into `figures/`: a report sent alone shows no figure |
| What the file needs | nothing outside it: styles inside, the fonts of the system, no script, no picture, font or style from the network, links only to its own parts; `<meta charset="utf-8">`; it reads without JavaScript and prints to PDF from the browser with figures and tables kept on one page and the contents left out | a template engine (jinja2) or a Markdown package: a new dependency for one file |
| Where a reader starts | a head saying what was computed and that it is a model, then the drawings of the scene and a table of the detectors; then a section per detector in the order of the configuration | the tables of 0.1-11 first: a reader who did not write the configuration does not get past them |
| What a detector looks through | in bins of its map: the directions of open sky (`reference` of the map) and, for every solid body, the directions whose lines of sight cross it (`bodies_in_view`, conventions, revision 8) | the opacity alone: it does not tell the ground from a pile |
| The direction of the largest change | the azimuth and the elevation of the centre of its bin (`azimuth_deg`, `zenith_deg` of the map) | — |
| Words for what has no number | a reason a reader can follow: the reference flux of this version holds no muons of that energy there, the tables end below 14.5°, more than 3·10⁴ g/cm² of matter | the status codes of the conventions |
| Language | English; every text is in `report.strings.ENGLISH`, by key, and `muoscene plan run.yaml --strings FILE` takes the texts of another language from a YAML file: a key it does not know, a field it adds or loses, a value that is not text — exit code 2 and no run folder; a key it leaves out stays in English and `plan` says how many. The file is copied into `config/report_strings.yaml` of the run folder and its SHA-256 into `run.json`. Numbers, the names of files, detectors, bodies and hypotheses, and the labels of the figures stay as they are. The Russian file is kept outside the repository (decided on 30 November 2026) | Russian texts in the code: two languages to keep in step in every task, in a repository that is English |
| `# PRIVATE-SITE` | the second line of `report.html` is the marker alone, inside a comment, so that `scripts/check_private.py` refuses the file by the line as well as by its type; the reader sees a red frame at the top and the title of the tab starts with PRIVATE-SITE; the drawings of the scene say it in their footer | — |
| `--no-figures` | the report is written without figures and says so where they would be | — |
| What `plan` prints at the end | `Open the report: <folder>/report.html`, the last line | — |
| Tests | the HTML is read back with `html.parser` of the standard library: no script, no address of the network, every link to a part of the page, every picture the figure of the folder byte for byte; the numbers of its text are those of `report.md` in the same order, and those of the map; a folder with a space and Cyrillic; a private configuration; a file of strings, and four wrong ones | pixels of a browser: no browser in CI |

## Decisions after the review of 1 December 2026

The report of `examples/canyon_demo` was read by someone who did not write its configuration (`docs/notes/figures.md`, "After the review of 1 December 2026"). What changed in the text of the report:

| Question | Decided | Alternatives and their price |
|---|---|---|
| A sum of tracks | says in how many directions it was taken: "4.943·10⁶ muon tracks above 1 GeV in 1324 of the 1324 directions", and in the table of the detectors "4.943·10⁶ in 1324 of 1324" | the bare sum: R22 had 4.943·10⁶ tracks above 1 GeV and 2.642·10⁵ above 0.2 GeV, nineteen times fewer above the lower threshold, because above 0.2 GeV 924 of its 1324 directions have no number — the open sky and thin layers, where the reference flux holds no muons of that energy — and the text said so three sentences later |
| Two thresholds | when they do not have a number in the same directions the report says that the sums do not compare, and gives both in the directions with a number above every threshold (`report.content.common_directions`): for R22, in 400 directions, 2.287·10⁵ above 1 GeV and 2.642·10⁵ above 0.2 GeV. When the directions are the same, nothing is added | the sums of the lower threshold left out: a number of the map hidden; the missing directions counted as zero: the conventions forbid it |
| Where a detector looks | its drawing, `figures/<name>_<detector>_view.png`, between "Where it looks" and "What it is expected to see" | the cones on the plan and the section of the scene: six on one drawing |
| A hypothesis | called one everywhere: "void (a hypothesis: -100 % of the density of ground)"; the caption of a sheet says that every ratio of the run is drawn on one scale, 0.8 to 1.2 | "an anomaly", with a map scaled to it: the reader took a hypothesis of the configuration for something found |

## Numbers

| Quantity | Value | Test or command |
|---|---|---|
| the sums of `examples/canyon_demo` in the directions with a number above 1 and above 0.2 GeV | L12n, 1292 directions: 1.720·10⁶ and 2.227·10⁶; L22n, 990: 1.471·10⁶ and 1.968·10⁶; R22, 400: 2.287·10⁵ and 2.642·10⁵ | `test_example_canyon_demo.py::test_what_the_report_says_of_a_detector` for L22n and R22; `report.md` of the run for all |
| `muoscene plan` of `examples/canyon_demo` on the Linux VM | 28.6 s with the flux tables built, 20.4 s with them cached, with the six drawings of the detectors (26.6 and 18.2 s before them; 27 and 19 s before 0.1-12, `docs/notes/configuration.md`) | `python -m muoscene plan run.yaml` in a copy of the example, twice, timed |
| its `report.html` | 7.9 MB, 24 figures inside: 2 of the scene, 6 of the detectors, 12 sheets, 4 flux curves (5.8 MB and 18 before the drawings of the detectors) | the same |
| its run folder | 15.9 MB, of it 5.9 MB figures and 2.0 MB maps | the same, `du -b` |
| the texts of a report | 157, all with their fields | `test_report.py::test_every_text_has_fields_that_format` |
| the tests of this note | 13 in `test_report.py`, 8 s on the Linux VM | `pytest tests/unit/test_report.py` |

## Adding a section

A task that adds to the report — the comparison of data with a model (roadmap 0.1-16), the significance (0.1-09) — writes a function of a `report.content.Run` that returns a list of `Section` and puts it into `report.content.SECTIONS`; its texts go into `report.strings.ENGLISH`; no other section changes. A figure of the run folder is a `Figure` of its path, and `report.html` puts it inside itself.

## Not here

Significance and days to kσ (0.1-09); data against model (0.1-16); a 3D scene (0.1-12b); the installation page and a check that `report.html` opens after an installation from a wheel (0.1-14).
