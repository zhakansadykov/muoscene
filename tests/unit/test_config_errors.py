"""Broken configurations: what the user is told, and the exit code of `muoscene check`.

Roadmap 0.1-11. Each case changes one line of the small run (`conftest.py`) and runs the command
in this process (`muoscene.cli.main`); the message must name the file, the line, the place and
the field, say what is wrong without a traceback, be ASCII where the configuration is, and the
exit code must be 2. Nothing here builds a flux table: the whole table takes about a second.
"""

import re

import pytest
from conftest import DETECTORS, RUN, SITE

from muoscene.cli import main

BOX = """\
    - kind: structure
      name: wall
      shapes:
        - {kind: box, lo_m: [-2.0, -2.0, 0.0], hi_m: [2.0, 2.0, 3.0]}
      material: {kind: concrete}
"""

CASES = [
    # (what is broken, file, old text, new text, what the message must say)
    (
        "a typo in the name of a field",
        "detectors",
        "tilt_deg: 0.0, exposure_days: 30}\n  - {name: low",
        "tilt_degs: 0.0, exposure_days: 30}\n  - {name: low",
        r'error in detectors.yaml, line 4, detectors\[0\] \(sky\), field "tilt_degs":\n  no such field. Did'
        r" you"
        r' mean "tilt_deg"\?',
    ),
    (
        "a negative exposure",
        "detectors",
        "exposure_days: 30}\n  - {name: low",
        "exposure_days: -30}\n  - {name: low",
        r'line 4, detectors\[0\] \(sky\), field "exposure_days": -30\n  must be greater than 0',
    ),
    (
        "a tilt above 90 degrees",
        "detectors",
        "z_m: 0.5, azimuth_deg: 0.0, tilt_deg: 0.0",
        "z_m: 0.5, azimuth_deg: 0.0, tilt_deg: 120.0",
        r'line 4, detectors\[0\] \(sky\), field "tilt_deg": 120.0\n  tilt_deg must lie between 0'
        r" \(horizontal\)"
        r" and 90 \(vertical\)",
    ),
    (
        "an unknown material",
        "site",
        "kind: loam",
        "kind: clay",
        r'error in site.yaml, line 14, scene.bodies\[0\] \(ground\), field "material.kind": "clay"\n  no'
        r" material"
        r" 'clay'. Soils: loam, loess, sand. Materials: air, calcite, concrete,",
    ),
    (
        "no threshold",
        "run",
        "thresholds_gev: [1.0]\n",
        "",
        r'error in run.yaml, field "thresholds_gev":\n  is missing: kinetic energy a muon needs at the'
        r" detector"
        r" to leave a track, GeV; one map for each. There is no default",
    ),
    (
        "a detector on the surface of the ground",
        "detectors",
        "z_m: 0.5,",
        "z_m: 0.0,",
        r"line 4, detectors\[0\] \(sky\):\n  the point \(0.0, 0.0, 0.0\) m lies on a boundary of 'ground'",
    ),
    (
        "a detector outside the scene",
        "detectors",
        "z_m: 0.5,",
        "z_m: 5.0,",
        r"line 4, detectors\[0\] \(sky\):\n  a point lies outside the box of the scene, .* the bodies and 1 m"
        r" around them: move the detector inside, or extend a body",
    ),
    (
        "a file of include that is not there",
        "run",
        "detectors.yaml]",
        "detektors.yaml]",
        r'error in run.yaml, line 3, field "include": "detektors.yaml"\n  no such file: .*detektors.yaml. In'
        r" that"
        r" folder: detectors.yaml, run.yaml, site.yaml",
    ),
    (
        "an unknown type of a detector",
        "detectors",
        "{name: low, type: film",
        "{name: low, type: filn",
        r'line 5, detectors\[1\] \(low\), field "type": "filn"\n  no detector type \'filn\'; detector_types'
        r" has film",
    ),
    (
        "an efficiency above 1",
        "detectors",
        "efficiency: 0.9",
        "efficiency: 1.5",
        r'line 2, detector_types.film, field "efficiency": 1.5\n  efficiency must lie in \(0, 1\]',
    ),
    (
        "a place on a wall in a scene of bodies",
        "detectors",
        "x_m: 5.0, y_m: 0.0, z_m: -2.0,",
        "bank: left, along_m: 0.0, depth_m: 2.0, mount: wall,",
        r'detectors\[1\] \(low\), field "bank": "left"\n  bank, along_m, depth_m and mount place a detector'
        r" on a"
        r" wall of a canyon; in a scene of bodies give x_m, y_m and z_m",
    ),
    (
        "two ways to place a detector",
        "detectors",
        "x_m: 5.0, y_m: 0.0, z_m: -2.0,",
        "x_m: 5.0, y_m: 0.0, z_m: -2.0, bank: left,",
        r"detectors\[1\] \(low\):\n  give x_m, y_m and z_m, or bank, along_m, depth_m and mount, not both",
    ),
    (
        "a kind of body that does not exist",
        "site",
        "kind: ground",
        "kind: grund",
        r'line 8, scene.bodies\[0\] \(ground\), field "kind": "grund"\n  kind "grund" is not known here; kind'
        r" is one of: ground, structure, cut, anomaly",
    ),
    (
        "a point of a profile with one coordinate",
        "site",
        "[[-50.0, 0.0], [50.0, 0.0]]",
        "[[-50.0, 0.0], [50.0]]",
        r'scene.bodies\[0\] \(ground\), field "profile_xz_m\[1\]":\n  needs 2 values, not 1',
    ),
    (
        "a layer above the surface",
        "site",
        "      material: {kind: loam",
        "      layers: [{name: deep, z_top_m: 5.0, material: {kind: concrete}}]\n      material: {kind: loam",
        r"scene.bodies\[0\] \(ground\):\n  ground: the tops of the layers must lie below the highest point of"
        r" the"
        r" profile",
    ),
    (
        "a hypothesis about a body the scene has not",
        "run",
        "  - name: as built\n",
        "  - name: as built\n  - {name: void, drho_rel: {void: -1.0}}\n",
        r"line 9, hypotheses\[1\] \(void\):\n  hypothesis \'void\': ",
    ),
    (
        "a soil without its water",
        "site",
        ", water_content_percent: 15.0",
        "",
        r'scene.bodies\[0\] \(ground\), field "material":\n  a soil \(loam\) needs water_content_percent',
    ),
    (
        "a soil density given to a soil",
        "site",
        "      material: {kind: loam",
        "      density_g_cm3: 2.0\n      material: {kind: loam",
        r'scene.bodies\[0\] \(ground\), field "density_g_cm3": 2.0\n  ground: a soil brings its bulk density',
    ),
    (
        "piles closer than their diameter",
        "site",
        "      material: {kind: loam, dry_density_g_cm3: 1.60, water_content_percent: 15.0}\n",
        "      material: {kind: loam, dry_density_g_cm3: 1.60, water_content_percent: 15.0}\n"
        "    - kind: structure\n      name: piles\n      material: {kind: concrete}\n      shapes:\n"
        "        - {kind: pile_grid, centre_xy_m: [20.0, 0.0], z_top_m: -1.0, length_m: 5.0, radius_m: 0.5,"
        " n_x: 2, n_y: 2, pitch_x_m: 0.8}\n",
        r'scene.bodies\[1\] \(piles\), field "shapes\[0\]":\n  the pitch of a pile grid is below the'
        r" diameter",
    ),
    (
        "a scene without a ground and no reference material",
        "site",
        "    - kind: ground\n      name: ground\n      profile_xz_m: [[-50.0, 0.0], [50.0, 0.0]]\n"
        "      z_bottom_m: -20.0\n      y_min_m: -50.0\n      y_max_m: 50.0\n"
        "      material: {kind: loam, dry_density_g_cm3: 1.60, water_content_percent: 15.0}\n",
        BOX,
        r'error in run.yaml, field "flux":\n  a scene without a ground needs flux.reference_material',
    ),
    (
        "dates of an exposure that end before they start",
        "detectors",
        "exposure_days: 30}\n  - {name: low",
        "exposure_start: 2026-10-31, exposure_end: 2026-10-01}\n  - {name: low",
        r"line 4, detectors\[0\] \(sky\):\n  exposure_end must be after exposure_start",
    ),
]


@pytest.mark.parametrize(("what", "file", "old", "new", "message"), CASES, ids=[c[0] for c in CASES])
def test_a_broken_configuration(small_run, capsys, what, file, old, new, message):
    texts = {"run": RUN, "site": SITE, "detectors": DETECTORS}
    assert texts[file].count(old) == 1, what
    texts[file] = texts[file].replace(old, new)
    path = small_run(**texts)
    assert main(["check", str(path)]) == 2
    captured = capsys.readouterr()
    assert "Traceback" not in captured.err and "check passed" not in captured.out
    assert re.search(message, captured.err), captured.err
    shown = captured.err.replace(str(path.parent), "")
    assert shown.isascii(), shown


def test_the_scene_of_a_structure_with_a_reference_material(small_run, capsys):
    """The same scene as the last but one case, with the material the tables are entered with."""
    site = SITE.split("    - kind: ground")[0] + BOX + "flux:\n  reference_material: {kind: concrete}\n"
    rows = DETECTORS.replace("z_m: -2.0", "z_m: 1.0").replace("x_m: 5.0", "x_m: 0.0")
    assert main(["check", str(small_run(site=site, detectors=rows))]) == 0
    out = capsys.readouterr().out
    assert re.search(r"low +0.00 +0.00 +1.00 .* wall ", out), out
    assert "check passed" in out


def test_debug_shows_the_traceback(small_run):
    """With --debug the error is raised, for a developer; without it, one message."""
    from muoscene.config.loader import ConfigError

    path = small_run(detectors=DETECTORS.replace("efficiency: 0.9", "efficiency: 1.5"))
    with pytest.raises(ConfigError, match="efficiency must lie in"):
        main(["check", str(path), "--debug"])
