"""`muoscene.config.schema` and `muoscene.config.defaults`: one default for each option, a description
for each field, strict types, what one field cannot check by itself.

Roadmap 0.1-11. No file and no Mulder: the models are given plain values.
"""

import inspect

import pytest
from pydantic import BaseModel, ValidationError

from muoscene.config import defaults, schema
from muoscene.detectors import DirectionGrid
from muoscene.model import expected
from muoscene.transport import direct

ROW = {"name": "a", "type": "film", "x_m": 0.0, "y_m": 0.0, "z_m": 1.0, "azimuth_deg": 0.0, "tilt_deg": 0.0}


def models(root=schema.Run, seen=None) -> set:
    """Every model reachable from `root`."""
    seen = set() if seen is None else seen
    if root in seen:
        return seen
    seen.add(root)
    for info in root.model_fields.values():
        for member in _members(info.annotation):
            models(member, seen)
    return seen


def _members(annotation):
    from typing import get_args

    if isinstance(annotation, type) and issubclass(annotation, BaseModel):
        return [annotation]
    return [member for argument in get_args(annotation) for member in _members(argument)]


def test_one_default_for_each_option():
    """The schema, the grid, the map and the check against Mulder take their defaults from one place."""
    run = schema.Run.model_fields
    assert schema.Square().tan_max == defaults.DEFAULT_TAN_MAX == DirectionGrid.square().tx_edges[-1]
    assert schema.Square().bin_width == defaults.DEFAULT_BIN_WIDTH
    assert run["supersample"].default == defaults.DEFAULT_SUPERSAMPLE
    assert run["check_directions"].default == defaults.CHECK_DIRECTIONS == expected.CHECK_DIRECTIONS == 256
    assert run["check_limit"].default == defaults.CHECK_LIMIT == direct.LIMIT == 5e-3
    signature = inspect.signature(expected.expected_map).parameters
    assert signature["supersample"].default == defaults.DEFAULT_SUPERSAMPLE
    assert signature["check_directions"].default == defaults.CHECK_DIRECTIONS
    assert signature["check_limit"].default == defaults.CHECK_LIMIT
    assert signature["reference_opacity_g_cm2"].default == run["reference_opacity_g_cm2"].default == 0.0
    for name in ("thresholds_gev", "undefined", "seed"):  # no default on purpose
        assert run[name].is_required(), name


def test_every_field_has_a_description_and_its_unit():
    """The schema is the reference of the configuration: every field says what it is."""
    found = models()
    assert len(found) >= 24
    for model in found:
        assert model.__doc__, model
        for name, info in model.model_fields.items():
            assert info.description, (model.__name__, name)
    units = ("_m", "_deg", "_gev", "_cm2", "_g_cm3", "_days", "_percent", "_g_cm2")
    with_unit = [name for model in found for name in model.model_fields if name.endswith(units)]
    assert {"altitude_m", "tilt_deg", "thresholds_gev", "area_cm2", "exposure_days"} <= set(with_unit)


@pytest.mark.parametrize(
    ("value", "accepted"),
    [(1, True), (1.5, True), ("1.5", False), (True, False), (None, False), (float("inf"), False)],
)
def test_types_are_strict(value, accepted):
    """An integer is a number; text, true and infinity are not."""
    data = {"latitude_deg": value, "longitude_deg": 1.0, "altitude_m": 1.0}
    if accepted:
        assert schema.Site.model_validate(data).latitude_deg == float(value)
    else:
        with pytest.raises(ValidationError):
            schema.Site.model_validate(data)


def test_unknown_fields_are_refused():
    with pytest.raises(ValidationError, match="extra_forbidden|Extra inputs"):
        schema.Site.model_validate(
            {"latitude_deg": 1.0, "longitude_deg": 1.0, "altitude_m": 1.0, "alt_m": 2.0}
        )


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ({"exposure_days": 30.0, "bank": "left"}, "not both"),
        ({"exposure_days": 30.0, "z_m": None}, "where it is"),
        ({}, "how long it was exposed"),
        ({"exposure_start": "2026-10-01"}, "how long it was exposed"),
        ({"exposure_days": 30.0, "name": "a/b"}, "goes into the names of files"),
        ({"exposure_days": 30.0, "name": " a"}, "no spaces at its start or end"),
        ({"exposure_days": 0.0}, "greater than 0"),
    ],
)
def test_a_detector_line(change, message):
    with pytest.raises(ValidationError, match=message):
        schema.Detector.model_validate(ROW | change)


def test_a_detector_in_a_canyon_and_by_dates():
    row = schema.Detector.model_validate(
        ROW
        | {"x_m": None, "y_m": None, "z_m": None, "bank": "left", "along_m": 0.0, "depth_m": 2.0}
        | {"mount": "niche", "exposure_start": "2026-10-01", "exposure_end": "2026-10-31T12:00"}
    )
    assert row.on_a_wall and row.exposure_days is None and row.exposure_end == "2026-10-31T12:00"


def test_the_name_of_a_run():
    assert schema.Run.model_fields["name"].description
    for bad in ("my run", "-a", "a/b", "x" * 65):
        with pytest.raises(ValueError, match="starts the name of its folder"):
            schema.Run._run_name(bad)
    assert schema.Run._run_name("canyon_demo-2.1") == "canyon_demo-2.1"


def test_models_and_kinds_at_a_place():
    """What the loader uses to name the fields of a place and the kinds a `kind` may take."""
    data = {"scene": {"kind": "bodies", "bodies": [{"kind": "structure", "shapes": [{"kind": "box"}]}]}}
    assert schema.model_at(("scene",), data) is schema.Bodies
    assert schema.model_at(("scene", "bodies", 0), data) is schema.Structure
    assert schema.model_at(("scene", "bodies", 0, "shapes", 0), data) is schema.Box
    assert schema.kinds_at(("scene", "bodies", 0), data) == ("ground", "structure", "cut", "anomaly")
    assert schema.kinds_at(("scene",), {"scene": {}}) == ("bodies", "canyon")
    assert schema.model_at(("detector_types", "film"), {"detector_types": {"film": {}}}) is schema.Emulsion
    assert schema.model_at(("nothing",), {}) is None


def test_what_one_field_cannot_check():
    """Names twice, an unknown type, a place on a wall in a scene of bodies, a threshold twice."""
    film = {"kind": "emulsion", "area_cm2": 1.0, "n_films": 1, "tan_max": 1.0, "efficiency": 1.0}
    ground = {"kind": "ground", "name": "g", "profile_xz_m": [[0.0, 0.0], [1.0, 0.0]], "z_bottom_m": -1.0}
    ground |= {"y_min_m": 0.0, "y_max_m": 1.0, "material": {"kind": "concrete"}}
    wall = ROW | {"name": "w", "x_m": None, "y_m": None, "z_m": None, "bank": "left", "along_m": 0.0}
    run = schema.Run.model_validate(
        {
            "name": "r",
            "site": {"latitude_deg": 0.0, "longitude_deg": 0.0, "altitude_m": 0.0},
            "scene": {"kind": "bodies", "bodies": [ground]},
            "detector_types": {"film": film},
            "detectors": [
                ROW | {"exposure_days": 1.0},
                ROW | {"exposure_days": 1.0, "type": "filn"},
                wall | {"depth_m": 1.0, "mount": "wall", "exposure_days": 1.0},
            ],
            "thresholds_gev": [1.0, 0.2, 1.0],
            "undefined": "mask",
            "seed": 1,
            "hypotheses": [{"name": "h"}, {"name": "h"}],
        }
    )
    found = dict(schema.cross_check(run))
    assert found[("detectors", 1, "name")] == "detectors[0] has this name too"
    assert found[("detectors", 1, "type")] == "no detector type 'filn'; detector_types has film"
    assert "in a scene of bodies give x_m, y_m and z_m" in found[("detectors", 2, "bank")]
    assert found[("thresholds_gev", 2)] == "the same threshold as thresholds_gev[0]"
    assert found[("hypotheses", 1, "name")] == "hypotheses[0] has this name too"


def test_the_reference_of_the_configuration_is_current():
    """`docs/configuration.md` is written from the schema by `scripts/make_config_reference.py`."""
    import pathlib
    import subprocess
    import sys

    root = pathlib.Path(__file__).resolve().parents[2]
    run = subprocess.run(
        [sys.executable, str(root / "scripts" / "make_config_reference.py"), "--check"],
        capture_output=True,
        text=True,
        cwd=root,
    )
    assert run.returncode == 0, run.stdout + run.stderr
