"""Write `docs/configuration.md`, the reference of the configuration of a run, from the schema.

    python scripts/make_config_reference.py           write the file
    python scripts/make_config_reference.py --check   exit with 1 when the file is not what the schema gives

The schema (`muoscene.config.schema`) is the single source of every option: its models, their
fields, types, defaults and descriptions. A test (`tests/unit/test_config_schema.py`) runs the
check, so that the reference never falls behind the code (roadmap 0.1-11).
"""

import json
import pathlib
import sys
import types
import typing

from pydantic import BaseModel

from muoscene.config import schema
from muoscene.materials.library import MATERIALS, SOILS

ROOT = pathlib.Path(__file__).resolve().parents[1]
TARGET = ROOT / "docs" / "configuration.md"

HEAD = """# Configuration

The reference of every option of a run, written from the schema (`muoscene.config.schema`) by
`scripts/make_config_reference.py`; do not edit it by hand. Decisions — `docs/notes/configuration.md`.

A run is one mapping, usually in three files that `run.yaml` includes:

| File | Keys |
|---|---|
| `run.yaml` | `name`, `include`, `thresholds_gev`, `undefined`, `seed`, `hypotheses` and the options |
|  | of the maps: `grid`, `supersample`, `check_directions`, `check_limit`, `reference_opacity_g_cm2` |
| `site.yaml` | `site`, `scene`, `flux` |
| `detectors.yaml` | `detector_types`, `detectors` |

`include` names a file or a list of files, relative to the file that names it; a key may be given
in one file only. The examples of the repository (`examples/open_sky`, `examples/slab`,
`examples/canyon_demo`) are configurations of this form.

Units are in the names of the fields: metres, degrees, g/cm³ (`g_cm3`), cm², GeV of kinetic energy,
days. Azimuths are from true north, clockwise; points of detectors are in ENU — x east, y north,
z up from the origin of the site — and bodies along the axes of the scene, which are turned by
`scene_azimuth_deg`. Where a mapping can be of several kinds, its field `kind` says which.

A field marked *required* has no default; the others take the default shown when they are not
given. Materials by `kind`: the soils {soils}, which take `dry_density_g_cm3` and
`water_content_percent`, and the materials of the library {materials}.
"""


def _name(model) -> str:
    return model.__name__


def _anchor(model) -> str:
    return f"[{_name(model)}](#{_name(model).lower()})"


def _describe(annotation) -> str:
    origin, arguments = typing.get_origin(annotation), typing.get_args(annotation)
    if origin is typing.Annotated:
        inner, constraints = arguments[0], arguments[1:]
        lowest = highest = None
        for info in constraints:
            for constraint in getattr(info, "metadata", ()):
                lowest = getattr(constraint, "min_length", lowest)
                highest = getattr(constraint, "max_length", highest)
        text = _describe(inner)
        if lowest is not None and lowest == highest:
            return text.replace("list of", f"list of {lowest}", 1)
        if lowest:
            return f"{text}, at least {lowest}"
        return text
    if origin in (typing.Union, types.UnionType):
        members = [a for a in arguments if a is not type(None)]
        text = " or ".join(_describe(a) for a in members)
        return f"{text} or null" if len(members) < len(arguments) else text
    if origin is typing.Literal:
        return " \\| ".join(f"`{a}`" for a in arguments)
    if origin is list:
        return f"list of {_describe(arguments[0])}"
    if origin is dict:
        return f"mapping of names to {_describe(arguments[1])}"
    if isinstance(annotation, type) and issubclass(annotation, BaseModel):
        return _anchor(annotation)
    return {float: "number", int: "whole number", str: "text", bool: "true or false"}.get(
        annotation, getattr(annotation, "__name__", str(annotation))
    )


def _default(info) -> str:
    if info.is_required():
        return "*required*"
    value = info.get_default(call_default_factory=True)
    if isinstance(value, BaseModel):
        value = value.model_dump(mode="json")
    return f"`{json.dumps(value)}`"


def _models() -> list:
    order, queue = [], [schema.Run]
    while queue:
        model = queue.pop(0)
        if model in order:
            continue
        order.append(model)
        for info in model.model_fields.values():
            queue.extend(_nested(info.annotation))
    return order


def _nested(annotation) -> list:
    if isinstance(annotation, type) and issubclass(annotation, BaseModel):
        return [annotation]
    out = []
    for argument in typing.get_args(annotation):
        out.extend(_nested(argument))
    return out


def reference() -> str:
    """The text of `docs/configuration.md`."""
    soils = ", ".join(f"`{s}`" for s in SOILS)
    materials = ", ".join(f"`{m}`" for m in sorted(MATERIALS))
    parts = [HEAD.format(soils=soils, materials=materials)]
    for model in _models():
        doc = " ".join((model.__doc__ or "").split())
        rows = [
            f"## {_name(model)}",
            "",
            doc,
            "",
            "| Field | Type | Default | What it is |",
            "|---|---|---|---|",
        ]
        for name, info in model.model_fields.items():
            annotation = info.annotation
            if info.metadata:
                annotation = typing.Annotated[annotation, *info.metadata]
            text = (info.description or "").replace("|", "\\|")
            rows.append(f"| `{name}` | {_describe(annotation)} | {_default(info)} | {text} |")
        parts.append("\n".join(rows) + "\n")
    return "\n".join(parts)


def main(argv: list[str]) -> int:
    text = reference()
    if "--check" in argv:
        current = TARGET.read_text(encoding="utf-8") if TARGET.exists() else ""
        if current != text:
            print(
                f"{TARGET.relative_to(ROOT)} is not what the schema gives: run {pathlib.Path(__file__).name}"
            )
            return 1
        print(f"{TARGET.relative_to(ROOT)} follows the schema")
        return 0
    TARGET.write_text(text, encoding="utf-8")
    print(f"wrote {TARGET.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
