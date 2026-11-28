"""config.loader — a YAML file of a run to a validated, resolved configuration, without losing where
every value came from.

`load(path)` reads the file and the files it includes, checks the whole against the schema
(`muoscene.config.schema`) and returns a `Loaded`: the `Run`, the resolved configuration as plain
values with every default filled in, its hash, the files read with their bytes, and for every
key and list item the file and the line it is written on. Every refusal is a `ConfigError`
whose message names the file, the line, the place in the configuration and the value, and says
what is wrong, without a traceback (decided on 28 November 2026, roadmap 0.1-11):

    error in detectors.yaml, line 9, detectors[1] (tilted), field "tilt_deg": 120.0
      tilt_deg must lie between 0 (horizontal) and 90 (vertical)

Files.
- `include` at the top of a file names one file or a list of files; a path is relative to the
  folder of the file that includes it, `/` works on every system and `\\` is read as `/`.
  Included files may include others. A file that includes itself, through others or directly,
  or that is included twice is refused with the chain of files. A key given in two files is
  refused with both places.
- A file is UTF-8, with or without a byte order mark, with LF or CRLF line ends. A file in
  another encoding is refused with the advice to save it as UTF-8.
- A line `# PRIVATE-SITE` marks a configuration of a real object (`scripts/check_private.py`):
  `Loaded.private` is then true, and a run folder says so first (`muoscene.provenance`).

What YAML would read in silence and is refused here:
- a key twice in one mapping;
- a tab in the indentation of a line;
- `yes`, `no`, `on`, `off` without quotes, which YAML 1.1 reads as true and false;
- a number with a leading zero, 010, which YAML 1.1 reads as 8 in octal;
- tags other than those of plain YAML, aliases that refer to themselves, more than one
  document in a file.
Values are read as YAML 1.2 does: `3e4` is a number (PyYAML reads it as text), `1:30` is text
(PyYAML reads it as 90), a date without quotes is a date and is refused where a name is
expected; `1,5` is text and is refused where a number is expected, with the advice to write
`1.5`; `.inf` and `.nan` are text.

The resolved configuration (`Loaded.resolved`) is what the schema makes of the files: every
field with its value, defaults included, the included files merged and `include` gone. Its
hash (`Loaded.sha256`) is the SHA-256 of it as canonical JSON — keys sorted, no spaces, UTF-8
(conventions, "Expected map"); the same configuration in other files, with other comments or
another order of keys, has the same hash.

Layer 0: imports only pydantic, PyYAML and the standard library.
"""

from __future__ import annotations

import datetime
import difflib
import hashlib
import json
import pathlib
import re
from dataclasses import dataclass, field
from typing import Annotated, get_args, get_origin

import yaml
from pydantic import ValidationError

from . import schema

PRIVATE_MARKER = "# PRIVATE-SITE"
"""The line that marks a configuration of a real object (`scripts/check_private.py`)."""
MAX_PROBLEMS = 10
"""At most this many problems are reported at once; the rest are counted."""
STANDARD_TAGS = frozenset(
    f"tag:yaml.org,2002:{name}" for name in ("str", "int", "float", "bool", "null", "timestamp", "map", "seq")
)
INTEGER = re.compile(r"[-+]?[0-9]+")
LEADING_ZERO = re.compile(r"[-+]?0[0-9]+")
NUMBER = re.compile(r"[-+]?([0-9]+\.[0-9]*|\.[0-9]+|[0-9]+)([eE][-+]?[0-9]+)?")
DATE = re.compile(r"[0-9]{4}-[0-9]{2}-[0-9]{2}")
TIME = re.compile(
    r"[0-9]{4}-[0-9]{2}-[0-9]{2}[Tt ][0-9]{2}:[0-9]{2}(:[0-9]{2}(\.[0-9]+)?)?([Zz]|[-+][0-9]{2}:?[0-9]{2})?"
)
DECIMAL_COMMA = re.compile(r"[-+]?[0-9]+,[0-9]+")
NOT_BOOLEANS = frozenset({"yes", "no", "on", "off"})
_NO_VALUE = object()


@dataclass(frozen=True)
class Location:
    """Where a value is written: the file as shown to the user, the line and the column, from 1."""

    file: str
    line: int | None = None
    column: int | None = None


@dataclass(frozen=True)
class Problem:
    """One thing wrong with a configuration, and where it is."""

    message: str
    location: Location | None = None
    where: str = ""
    field: str | None = None
    value: object = _NO_VALUE

    def __str__(self) -> str:
        head = "error"
        if self.location is not None:
            head += f" in {self.location.file}"
            if self.location.line is not None:
                head += f", line {self.location.line}"
        parts = [head]
        if self.where:
            parts.append(self.where)
        if self.field:
            parts.append(f'field "{self.field}"')
        text = ", ".join(parts)
        text += f": {_shown(self.value)}" if self.value is not _NO_VALUE else ":"
        lines = self.message.splitlines() or [""]
        return "\n".join([text, *(f"  {line}" for line in lines)])


class ConfigError(ValueError):
    """A configuration that cannot be used: one or more `Problem`s, each with its place."""

    def __init__(self, problems, more: int = 0) -> None:
        self.problems = tuple(problems)
        self.more = more
        super().__init__(str(self))

    def __str__(self) -> str:
        text = "\n".join(str(p) for p in self.problems)
        if self.more:
            text += f"\nand {self.more} more problem{'s' if self.more > 1 else ''} of the same files"
        return text


@dataclass(frozen=True)
class Source:
    """A file read for a configuration: its path, its name as shown, its bytes, whether it is private."""

    path: pathlib.Path
    shown: str
    data: bytes
    private: bool

    @property
    def sha256(self) -> str:
        """SHA-256 of the bytes of the file."""
        return hashlib.sha256(self.data).hexdigest()


@dataclass(frozen=True)
class Loaded:
    """A configuration as read: the run, the resolved values and where every value came from."""

    path: pathlib.Path
    run: schema.Run
    data: dict
    locations: dict = field(repr=False)
    sources: tuple[Source, ...] = ()

    @property
    def resolved(self) -> dict:
        """The resolved configuration as plain values, defaults included."""
        return self.run.model_dump(mode="json")

    @property
    def sha256(self) -> str:
        """SHA-256 of the resolved configuration as canonical JSON (conventions, "Expected map")."""
        return configuration_sha256(self.resolved)

    @property
    def private(self) -> bool:
        """Whether a file of the configuration carries the line `# PRIVATE-SITE`."""
        return any(source.private for source in self.sources)

    def locate(self, path) -> Location | None:
        """The place of the value at `path`, or of the nearest mapping or list that holds it."""
        return _locate(self.locations, tuple(path), self.sources[0].shown if self.sources else str(self.path))

    def problem(self, path, message: str, *, value=_NO_VALUE) -> Problem:
        """A `Problem` at `path` of the configuration (keys and list indices)."""
        path = tuple(path)
        where, name = _where(path, self.data)
        return Problem(message, self.locate(path), where, name, value)

    def error(self, path, message: str, *, value=_NO_VALUE) -> ConfigError:
        """A `ConfigError` at `path` of the configuration."""
        return ConfigError([self.problem(path, message, value=value)])

    def error_from(self, error: Exception, path=()) -> ConfigError:
        """The `ConfigError` for an error raised while building the objects of a run.

        The place is `path` followed by the `config_path` that `muoscene.config.at` gave the error.
        Where the message names one field of the mapping at that place, or one item of a list in
        it by its quoted name, the place is narrowed to it, and the value of a field is shown.
        """
        if isinstance(error, ConfigError):
            return error
        full = _refine(tuple(path) + tuple(getattr(error, "config_path", ())), str(error), self.data)
        value = _node(self.data, full)
        shown = value if full and _scalar(value) else _NO_VALUE
        return self.error(full, str(error), value=shown)


def configuration_sha256(resolved: dict) -> str:
    """SHA-256 of a resolved configuration as canonical JSON: keys sorted, no spaces, UTF-8."""
    text = json.dumps(resolved, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def load(path) -> Loaded:
    """Read the configuration of a run from `path` and the files it includes, and check it.

    Returns a `Loaded`; raises `ConfigError` with every problem found, at most `MAX_PROBLEMS`.
    """
    top = _absolute(pathlib.Path(path))
    data, locations, sources = read(top)
    try:
        run = schema.Run.model_validate(data)
    except ValidationError as error:
        items = sorted(error.errors(), key=lambda item: item["type"] != "extra_forbidden")  # stable
        problems = [_from_pydantic(item, data, locations, sources) for item in items]
        raise ConfigError(problems[:MAX_PROBLEMS], max(0, len(problems) - MAX_PROBLEMS)) from None
    loaded = Loaded(top, run, data, locations, sources)
    crossed = schema.cross_check(run)
    if crossed:
        problems = [loaded.problem(p, m, value=_shown_or_not(_node(data, p))) for p, m in crossed]
        raise ConfigError(problems[:MAX_PROBLEMS], max(0, len(problems) - MAX_PROBLEMS))
    return loaded


def read(path) -> tuple[dict, dict, tuple[Source, ...]]:
    """The values of a configuration with its includes merged, where each was written, and the files.

    Nothing is checked against the schema; what YAML itself would get wrong is refused.
    """
    top = _absolute(pathlib.Path(path))
    if not top.is_file():
        raise ConfigError([Problem(f"no such file: {top}{_listing(top.parent)}", Location(str(top)))])
    sources: list[Source] = []
    data, locations = _tree(top, top.parent, (), sources)
    return data, locations, tuple(sources)


# ------------------------------------------------------------------ files and includes


def _absolute(path: pathlib.Path) -> pathlib.Path:
    return pathlib.Path(path).expanduser().absolute()


def _shown_name(path: pathlib.Path, root: pathlib.Path) -> str:
    try:
        return str(path.relative_to(root))
    except ValueError:
        return str(path)


def _listing(folder: pathlib.Path) -> str:
    try:
        names = sorted(p.name for p in folder.iterdir() if p.suffix.lower() in (".yaml", ".yml"))
    except OSError:
        return ""
    return f". In that folder: {', '.join(names)}" if names else ""


def _tree(path: pathlib.Path, root: pathlib.Path, chain: tuple, sources: list) -> tuple[dict, dict]:
    shown = _shown_name(path, root)
    raw = path.read_bytes()
    source_data, locations = _parse(raw, shown)
    lines = raw.decode("utf-8-sig", errors="replace").splitlines()
    sources.append(Source(path, shown, raw, any(line.strip() == PRIVATE_MARKER for line in lines)))
    include = source_data.pop("include", None)
    if include is None:
        return source_data, locations
    names = [include] if isinstance(include, str) else include
    if not isinstance(names, list) or not all(isinstance(n, str) and n.strip() for n in names):
        here = _locate(locations, ("include",), shown)
        raise ConfigError([Problem("include names a file or a list of files", here, field="include")])
    merged, where = dict(source_data), dict(locations)
    owner = {key: shown for key in source_data}
    for k, name in enumerate(names):
        here = _locate(locations, ("include", k) if isinstance(include, list) else ("include",), shown)
        target = _absolute(path.parent / name.replace("\\", "/"))
        resolved = target.resolve()
        if not target.is_file():
            raise ConfigError(
                [
                    Problem(
                        f"no such file: {target}{_listing(target.parent)}", here, field="include", value=name
                    )
                ]
            )
        if resolved in chain or resolved == path.resolve():
            loop = " -> ".join([*(_shown_name(p, root) for p in chain), shown, _shown_name(target, root)])
            raise ConfigError([Problem(f"a file includes itself: {loop}", here, field="include", value=name)])
        if any(s.path.resolve() == resolved for s in sources):
            raise ConfigError(
                [Problem("this file is included twice; include it once", here, field="include", value=name)]
            )
        data, places = _tree(target, root, (*chain, path.resolve()), sources)
        places = {key: place for key, place in places.items() if key}  # the file of () is the including one
        for key in data:
            if key in merged:
                first = where.get((key,))
                at = f"{first.file}, line {first.line}" if first and first.line else owner[key]
                raise ConfigError(
                    [
                        Problem(
                            f"{key} is given in two files; it is also in {at}", places.get((key,)), field=key
                        )
                    ]
                )
            merged[key] = data[key]
            owner[key] = _shown_name(target, root)
        where.update(places)
    return merged, where


# ------------------------------------------------------------------ YAML


def _parse(raw: bytes, shown: str) -> tuple[dict, dict]:
    try:
        text = raw.decode("utf-8-sig")
    except UnicodeDecodeError as error:
        line = raw[: error.start].count(b"\n") + 1
        raise ConfigError(
            [
                Problem(
                    "the file is not in UTF-8: save it as UTF-8 (in Notepad: Save as, Encoding UTF-8)",
                    Location(shown, line),
                )
            ]
        ) from None
    for number, line in enumerate(text.splitlines(), start=1):
        indent = line[: len(line) - len(line.lstrip(" \t"))]
        if "\t" in indent:
            raise ConfigError(
                [
                    Problem(
                        "a tab in the indentation: indent with spaces",
                        Location(shown, number, indent.index("\t") + 1),
                    )
                ]
            )
    try:
        nodes = list(yaml.compose_all(text, Loader=yaml.SafeLoader))
    except yaml.YAMLError as error:
        mark = getattr(error, "problem_mark", None)
        problem = getattr(error, "problem", None) or str(error)
        if "\\t" in repr(problem) or "'\\t'" in str(error):
            problem = "a tab character: use spaces"
        raise ConfigError(
            [
                Problem(
                    f"this is not valid YAML: {problem}",
                    Location(shown, mark.line + 1 if mark else None, mark.column + 1 if mark else None),
                )
            ]
        ) from None
    if not nodes or nodes[0] is None:
        raise ConfigError([Problem("the file is empty", Location(shown))])
    if len(nodes) > 1:
        raise ConfigError(
            [Problem("the file holds more than one YAML document (---): one is read", Location(shown))]
        )
    node = nodes[0]
    if not isinstance(node, yaml.MappingNode):
        raise ConfigError(
            [
                Problem(
                    "a configuration file is a mapping of keys to values",
                    Location(shown, node.start_mark.line + 1),
                )
            ]
        )
    locations: dict = {(): Location(shown, None)}
    return _value(node, (), shown, locations, set()), locations


def _place(shown: str, node) -> Location:
    return Location(shown, node.start_mark.line + 1, node.start_mark.column + 1)


def _value(node, path: tuple, shown: str, locations: dict, active: set):
    if id(node) in active:
        raise ConfigError([Problem("an alias that refers to itself", _place(shown, node))])
    if node.tag not in STANDARD_TAGS:
        raise ConfigError([Problem(f"the tag {node.tag} is not read: plain YAML only", _place(shown, node))])
    if isinstance(node, yaml.ScalarNode):
        return _scalar_value(node, shown, path)
    active = active | {id(node)}
    if isinstance(node, yaml.SequenceNode):
        out = []
        for i, item in enumerate(node.value):
            locations[(*path, i)] = _place(shown, item)
            out.append(_value(item, (*path, i), shown, locations, active))
        return out
    out = {}
    for key_node, value_node in node.value:
        if not isinstance(key_node, yaml.ScalarNode):
            raise ConfigError([Problem("a key is a plain word", _place(shown, key_node))])
        key = key_node.value
        if key in out:
            first = locations[(*path, key)]
            raise ConfigError(
                [
                    Problem(
                        f"{key} is given twice in this mapping, first on line {first.line}",
                        _place(shown, key_node),
                        field=key,
                    )
                ]
            )
        locations[(*path, key)] = _place(shown, key_node)
        out[key] = _value(value_node, (*path, key), shown, locations, active)
    return out


def _scalar_value(node, shown: str, path: tuple = ()):
    text = node.value
    if node.style is not None:  # quoted, literal or folded: text
        return text
    lowered = text.lower()
    if text in ("", "~") or lowered == "null":
        return None
    if lowered in ("true", "false"):
        return lowered == "true"
    if lowered in NOT_BOOLEANS:
        raise ConfigError(
            [
                Problem(
                    f"{text}: write true or false, or put it in quotes if it is text",
                    _place(shown, node),
                    field=_render(path) or None,
                )
            ]
        )
    if INTEGER.fullmatch(text):
        if LEADING_ZERO.fullmatch(text):
            raise ConfigError(
                [
                    Problem(
                        f"{text}: write {int(text)} without the leading zero (YAML reads 010 as 8), or put it"
                        " in quotes if it is text",
                        _place(shown, node),
                        field=_render(path) or None,
                    )
                ]
            )
        return int(text)
    if NUMBER.fullmatch(text):
        return float(text)
    try:
        if DATE.fullmatch(text):
            return datetime.date.fromisoformat(text)
        if TIME.fullmatch(text):
            return datetime.datetime.fromisoformat(text)
    except ValueError:
        return text
    return text


# ------------------------------------------------------------------ places and messages


def _node(data, path):
    node = data
    for element in path:
        try:
            node = node[element]
        except (KeyError, IndexError, TypeError):
            return None
    return node


def _scalar(value) -> bool:
    return value is None or isinstance(value, str | int | float | bool | datetime.date)


def _shown_or_not(value):
    return value if _scalar(value) and value is not None else _NO_VALUE


def _shown(value) -> str:
    if isinstance(value, str):
        text = json.dumps(value, ensure_ascii=False)
    elif isinstance(value, bool) or value is None:
        text = json.dumps(value)
    elif isinstance(value, datetime.date):
        text = value.isoformat()
    elif isinstance(value, int | float):
        text = repr(value)
    else:
        text = json.dumps(value, ensure_ascii=False, default=str)
    return text if len(text) <= 80 else text[:77] + "..."


def _locate(locations: dict, path: tuple, fallback: str) -> Location | None:
    for n in range(len(path), -1, -1):
        found = locations.get(path[:n])
        if found is not None:
            return found
    return Location(fallback)


def _render(path) -> str:
    out = ""
    for element in path:
        out += f"[{element}]" if isinstance(element, int) else (f".{element}" if out else str(element))
    return out


def _where(path: tuple, data) -> tuple[str, str | None]:
    """The place shown before the field — `detectors[1] (tilted)` — and the field."""
    for i in range(len(path) - 1, -1, -1):
        if isinstance(path[i], int):
            item = _node(data, path[: i + 1])
            if isinstance(item, dict) and isinstance(item.get("name"), str):
                head = f"{_render(path[: i + 1])} ({item['name']})"
                return head, (_render(path[i + 1 :]) or None)
    last = max((i for i, e in enumerate(path) if isinstance(e, str)), default=None)
    if last is None:
        return _render(path), None
    return _render(path[:last]), _render(path[last:])


def _refine(path: tuple, message: str, data) -> tuple:
    """Narrow the place of a message to the item of a list it names, then to the field it names."""
    node = _node(data, path)
    if isinstance(node, dict):
        hits = []
        for key, value in node.items():
            if isinstance(value, list):
                for i, item in enumerate(value):
                    name = item.get("name") if isinstance(item, dict) else None
                    if isinstance(name, str) and (f"'{name}'" in message or f'"{name}"' in message):
                        hits.append((key, i))
        if len(hits) == 1:
            path, node = path + hits[0], _node(data, path + hits[0])
    if isinstance(node, dict):
        named = [
            key
            for key in node
            if isinstance(key, str) and re.search(rf"(?<![\w.]){re.escape(key)}(?!\w)", message)
        ]
        if len(named) == 1 and named[0] != "name":
            path = (*path, named[0])
    return path


def _data_path(loc: tuple, data) -> tuple:
    """The path of a pydantic error in the data: the tags of unions and the names of validators dropped."""
    out, node = [], data
    for n, element in enumerate(loc):
        present = (isinstance(node, dict) and element in node) or (
            isinstance(node, list) and isinstance(element, int) and 0 <= element < len(node)
        )
        if present:
            out.append(element)
            node = node[element]
        elif n == len(loc) - 1 and isinstance(element, str) and isinstance(node, dict):
            out.append(element)  # a missing or unknown field: the place of its mapping
            node = None
    return tuple(out)


EXPECTED = {
    "float_type": "a number",
    "int_type": "a whole number",
    "string_type": "text",
    "bool_type": "true or false",
    "list_type": "a list",
    "dict_type": "a mapping of keys to values",
    "model_type": "a mapping of keys to values",
    "model_attributes_type": "a mapping of keys to values",
    "tuple_type": "a list",
}


def _given(value) -> str:
    if value is None:
        return "nothing (an empty value)"
    if isinstance(value, bool):
        return f"{json.dumps(value)}"
    if isinstance(value, datetime.date):
        return f"the date {value.isoformat()}: put it in quotes if it is text"
    if isinstance(value, str):
        hint = ""
        if DECIMAL_COMMA.fullmatch(value.strip()):
            hint = f": write {value.strip().replace(',', '.')}, with a decimal point"
        elif value.strip().lower() in (".inf", "-.inf", "+.inf", ".nan", "inf", "nan", "infinity"):
            hint = ": a finite number is needed"
        return f"the text {json.dumps(value, ensure_ascii=False)}{hint}"
    if isinstance(value, dict):
        return "a mapping"
    if isinstance(value, list):
        return "a list"
    return repr(value)


def _lengths(path, data) -> tuple[int | None, int | None]:
    """The least and the most number of items the list at `path` may hold, from its annotation."""
    annotation = schema.annotation_at(path, data)
    lowest = highest = None
    while get_origin(annotation) is Annotated:
        arguments = get_args(annotation)
        for info in arguments[1:]:
            for constraint in getattr(info, "metadata", ()):
                lowest = getattr(constraint, "min_length", lowest)
                highest = getattr(constraint, "max_length", highest)
        annotation = arguments[0]
    model = schema.model_at(path[:-1], data) if path else None
    info = model.model_fields.get(path[-1]) if model is not None and isinstance(path[-1], str) else None
    for constraint in getattr(info, "metadata", ()):
        lowest = getattr(constraint, "min_length", lowest)
        highest = getattr(constraint, "max_length", highest)
    return lowest, highest


def _from_pydantic(item: dict, data, locations: dict, sources) -> Problem:
    kind, loc, given = item["type"], tuple(item["loc"]), item.get("input")
    ctx = item.get("ctx") or {}
    path = _data_path(loc, data)
    top = sources[0].shown if sources else "configuration"
    where, name = _where(path, data)
    location = _locate(locations, path, top)
    value = _NO_VALUE
    if kind == "missing":
        model = schema.model_at(path[:-1], data)
        described = (
            model.model_fields[path[-1]].description if model and path[-1] in model.model_fields else ""
        )
        message = f"is missing: {described}" if described else "is missing"
        return Problem(message, location, where, name)
    if kind == "extra_forbidden":
        model = schema.model_at(path[:-1], data)
        allowed = sorted(model.model_fields) if model else []
        close = difflib.get_close_matches(str(path[-1]), allowed, n=1, cutoff=0.6)
        if close:
            message = f'no such field. Did you mean "{close[0]}"?'
        else:
            message = f"no such field. Fields here: {', '.join(allowed)}" if allowed else "no such field"
        return Problem(message, location, where, name)
    if kind in ("union_tag_invalid", "union_tag_not_found"):
        kinds = schema.kinds_at(path, data)
        known = ", ".join(kinds) if kinds else str(ctx.get("expected_tags", "")).replace("'", "")
        if kind == "union_tag_invalid":
            message = f"kind {json.dumps(ctx.get('tag'))} is not known here; kind is one of: {known}"
            sub = (*path, "kind")
            return Problem(message, _locate(locations, sub, top), *_where(sub, data), ctx.get("tag"))
        return Problem(f'"kind" is missing; it is one of: {known}', location, where, name)
    if kind in EXPECTED:
        message = f"expected {EXPECTED[kind]}, not {_given(given)}"
        return Problem(message, location, where, name, given if _scalar(given) else _NO_VALUE)
    if _scalar(given):
        value = given
    if kind in ("greater_than", "greater_than_equal", "less_than", "less_than_equal"):
        words = {
            "greater_than": "greater than",
            "greater_than_equal": "at least",
            "less_than": "less than",
            "less_than_equal": "at most",
        }[kind]
        bound = next(iter(ctx.values()), "")
        message = (
            f"must be {words} {bound:g}" if isinstance(bound, int | float) else f"must be {words} {bound}"
        )
    elif kind == "literal_error":
        message = f"must be one of: {ctx.get('expected', '')}"
    elif kind in ("too_short", "too_long"):
        lowest, highest = _lengths(path, data)
        actual = ctx.get("actual_length")
        if lowest is not None and lowest == highest:
            message = f"needs {lowest} value{'s' if lowest != 1 else ''}, not {actual}"
        elif kind == "too_short":
            message = (
                f"needs at least {ctx.get('min_length')} value{'s' if ctx.get('min_length') != 1 else ''}"
            )
        else:
            message = f"takes at most {ctx.get('max_length')} values, not {actual}"
        value = _NO_VALUE
    elif kind == "string_too_short":
        message = "must not be empty"
    elif kind == "finite_number":
        message = "must be a finite number"
    elif kind == "value_error":
        message = str(ctx.get("error", item["msg"]))
        if isinstance(given, dict):
            value = _NO_VALUE
    else:
        message = item["msg"]
    return Problem(message, location, where, name, value)
