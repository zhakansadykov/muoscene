"""Configuration schema and loading.

The pydantic schema (`muoscene.config.schema`) is the single source of truth for every option
and doubles as the configuration reference in the documentation (`docs/configuration.md`). The
loader (`muoscene.config.loader`) reads YAML, resolves `include`, keeps for every value the file
and the line it came from, validates the whole against the schema, fills defaults
(`muoscene.config.defaults`) and produces the fully resolved configuration stored in each run
folder, with its hash. A type of object is chosen by a field `kind` of its mapping (a detector
type, a scene, a body, a shape, a grid); no registry is needed in version 0.1.

This package validates only; objects are built by each module's `from_config`, and `at` marks
the errors they raise with the place of the configuration they come from.

Layer 0: may import only `muoscene` modules of layer <= 0 (see `muoscene._layers`).
"""

import contextlib


@contextlib.contextmanager
def at(*path):
    """Mark a ValueError raised inside with the place in the configuration it comes from.

    path   keys and list indices from the top of the configuration, or from the place an
           enclosing `at` marks: `at("scene")` around `at("piers", 0)` gives ("scene", "piers", 0)

    The path is put in front of the attribute `config_path` of the error, and the error raised
    again; `muoscene.config.loader.Loaded.error` turns it into a message that names the file,
    the line and the field.
    """
    try:
        yield
    except ValueError as error:
        error.config_path = tuple(path) + tuple(getattr(error, "config_path", ()))
        raise
