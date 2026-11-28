"""config.defaults — the values a configuration takes when a field is not given.

Every default of an option of a run is written here once. The modules that use one import it
from here (`muoscene.detectors.grid`, `muoscene.model.expected`, `muoscene.transport.direct`),
and the schema (`muoscene.config.schema`) gives it to its field and to the reference of the
configuration (`docs/configuration.md`), so that the default of a run from the command line and
that of a call from Python are one number (decided on 28 November 2026, roadmap 0.1-11).

What has no default has none on purpose: the threshold of a detector (conventions, "Detector
energy response"), the seed of a run (conventions, "Randomness"), what a run does with bins the
reference flux has no number for.

Layer 0.
"""

DEFAULT_TAN_MAX = 1.0
"""Half-width of the default grid in the slopes: the cone of the preliminary calculation, 45 degrees."""
DEFAULT_BIN_WIDTH = 0.05
"""Bin width of the default grid in the slopes: 2.9 degrees on the axis, 40 × 40 bins (21 November 2026).

Of these bins 1176 lie in the circle of the default `tan_max`, 148 are cut by it and 276 lie outside."""
DEFAULT_SUPERSAMPLE = 4
"""Sub-samples per side of a bin by default: 16 directions per bin (21 November 2026)."""
CHECK_DIRECTIONS = 256
"""Lines of sight per detector on which a run compares the fast path with Mulder: 0.3 s on a Linux VM"""
CHECK_LIMIT = 5.0e-3
"""Largest deviation of the fast path from the direct one a run accepts: the 0.5 % of the roadmap."""
