"""Comparison with measured data.

Tracks -> counts in the same DirectionGrid with the same cuts; data/model ratio, pulls, chi2;
fit of densities by region with nuisance parameters. File reading lives in `io`.

Version 0.1 has `bin_tracks` and `BinnedTracks` (`docs/notes/tracks.md`) and the first comparison:
`azimuth_profile`, `rotated` and `roll_scan` (`docs/notes/compare.md`); pulls and fits come later.

Layer 4: may import only `muoscene` modules of layer <= 4 (see `muoscene._layers`).
"""

from .binning import BinnedTracks, bin_tracks
from .compare import AzimuthProfile, RollScan, azimuth_profile, roll_scan, rotated

__all__ = [
    "AzimuthProfile",
    "BinnedTracks",
    "RollScan",
    "azimuth_profile",
    "bin_tracks",
    "roll_scan",
    "rotated",
]
