"""data.compare — tracks against an expected map: distributions around the normal, in rings.

The first comparison of data with the model (roadmap 0.1-16, decided on 2 December 2026,
`docs/notes/compare.md`). The counts of binned tracks and the counts of an expected map, on one
grid, are summed over sectors of the angle around the normal of the film inside rings of the
angle from the normal, and each ring is normalised on its own:

- Angles. The angle from the normal is arctan sqrt(tx² + ty²); for a horizontal film it is the
  zenith angle. The angle in the plane of the film is atan2(ty, tx), from x_d towards y_d,
  counter-clockwise seen from the tip of the normal, 0 to 360 degrees. It is not the azimuth of
  `docs/conventions.md`, which runs from true north clockwise (revision 9, "Angles in the frame
  of a detector").
- Bins. A bin of the grid belongs to the ring and the sector of its centre, for the tracks and
  for the model alike, so the two are sums over the same bins. Only whole bins with a number
  enter: a bin the model accepts in part — cut by the acceptance circle, by the horizon or by the
  plane of the detector — and a bin the map has no number for are left out and counted.
- Normalisation. In each ring the model is scaled to the number of tracks of the ring: the
  exposure, the efficiency and their dependence on the angle from the normal are not compared.
  What is compared is the shape around the normal — the position, width and depth of shadows.
- Errors. Those of the tracks are Poisson, sqrt(N) of a sector. An expected map carries no
  error per bin, so the model has none here; how far the fast path is from Mulder is in the
  attribute "fast_vs_direct" of the map.
- χ². Pearson's, sum of (N − sM)²/(sM) over the sectors of a ring with s the scale of the ring,
  and sectors − 1 degrees of freedom. It describes the disagreement and is not a test: with
  10⁶ tracks the statistical error is far below what the scene is known to.
- Roll. `roll_scan` turns the tracks about the normal by each angle of a list, bins them again
  and keeps χ² against the one map. For a horizontal film this equals turning the model: the
  open-sky flux does not depend on the azimuth and the acceptance is a circle. For a tilted film
  it does not — the horizon moves in the frame of the film — and the scan is refused.

Layer 4: may import only `muoscene` modules of layer <= 4 (see `muoscene._layers`).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import xarray as xr

from ..detectors import Pose, TrackSet
from ..model import expected_counts, grid_of
from .binning import BinnedTracks, bin_tracks

WHOLE = 1e-9
"""A bin is whole when the solid angle the model accepts is that of the bin within this relative
difference; the two are computed by different formulas and agree to 3e-13."""


def _frozen(values, dtype) -> np.ndarray:
    array = np.array(values, dtype=dtype)
    array.flags.writeable = False
    return array


def _rings(rings_deg, shown_only_deg) -> list[tuple[float, float, bool]]:
    rings = []
    for compared, group in ((True, rings_deg), (False, shown_only_deg)):
        for ring in group:
            try:
                low, high = (float(value) for value in ring)
            except (TypeError, ValueError):
                raise ValueError(
                    "a ring is a pair of angles from the normal in degrees, (low, high)"
                ) from None
            if not 0.0 <= low < high < 90.0:
                raise ValueError(f"a ring needs 0 <= low < high < 90 degrees, not ({low:g}, {high:g})")
            rings.append((low, high, compared))
    if not any(compared for _, _, compared in rings):
        raise ValueError("rings_deg must name at least one ring")
    rings.sort()
    for (_, high, _), (low, _, _) in zip(rings, rings[1:], strict=False):
        if low < high:
            raise ValueError("rings must not overlap")
    return rings


def _sectors(step_deg) -> int:
    if isinstance(step_deg, bool) or not isinstance(step_deg, int | float) or not 0 < step_deg <= 360:
        raise ValueError("step_deg must be a positive number of degrees")
    n = round(360.0 / step_deg)
    if abs(n * step_deg - 360.0) > 1e-9:
        raise ValueError(f"step_deg must divide 360 degrees: {step_deg:g} does not")
    return n


@dataclass(frozen=True, eq=False)
class AzimuthProfile:
    """Tracks and model in sectors of the angle around the normal, ring by ring.

    detector        name of the detector of the map
    hypothesis      name of the hypothesis of the map
    rings_deg       rings of the angle from the normal, degrees; shape (rings, 2), from the normal out
    compared        whether a ring is one of the comparison (True) or only shown; shape (rings,)
    edges_deg       edges of the sectors of the angle in the plane of the film, degrees, from 0 to
                    360; shape (sectors + 1,)
    counts          tracks in each sector; shape (rings, sectors), integers
    expected        counts of the model in each sector, as the map gives them; the same shape
    solid_angle_sr  solid angle of the bins of each sector, sr; the same shape
    bins            bins of the grid in each sector; the same shape
    bins_cut        bins inside the rings left out because the model accepts them in part
    bins_without_number
                    bins inside the rings left out because the map has no number for them

    A sector without a bin has no value: `data`, `model` and `ratio` are masked there. Arrays are
    read-only. See the module docstring for the normalisation, the errors and χ².
    """

    detector: str
    hypothesis: str
    rings_deg: np.ndarray
    compared: np.ndarray
    edges_deg: np.ndarray
    counts: np.ndarray
    expected: np.ndarray
    solid_angle_sr: np.ndarray
    bins: np.ndarray
    bins_cut: int
    bins_without_number: int

    def __post_init__(self) -> None:
        rings = _frozen(self.rings_deg, float)
        compared = _frozen(self.compared, bool)
        edges = _frozen(self.edges_deg, float)
        if rings.ndim != 2 or rings.shape[1] != 2 or compared.shape != (rings.shape[0],):
            raise ValueError("rings_deg has the shape (rings, 2) and compared the shape (rings,)")
        if edges.ndim != 1 or edges.size < 2:
            raise ValueError("edges_deg holds the edges of at least one sector")
        shape = (rings.shape[0], edges.size - 1)
        arrays = {
            "counts": _frozen(self.counts, np.int64),
            "expected": _frozen(self.expected, float),
            "solid_angle_sr": _frozen(self.solid_angle_sr, float),
            "bins": _frozen(self.bins, np.int64),
        }
        for name, array in arrays.items():
            if array.shape != shape:
                raise ValueError(f"{name} must have the shape (rings, sectors), {shape}")
            if not np.all(np.isfinite(array)) or np.any(array < 0):
                raise ValueError(f"{name} must be finite and not negative")
        empty = arrays["bins"] == 0
        if np.any(arrays["counts"][empty] != 0) or np.any(arrays["expected"][empty] != 0.0):
            raise ValueError("a sector without a bin holds neither tracks nor expected counts")
        for index, (low, high) in enumerate(rings):
            if arrays["counts"][index].sum() == 0 or not arrays["expected"][index].sum() > 0.0:
                raise ValueError(
                    f"the ring {low:g}-{high:g} degrees has no tracks or no expected counts:"
                    " there is nothing to normalise"
                )
        for name, array in {"rings_deg": rings, "compared": compared, "edges_deg": edges, **arrays}.items():
            object.__setattr__(self, name, array)

    @property
    def centers_deg(self) -> np.ndarray:
        """Middle of each sector, degrees; shape (sectors,)."""
        return 0.5 * (self.edges_deg[:-1] + self.edges_deg[1:])

    @property
    def scale(self) -> np.ndarray:
        """Tracks of a ring over the expected counts of the ring: the factor of the model; shape (rings,)."""
        return self.counts.sum(axis=1) / self.expected.sum(axis=1)

    def _density(self, values: np.ndarray) -> np.ma.MaskedArray:
        """Values per solid angle in units of that of their ring; masked where a sector has no bin."""
        empty = self.bins == 0
        mean = values.sum(axis=1) / self.solid_angle_sr.sum(axis=1)
        solid = np.where(empty, 1.0, self.solid_angle_sr)
        return np.ma.MaskedArray(values / solid / mean[:, None], mask=empty)

    @property
    def data(self) -> np.ma.MaskedArray:
        """Tracks per solid angle, in units of the mean of the ring; shape (rings, sectors)."""
        return self._density(self.counts.astype(float))

    @property
    def data_error(self) -> np.ma.MaskedArray:
        """Poisson error of `data`, sqrt(N) of the sector in the same units."""
        counts = self.counts.astype(float)
        relative = np.divide(1.0, np.sqrt(counts), out=np.zeros_like(counts), where=counts > 0)
        return self.data * relative

    @property
    def model(self) -> np.ma.MaskedArray:
        """Expected counts per solid angle, in units of the mean of the ring; shape (rings, sectors)."""
        return self._density(self.expected)

    @property
    def ratio(self) -> np.ma.MaskedArray:
        """Tracks over the scaled model, N/(sM); masked where there is no bin or the model expects nothing."""
        scaled = self.scale[:, None] * self.expected
        nothing = scaled <= 0.0
        return np.ma.MaskedArray(self.counts / np.where(nothing, 1.0, scaled), mask=nothing)

    @property
    def ratio_error(self) -> np.ma.MaskedArray:
        """Poisson error of `ratio`, sqrt(N)/(sM)."""
        scaled = self.scale[:, None] * self.expected
        nothing = scaled <= 0.0
        return np.ma.MaskedArray(np.sqrt(self.counts) / np.where(nothing, 1.0, scaled), mask=nothing)

    @property
    def chi2(self) -> np.ndarray:
        """Pearson's χ² of each ring, sum of (N − sM)²/(sM) over its sectors; shape (rings,).

        A sector where the model expects nothing adds nothing when it holds no track and makes
        χ² infinite when it holds one.
        """
        scaled = self.scale[:, None] * self.expected
        nothing = scaled <= 0.0
        terms = (self.counts - scaled) ** 2 / np.where(nothing, 1.0, scaled)
        terms = np.where(nothing, np.where(self.counts > 0, math.inf, 0.0), terms)
        return terms.sum(axis=1)

    @property
    def ndf(self) -> np.ndarray:
        """Degrees of freedom of each ring: its sectors with a bin, less one for the scale; shape (rings,)."""
        return np.count_nonzero(self.bins > 0, axis=1) - 1

    def summary(self) -> list[dict]:
        """One dictionary of plain values per ring: the ring, tracks, sectors, scale, χ² and its degrees."""
        chi2, ndf, scale = self.chi2, self.ndf, self.scale
        return [
            {
                "ring_deg": [float(low), float(high)],
                "compared": bool(self.compared[index]),
                "tracks": int(self.counts[index].sum()),
                "bins": int(self.bins[index].sum()),
                "sectors": int(ndf[index]) + 1,
                "scale": float(scale[index]),
                "chi2": float(chi2[index]),
                "ndf": int(ndf[index]),
            }
            for index, (low, high) in enumerate(self.rings_deg)
        ]


def azimuth_profile(
    binned: BinnedTracks,
    expected: xr.Dataset,
    detector: str,
    hypothesis: str,
    *,
    rings_deg,
    step_deg: float,
    shown_only_deg=(),
) -> AzimuthProfile:
    """Tracks and model in sectors around the normal of the film, in rings of the angle from it.

    binned          tracks binned on the grid of the map (`bin_tracks`)
    expected        an `ExpectedMap`
    detector        name of the detector in the map
    hypothesis      name of the hypothesis in the map
    rings_deg       rings of the comparison: pairs (low, high) of the angle from the normal, degrees
    step_deg        width of a sector of the angle in the plane of the film, degrees; it divides 360
    shown_only_deg  more rings, summed and shown but marked as not compared

    Returns an `AzimuthProfile`. A ring without tracks or without expected counts is refused.
    """
    if not isinstance(binned, BinnedTracks):
        raise TypeError("binned must be a BinnedTracks: bin the tracks with bin_tracks first")
    grid = grid_of(expected)
    if binned.grid != grid:
        raise ValueError("the tracks must be binned on the grid of the map (muoscene.model.grid_of)")
    rings = _rings(rings_deg, shown_only_deg)
    n_sectors = _sectors(step_deg)
    model = expected_counts(expected, detector, hypothesis)
    accepted = expected["accepted_solid_angle_sr"].sel(detector=detector).values
    solid = expected["solid_angle_sr"].values
    whole = (accepted > 0.0) & (np.abs(accepted - solid) <= WHOLE * solid) & binned.accepted
    numbered = ~np.ma.getmaskarray(model)
    used = whole & numbered

    tx, ty = np.meshgrid(grid.tx_centers, grid.ty_centers)
    from_normal = np.degrees(np.arctan(np.hypot(tx, ty)))
    around = np.degrees(np.arctan2(ty, tx)) % 360.0
    sector = np.floor(around / step_deg).astype(int)
    sector[sector >= n_sectors] = 0
    ring = np.full(grid.shape, -1)
    for index, (low, high, _) in enumerate(rings):
        ring[(from_normal >= low) & (from_normal < high)] = index

    chosen = used & (ring >= 0)
    flat = ring[chosen] * n_sectors + sector[chosen]
    size = len(rings) * n_sectors
    shape = (len(rings), n_sectors)

    def summed(values) -> np.ndarray:
        return np.bincount(flat, weights=values[chosen], minlength=size).reshape(shape)

    return AzimuthProfile(
        detector=detector,
        hypothesis=hypothesis,
        rings_deg=[(low, high) for low, high, _ in rings],
        compared=[compared for _, _, compared in rings],
        edges_deg=np.arange(n_sectors + 1) * float(step_deg),
        counts=np.rint(summed(binned.counts.astype(float))),
        expected=summed(np.ma.filled(model, 0.0)),
        solid_angle_sr=summed(solid),
        bins=np.bincount(flat, minlength=size).reshape(shape),
        bins_cut=int(np.count_nonzero((ring >= 0) & ~whole)),
        bins_without_number=int(np.count_nonzero((ring >= 0) & whole & ~numbered)),
    )


def rotated(tracks: TrackSet, roll_deg: float) -> TrackSet:
    """The tracks turned about the normal of the film by `roll_deg`, as a new `TrackSet`.

    The turn is counter-clockwise seen from the tip of the normal, from x_d towards y_d, as the
    roll of a `Pose`: slopes and positions turn together and the frame stays. If a film lay
    rolled by γ against the pose the model assumes, `rotated(tracks, γ)` gives its tracks in the
    assumed frame. The sum of the turns is kept in `meta["rolled_deg"]`.
    """
    if not isinstance(tracks, TrackSet):
        raise TypeError("tracks must be a TrackSet")
    if isinstance(roll_deg, bool) or not isinstance(roll_deg, int | float) or not math.isfinite(roll_deg):
        raise ValueError("roll_deg must be a finite number of degrees")
    cosine, sine = math.cos(math.radians(roll_deg)), math.sin(math.radians(roll_deg))

    def turned(x, y):
        return cosine * x - sine * y, sine * x + cosine * y

    tx, ty = turned(tracks.tx, tracks.ty)
    x_m, y_m = (None, None) if tracks.x_m is None else turned(tracks.x_m, tracks.y_m)
    meta = tracks.meta
    meta["rolled_deg"] = float(meta.get("rolled_deg", 0.0)) + float(roll_deg)
    return TrackSet(
        tx,
        ty,
        frame=tracks.frame,
        source=tracks.source,
        detector=tracks.detector,
        x_m=x_m,
        y_m=y_m,
        area_cm2=tracks.area_cm2,
        exposure_days=tracks.exposure_days,
        cuts=tracks.cuts,
        meta=meta,
    )


@dataclass(frozen=True, eq=False)
class RollScan:
    """χ² of tracks against one map for a list of turns of the tracks about the normal.

    rolls_deg    the turns tried, degrees, as `rotated` takes them; shape (rolls,)
    chi2         Pearson's χ² of every ring at every turn; shape (rolls, rings)
    ndf          degrees of freedom of every ring; shape (rings,)
    rings_deg    the rings, degrees; shape (rings, 2)
    compared     the rings of the comparison; shape (rings,)
    best         index of the turn with the least `total`; the first one when several are equal
    profile      the `AzimuthProfile` at that turn

    The turn with the least χ² estimates the roll of the film against the pose the model assumes.
    The scan gives no error of it: the statistical one, from Δχ² = 1, would be far below what
    the scene is known to (see `docs/notes/compare.md`).
    """

    rolls_deg: np.ndarray
    chi2: np.ndarray
    ndf: np.ndarray
    rings_deg: np.ndarray
    compared: np.ndarray
    best: int
    profile: AzimuthProfile

    def __post_init__(self) -> None:
        rolls = _frozen(self.rolls_deg, float)
        chi2 = _frozen(self.chi2, float)
        if rolls.ndim != 1 or chi2.shape != (rolls.size, len(self.rings_deg)):
            raise ValueError("chi2 must have the shape (rolls, rings)")
        if not 0 <= self.best < rolls.size:
            raise ValueError("best must be the index of a turn")
        object.__setattr__(self, "rolls_deg", rolls)
        object.__setattr__(self, "chi2", chi2)
        object.__setattr__(self, "ndf", _frozen(self.ndf, np.int64))
        object.__setattr__(self, "rings_deg", _frozen(self.rings_deg, float))
        object.__setattr__(self, "compared", _frozen(self.compared, bool))

    @property
    def total(self) -> np.ndarray:
        """χ² summed over the rings of the comparison, for every turn; shape (rolls,)."""
        return self.chi2[:, self.compared].sum(axis=1)

    @property
    def total_ndf(self) -> int:
        """Degrees of freedom of `total`."""
        return int(self.ndf[self.compared].sum())

    @property
    def best_deg(self) -> float:
        """The turn with the least `total`, degrees."""
        return float(self.rolls_deg[self.best])


def roll_scan(
    tracks: TrackSet,
    expected: xr.Dataset,
    detector: str,
    hypothesis: str,
    *,
    pose: Pose,
    tan_max: float,
    rolls_deg,
    rings_deg,
    step_deg: float,
    shown_only_deg=(),
) -> RollScan:
    """Turn the tracks about the normal by each of `rolls_deg` and compare them with one map.

    tracks          a `TrackSet` in the frame of the detector
    expected        an `ExpectedMap`
    detector        name of the detector in the map
    hypothesis      name of the hypothesis in the map
    pose            the pose of the detector the map was computed for; its tilt must be zero
    tan_max         radius of the acceptance circle of the detector in the slopes
    rolls_deg       the turns to try, degrees; finite and different
    rings_deg, step_deg, shown_only_deg
                    as in `azimuth_profile`

    For every turn: `rotated`, `bin_tracks` with the cuts of the model, `azimuth_profile`. Returns
    a `RollScan`. Turning the tracks equals turning the model only for a horizontal film (see the
    module docstring); a tilted one is refused: compute a map for each roll of its pose instead.
    """
    if not isinstance(pose, Pose):
        raise TypeError("pose must be the Pose of the detector")
    if pose.tilt_deg != 0.0:
        raise ValueError(
            f"the film is tilted by {pose.tilt_deg:g} degrees: turning its tracks about the normal is not"
            " turning the model. Compute a map for each roll_deg of the pose and compare each"
        )
    rolls = np.array(rolls_deg, dtype=float).reshape(-1)
    if rolls.size == 0 or not np.all(np.isfinite(rolls)) or np.unique(rolls).size != rolls.size:
        raise ValueError("rolls_deg must hold at least one turn; finite and different numbers of degrees")
    grid = grid_of(expected)
    supersample = int(expected.attrs["supersample"])
    profiles = []
    for roll in rolls:
        binned = bin_tracks(
            rotated(tracks, float(roll)), grid, tan_max=tan_max, pose=pose, supersample=supersample
        )
        profiles.append(
            azimuth_profile(
                binned,
                expected,
                detector,
                hypothesis,
                rings_deg=rings_deg,
                step_deg=step_deg,
                shown_only_deg=shown_only_deg,
            )
        )
    chi2 = np.array([profile.chi2 for profile in profiles])
    first = profiles[0]
    best = int(np.argmin(chi2[:, first.compared].sum(axis=1)))
    return RollScan(
        rolls_deg=rolls,
        chi2=chi2,
        ndf=first.ndf,
        rings_deg=first.rings_deg,
        compared=first.compared,
        best=best,
        profile=profiles[best],
    )
