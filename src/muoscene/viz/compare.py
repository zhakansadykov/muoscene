"""viz.compare — tracks against the model around the normal of a film, a panel for each ring.

The figure of the first comparison with an exposure (roadmap 0.1-16, `docs/notes/compare.md`),
drawn from an `AzimuthProfile` of `muoscene.data`. Decided on 2 December 2026:

- A panel for a ring of the angle from the normal: the tracks as points with their Poisson
  errors, the model as a stepped line, both per solid angle in units of the mean of the ring;
  under it the ratio of the tracks to the scaled model.
- Data and model are shown alike and nothing is marked: no sector is coloured, shaded or named,
  a deviation is what the eye sees between the points and the line.
- One scale for every panel, from zero; one scale of the ratio for every figure, `RATIO_LIMITS`
  of `muoscene.viz.maps`, 0.8 to 1.2; a ratio beyond it is drawn as a triangle on the limit.
- The horizontal axis is the angle in the plane of the film from x_d towards y_d, not an
  azimuth from north: the frame of the film is what the scan knows.
- A ring that is only shown says so in its title.

Layer 5: may import only `muoscene` modules of layer <= 5 (see `muoscene._layers`).
"""

from __future__ import annotations

import math

import numpy as np

from .. import __version__
from ..data import AzimuthProfile
from . import style
from .maps import RATIO_LIMITS, _ratio_limits, _texts

DATA_GID = "muoscene-data-{ring}"
MODEL_GID = "muoscene-model-{ring}"
RATIO_GID = "muoscene-ratio-{ring}"
BEYOND_GID = "muoscene-{side}-{ring}"
NOTE_GID = "muoscene-not-compared-{ring}"
"""gid of the artists of the ring number `ring`: the points of the tracks, the line of the model,
the points of the ratio, the triangles of the ratios beyond the scale (`side` is "above" or "below") and the
note of a ring only shown."""

PANEL_MM = 50.0
"""Height of a panel with its ratio, mm."""
MODEL_COLOUR = "0.45"


def _count(n: int) -> str:
    return f"{n:,}".replace(",", " ")


NOT_COMPARED = "shown, not compared"
"""Written inside the panel of a ring that is only shown."""


def ring_title(profile: AzimuthProfile, ring: int) -> str:
    """Title of the panel of a ring: its angles from the normal, its tracks, χ² over its degrees."""
    low, high = profile.rings_deg[ring]
    chi2, ndf = float(profile.chi2[ring]), int(profile.ndf[ring])
    described = f"χ² = {chi2:.0f} / {ndf}" if math.isfinite(chi2) else f"χ² infinite / {ndf}"
    parts = [
        f"{low:g}–{high:g}°",
        f"{_count(int(profile.counts[ring].sum()))} tracks",
        described,
    ]
    return " · ".join(parts)


def azimuth_figure(
    profile: AzimuthProfile,
    *,
    limits=RATIO_LIMITS,
    columns: int = 2,
    width="full",
    annotate: bool = True,
    source: str = "",
):
    """Tracks and model in sectors around the normal of the film, a panel for each ring.

    profile     an `AzimuthProfile` (`muoscene.data.azimuth_profile`, or `RollScan.profile`)
    limits      the two ends of the scale of the ratio, below and above one
    columns     panels in a row
    width       a name of `muoscene.viz.style.WIDTHS_MM` or mm
    annotate    False leaves out the lines above and under the panels, for a caption to carry
    source      a line of the header on what the tracks are, such as "synthetic tracks, rolled back
                by 7°"; empty leaves it out

    Returns a `matplotlib.figure.Figure`.
    """
    import matplotlib

    if not isinstance(profile, AzimuthProfile):
        raise TypeError("profile must be an AzimuthProfile (muoscene.data.azimuth_profile)")
    low, high = _ratio_limits(limits)
    if isinstance(columns, bool) or not isinstance(columns, int) or columns < 1:
        raise ValueError("columns must be a positive integer")
    n_rings = len(profile.rings_deg)
    columns = min(columns, n_rings)
    rows = math.ceil(n_rings / columns)
    edges, centers = profile.edges_deg, profile.centers_deg
    data, error, model = profile.data, profile.data_error, profile.model
    ratio, ratio_error = profile.ratio, profile.ratio_error
    top = 1.08 * max(float(np.ma.max(data + error)), float(np.ma.max(model)))
    figure = style.new_figure(width, height_mm=rows * PANEL_MM + (22.0 if annotate else 4.0))
    with matplotlib.rc_context(style.rc()):
        outer = figure.add_gridspec(rows, columns)
        for ring in range(n_rings):
            inner = outer[ring // columns, ring % columns].subgridspec(
                2, 1, height_ratios=(2.6, 1.0), hspace=0.0
            )
            ax = figure.add_subplot(inner[0])
            below = figure.add_subplot(inner[1], sharex=ax)
            filled = ~np.ma.getmaskarray(data[ring])
            steps = ax.stairs(
                np.ma.filled(model[ring], np.nan),
                edges,
                color=MODEL_COLOUR,
                linewidth=1.0,
                label="model",
                baseline=None,
            )
            steps.set_gid(MODEL_GID.format(ring=ring))
            points = ax.errorbar(
                centers[filled],
                data[ring].compressed(),
                yerr=error[ring].compressed(),
                fmt="o",
                color="0.0",
                markersize=2.2,
                elinewidth=0.6,
                label="tracks",
            )
            points.lines[0].set_gid(DATA_GID.format(ring=ring))
            ax.set_ylim(0.0, top)
            ax.set_title(ring_title(profile, ring), fontsize=style.TICK_PT, loc="left")
            ax.tick_params(labelbottom=False)
            if not profile.compared[ring]:
                ax.text(
                    0.98,
                    0.06,
                    NOT_COMPARED,
                    transform=ax.transAxes,
                    ha="right",
                    fontsize=style.FOOTER_PT,
                    color="0.25",
                    gid=NOTE_GID.format(ring=ring),
                )
            ax.grid(True, which="major", linewidth=0.3, color="0.88")
            if ring % columns == 0:
                ax.set_ylabel("per solid angle /\nmean of the ring", fontsize=style.TICK_PT)
                below.set_ylabel("ratio", fontsize=style.TICK_PT)
            if ring == 0:
                ax.legend(loc="lower left", fontsize=style.FOOTER_PT, ncols=2)

            shown = ~np.ma.getmaskarray(ratio[ring])
            value, spread = ratio[ring].compressed(), ratio_error[ring].compressed()
            inside = (value >= low) & (value <= high)
            below.axhline(1.0, color=MODEL_COLOUR, linewidth=0.8)
            drawn = below.errorbar(
                centers[shown][inside],
                value[inside],
                yerr=spread[inside],
                fmt="o",
                color="0.0",
                markersize=2.2,
                elinewidth=0.6,
            )
            drawn.lines[0].set_gid(RATIO_GID.format(ring=ring))
            for side, beyond, at, marker in (
                ("above", value > high, high, "^"),
                ("below", value < low, low, "v"),
            ):
                if np.any(beyond):
                    (marks,) = below.plot(
                        centers[shown][beyond],
                        np.full(np.count_nonzero(beyond), at),
                        marker,
                        color="0.0",
                        markersize=3.2,
                        clip_on=False,
                        zorder=4,
                    )
                    marks.set_gid(BEYOND_GID.format(side=side, ring=ring))
            below.set_ylim(low, high)
            below.set_yticks([low, 1.0, high])
            below.set_xlim(0.0, 360.0)
            below.set_xticks(np.arange(0.0, 361.0, 90.0))
            below.set_xticks(np.arange(0.0, 361.0, 30.0), minor=True)
            below.grid(True, which="major", linewidth=0.3, color="0.88")
            below.set_xlabel("angle in the plane of the film, degrees", fontsize=style.TICK_PT)
    step = float(edges[1] - edges[0])
    left_out = []
    if profile.bins_cut:
        left_out.append(f"{profile.bins_cut} bins cut by the acceptance")
    if profile.bins_without_number:
        left_out.append(f"{profile.bins_without_number} bins without a number of the model")
    header = [
        f"Tracks and model around the normal of the film · detector {profile.detector}"
        f" · hypothesis {profile.hypothesis}",
        source,
        f"rings of the angle from the normal · sectors of {step:g}° of the angle in the plane of the film,"
        " from x towards y · each ring normalised on its own: the model is scaled to the tracks of the ring"
        + (" · left out: " + ", ".join(left_out) if left_out else ""),
    ]
    footer = [
        f"muoscene {__version__} · error bars: Poisson, of the tracks; the model carries none"
        f" · ratio: tracks over the scaled model; a triangle: a ratio beyond {low:g}–{high:g}"
        " · χ² describes, it is not a test",
    ]
    if annotate:
        _texts(figure, header, footer)
    return figure
