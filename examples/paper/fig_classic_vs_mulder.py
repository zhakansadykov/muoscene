"""Figure of docs/notes/classic.md: the classic calculation over MulderTable against the opacity.

Classic with CAPRICE94 (tests/validation/classic.py) over MulderTable(altitude, STANDARD_ROCK) on
slabs of standard rock, one curve per zenith angle; columns 0 and 1150 m, rows the thresholds 0.2
and 1 GeV at the detector. Run from the root of the repository:

    python examples/paper/fig_classic_vs_mulder.py docs/img/classic_vs_mulder.png
"""

from __future__ import annotations

import argparse
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))  # tests.validation is not installed with the package

import matplotlib  # noqa: E402
import numpy as np  # noqa: E402

from muoscene.viz import style  # noqa: E402
from tests.validation import make_classic_note as note  # noqa: E402


def figure(grid: note.Grid, path: str) -> None:
    import matplotlib.pyplot as plt

    colours = plt.get_cmap("Blues")(np.linspace(0.35, 1.0, len(note.ZENITHS_DEG)))
    x = np.array(note.OPACITIES_G_CM2)
    fig = style.new_figure("full", height_mm=120.0)
    with matplotlib.rc_context(style.rc()):
        axes = fig.subplots(len(note.THRESHOLDS_GEV), len(note.ALTITUDES_M), sharex=True, sharey=True)
        for row, k in enumerate(note.THRESHOLDS_GEV):
            for column, altitude in enumerate(note.ALTITUDES_M):
                ax = axes[row, column]
                for zenith, colour in zip(note.ZENITHS_DEG, colours, strict=True):
                    y = [grid.ratio(note.MAIN_SPECTRUM, altitude, zenith, xx, k) for xx in x]
                    ax.plot(x, y, "-o", color=colour, linewidth=1.2, markersize=3.0, label=f"θ = {zenith:g}°")
                ax.axhline(1.0, color="0.45", linewidth=0.8)
                ax.set_xscale("log")
                ax.grid(True, which="major", linewidth=0.3, color="0.88")
                ax.set_title(f"{altitude:g} m, k ≥ {k:g} GeV", fontsize=style.TICK_PT, loc="left")
                if row == len(note.THRESHOLDS_GEV) - 1:
                    ax.set_xlabel("X, g/cm² of standard rock")
                if column == 0:
                    ax.set_ylabel("classic / MulderTable")
        axes[0, 0].set_ylim(bottom=0.0)
        axes[0, 0].legend(loc="lower left", fontsize=style.FOOTER_PT, ncols=2)
    style.save(fig, path)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("output", help="PNG, PDF or SVG file of the figure")
    args = parser.parse_args(argv)
    figure(note.compute(), args.output)
    print(f"figure: {args.output}")


if __name__ == "__main__":
    main()
