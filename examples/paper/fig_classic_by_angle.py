"""Second figure of docs/notes/classic.md: the classic calculation over MulderTable against the zenith angle.

CAPRICE94 and CAPRICE97 times cos²θ and the formula of the group (tests/validation/classic.py) over
MulderTable(altitude, STANDARD_ROCK) on slabs of standard rock, 1 GeV at the detector; rows 0 and
1150 m, columns 1000, 5400 and 20 000 g/cm². The default table ends at 75.5°, so the tables here are
built down to a sine of the elevation of 0.1, 84.3°. Run from the root of the repository:

    python examples/paper/fig_classic_by_angle.py docs/img/classic_by_angle.png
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

from muoscene.flux import EnergyResponse, MulderTable  # noqa: E402
from muoscene.materials import STANDARD_ROCK  # noqa: E402
from muoscene.viz import style  # noqa: E402
from tests.validation import classic, open_sky  # noqa: E402
from tests.validation import make_classic_note as note  # noqa: E402

K_GEV = 1.0
OPACITIES_G_CM2 = (1000.0, 5400.0, 20000.0)
SIN_ELEVATION = np.linspace(0.10, 1.0, 181)
ZENITHS_DEG = np.concatenate([np.arange(0.0, 75.0), [74.999, 75.0], np.arange(76.0, 85.0)])
"""Two points at 75°: the last of the branch below it and the first of the branch from it."""

LOOK = {  # method: colour, line, label
    "caprice94": ("#0072B2", "-", "CAPRICE94 × cos²θ"),
    "caprice97": ("#56B4E9", "--", "CAPRICE97 × cos²θ"),
    note.GROUP: ("#D55E00", "-", "formula of the group"),
}


def ratios() -> dict:
    """{(method, altitude, opacity): ratio to MulderTable at ZENITHS_DEG}."""
    rock = classic.read_pdg_range_table(classic.DATA_DIR / "standard_rock.txt")
    spectra = {n: open_sky.read_open_sky(open_sky.DATA_DIR / f"{n}.csv") for n in note.SPECTRA}
    response = EnergyResponse.threshold(K_GEV)
    cosines = np.cos(np.radians(ZENITHS_DEG))
    out = {}
    for altitude in note.ALTITUDES_M:
        table = MulderTable(altitude, STANDARD_ROCK, sin_elevation=SIN_ELEVATION)
        for x in OPACITIES_G_CM2:
            full = np.array([float(table.integral(response, c, x)) for c in cosines])
            for name, spectrum in spectra.items():
                flux = [classic.classic_integral(c, x, K_GEV, spectrum, rock) for c in cosines]
                out[name, altitude, x] = np.array(flux) / full
            flux = [classic.group_integral(z, x, K_GEV, rock) for z in ZENITHS_DEG]
            out[note.GROUP, altitude, x] = np.array(flux) / full
    return out


def figure(values: dict, path: str) -> None:
    fig = style.new_figure("full", height_mm=105.0)
    with matplotlib.rc_context(style.rc()):
        axes = fig.subplots(len(note.ALTITUDES_M), len(OPACITIES_G_CM2), sharex=True, sharey=True)
        for row, altitude in enumerate(note.ALTITUDES_M):
            for column, x in enumerate(OPACITIES_G_CM2):
                ax = axes[row, column]
                for method, (colour, line, label) in LOOK.items():
                    ax.plot(ZENITHS_DEG, values[method, altitude, x], line, color=colour, lw=1.4, label=label)
                ax.axhline(1.0, color="0.45", linewidth=0.8)
                ax.axvline(75.0, color="0.6", linewidth=0.6, linestyle=":")
                ax.grid(True, which="major", linewidth=0.3, color="0.88")
                ax.set_title(f"{altitude:g} m, X = {x:g} g/cm²", fontsize=style.TICK_PT, loc="left")
                if row == len(note.ALTITUDES_M) - 1:
                    ax.set_xlabel("zenith angle θ, deg")
                if column == 0:
                    ax.set_ylabel("method / MulderTable")
        axes[0, 0].set_xlim(0, 85)
        axes[0, 0].set_ylim(0, 1.4)
        axes[0, 0].legend(loc="lower left", fontsize=style.FOOTER_PT)
    style.save(fig, path)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("output", help="PNG, PDF or SVG file of the figure")
    args = parser.parse_args(argv)
    values = ratios()
    for (method, altitude, x), ratio in values.items():
        if method == note.GROUP:
            shown = ", ".join(f"{z:g}°: {ratio[ZENITHS_DEG == z][0]:.3f}" for z in (74.999, 75.0, 80.0, 84.0))
            print(f"{altitude:g} m, {x:g} g/cm²: {shown}")
    figure(values, args.output)
    print(f"figure: {args.output}")


if __name__ == "__main__":
    main()
