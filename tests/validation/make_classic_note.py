"""Numbers of docs/notes/classic.md: the classic calculation against MulderTable on slabs of standard rock.

For altitudes 0 and 1150 m, zenith angles 0-75°, opacities 1000-20 000 g/cm² of standard rock and
thresholds of 0.2 and 1 GeV at the detector, the classic integral with CAPRICE94 and CAPRICE97
(classic.py) against MulderTable(altitude_m, STANDARD_ROCK).integral(EnergyResponse.threshold(k),
sin_elevation, X), and the formula of the group integrated above the same threshold
(classic.group_integral). The classic integrals do not depend on the altitude, so every one of them
meets the model at both altitudes. A separate table gives the share of the open-sky flux above the
threshold that lies above the last bin of the measurement, 120 GeV/c, by the model.

Run from the root of the repository:
    python -m tests.validation.make_classic_note --table classic.md

Without --table the tables are printed. The figures are drawn by
examples/paper/fig_classic_vs_mulder.py and fig_classic_by_angle.py.
"""

from __future__ import annotations

import argparse
import math
import time
from dataclasses import dataclass

import numpy as np

from muoscene.units import MUON_MASS
from tests.validation import classic, open_sky

ALTITUDES_M = (0.0, 1150.0)
ZENITHS_DEG = (0.0, 30.0, 45.0, 56.0, 65.0, 75.0)
OPACITIES_G_CM2 = (1000.0, 2000.0, 5400.0, 10000.0, 20000.0)
THRESHOLDS_GEV = (0.2, 1.0)
SPECTRA = ("caprice94", "caprice97")
MAIN_SPECTRUM = "caprice94"
GROUP = "formula of the group"
"""The second classic method: the function Formula of N. I. Starkov integrated above the threshold."""


@dataclass(frozen=True)
class Grid:
    """Every number of the comparison, keyed by tuples; NaN where there is none, with the reason."""

    k_top_gev: dict  # (X, k) -> kinetic energy at the surface
    classic: dict  # (spectrum, zenith, X, k) -> m^-2 s^-1 sr^-1
    reasons: dict  # (spectrum, zenith, X, k) -> why the classic integral has no number
    mulder: dict  # (altitude, zenith, X, k) -> m^-2 s^-1 sr^-1
    above_last_bin: dict  # (altitude, zenith, X, k) -> share of the open-sky flux above 120 GeV/c
    p_last_gev_c: float
    build_s: float

    def ratio(self, spectrum: str, altitude: float, zenith: float, x: float, k: float) -> float:
        return self.classic[spectrum, zenith, x, k] / self.mulder[altitude, zenith, x, k]


def compute() -> Grid:
    """The comparison on the whole grid; builds or reads the two tables of Mulder."""
    from muoscene.flux import EnergyResponse, MulderTable
    from muoscene.materials import STANDARD_ROCK

    rock = classic.read_pdg_range_table(classic.DATA_DIR / "standard_rock.txt")
    spectra = {name: open_sky.read_open_sky(open_sky.DATA_DIR / f"{name}.csv") for name in SPECTRA}
    p_last = float(spectra[MAIN_SPECTRUM].p_high_gev_c[-1])
    k_last = math.sqrt(p_last**2 + MUON_MASS**2) - MUON_MASS

    k_top, values, reasons = {}, {}, {}
    for x in OPACITIES_G_CM2:
        for k in THRESHOLDS_GEV:
            k_top[x, k] = classic.threshold_gev(x, k, *rock)
    for name, spectrum in spectra.items():
        for zenith in ZENITHS_DEG:
            s = math.cos(math.radians(zenith))
            for x in OPACITIES_G_CM2:
                for k in THRESHOLDS_GEV:
                    try:
                        values[name, zenith, x, k] = classic.classic_integral(s, x, k, spectrum, rock)
                        reasons[name, zenith, x, k] = ""
                    except ValueError as error:
                        values[name, zenith, x, k] = math.nan
                        reasons[name, zenith, x, k] = str(error)
    for zenith in ZENITHS_DEG:
        for x in OPACITIES_G_CM2:
            for k in THRESHOLDS_GEV:
                values[GROUP, zenith, x, k] = classic.group_integral(zenith, x, k, rock)
                reasons[GROUP, zenith, x, k] = ""

    start = time.perf_counter()
    tables = {altitude: MulderTable(altitude, STANDARD_ROCK) for altitude in ALTITUDES_M}
    build_s = time.perf_counter() - start
    mulder, share = {}, {}
    for altitude, table in tables.items():
        for zenith in ZENITHS_DEG:
            s = math.cos(math.radians(zenith))
            for x in OPACITIES_G_CM2:
                for k in THRESHOLDS_GEV:
                    response = EnergyResponse.threshold(k)
                    mulder[altitude, zenith, x, k] = float(table.integral(response, s, x))
                    open_above_top = table.integral(EnergyResponse.threshold(k_top[x, k]), s, 0.0)
                    open_above_last = table.integral(EnergyResponse.threshold(k_last), s, 0.0)
                    share[altitude, zenith, x, k] = float(open_above_last / open_above_top)
    return Grid(k_top, values, reasons, mulder, share, p_last, build_s)


def _r(x: float) -> str:
    return "-" if not np.isfinite(x) else f"{x:.3f}"


def markdown(grid: Grid) -> str:
    """Thresholds, the ratios for each spectrum and altitude, the share above the last bin."""
    zen = " | ".join(f"{z:g}°" for z in ZENITHS_DEG)
    rule = "|---|---|" + "---|" * len(ZENITHS_DEG)
    out = [
        f"Tables of Mulder built or read in {grid.build_s:.1f} s.",
        "",
        "### Threshold at the surface, standard rock",
        "",
        "| X, g/cm² | k at the detector, GeV | K at the surface, GeV | p at the surface, GeV/c |",
        "|---|---|---|---|",
    ]
    for x in OPACITIES_G_CM2:
        for k in THRESHOLDS_GEV:
            kt = grid.k_top_gev[x, k]
            out.append(f"| {x:g} | {k:g} | {kt:.4g} | {classic.momentum_gev_c(kt):.4g} |")
    for name in (*SPECTRA, GROUP):
        for altitude in ALTITUDES_M:
            out += ["", f"### Classic with {name} / MulderTable at {altitude:g} m", ""]
            out += [f"| X, g/cm² | k, GeV | {zen} |", rule]
            for x in OPACITIES_G_CM2:
                for k in THRESHOLDS_GEV:
                    cells = " | ".join(_r(grid.ratio(name, altitude, z, x, k)) for z in ZENITHS_DEG)
                    out.append(f"| {x:g} | {k:g} | {cells} |")
    out += [
        "",
        "### Values, m⁻² s⁻¹ sr⁻¹",
        "",
        "| X, g/cm² | k, GeV | zenith | classic 94 | classic 97 | group | Mulder 0 m | Mulder 1150 m |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for x in OPACITIES_G_CM2:
        for k in THRESHOLDS_GEV:
            for z in ZENITHS_DEG:
                c94, c97 = grid.classic["caprice94", z, x, k], grid.classic["caprice97", z, x, k]
                group = grid.classic[GROUP, z, x, k]
                m0, m1 = grid.mulder[0.0, z, x, k], grid.mulder[1150.0, z, x, k]
                out.append(
                    f"| {x:g} | {k:g} | {z:g} | {c94:.4g} | {c97:.4g} | {group:.4g} | {m0:.4g} | {m1:.4g} |"
                )
    for altitude in ALTITUDES_M:
        out += [
            "",
            f"### Open sky above {grid.p_last_gev_c:g} GeV/c, share of that above K, {altitude:g} m",
            "",
        ]
        out += [f"| X, g/cm² | k, GeV | {zen} |", rule]
        for x in OPACITIES_G_CM2:
            for k in THRESHOLDS_GEV:
                cells = " | ".join(_r(grid.above_last_bin[altitude, z, x, k]) for z in ZENITHS_DEG)
                out.append(f"| {x:g} | {k:g} | {cells} |")
    missing = sorted({reason for reason in grid.reasons.values() if reason})
    if missing:
        out += ["", "Classic integrals without a number:", "", *(f"- {reason}" for reason in missing)]
    return "\n".join(out) + "\n"


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--table", help="write the tables to this Markdown file (UTF-8) instead of printing them"
    )
    args = parser.parse_args(argv)
    text = markdown(compute())
    if args.table:
        with open(args.table, "w", encoding="utf-8", newline="\n") as f:
            f.write(text)
        print(f"tables: {args.table}")
    else:
        print(text)


if __name__ == "__main__":
    main()
