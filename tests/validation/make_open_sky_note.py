"""Numbers and figure of docs/notes/reference.md: CAPRICE94 and CAPRICE97 against MulderTable.

The model is MulderTable(altitude of the measurement, STANDARD_ROCK) in the open sky, averaged over
the momentum bins of the measurement along the vertical and at 9 degrees, the mean zenith angle
of the acceptance of the spectrometer. The ratio is measured mu+ + mu- over the model.

Run from the root of the repository:
    python -m tests.validation.make_open_sky_note --table ratio.md --figure docs/img/reference_open_sky.png

Without --table the tables are printed.

The first run builds the two tables with Mulder; later runs read them from the cache.
"""

from __future__ import annotations

import argparse
import math
import time
from dataclasses import dataclass

import numpy as np

from muoscene.units import MUON_MASS
from tests.validation import open_sky

FILES = ("caprice94", "caprice97")
ZENITHS_DEG = (0.0, 9.0)


@dataclass(frozen=True)
class Comparison:
    """A measured spectrum, the model in its bins at each zenith angle and the ratios."""

    spectrum: open_sky.OpenSkySpectrum
    cutoff_gev: dict[float, float]
    model: dict[float, np.ndarray]
    reasons: dict[float, tuple[str, ...]]
    ratio: dict[float, np.ndarray]
    ratio_err: dict[float, np.ndarray]
    build_s: float


def momentum_gev_c(kinetic_energy_gev: float) -> float:
    """Momentum of a muon of kinetic energy K, GeV/c."""
    return math.sqrt(kinetic_energy_gev * (kinetic_energy_gev + 2.0 * MUON_MASS))


def compare(name: str) -> Comparison:
    """Read the measurement `name`, build the table at its altitude and compare."""
    from muoscene.flux import MulderTable
    from muoscene.materials import STANDARD_ROCK

    spectrum = open_sky.read_open_sky(open_sky.DATA_DIR / f"{name}.csv")
    start = time.perf_counter()
    table = MulderTable(spectrum.altitude_m, STANDARD_ROCK)
    build_s = time.perf_counter() - start
    cutoff, model, reasons, ratio, ratio_err = {}, {}, {}, {}, {}
    for zenith in ZENITHS_DEG:
        cutoff[zenith] = float(table.cutoff(math.cos(math.radians(zenith)), 0.0))
        result = open_sky.model_in_bins(open_sky.table_dphi_dk(table, zenith), spectrum)
        model[zenith], reasons[zenith] = result.values, result.reasons
        ratio[zenith], ratio_err[zenith] = open_sky.ratio_to_model(spectrum, model[zenith])
    return Comparison(spectrum, cutoff, model, reasons, ratio, ratio_err, build_s)


def _g(x: float, digits: int = 4) -> str:
    return "—" if not np.isfinite(x) else f"{x:.{digits}g}"


def markdown(c: Comparison) -> str:
    """Table of one measurement: bins, measured flux, model at both angles, ratios."""
    s = c.spectrum
    lines = [
        f"### {s.name}: {s.metadata.get('site', '')}, {s.altitude_m:g} m",
        "",
        "Cut-off of the table: "
        + ", ".join(
            f"{c.cutoff_gev[z]:.4g} GeV ({momentum_gev_c(c.cutoff_gev[z]):.4g} GeV/c) at {z:g}°"
            for z in ZENITHS_DEG
        )
        + f". Table built or read in {c.build_s:.1f} s.",
        "",
        "| p, GeV/c | p mean | measured | model 0° | model 9° | ratio 0° | ratio 9° | model 9° / 0° |",
        "|---|---|---|---|---|---|---|---|",
    ]
    m0, m9 = c.model[0.0], c.model[9.0]
    for i in range(len(s.p_low_gev_c)):
        measured = "—" if not np.isfinite(s.total[i]) else f"{_g(s.total[i])} ± {_g(s.total_err[i], 2)}"
        ratios = [
            "—" if not np.isfinite(c.ratio[z][i]) else f"{c.ratio[z][i]:.3f} ± {c.ratio_err[z][i]:.3f}"
            for z in ZENITHS_DEG
        ]
        lines.append(
            f"| {s.p_low_gev_c[i]:g}–{s.p_high_gev_c[i]:g} | {s.p_mean_gev_c[i]:g} | {measured} "
            f"| {_g(m0[i])} | {_g(m9[i])} | {ratios[0]} | {ratios[1]} | {_g(m9[i] / m0[i])} |"
        )
    missing = [
        f"- {s.p_low_gev_c[i]:g}–{s.p_high_gev_c[i]:g} GeV/c, {z:g}°: {c.reasons[z][i]}"
        for z in ZENITHS_DEG
        for i in range(len(s.p_low_gev_c))
        if c.reasons[z][i]
    ]
    if missing:
        lines += ["", "Bins where the model has no number:", "", *missing]
    return "\n".join(lines)


def figure(comparisons: list[Comparison], path: str) -> None:
    """Spectrum times p^3 and the ratio, one column per measurement."""
    import matplotlib

    from muoscene.viz import style

    model_colour = "0.45"
    fig = style.new_figure("full", height_mm=115.0)
    with matplotlib.rc_context(style.rc()):
        grid = fig.add_gridspec(2, len(comparisons), height_ratios=(2.0, 1.0))
        for column, c in enumerate(comparisons):
            s = c.spectrum
            p = s.p_mean_gev_c
            p3 = p**3
            top = fig.add_subplot(grid[0, column])
            below = fig.add_subplot(grid[1, column], sharex=top)
            shown = np.isfinite(s.total)
            top.errorbar(
                p[shown],
                (p3 * s.total)[shown],
                yerr=(p3 * s.total_err)[shown],
                fmt="o",
                color="0.0",
                markersize=2.2,
                elinewidth=0.6,
                label="measured, μ⁺ + μ⁻",
            )
            for zenith, line in zip(ZENITHS_DEG, ("-", "--"), strict=True):
                m = c.model[zenith]
                d = np.isfinite(m)
                top.plot(
                    p[d],
                    (p3 * m)[d],
                    line,
                    color=model_colour,
                    linewidth=0.9,
                    label=f"model, θ = {zenith:g}°",
                )
            for zenith, marker in zip(ZENITHS_DEG, ("o", "s"), strict=True):
                r, e = c.ratio[zenith], c.ratio_err[zenith]
                d = np.isfinite(r)
                below.errorbar(
                    p[d] * (1.0 if zenith == 0.0 else 1.04),  # 9 degrees shifted to the right to be seen
                    r[d],
                    yerr=e[d],
                    fmt=marker,
                    color="0.0",
                    markerfacecolor="0.0" if zenith == 0.0 else "none",
                    markersize=2.4,
                    elinewidth=0.6,
                    label=f"θ = {zenith:g}°",
                )
            below.axhline(1.0, color=model_colour, linewidth=0.8)
            p_cut = momentum_gev_c(c.cutoff_gev[0.0])
            for ax in (top, below):
                ax.axvline(p_cut, color="0.3", linestyle=":", linewidth=0.8)
                ax.grid(True, which="major", linewidth=0.3, color="0.88")
            top.text(
                p_cut * 1.08,
                0.96,
                "cut-off of the table",
                transform=top.get_xaxis_transform(),
                va="top",
                fontsize=style.FOOTER_PT,
            )
            top.set_xscale("log")
            top.set_yscale("log")
            top.tick_params(labelbottom=False)
            experiment = s.metadata.get("experiment", s.name).split()[0]
            top.set_title(f"{experiment}, {s.altitude_m:g} m", fontsize=style.TICK_PT, loc="left")
            below.set_xlabel("p, GeV/c")
            if column == 0:
                top.set_ylabel("p³ dΦ/dp, (GeV/c)² m⁻² s⁻¹ sr⁻¹")
                below.set_ylabel("measured / model")
                top.legend(loc="lower right", fontsize=style.FOOTER_PT)
                below.legend(loc="upper right", fontsize=style.FOOTER_PT, ncols=2)
    style.save(fig, path)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--table", help="write the tables to this Markdown file (UTF-8) instead of printing them"
    )
    parser.add_argument("--figure", help="write the figure to this PNG, PDF or SVG file")
    args = parser.parse_args(argv)
    comparisons = [compare(name) for name in FILES]
    text = "\n\n".join(markdown(c) for c in comparisons) + "\n"
    if args.table:
        with open(args.table, "w", encoding="utf-8", newline="\n") as f:
            f.write(text)
        print(f"tables: {args.table}")
    else:
        print(text)
    if args.figure:
        figure(comparisons, args.figure)
        print(f"figure: {args.figure}")


if __name__ == "__main__":
    main()
