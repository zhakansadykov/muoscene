"""The classic calculation of the group: a threshold from a range table, then the measured spectrum above it.

A muon that leaves an opacity X (g/cm²) with kinetic energy k_exit entered it with K_top, where the
CSDA ranges satisfy R(K_top) = R(k_exit) + X. The classic integral is the measured open-sky spectrum
along the vertical, summed above the momentum of K_top, times cos²(zenith):

    I = cos²θ · Σ dΦ/dp · Δp   over the bins above p(K_top), the first one cut at p(K_top).

No energy loss straggling, no change of the spectrum with altitude, no flux above the last bin of
the measurement. Energies are kinetic, in GeV; momenta in GeV/c; opacities in g/cm².

Pure functions without state, after the model of tests/regression/legacy.py; the range tables are
in data/pdg/, the spectra in data/open_sky/ (open_sky.py).
"""

from __future__ import annotations

import math
import pathlib

import numpy as np

from muoscene.units import MUON_MASS
from tests.validation.open_sky import OpenSkySpectrum

DATA_DIR = pathlib.Path(__file__).parent / "data" / "pdg"

K_MIN_GEV = 0.01
"""Rows of a PDG table below 10 MeV are dropped: the table says they are not dependable."""

N_COLUMNS = 12
"""Numbers in a row of a PDG muon table: T, p, five energy losses, dE/dx, CSDA range, delta, beta, dE/dx_R."""

RANGE_COLUMN = 8


def read_pdg_range_table(path) -> tuple[np.ndarray, np.ndarray]:
    """Kinetic energy (GeV) and CSDA range (g/cm²) from a PDG muon table.

    The rows below the line of units, from 10 MeV up; the rows of minimum ionization and of the
    muon critical energy carry no range and are skipped, a row of numbers with other than twelve of
    them is refused. Both arrays are read-only and strictly increasing."""
    path = pathlib.Path(path)
    lines = path.read_text(encoding="utf-8").splitlines()
    if not any("Incident particle is a" in line and "Muon" in line for line in lines):
        raise ValueError(f"{path.name}: not a PDG muon table")
    units = [n for n, line in enumerate(lines) if "[MeV]" in line and "[g/cm^2]" in line]
    if not units:
        raise ValueError(f"{path.name}: no line of units above the rows")
    energy_mev, range_g_cm2 = [], []
    for number, line in enumerate(lines[units[0] + 1 :], start=units[0] + 2):
        fields = line.split()
        if not fields or line.lstrip().startswith("#"):
            continue
        try:
            values = [float(field) for field in fields]
        except ValueError:
            continue  # text: the header, minimum ionization, muon critical energy
        if len(values) != N_COLUMNS:
            raise ValueError(f"{path.name}, line {number}: {len(values)} numbers instead of {N_COLUMNS}")
        if values[0] >= K_MIN_GEV * 1e3:
            energy_mev.append(values[0])
            range_g_cm2.append(values[RANGE_COLUMN])
    k = np.array(energy_mev) / 1e3
    r = np.array(range_g_cm2)
    if k.size < 2:
        raise ValueError(f"{path.name}: fewer than two rows of a range table")
    if not (np.all(np.diff(k) > 0) and np.all(np.diff(r) > 0) and r[0] > 0):
        raise ValueError(f"{path.name}: energy and range must increase from row to row")
    k.setflags(write=False)
    r.setflags(write=False)
    return k, r


def _log_interp(x, xp, fp):
    return np.exp(np.interp(np.log(x), np.log(xp), np.log(fp)))


def threshold_gev(opacity_g_cm2: float, k_exit_gev: float, energy_gev, range_g_cm2) -> float:
    """Kinetic energy at the surface: R(K_top) = R(k_exit) + X, log-log interpolation.

    ValueError when k_exit or K_top lies outside the table, or the opacity is negative."""
    energy_gev = np.asarray(energy_gev, dtype=float)
    range_g_cm2 = np.asarray(range_g_cm2, dtype=float)
    if not opacity_g_cm2 >= 0.0:
        raise ValueError("the opacity must not be negative")
    if not energy_gev[0] <= k_exit_gev <= energy_gev[-1]:
        raise ValueError(
            f"k_exit {k_exit_gev:g} GeV is outside the range table, {energy_gev[0]:g}-{energy_gev[-1]:g} GeV"
        )
    if opacity_g_cm2 == 0.0:
        return float(k_exit_gev)
    r_top = float(_log_interp(k_exit_gev, energy_gev, range_g_cm2)) + opacity_g_cm2
    if r_top > range_g_cm2[-1]:
        raise ValueError(f"a range of {r_top:g} g/cm² is beyond the range table")
    return float(_log_interp(r_top, range_g_cm2, energy_gev))


def momentum_gev_c(kinetic_energy_gev: float) -> float:
    """Momentum of a muon of kinetic energy K, GeV/c."""
    return math.sqrt(kinetic_energy_gev * (kinetic_energy_gev + 2.0 * MUON_MASS))


def histogram_above(spectrum: OpenSkySpectrum, p_threshold_gev_c: float) -> float:
    """Measured mu+ + mu- integrated above a momentum: Σ dΦ/dp · Δp, the first bin cut there.

    m⁻² s⁻¹ sr⁻¹. ValueError when the threshold is at or beyond the upper edge of the last bin, or
    when a bin from the threshold up has no measurement of either sign."""
    lo, hi, flux = spectrum.p_low_gev_c, spectrum.p_high_gev_c, spectrum.total
    if p_threshold_gev_c >= hi[-1]:
        raise ValueError(
            f"{spectrum.name}: the threshold {p_threshold_gev_c:.4g} GeV/c is beyond the last bin, "
            f"which ends at {hi[-1]:g} GeV/c"
        )
    used = hi > p_threshold_gev_c
    missing = used & ~np.isfinite(flux)
    if missing.any():
        bins = ", ".join(f"{a:g}-{b:g}" for a, b in zip(lo[missing], hi[missing], strict=True))
        raise ValueError(
            f"{spectrum.name}: no measurement in the bin {bins} GeV/c"
            f" above the threshold {p_threshold_gev_c:.4g} GeV/c"
        )
    width = hi - np.maximum(lo, p_threshold_gev_c)
    return float(np.sum(flux[used] * width[used]))


def classic_integral(
    sin_elevation: float, opacity_g_cm2: float, k_exit_gev: float, spectrum: OpenSkySpectrum, range_table
) -> float:
    """cos²(zenith) times the vertical measured spectrum integrated above the threshold momentum.

    m⁻² s⁻¹ sr⁻¹; sin_elevation is the cosine of the zenith angle, range_table the pair of
    read_pdg_range_table. ValueError when the threshold is beyond the last bin of the spectrum or
    a bin above it has no measurement (histogram_above)."""
    if not 0.0 < sin_elevation <= 1.0:
        raise ValueError("sin_elevation must lie in (0, 1]")
    energy_gev, range_g_cm2 = range_table
    k_top = threshold_gev(opacity_g_cm2, k_exit_gev, energy_gev, range_g_cm2)
    return sin_elevation**2 * histogram_above(spectrum, momentum_gev_c(k_top))


# The formula of the group: N. I. Starkov's function Formula, the spectrum at the surface.
# Below 75° the parametrization of D. Reyna, arXiv:hep-ph/0604145 (2006):
#     I = c1 · cos³θ · x^-(c2 + c3·lg x + c4·lg²x + c5·lg³x),  x = E·cosθ / E0,
# from 75° the form of P. Shukla, S. Sankrith, Int. J. Mod. Phys. A 33 (2018) 1850175:
#     I = I0 · (E1 + E)^-n · (1 + E/ε)^-1 · D(θ)^-(n-1),  D = √((R/d)²cos²θ + 2R/d + 1) − (R/d)·cosθ,
# with the constants of the function Formula: E1, ε and n are those of the article, its fit at 75°
# above 1 GeV, and R/d that of its fit of the zenith angle; I0 is not: the article has the product
# I0·N, N = (n - 1)·(E1 + Ec)^(n-1), in its place. E is the kinetic energy at the surface; above
# 10 GeV energy and momentum practically coincide (N. I. Starkov, December 2026). Both give
# cm⁻² s⁻¹ sr⁻¹ GeV⁻¹; the functions below return m⁻².

GROUP = {
    "c1": 0.00253,
    "c2": 0.2455,
    "c3": 1.288,
    "c4": -0.2555,
    "c5": 0.0209,
    "e0_gev": 1.0,
    "i0": 6.52,
    "e1_gev": 23.78,
    "eps_gev": 2000.0,
    "n": 3,
    "r_over_d": 174.0,
    "zenith_switch_deg": 75.0,
}
"""Constants of the function Formula of N. I. Starkov."""

CM2_PER_M2 = 1e4
E_MAX_GEV = 1e6
"""Upper end of the integral of the formula; above it the flux is below 1e-12 of that above 2 GeV."""


def group_intensity(kinetic_energy_gev, zenith_deg):
    """Differential flux of the formula of the group at the surface, m⁻² s⁻¹ sr⁻¹ GeV⁻¹.

    Reyna below 75°, Shukla and Sankrith from 75° (with the jump between them that the function
    has); ValueError for an energy that is not positive or an angle outside [0, 90)."""
    e = np.asarray(kinetic_energy_gev, dtype=float)
    theta = np.asarray(zenith_deg, dtype=float)
    if not np.all(e > 0):
        raise ValueError("the kinetic energy must be positive")
    if not np.all((theta >= 0) & (theta < 90)):
        raise ValueError("the zenith angle must lie in [0, 90)")
    g = GROUP
    e, theta = np.broadcast_arrays(e, theta)
    c = np.cos(np.radians(theta))
    x = e / g["e0_gev"] * c
    lg = np.log10(x)
    reyna = g["c1"] * c**3 * x ** -(g["c2"] + g["c3"] * lg + g["c4"] * lg**2 + g["c5"] * lg**3)
    r = g["r_over_d"]
    d = np.sqrt(r * r * c * c + 2 * r + 1) - r * c
    n = g["n"]
    shukla = g["i0"] * (g["e1_gev"] + e) ** -n / (1 + e / g["eps_gev"]) * d ** -(n - 1)
    out = np.where(theta < g["zenith_switch_deg"], reyna, shukla) * CM2_PER_M2
    return float(out) if out.ndim == 0 else out


def group_integral(
    zenith_deg: float, opacity_g_cm2: float, k_exit_gev: float, range_table, n_points: int = 4001
) -> float:
    """The formula of the group integrated above the threshold at the surface, m⁻² s⁻¹ sr⁻¹.

    The threshold K as in classic_integral; the integral of group_intensity over the kinetic energy
    from K to E_MAX_GEV, by trapezoids in ln E. Unlike classic_integral the angle enters through
    the formula itself, not through cos²θ."""
    energy_gev, range_g_cm2 = range_table
    k_top = threshold_gev(opacity_g_cm2, k_exit_gev, energy_gev, range_g_cm2)
    ln_e = np.linspace(math.log(k_top), math.log(E_MAX_GEV), n_points)
    e = np.exp(ln_e)
    y = group_intensity(e, zenith_deg) * e
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(ln_e)))
