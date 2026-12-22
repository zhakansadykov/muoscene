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
