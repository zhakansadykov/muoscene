"""Measured open-sky muon spectra and model averages in the same momentum bins.

The measured spectra are the CAPRICE94 and CAPRICE97 tables of Kremer et al., Phys. Rev. Lett.
83 (1999) 4241, stored in tests/validation/data/open_sky/. Fluxes are differential in momentum,
m^-2 s^-1 sr^-1 (GeV/c)^-1; momenta are in GeV/c.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from pathlib import Path
from types import MappingProxyType

import numpy as np

from muoscene.units import MUON_MASS

DATA_DIR = Path(__file__).resolve().parent / "data" / "open_sky"
COLUMNS = (
    "p_low_gev_c",
    "p_high_gev_c",
    "p_mean_gev_c",
    "mu_plus",
    "mu_plus_err",
    "mu_minus",
    "mu_minus_err",
)


def _read_only(a: np.ndarray) -> np.ndarray:
    a = np.array(a, dtype=float)
    a.setflags(write=False)
    return a


@dataclass(frozen=True)
class OpenSkySpectrum:
    """A measured muon momentum spectrum in bins [p_low, p_high], GeV/c.

    mu_plus, mu_minus and their errors are fluxes in m^-2 s^-1 sr^-1 (GeV/c)^-1; NaN marks a value
    that the source does not give. metadata holds the '# key: value' lines of the file header.
    """

    name: str
    metadata: Mapping[str, str]
    p_low_gev_c: np.ndarray
    p_high_gev_c: np.ndarray
    p_mean_gev_c: np.ndarray
    mu_plus: np.ndarray
    mu_plus_err: np.ndarray
    mu_minus: np.ndarray
    mu_minus_err: np.ndarray

    def __post_init__(self) -> None:
        lo, hi, mean = self.p_low_gev_c, self.p_high_gev_c, self.p_mean_gev_c
        if not (np.all(lo > 0) and np.all(hi > lo)):
            raise ValueError(f"{self.name}: every bin needs 0 < p_low_gev_c < p_high_gev_c")
        if not np.allclose(lo[1:], hi[:-1], rtol=0, atol=1e-12):
            raise ValueError(
                f"{self.name}: momentum bins must be adjacent (p_low of a bin = p_high of the previous)"
            )
        if not np.all((mean > lo) & (mean < hi)):
            raise ValueError(f"{self.name}: p_mean_gev_c must lie inside its bin")
        for value, err, label in (
            (self.mu_plus, self.mu_plus_err, "mu_plus"),
            (self.mu_minus, self.mu_minus_err, "mu_minus"),
        ):
            if not np.array_equal(np.isnan(value), np.isnan(err)):
                raise ValueError(f"{self.name}: {label} and {label}_err must be given or missing together")
            given = ~np.isnan(value)
            if not (np.all(value[given] > 0) and np.all(err[given] > 0)):
                raise ValueError(f"{self.name}: {label} and its error must be positive")

    @property
    def altitude_m(self) -> float:
        """Altitude of the measurement above sea level, m."""
        return float(self.metadata["altitude_m"].split()[0])

    @property
    def total(self) -> np.ndarray:
        """mu+ + mu- flux, m^-2 s^-1 sr^-1 (GeV/c)^-1; NaN where either sign is missing."""
        return self.mu_plus + self.mu_minus

    @property
    def total_err(self) -> np.ndarray:
        """Error of the mu+ + mu- flux, same units: the two errors added in quadrature.

        The errors of the source combine statistical and systematic parts, and the systematic part
        is partly common to both signs, so this is a lower estimate."""
        return np.hypot(self.mu_plus_err, self.mu_minus_err)


def read_open_sky(path: str | Path) -> OpenSkySpectrum:
    """Read a spectrum file: '# key: value' header lines, one line of column names, CSV rows.

    An empty field is a missing value. Raises ValueError if the columns are not COLUMNS or a row
    is malformed."""
    path = Path(path)
    metadata: dict[str, str] = {}
    rows: list[list[float]] = []
    names: list[str] | None = None
    for n, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip():
            continue
        if line.startswith("#"):
            key, sep, value = line[1:].partition(":")
            if sep:
                metadata[key.strip()] = value.strip()
            continue
        fields = [f.strip() for f in line.split(",")]
        if names is None:
            names = fields
            if tuple(names) != COLUMNS:
                raise ValueError(f"{path}:{n}: expected columns {','.join(COLUMNS)}")
            continue
        if len(fields) != len(COLUMNS):
            raise ValueError(f"{path}:{n}: expected {len(COLUMNS)} fields, got {len(fields)}")
        rows.append([float(f) if f else math.nan for f in fields])
    if names is None or not rows:
        raise ValueError(f"{path}: no data rows")
    a = np.array(rows)
    columns = (_read_only(a[:, i]) for i in range(len(COLUMNS)))
    return OpenSkySpectrum(path.stem, MappingProxyType(metadata), *columns)


def kinetic_energy_gev(p_gev_c: np.ndarray) -> np.ndarray:
    """Kinetic energy K = sqrt(p^2 + m^2) - m, GeV, of a muon with momentum p, GeV/c."""
    p = np.asarray(p_gev_c, dtype=float)
    return np.sqrt(p * p + MUON_MASS**2) - MUON_MASS


def bin_average_dphi_dp(
    dphi_dk: Callable[[np.ndarray], np.ndarray], p_low_gev_c: float, p_high_gev_c: float, n_points: int = 41
) -> float:
    """Mean of dPhi/dp over [p_low, p_high], m^-2 s^-1 sr^-1 (GeV/c)^-1.

    dphi_dk(K) is a flux differential in kinetic energy, m^-2 s^-1 sr^-1 GeV^-1, for K in GeV.
    dPhi/dp = dPhi/dK * p / sqrt(p^2 + m^2); the integral over p is taken by the trapezoidal rule on
    n_points nodes uniform in ln p. A ValueError raised by dphi_dk is passed on."""
    if not 0 < p_low_gev_c < p_high_gev_c:
        raise ValueError("need 0 < p_low_gev_c < p_high_gev_c")
    if n_points < 2:
        raise ValueError("n_points must be at least 2")
    p = np.geomspace(p_low_gev_c, p_high_gev_c, n_points)
    dphi_dp = np.asarray(dphi_dk(kinetic_energy_gev(p)), dtype=float) * p / np.sqrt(p * p + MUON_MASS**2)
    y = dphi_dp * p  # integrand in ln p
    integral = float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(np.log(p))))
    return integral / (p_high_gev_c - p_low_gev_c)


def model_in_bins(
    dphi_dk: Callable[[np.ndarray], np.ndarray], spectrum: OpenSkySpectrum, n_points: int = 41
) -> tuple[np.ndarray, np.ndarray]:
    """Model dPhi/dp averaged over every bin of spectrum, m^-2 s^-1 sr^-1 (GeV/c)^-1.

    Returns (values, defined). A bin where dphi_dk raises ValueError (for example, below the
    cutoff of the flux table) is not defined: its value is NaN and defined is False."""
    values = np.full(len(spectrum.p_low_gev_c), np.nan)
    for i, (lo, hi) in enumerate(zip(spectrum.p_low_gev_c, spectrum.p_high_gev_c, strict=True)):
        try:
            values[i] = bin_average_dphi_dp(dphi_dk, float(lo), float(hi), n_points)
        except ValueError:
            pass
    defined = np.isfinite(values)
    defined.setflags(write=False)
    return _read_only(values), defined
