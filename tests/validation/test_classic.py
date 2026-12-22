"""The classic calculation: PDG range tables, the threshold from them and the integral of a spectrum.

These tests take a fraction of a second and do not use Mulder, so they run in every pass."""

import math

import numpy as np
import pytest

from tests.validation import classic, open_sky

ROCK = classic.DATA_DIR / "standard_rock.txt"
CONCRETE = classic.DATA_DIR / "concrete.txt"
CAPRICE94 = open_sky.DATA_DIR / "caprice94.csv"
CAPRICE97 = open_sky.DATA_DIR / "caprice97.csv"

K_NODES = (0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0)  # kinetic energy, GeV
PDG_RANGE = {  # g/cm^2, as in tests/unit/test_materials_ranges.py
    ROCK: (1.523e2, 5.534e2, 1.599e3, 4.920e3, 1.362e4, 4.084e4, 1.041e5, 2.453e5),
    CONCRETE: (1.506e2, 5.460e2, 1.577e3, 4.855e3, 1.346e4, 4.038e4, 1.030e5, 2.434e5),
}


@pytest.fixture(scope="module")
def rock():
    return classic.read_pdg_range_table(ROCK)


@pytest.mark.parametrize("path", [ROCK, CONCRETE])
def test_range_in_a_node_is_the_tabulated_one(path):
    k, r = classic.read_pdg_range_table(path)
    for energy, expected in zip(K_NODES, PDG_RANGE[path], strict=True):
        (i,) = np.flatnonzero(np.isclose(k, energy, rtol=1e-12))
        assert r[i] == expected


@pytest.mark.parametrize("path", [ROCK, CONCRETE])
def test_table_runs_from_10_mev_to_1000_tev_without_the_text_rows(path):
    k, r = classic.read_pdg_range_table(path)
    assert k[0] == pytest.approx(0.01) and k[-1] == pytest.approx(1e6)
    assert len(k) == 129  # 147 rows of numbers, less 16 below 10 MeV and 2 without a range
    assert not k.flags.writeable and not r.flags.writeable


def test_a_file_that_is_not_a_muon_table_is_refused(tmp_path):
    path = tmp_path / "other.txt"
    path.write_text("T p\n1 2\n", encoding="utf-8")
    with pytest.raises(ValueError, match="not a PDG muon table"):
        classic.read_pdg_range_table(path)


def test_a_short_row_is_refused(tmp_path):
    lines = ROCK.read_text(encoding="utf-8").splitlines()
    i = next(n for n, line in enumerate(lines) if line.split()[:1] == ["1.000E+04"])
    lines[i] = " ".join(lines[i].split()[:10])
    path = tmp_path / "short.txt"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    with pytest.raises(ValueError, match="10 numbers instead of 12"):
        classic.read_pdg_range_table(path)


def test_threshold_without_opacity_is_k_exit(rock):
    for k_exit in (0.2, 1.0, 7.3):
        assert classic.threshold_gev(0.0, k_exit, *rock) == k_exit


def test_threshold_between_two_nodes_is_the_upper_node(rock):
    k, r = rock
    i, j = int(np.argmin(abs(k - 1.0))), int(np.argmin(abs(k - 10.0)))
    assert classic.threshold_gev(r[j] - r[i], k[i], k, r) == pytest.approx(k[j], rel=1e-12)


def test_threshold_rises_with_opacity(rock):
    values = [classic.threshold_gev(x, 0.2, *rock) for x in (1000.0, 2000.0, 5400.0, 1e4, 2e4)]
    assert np.all(np.diff(values) > 0)
    assert values[0] == pytest.approx(2.1, rel=0.05)  # about 2 MeV per g/cm^2


@pytest.mark.parametrize(
    ("x", "k_exit", "match"),
    [
        (-1.0, 0.2, "must not be negative"),
        (100.0, 0.001, "outside the range table"),
        (1e7, 0.2, "beyond the range table"),
    ],
)
def test_threshold_refuses_what_the_table_does_not_hold(rock, x, k_exit, match):
    with pytest.raises(ValueError, match=match):
        classic.threshold_gev(x, k_exit, *rock)


def test_integral_with_a_threshold_below_the_first_bin_is_the_sum_of_the_histogram(rock):
    s = open_sky.read_open_sky(CAPRICE94)
    total = float(np.sum(s.total * (s.p_high_gev_c - s.p_low_gev_c)))
    assert classic.momentum_gev_c(0.05) < s.p_low_gev_c[0]
    assert classic.classic_integral(1.0, 0.0, 0.05, s, rock) == pytest.approx(total, rel=1e-12)


def test_integral_cuts_the_first_bin_at_the_threshold(rock):
    s = open_sky.read_open_sky(CAPRICE94)
    lo, hi = s.p_low_gev_c, s.p_high_gev_c
    i = 5
    p = 0.25 * lo[i] + 0.75 * hi[i]
    expected = s.total[i] * (hi[i] - p) + float(np.sum(s.total[i + 1 :] * (hi[i + 1 :] - lo[i + 1 :])))
    assert classic.histogram_above(s, p) == pytest.approx(expected, rel=1e-12)


def test_integral_is_cos_squared_times_the_vertical(rock):
    s = open_sky.read_open_sky(CAPRICE94)
    vertical = classic.classic_integral(1.0, 2000.0, 1.0, s, rock)
    c = math.cos(math.radians(60.0))
    assert classic.classic_integral(c, 2000.0, 1.0, s, rock) == pytest.approx(c**2 * vertical, rel=1e-12)


def test_threshold_beyond_the_last_bin_is_refused(rock):
    s = open_sky.read_open_sky(CAPRICE94)
    with pytest.raises(ValueError, match="beyond the last bin"):
        classic.classic_integral(1.0, 6e4, 0.2, s, rock)


def test_a_bin_without_a_measurement_above_the_threshold_is_refused(rock):
    s = open_sky.read_open_sky(CAPRICE97)
    with pytest.raises(ValueError, match="no measurement in the bin 1.6-2.1 GeV/c"):
        classic.histogram_above(s, 1.0)
    assert classic.histogram_above(s, 2.1) > 0.0


@pytest.mark.parametrize("sin_elevation", [0.0, -0.5, 1.01])
def test_integral_refuses_a_direction_below_the_horizon(rock, sin_elevation):
    s = open_sky.read_open_sky(CAPRICE94)
    with pytest.raises(ValueError, match="sin_elevation"):
        classic.classic_integral(sin_elevation, 1000.0, 1.0, s, rock)


def test_formula_of_the_group_below_75_degrees_is_reyna():
    g = classic.GROUP
    e, theta = 10.0, 30.0
    x = e * math.cos(math.radians(theta))
    lg = math.log10(x)
    power = g["c2"] + g["c3"] * lg + g["c4"] * lg**2 + g["c5"] * lg**3
    expected = g["c1"] * math.cos(math.radians(theta)) ** 3 * x**-power * 1e4
    assert classic.group_intensity(e, theta) == pytest.approx(expected, rel=1e-12)


def test_formula_of_the_group_from_75_degrees_is_shukla_and_sankrith():
    g = classic.GROUP
    e, theta = 10.0, 80.0
    c, r = math.cos(math.radians(theta)), g["r_over_d"]
    d = math.sqrt(r * r * c * c + 2 * r + 1) - r * c
    expected = g["i0"] * (g["e1_gev"] + e) ** -3 / (1 + e / g["eps_gev"]) * d**-2 * 1e4
    assert classic.group_intensity(e, theta) == pytest.approx(expected, rel=1e-12)
    assert classic.group_intensity(e, 75.0) / classic.group_intensity(e, 74.999) == pytest.approx(
        0.558, abs=0.001
    )


@pytest.mark.parametrize(("e", "theta"), [(0.0, 0.0), (-1.0, 30.0), (10.0, 90.0), (10.0, -1.0)])
def test_formula_of_the_group_refuses_what_it_does_not_hold(e, theta):
    with pytest.raises(ValueError):
        classic.group_intensity(e, theta)


@pytest.mark.parametrize("theta", [0.0, 45.0, 75.0, 80.0])
def test_integral_of_the_formula_agrees_with_quad(rock, theta):
    integrate = pytest.importorskip("scipy.integrate")
    k = classic.threshold_gev(2000.0, 1.0, *rock)
    expected, _ = integrate.quad(
        lambda e: classic.group_intensity(e, theta),
        k,
        classic.E_MAX_GEV,
        limit=500,
        points=[10 * k, 100 * k, 1e4],
    )
    assert classic.group_integral(theta, 2000.0, 1.0, rock) == pytest.approx(expected, rel=1e-5)


# The classic calculation against MulderTable. These tests build two tables with Mulder, so they
# carry the mark `validation`; the numbers behind the band are in docs/notes/classic.md.

BAND = (0.85, 1.10)
"""Classic over MulderTable along the vertical under 2000 g/cm² of standard rock, k = 0.2 and 1 GeV."""


@pytest.fixture(scope="module")
def mulder_vertical_2000():
    from muoscene.flux import EnergyResponse, MulderTable
    from muoscene.materials import STANDARD_ROCK

    values = {}
    for altitude in (0.0, 1150.0):
        table = MulderTable(altitude, STANDARD_ROCK)
        for k in (0.2, 1.0):
            values[altitude, k] = float(table.integral(EnergyResponse.threshold(k), 1.0, 2000.0))
    return values


@pytest.mark.validation
@pytest.mark.parametrize("altitude", [0.0, 1150.0])
@pytest.mark.parametrize("name", ["caprice94", "caprice97"])
def test_classic_over_mulder_along_the_vertical_under_2000_g_cm2_lies_in_the_band(
    rock, mulder_vertical_2000, name, altitude
):
    spectrum = open_sky.read_open_sky(open_sky.DATA_DIR / f"{name}.csv")
    for k in (0.2, 1.0):
        ratio = classic.classic_integral(1.0, 2000.0, k, spectrum, rock) / mulder_vertical_2000[altitude, k]
        assert BAND[0] <= ratio <= BAND[1], f"{name} at {altitude:g} m, k = {k:g} GeV: {ratio:.3f}"
