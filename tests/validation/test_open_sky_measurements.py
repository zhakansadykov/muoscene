"""Measured open-sky spectra (CAPRICE94, CAPRICE97): data files and bin averaging.

The tests of the files and of the averaging take a fraction of a second and do not use Mulder, so
they run in every pass; the comparison with MulderTable at the end is marked `validation`."""

import math

import numpy as np
import pytest

from muoscene.units import MUON_MASS
from tests.validation import open_sky

FILES = ("caprice94", "caprice97")
CAPRICE94 = open_sky.DATA_DIR / "caprice94.csv"


@pytest.fixture(scope="module", params=FILES)
def spectrum(request):
    return open_sky.read_open_sky(open_sky.DATA_DIR / f"{request.param}.csv")


def test_each_file_has_22_adjacent_bins_from_0_2_to_120_gev_c(spectrum):
    assert len(spectrum.p_low_gev_c) == 22
    assert spectrum.p_low_gev_c[0] == 0.2
    assert spectrum.p_high_gev_c[-1] == 120.0


def test_header_gives_source_site_and_uncertainty_definition(spectrum):
    keys = (
        "source",
        "table",
        "site",
        "altitude_m",
        "atmospheric_depth_g_cm2",
        "dates",
        "zenith_angles",
        "flux_definition",
        "uncertainties",
        "units",
        "entry",
    )
    for key in keys:
        assert key in spectrum.metadata, key
    assert "4241" in spectrum.metadata["source"]


def test_altitudes_are_360_and_1270_m():
    assert open_sky.read_open_sky(open_sky.DATA_DIR / "caprice94.csv").altitude_m == 360.0
    assert open_sky.read_open_sky(open_sky.DATA_DIR / "caprice97.csv").altitude_m == 1270.0


def test_only_caprice97_mu_plus_at_1_6_to_2_1_gev_c_is_missing():
    c94 = open_sky.read_open_sky(open_sky.DATA_DIR / "caprice94.csv")
    c97 = open_sky.read_open_sky(open_sky.DATA_DIR / "caprice97.csv")
    assert not np.isnan(c94.mu_plus).any() and not np.isnan(c94.mu_minus).any()
    missing = np.where(np.isnan(c97.mu_plus))[0]
    assert missing.tolist() == [9]
    assert (c97.p_low_gev_c[9], c97.p_high_gev_c[9]) == (1.6, 2.1)
    assert not np.isnan(c97.mu_minus).any()
    assert np.isnan(c97.total[9])


@pytest.mark.parametrize(
    ("name", "row", "column", "value", "error"),
    [
        ("caprice94", 0, "mu_plus", 14.0, 2.0),  # (1.4 ± 0.2) × 10^1
        ("caprice94", 8, "mu_minus", 8.7, 0.2),
        ("caprice94", 14, "mu_plus", 0.90, 0.02),  # (9.0 ± 0.2) × 10^-1
        ("caprice97", 8, "mu_minus", 11.40, 0.26),
        ("caprice97", 21, "mu_minus", 0.0011, 0.0001),  # (1.1 ± 0.1) × 10^-3
    ],
)
def test_values_match_table_i_of_the_article(name, row, column, value, error):
    s = open_sky.read_open_sky(open_sky.DATA_DIR / f"{name}.csv")
    assert getattr(s, column)[row] == pytest.approx(value, rel=1e-12)
    assert getattr(s, column + "_err")[row] == pytest.approx(error, rel=1e-12)


def test_charge_ratio_lies_between_1_1_and_1_5(spectrum):
    ratio = spectrum.mu_plus / spectrum.mu_minus
    ratio = ratio[np.isfinite(ratio)]
    assert np.all((ratio > 1.1) & (ratio < 1.5))


def test_arrays_are_read_only(spectrum):
    with pytest.raises(ValueError):
        spectrum.mu_plus[0] = 1.0


def test_reader_rejects_a_gap_between_bins(tmp_path):
    text = CAPRICE94.read_text(encoding="utf-8").replace("\n0.3,0.4,", "\n0.31,0.4,")
    path = tmp_path / "gap.csv"
    path.write_text(text, encoding="utf-8")
    with pytest.raises(ValueError, match="adjacent"):
        open_sky.read_open_sky(path)


def test_reader_rejects_a_value_without_error(tmp_path):
    text = CAPRICE94.read_text(encoding="utf-8").replace("0.3,0.4,0.35,16.8,0.8,", "0.3,0.4,0.35,16.8,,")
    path = tmp_path / "no_error.csv"
    path.write_text(text, encoding="utf-8")
    with pytest.raises(ValueError, match="together"):
        open_sky.read_open_sky(path)


def power_law_dphi_dk(gamma):
    """dPhi/dK for dPhi/dp = p^-gamma: dPhi/dK = p^-gamma * (K + m) / p."""

    def f(k):
        p = np.sqrt(k * k + 2 * k * MUON_MASS)
        return p**-gamma * (k + MUON_MASS) / p

    return f


@pytest.mark.parametrize(("lo", "hi"), [(0.2, 0.3), (1.6, 2.1), (85.6, 120.0)])
def test_bin_average_of_a_power_law_matches_the_exact_integral(lo, hi):
    gamma = 2.7
    exact = (lo ** (1 - gamma) - hi ** (1 - gamma)) / ((gamma - 1) * (hi - lo))
    assert open_sky.bin_average_dphi_dp(power_law_dphi_dk(gamma), lo, hi) == pytest.approx(exact, rel=1e-4)


def test_kinetic_energy_of_momentum_equal_to_mass():
    assert open_sky.kinetic_energy_gev(MUON_MASS) == pytest.approx((math.sqrt(2) - 1) * MUON_MASS)


def test_bin_below_model_cutoff_is_marked_undefined_not_zero():
    cutoff_gev = 0.3

    def refusing(k):
        if np.any(k < cutoff_gev):
            raise ValueError("below the cutoff")
        return power_law_dphi_dk(2.7)(k)

    s = open_sky.read_open_sky(open_sky.DATA_DIR / "caprice94.csv")
    result = open_sky.model_in_bins(refusing, s)
    first_defined = int(np.argmax(result.defined))
    assert not result.defined[:first_defined].any() and result.defined[first_defined:].all()
    assert np.isnan(result.values[:first_defined]).all()
    assert open_sky.kinetic_energy_gev(s.p_low_gev_c[first_defined]) >= cutoff_gev
    assert all(r == "ValueError: below the cutoff" for r in result.reasons[:first_defined])
    assert all(r == "" for r in result.reasons[first_defined:])


def test_a_mistake_in_the_model_is_not_taken_for_a_bin_without_a_number():
    def broken(k):
        raise TypeError("a mistake")

    with pytest.raises(TypeError, match="a mistake"):
        open_sky.model_in_bins(broken, open_sky.read_open_sky(CAPRICE94))


def test_a_model_that_gives_nan_without_refusing_has_its_own_reason():
    result = open_sky.model_in_bins(lambda k: np.full_like(k, np.nan), open_sky.read_open_sky(CAPRICE94))
    assert not result.defined.any()
    assert set(result.reasons) == {open_sky.NO_FINITE_VALUE}


class PowerLawTable:
    """Stands in for a flux table: dPhi/dK = sin_elevation^2 * p^-2.7 * (K + m) / p above 0.3 GeV."""

    def differential(self, k, sin_elevation, opacity_g_cm2):
        assert opacity_g_cm2 == 0.0
        if np.any(np.asarray(k) < 0.3):
            raise ValueError("below the cut-off of the table")
        return sin_elevation**2 * power_law_dphi_dk(2.7)(np.asarray(k))


def test_table_model_takes_the_sine_of_elevation_from_the_zenith_angle():
    k = np.array([1.0, 10.0])
    vertical = open_sky.table_dphi_dk(PowerLawTable(), 0.0)(k)
    inclined = open_sky.table_dphi_dk(PowerLawTable(), 9.0)(k)
    assert inclined / vertical == pytest.approx(np.cos(np.radians(9.0)) ** 2)


@pytest.mark.parametrize("zenith_deg", [-1.0, 90.0])
def test_table_model_refuses_a_zenith_angle_outside_0_to_90(zenith_deg):
    with pytest.raises(ValueError, match="zenith_deg"):
        open_sky.table_dphi_dk(PowerLawTable(), zenith_deg)


def test_ratio_to_model_divides_the_sum_of_signs_and_its_error():
    s = open_sky.read_open_sky(CAPRICE94)
    model = np.full(len(s.p_low_gev_c), 2.0)
    model[0] = np.nan
    ratio, error = open_sky.ratio_to_model(s, model)
    assert np.isnan(ratio[0]) and np.isnan(error[0])
    assert ratio[1:] == pytest.approx(s.total[1:] / 2.0)
    assert error[1:] == pytest.approx(s.total_err[1:] / 2.0)
    with pytest.raises(ValueError, match="one model value per bin"):
        open_sky.ratio_to_model(s, model[1:])


# Step 3: the measurement against MulderTable. These tests build two tables with Mulder, so they
# carry the mark `validation`; the numbers behind the band are in docs/notes/reference.md.

P_MIN_GEV_C = 0.7
"""Lower edge of the bins held to the band: below it the ratio rises steeply from the cut-off."""

BAND = (0.80, 1.15)
"""Measured mu+ + mu- over the model above P_MIN_GEV_C, both sites, vertical and 9 degrees."""


@pytest.fixture(scope="module")
def comparisons():
    from tests.validation import make_open_sky_note

    return {name: make_open_sky_note.compare(name) for name in FILES}


def _bins(c, zenith, above):
    """Lower edges and ratios of the bins with a measurement on one side of P_MIN_GEV_C."""
    s = c.spectrum
    side = s.p_low_gev_c >= P_MIN_GEV_C if above else s.p_low_gev_c < P_MIN_GEV_C
    chosen = side & np.isfinite(s.total)
    return s.p_low_gev_c[chosen], c.ratio[zenith][chosen]


@pytest.mark.validation
@pytest.mark.parametrize("zenith", [0.0, 9.0])
@pytest.mark.parametrize("name", FILES)
def test_measured_over_model_lies_in_the_band_above_0_7_gev_c(comparisons, name, zenith):
    p_low, ratio = _bins(comparisons[name], zenith, above=True)
    assert len(ratio) >= 17
    assert np.isfinite(ratio).all(), "the model has a number in every measured bin above 0.7 GeV/c"
    outside = [
        (float(p), round(float(r), 3))
        for p, r in zip(p_low, ratio, strict=True)
        if not BAND[0] <= r <= BAND[1]
    ]
    assert not outside, f"bins (lower edge, ratio) outside {BAND}: {outside}"


@pytest.mark.validation
@pytest.mark.parametrize("name", FILES)
def test_model_is_above_the_measurement_just_over_its_cut_off(comparisons, name):
    for zenith in (0.0, 9.0):
        _, ratio = _bins(comparisons[name], zenith, above=False)
        defined = ratio[np.isfinite(ratio)]
        assert len(defined) >= 1
        assert (defined < 1.0).all()
