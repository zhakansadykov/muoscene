"""Measured open-sky spectra (CAPRICE94, CAPRICE97): data files and bin averaging."""

import math

import numpy as np
import pytest

from muoscene.units import MUON_MASS
from tests.validation import open_sky

pytestmark = pytest.mark.validation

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
    values, defined = open_sky.model_in_bins(refusing, s)
    first_defined = int(np.argmax(defined))
    assert not defined[:first_defined].any() and defined[first_defined:].all()
    assert np.isnan(values[:first_defined]).all()
    assert open_sky.kinetic_energy_gev(s.p_low_gev_c[first_defined]) >= cutoff_gev
