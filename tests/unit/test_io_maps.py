"""`muoscene.io.maps`: an `ExpectedMap` to NetCDF-4 and back, without Mulder.

Roadmap 0.1-11. The map is made by hand with the variables, coordinates and attributes of a real
one (`muoscene.model.expected`): names of detectors in Cyrillic, nan where a bin has no number,
`reference` a boolean, mappings as JSON text.
"""

import json

import numpy as np
import pytest
import xarray as xr

from muoscene.io.maps import read_map, write_map


def made_by_hand() -> xr.Dataset:
    shape = (2, 2, 3, 3)
    counts = np.arange(np.prod(shape), dtype=float).reshape(shape)
    counts[0, 0, 0, 0] = np.nan
    status = np.zeros(shape, dtype=np.int8)
    status[0, 0, 0, 0] = 2
    return xr.Dataset(
        {
            "counts": (
                ("detector", "hypothesis", "ty", "tx"),
                counts,
                {"long_name": "expected number of tracks"},
            ),
            "status": (
                ("detector", "hypothesis", "ty", "tx"),
                status,
                {"flag_meanings": "defined not_accepted"},
            ),
            "reference": (("detector", "ty", "tx"), np.eye(3, dtype=bool)[None].repeat(2, axis=0)),
            "exposure_days": (("detector",), np.array([60.0, 30.5])),
        },
        coords={
            "detector": ["плёнка 1", "L12n"],
            "hypothesis": ["none", "void"],
            "ty": [-0.5, 0.0, 0.5],
            "tx": [-0.5, 0.0, 0.5],
            "tx_edges": ("tx_edge", np.array([-0.75, -0.25, 0.25, 0.75])),
        },
        attrs={
            "title": "muoscene expected map",
            "supersample": 4,
            "fast_vs_direct": json.dumps({"плёнка 1": {"compared": True, "max": 1e-4}}, ensure_ascii=False),
            "fast_vs_direct_max": float("nan"),
        },
    )


def test_a_map_comes_back_the_same(tmp_path):
    expected = made_by_hand()
    path = write_map(expected, tmp_path / "папка" / "expected_1GeV.nc")
    again = read_map(path)
    xr.testing.assert_identical(again, expected)
    assert again["reference"].dtype == bool and again["status"].dtype == np.int8
    assert json.loads(again.attrs["fast_vs_direct"])["плёнка 1"]["max"] == 1e-4
    path.unlink()  # the file is closed once it is read, also on Windows


def test_what_is_refused(tmp_path):
    with pytest.raises(ValueError, match=r"a map is written to a \.nc file"):
        write_map(made_by_hand(), tmp_path / "map.h5")
    with pytest.raises(TypeError, match="takes an ExpectedMap"):
        write_map({"counts": 1}, tmp_path / "map.nc")
