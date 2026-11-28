"""io.maps — an `ExpectedMap` to a file and back.

A map is written as NetCDF-4 (an HDF5 file) through `h5netcdf` and `h5py` (decided on
28 November 2026, roadmap 0.1-11): `xarray` reads it back with the same variables, coordinates
and attributes, and any NetCDF reader — ncdump, Panoptic, the netCDF4 library of the processing
program of the group — reads it without muoscene. The attributes that are mappings are JSON
text already (`muoscene.model.expected`); `reference`, a boolean, is stored as 0 and 1 with the
attribute `dtype: bool` and read back as a boolean by xarray.

Not NetCDF-3 through scipy, which needs no h5py: it has no compression, no 64-bit integers and
keeps strings as arrays of characters, and h5netcdf would stay among the dependencies without a
use.

Layer 5.
"""

from __future__ import annotations

import pathlib

import xarray as xr

ENGINE = "h5netcdf"
"""The xarray engine of the files of maps: NetCDF-4 through h5py."""
SUFFIX = ".nc"


def write_map(expected: xr.Dataset, path) -> pathlib.Path:
    """Write an `ExpectedMap` to `path` (`.nc`), the folder created; returns the path."""
    if not isinstance(expected, xr.Dataset):
        raise TypeError("write_map takes an ExpectedMap, an xarray.Dataset")
    path = pathlib.Path(path)
    if path.suffix != SUFFIX:
        raise ValueError(f"a map is written to a {SUFFIX} file, not {path.name!r}")
    path.parent.mkdir(parents=True, exist_ok=True)
    expected.to_netcdf(path, engine=ENGINE)
    return path


def read_map(path) -> xr.Dataset:
    """Read an `ExpectedMap` written by `write_map`, into memory: the file is closed when it returns."""
    return xr.load_dataset(pathlib.Path(path), engine=ENGINE)
