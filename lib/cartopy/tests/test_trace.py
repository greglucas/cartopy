# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
"""Tests for the deprecated cartopy.trace module."""

import warnings

import pytest

import cartopy.crs as ccrs


def test_importing_trace_warns_deprecated():
    # cartopy.trace is kept only for existing external callers; cartopy
    # itself uses cartopy._resample. Reload it fresh so the warning,
    # which fires once at import time, is observed even if some earlier
    # test already imported the module.
    import importlib
    import sys

    sys.modules.pop('cartopy.trace', None)
    with pytest.warns(DeprecationWarning, match='trace module is deprecated'):
        importlib.import_module('cartopy.trace')


def test_interpolator_cache_tells_geodetic_and_straight_systems_apart():
    # RotatedPole and RotatedGeodetic, given the same rotation and an
    # explicitly named datum, compare and hash equal even though one
    # treats its edges as geodesics and the other as straight lines, so
    # the interpolator cache key includes their classes.
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', DeprecationWarning)
        import cartopy.trace as trace

    globe = ccrs.Globe(datum='WGS84', ellipse='WGS84')
    rotated_pole = ccrs.RotatedPole(pole_longitude=177.5, pole_latitude=37.5,
                                    globe=globe)
    rotated_geodetic = ccrs.RotatedGeodetic(pole_longitude=177.5,
                                            pole_latitude=37.5, globe=globe)
    assert rotated_pole == rotated_geodetic

    plate_carree = ccrs.PlateCarree()
    interpolator_for_pole = trace._interpolator(rotated_pole, plate_carree)
    interpolator_for_geodetic = trace._interpolator(rotated_geodetic,
                                                     plate_carree)
    assert interpolator_for_pole is not interpolator_for_geodetic
