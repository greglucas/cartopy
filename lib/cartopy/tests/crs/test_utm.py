# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
"""
Tests for the UTM coordinate system.

"""

import numpy as np
from numpy.testing import assert_almost_equal
import pyproj
import pytest

import cartopy.crs as ccrs
from .helpers import check_proj_params


def pole_northing(ellps):
    """
    UTM's northing at a pole: the meridian arc from the equator to the
    pole, scaled by UTM's 0.9996 scale factor along the central
    meridian.  Southern zones then add the 10 000 km false northing.

    """
    return 0.9996 * pyproj.Geod(ellps=ellps).inv(0, 0, 0, 90)[2]


@pytest.mark.parametrize('south', [False, True])
def test_default(south):
    zone = 1  # Limits are fixed, so don't bother checking other zones.
    utm = ccrs.UTM(zone, southern_hemisphere=south)
    other_args = {'ellps=WGS84', 'units=m', f'zone={zone}'}
    if south:
        other_args |= {'south'}
    check_proj_params('utm', utm, other_args)

    assert_almost_equal(np.array(utm.x_limits),
                        [-250000, 1250000])

    # The northing range runs from pole to pole, offset by the false
    # northing of a southern zone.  Beyond the poles a Transverse
    # Mercator does not round-trip.
    pole = pole_northing('WGS84')
    offset = 10000000 if south else 0
    assert_almost_equal(np.array(utm.y_limits),
                        [offset - pole, offset + pole], decimal=3)


def test_ellipsoid_transform():
    # USGS Professional Paper 1395, pp 269 - 271
    globe = ccrs.Globe(ellipse='clrk66')
    utm = ccrs.UTM(zone=18, globe=globe)
    geodetic = utm.as_geodetic()

    other_args = {'ellps=clrk66', 'units=m', 'zone=18'}
    check_proj_params('utm', utm, other_args)

    assert_almost_equal(np.array(utm.x_limits),
                        [-250000, 1250000])
    pole = pole_northing('clrk66')
    assert_almost_equal(np.array(utm.y_limits), [-pole, pole], decimal=3)

    result = utm.transform_point(-73.5, 40.5, geodetic)
    assert_almost_equal(result, np.array([127106.5 + 500000, 4484124.4]),
                        decimal=1)

    inverse_result = geodetic.transform_point(result[0], result[1], utm)
    assert_almost_equal(inverse_result, [-73.5, 40.5])
