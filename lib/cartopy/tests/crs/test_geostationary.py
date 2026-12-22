# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
"""
Tests for the Geostationary projection.

"""

import math

import numpy as np
from numpy.testing import assert_allclose, assert_almost_equal

import cartopy._boundary
import cartopy.crs as ccrs
from .helpers import check_proj_params


WGS84_A = 6378137.0
WGS84_B = 6356752.314245179

# The boundary samples the limb at enough angles that each chord stays
# within a millionth of the boundary's width of the true curve, so its
# extremes stop just short of the exact half-width and half-height
# below.  That is what this relative tolerance allows for.
BOUNDARY_RTOL = 1e-5


def limb_extent(h, a=WGS84_A, b=WGS84_B):
    """
    Exact half-width and half-height of a Geostationary view.

    The boundary is where the line of sight from a satellite at height
    ``h`` grazes the ellipsoid, expressed as scanning angles multiplied
    by ``h``.  At the left and right of the disc the grazing point lies
    on the equatorial cross-section, of radius ``a``, and at the top and
    bottom it lies on the polar one, of radius ``b``; substituting each
    into the tangency condition gives these two closed forms.

    """
    d = a + h
    return (h * math.atan(a / math.sqrt(d ** 2 - a ** 2)),
            h * math.asin(b / math.sqrt(d ** 2 - a ** 2 + b ** 2)))


class TestGeostationary:
    test_class = ccrs.Geostationary
    expected_proj_name = 'geos'

    def adjust_expected_params(self, expected):
        # Only for Geostationary do we expect the sweep parameter
        if self.expected_proj_name == 'geos':
            expected.add('sweep=y')

    def test_default(self):
        geos = self.test_class()
        other_args = {'ellps=WGS84', 'h=35785831', 'lat_0=0.0', 'lon_0=0.0',
                      'units=m', 'x_0=0', 'y_0=0'}
        self.adjust_expected_params(other_args)

        check_proj_params(self.expected_proj_name, geos, other_args)

        half_x, half_y = limb_extent(35785831)
        assert_allclose(geos.boundary.bounds,
                        (-half_x, -half_y, half_x, half_y),
                        rtol=BOUNDARY_RTOL)

    def test_low_orbit(self):
        geos = self.test_class(satellite_height=700000)
        other_args = {'ellps=WGS84', 'h=700000', 'lat_0=0.0', 'lon_0=0.0',
                      'units=m', 'x_0=0', 'y_0=0'}
        self.adjust_expected_params(other_args)

        check_proj_params(self.expected_proj_name, geos, other_args)

        half_x, half_y = limb_extent(700000)
        assert_allclose(geos.boundary.bounds,
                        (-half_x, -half_y, half_x, half_y),
                        rtol=BOUNDARY_RTOL)

        # Checking that this isn't just a simple elliptical border: an
        # ellipse with those half-axes would put every boundary point at
        # a normalised radius of exactly 1, but the true limb bulges
        # well outside it from this low a vantage point.
        coords = np.array(geos.boundary.coords)
        radius = np.hypot(coords[:, 0] / half_x, coords[:, 1] / half_y)
        assert_allclose(radius.min(), 1.0, rtol=BOUNDARY_RTOL)
        assert_allclose(radius.max(), 1.07317, rtol=1e-4)

    def test_eastings(self):
        geos = self.test_class(false_easting=5000000,
                               false_northing=-125000,)
        other_args = {'ellps=WGS84', 'h=35785831', 'lat_0=0.0', 'lon_0=0.0',
                      'units=m', 'x_0=5000000', 'y_0=-125000'}
        self.adjust_expected_params(other_args)

        check_proj_params(self.expected_proj_name, geos, other_args)

        # The boundary is drawn inside the limb by the boundary budget.
        half_x, half_y = np.multiply(limb_extent(35785831),
                                     cartopy._boundary._inside_edge(1.0))
        assert_allclose(geos.boundary.bounds,
                        (5000000 - half_x, -125000 - half_y,
                         5000000 + half_x, -125000 + half_y),
                        rtol=BOUNDARY_RTOL)

    def test_sweep(self):
        geos = ccrs.Geostationary(sweep_axis='x')
        other_args = {'ellps=WGS84', 'h=35785831', 'lat_0=0.0', 'lon_0=0.0',
                      'sweep=x', 'units=m', 'x_0=0', 'y_0=0'}

        check_proj_params(self.expected_proj_name, geos, other_args)

        pt = geos.transform_point(-60, 25, ccrs.PlateCarree())

        assert_almost_equal(pt,
                            (-4529521.6442, 2437479.4195),
                            decimal=4)
