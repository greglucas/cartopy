# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
"""
Tests for the NearsidePerspective projection.

"""

from numpy.testing import assert_allclose

import cartopy._boundary
import cartopy.crs as ccrs
from .helpers import check_proj_params


# The visible limb of a Nearside Perspective view seen from height h
# above a sphere of radius a is a circle of radius
# a * sqrt(h / (2 * a + h)), which for the default WGS84 radius and
# geostationary height is this many metres.
LIMB_RADIUS = 5476336.098

# The boundary samples that circle at enough equally spaced angles that
# each chord stays within a millionth of the boundary's width of it, so
# the sampled extremes stop just short of the radius itself.  That is
# what the relative tolerance below allows for.
BOUNDARY_RTOL = 1e-5


def test_default():
    geos = ccrs.NearsidePerspective()
    other_args = {'a=6378137.0', 'h=35785831', 'lat_0=0.0', 'lon_0=0.0',
                  'units=m', 'x_0=0', 'y_0=0'}

    check_proj_params('nsper', geos, other_args)

    assert_allclose(geos.boundary.bounds,
                    (-LIMB_RADIUS, -LIMB_RADIUS,
                     LIMB_RADIUS, LIMB_RADIUS),
                    rtol=BOUNDARY_RTOL)


def test_offset():
    geos = ccrs.NearsidePerspective(false_easting=5000000,
                                    false_northing=-123000,)
    other_args = {'a=6378137.0', 'h=35785831', 'lat_0=0.0', 'lon_0=0.0',
                  'units=m', 'x_0=5000000', 'y_0=-123000'}

    check_proj_params('nsper', geos, other_args)

    # The boundary is drawn inside the limb by the boundary budget.
    radius = cartopy._boundary._inside_edge(LIMB_RADIUS)
    assert_allclose(geos.boundary.bounds,
                    (5000000 - radius, -123000 - radius,
                     5000000 + radius, -123000 + radius),
                    rtol=BOUNDARY_RTOL)


def test_central_latitude():
    # Check the effect of the added 'central_latitude' key.
    geos = ccrs.NearsidePerspective(central_latitude=53.7)
    other_args = {'a=6378137.0', 'h=35785831', 'lat_0=53.7', 'lon_0=0.0',
                  'units=m', 'x_0=0', 'y_0=0'}
    check_proj_params('nsper', geos, other_args)

    assert_allclose(geos.boundary.bounds,
                    (-LIMB_RADIUS, -LIMB_RADIUS,
                     LIMB_RADIUS, LIMB_RADIUS),
                    rtol=BOUNDARY_RTOL)
