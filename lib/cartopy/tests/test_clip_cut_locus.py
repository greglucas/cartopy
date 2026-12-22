# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
"""
Rings that follow the cut locus of an azimuthal equidistant map.

The whole rim of an azimuthal equidistant map is the image of the
antipode of its centre, which on the ellipsoid is a short piece of
curve rather than a point.  A ring that runs along the region face next
to it is drawn by walking the rim between the declared positions of its
ends, so it covers the rim at most once however close to the cut locus
its vertices lie.
"""

import numpy as np
import pytest
import shapely

import cartopy.crs as ccrs
from cartopy.tests.conftest import cached_natural_earth_union


# Guard against hangs where pytest-timeout is installed, as the feature
# matrix does.
try:
    import pytest_timeout  # noqa: F401
except ImportError:
    pytestmark = []
else:
    pytestmark = [pytest.mark.timeout(60, method='thread')]


def assert_membership(target, source, geometry):
    """
    Check that the projected *geometry* holds the map points whose source
    points *geometry* holds, away from either boundary.
    """
    result = target.project_geometry(geometry, source)

    assert result.is_valid and not result.is_empty
    x, y = np.meshgrid(np.linspace(*target.x_limits, 67)[1:-1],
                       np.linspace(*target.y_limits, 53)[1:-1])
    xy = np.column_stack([x.ravel(), y.ravel()])
    xy = xy[shapely.contains_xy(target.domain, *xy.T)]
    ll = source.transform_points(target, *xy.T)[:, :2]
    # Points whose inverse does not come back are on or next to the rim,
    # where membership says nothing about the clip.
    back = target.transform_points(source, *ll.T)[:, :2]
    exact = np.hypot(*(back - xy).T) < 1e-6 * np.ptp(target.x_limits)
    xy, ll = xy[exact], ll[exact]
    truth = shapely.contains_xy(geometry, *ll.T)
    assert truth.any() and (~truth).any()
    mismatch = truth != shapely.contains_xy(result, *xy.T)
    # The sampled interiors must agree.  Either boundary may differ within
    # its approximation budget after projection and resampling.
    near_source = shapely.dwithin(geometry.boundary,
                                  shapely.points(ll[mismatch]), 180e-6)
    near_output = shapely.dwithin(result.boundary,
                                  shapely.points(xy[mismatch]), target.threshold)
    assert np.all(near_source | near_output)


@pytest.mark.parametrize('name', ['land', 'ocean'])
def test_polar_azimuthal_equidistant_feature_membership(name):
    # The feature matrix covers the oblique centres; the polar one, whose
    # cut locus is the opposite pole, is only here.
    assert_membership(ccrs.AzimuthalEquidistant(0, 90), ccrs.PlateCarree(),
                      cached_natural_earth_union(name, '110m'))


@pytest.mark.parametrize('centre', [(10, 45), (0, 0), (0, 90), (-100, -30)])
@pytest.mark.parametrize('source', [ccrs.PlateCarree, ccrs.Geodetic])
def test_spherical_azimuthal_equidistant_membership(centre, source):
    # On a sphere the cut locus is the antipode alone, and the spherical
    # formulas lose their precision near it, so the rim stops short of it
    # where points still project correctly.  Building the clip region used
    # to refine the inverted rim without end.
    globe = ccrs.Globe(ellipse='sphere')
    target = ccrs.AzimuthalEquidistant(*centre, globe=globe)
    xy = shapely.get_coordinates(target.boundary)
    geodetic = target.as_geodetic()
    ll = geodetic.transform_points(target, *xy.T)[:, :2]
    back = target.transform_points(geodetic, *ll.T)[:, :2]
    assert np.all(np.hypot(*(back - xy).T) <= 1e-6 * np.ptp(target.x_limits))
    land = cached_natural_earth_union('land', '110m')
    if source is ccrs.Geodetic:
        # Antarctica's edges along the pole are not geodesics.
        land = shapely.MultiPolygon([part for part in land.geoms
                                     if part.bounds[1] > -89])
    assert_membership(target, source(globe=globe), land)
