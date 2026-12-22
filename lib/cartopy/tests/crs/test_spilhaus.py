# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
"""
Tests for the Spilhaus projection.
"""
import numpy as np
from numpy.testing import assert_allclose
from packaging.version import parse as parse_version
import pyproj
import pytest
import shapely

import cartopy.crs as ccrs
from .helpers import check_proj_params


proj_version = parse_version(pyproj.proj_version_str)
common_arg = {
    'ellps=WGS84',
    'lon_0=66.94970198',
    'lat_0=-49.56371678',
    'azi=40.17823482',
    'no_defs',
}


@pytest.mark.skipif(
    (proj_version < parse_version("9.6.0")),
    reason="Requires PROJ >= 9.6.0"
)
def test_defaults():
    crs = ccrs.Spilhaus()
    expected = {'rot=45', 'x_0=0.0', 'y_0=0.0'} | common_arg
    check_proj_params('spilhaus', crs, expected)


@pytest.mark.skipif(
    (proj_version < parse_version("9.6.0")),
    reason="Requires PROJ >= 9.6.0"
)
@pytest.mark.parametrize("rotation", [45, 135, 225])
def test_rotation(rotation):
    crs = ccrs.Spilhaus(rotation=rotation)
    expected = {f'rot={rotation}', 'x_0=0.0', 'y_0=0.0'} | common_arg
    check_proj_params('spilhaus', crs, expected)


requires_spilhaus = pytest.mark.skipif(
    proj_version < parse_version("9.6.0"), reason="Requires PROJ >= 9.6.0")


@requires_spilhaus
def test_aspect_round_trip():
    # The clipping system is the oblique aspect of the conformal sphere,
    # mapped to and from geodetic coordinates outside PROJ.
    crs = ccrs.Spilhaus()
    aspect, geodetic = crs._built_boundary.clip_crs, crs.as_geodetic()
    rng = np.random.default_rng(0)
    lon = rng.uniform(-180, 180, 1000)
    lat = np.degrees(np.arcsin(rng.uniform(-1, 1, 1000)))
    xy = aspect.transform_points(geodetic, lon, lat)
    back = geodetic.transform_points(aspect, xy[:, 0], xy[:, 1])
    assert_allclose((back[:, 0] - lon + 180) % 360 - 180, 0, atol=1e-10)
    assert_allclose(back[:, 1], lat, atol=1e-10)


@requires_spilhaus
def test_aspect_matches_proj_on_sphere():
    # On a sphere conformal latitude is latitude, so the aspect is PROJ's
    # own rotated pole transformation, which its definition states.
    crs = ccrs.Spilhaus(globe=ccrs.Globe(ellipse='sphere'))
    aspect, geodetic = crs._built_boundary.clip_crs, crs.as_geodetic()
    lon, lat = np.meshgrid(np.linspace(-179, 179, 37), np.linspace(-89, 89, 19))
    ours = aspect.transform_points(geodetic, lon.ravel(), lat.ravel())
    plain = ccrs.CRS(aspect.proj4_init).transform_points(
        ccrs.CRS(geodetic.proj4_init), lon.ravel(), lat.ravel())
    assert_allclose((ours[:, 0] - plain[:, 0] + 180) % 360 - 180, 0,
                    atol=1e-9)
    assert_allclose(ours[:, 1], plain[:, 1], atol=1e-9)


@requires_spilhaus
@pytest.mark.parametrize('rotation', [45, 100])
def test_cut_sides_draw_the_boundary(rotation):
    # Points just inside either side of the aspect meridian at 180 degrees
    # are drawn next to that side's image on the domain boundary.
    crs = ccrs.Spilhaus(rotation=rotation, false_easting=1e6)
    aspect, geodetic = crs._built_boundary.clip_crs, crs.as_geodetic()
    decl = crs._built_boundary.declaration
    lat = np.linspace(-80, 80, 33)
    images = []
    for lon in (-180.0, 180.0):
        assert (decl.outline[:, 0] == lon).sum() > 2
        ll = geodetic.transform_points(
            aspect, np.full(len(lat), lon - np.sign(lon) * 1e-7), lat)
        xy = crs.transform_points(geodetic, ll[:, 0], ll[:, 1])[:, :2]
        assert shapely.distance(crs.boundary, shapely.points(xy)).max() < (
            1e-3 * crs.threshold)
        images.append(xy)
    # The two sides are drawn apart.
    assert np.hypot(*(images[0] - images[1]).T).min() > crs.threshold
