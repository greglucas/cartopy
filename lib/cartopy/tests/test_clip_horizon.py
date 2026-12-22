# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
"""
Polygons that cross the horizon of a satellite or orthographic view.

The horizon is a declared side of these views.  Geometry that reaches it
is clipped there and drawn at its position along the domain boundary, so
nothing on the side is projected; the face edge next to it has to be
computable, since the clip puts vertices anywhere inside the face.
The 110m land polygon of Hispaniola touches the horizon of
NearsidePerspective(20, 40) and must project without error.
"""

import numpy as np
import pytest
import shapely

from cartopy import _clip_region
import cartopy.crs as ccrs


CENTRES = [(20, 40), (-100, 30), (0, 0), (0, 90), (150, -60), (60, -20),
           (-45, 70), (179, 10)]


def _factories():
    for lon, lat in CENTRES:
        yield pytest.param(
            lambda lon=lon, lat=lat: ccrs.NearsidePerspective(lon, lat),
            id=f'NearsidePerspective({lon},{lat})')
        yield pytest.param(
            lambda lon=lon, lat=lat: ccrs.Orthographic(lon, lat),
            id=f'Orthographic({lon},{lat})')
    for lon in sorted({lon for lon, _ in CENTRES}):
        yield pytest.param(lambda lon=lon: ccrs.Geostationary(lon),
                           id=f'Geostationary({lon})')


def _horizon_pentagons(projection, size, count=60):
    """Small pentagons and their source centres just inside the horizon."""
    source = ccrs.PlateCarree()
    edge = np.asarray(projection.boundary.coords)[:-1]
    edge = edge[np.linspace(0, len(edge) - 1, count, endpoint=False, dtype=int)]
    centre = np.mean(edge, axis=0)
    edge = centre + (edge - centre) * (1 - 1e-6)
    lonlat = source.transform_points(projection, *edge.T)[:, :2]
    turn = np.linspace(0, 2 * np.pi, 6)[:-1] + 0.3
    geometry = shapely.MultiPolygon([
        shapely.Polygon(np.column_stack([
            lon + 1.3 * size * np.cos(turn),
            np.clip(lat + size * np.sin(turn), -89.9, 89.9)]))
        for lon, lat in lonlat])
    return geometry, lonlat


def _mismatch(projection, geometry, result, n=161):
    """
    Share of domain grid points whose membership in *result* differs
    from the membership of their inverse in *geometry*.  Points within
    the projection threshold of either outline are left out, since the
    projected outline is only an approximation of the true one there.
    """
    source = ccrs.PlateCarree()
    x, y = np.meshgrid(np.linspace(*projection.x_limits, n)[1:-1],
                       np.linspace(*projection.y_limits, n)[1:-1])
    xy = np.column_stack([x.ravel(), y.ravel()])
    ll = source.transform_points(projection, *xy.T)[:, :2]
    keep = (np.isfinite(ll).all(axis=1)
            & shapely.contains_xy(projection.domain, *xy.T))
    xy, ll = xy[keep], ll[keep]
    assert len(xy), 'the grid has no invertible points in the map'
    points = shapely.points(xy)
    keep = ~shapely.dwithin(result.boundary, points, projection.threshold)
    assert keep.any(), 'every sample is within the outline budget'
    truth = shapely.contains_xy(geometry, *ll[keep].T)
    return np.mean(truth != shapely.contains_xy(result, *xy[keep].T))


@pytest.mark.parametrize('factory', list(_factories()))
def test_face_edge_is_computable(factory):
    # Every vertex of a face edge and the midpoint of every one of its
    # segments has to project, since the clip puts vertices anywhere
    # along the edge.
    projection = factory()
    region = _clip_region.clip_region_for(projection, ccrs.Geodetic())
    for face in region.faces:
        for ring in (face.polygon.exterior, *face.polygon.interiors):
            coords = shapely.get_coordinates(ring)
            coords = np.vstack([coords, 0.5 * (coords[1:] + coords[:-1])])
            coords = region._in_base_period(coords)
            xy = projection.transform_points(ccrs.Geodetic(), *coords.T)
            assert np.isfinite(xy).all()


@pytest.mark.parametrize('factory', list(_factories()))
@pytest.mark.parametrize('size', [0.3, 1.7])
def test_polygons_across_the_horizon(factory, size):
    projection = factory()
    source = ccrs.PlateCarree()
    geometry, centres = _horizon_pentagons(projection, size)
    result = projection.project_geometry(geometry, source)
    assert result.is_valid and not result.is_empty
    # The grid can miss every small pentagon.  Each construction centre is
    # strictly inside its source polygon and the visible map, so its
    # projected point must be inside the result too.  This checks every
    # pentagon without a sampling tolerance or a fixed piece count.
    polygons = shapely.get_parts(geometry)
    assert len(centres) == len(polygons) and len(centres)
    assert all(shapely.contains_xy(polygon, *centre)
               for polygon, centre in zip(polygons, centres))
    xy = projection.transform_points(source, *centres.T)[:, :2]
    assert np.isfinite(xy).all()
    assert shapely.contains_xy(projection.domain, *xy.T).all()
    assert shapely.contains_xy(result, *xy.T).all()
    assert _mismatch(projection, geometry, result) == 0
