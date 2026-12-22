# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
"""
Tests of clip regions built from a projection's declared source region.

A projection that declares the source region its boundary was built from
gets its faces from the declaration, and draws geometry that runs along a
face edge by walking the map's boundary.  Nothing is found by inverting
the boundary.
"""

import numpy as np
import pytest
import shapely

from cartopy._clip_region import ClipRegion, _DomainBoundary
import cartopy._clip_source as _clip_source
import cartopy.crs as ccrs


DECLARED = [
    ccrs.PlateCarree(), ccrs.PlateCarree(central_longitude=180),
    ccrs.PlateCarree(central_longitude=-37.3), ccrs.Robinson(),
    ccrs.Robinson(central_longitude=37.3), ccrs.Mollweide(), ccrs.Hammer(),
    ccrs.Aitoff(), ccrs.EckertIV(), ccrs.EqualEarth(), ccrs.Miller(),
    ccrs.LambertCylindrical(central_longitude=100), ccrs.Mercator(),
    ccrs.Sinusoidal(),
]


def _label(projection):
    return type(projection).__name__


@pytest.mark.parametrize('projection', DECLARED, ids=_label)
def test_declared_region_is_not_inverted(monkeypatch, projection):
    def unexpected(self):
        pytest.fail('A declared region should not be inverted')

    monkeypatch.setattr(ClipRegion, '_inverted_boundary', unexpected)
    region = ClipRegion(projection, ccrs.PlateCarree())
    assert region.faces and region.seams is not None


@pytest.mark.parametrize('projection', DECLARED, ids=_label)
def test_declared_faces_are_copies_of_the_region(projection):
    region = ClipRegion(projection, ccrs.PlateCarree())
    lons = projection._built_boundary.declaration.outline[:, 0]
    x0, x1 = lons.min(), lons.max()
    lefts = sorted(face.polygon.bounds[0] for face in region.faces)
    # Offset by the source's prime meridian, which is zero here.
    assert np.allclose(np.diff(lefts), 360.0)
    assert any(left == pytest.approx(x0 + region.seam_tol) for left in lefts)
    # Each face stops short of the seam at either end of it.
    for face in region.faces:
        left, _, right, _ = face.polygon.bounds
        assert (right - left
                == pytest.approx(x1 - x0 - 2 * region.seam_tol))


def test_a_subclass_with_its_own_boundary_is_not_declared():
    class Narrow(ccrs.PlateCarree):
        @property
        def boundary(self):
            return shapely.LinearRing([(-170, -90), (-170, 90), (170, 90),
                                       (170, -90), (-170, -90)])

    region = ClipRegion(Narrow(), ccrs.PlateCarree())
    # Built by inversion instead.
    assert region._declaration() is None
    assert region.faces and region.seams is not None


def test_walk_between_positions_goes_the_given_way():
    bd = _DomainBoundary(ccrs.Robinson())
    a, b = bd.position(np.array([10, 20]))
    forward, = bd.between(np.array([a]), np.array([b]))
    backward, = bd.between(np.array([b]), np.array([a]))
    np.testing.assert_array_equal(forward, bd.xy[11:20])
    np.testing.assert_array_equal(backward, bd.xy[19:10:-1])
    # A position one lap on is the same point, and the walk to it goes
    # all the way round, passing every other vertex once.
    lap, = bd.between(np.array([a]), np.array([a + bd.perimeter]))
    assert len(lap) == bd.count - 1


def _membership_errors(projection, polygon, n=4000):
    """Return mismatches beyond either boundary's approximation budget."""
    rng = np.random.default_rng(0)
    x0, y0, x1, y1 = polygon.bounds
    lon, lat = rng.uniform(x0, x1, n), rng.uniform(y0, y1, n)
    truth = shapely.contains_xy(polygon, lon, lat)
    assert truth.any() and (~truth).any()
    result = projection.project_geometry(polygon, ccrs.PlateCarree())
    xy = projection.transform_points(ccrs.PlateCarree(), lon, lat)[:, :2]
    got = shapely.contains_xy(result, xy[:, 0], xy[:, 1])
    mismatch = got != truth
    near_source = shapely.dwithin(polygon.boundary,
                                  shapely.points(np.column_stack([lon[mismatch],
                                                                  lat[mismatch]])),
                                  180e-6)
    near_output = shapely.dwithin(result.boundary,
                                  shapely.points(xy[mismatch]),
                                  projection.threshold)
    return np.count_nonzero(~(near_source | near_output))


@pytest.mark.parametrize('projection', [ccrs.Robinson(), ccrs.Mollweide()],
                         ids=_label)
def test_edge_along_a_seam_between_face_vertices(projection):
    # A ring edge along the seam that passes over vertices of the densely
    # sampled side.  Its ends lie on different segments of the side, and
    # it is drawn by walking the boundary between them, not round it.
    polygon = shapely.Polygon([(-179.93, -16.5028), (-180, -16.54),
                               (-180, -16.5129), (-179.99995, -16.4889),
                               (-179.9437, -16.4414), (-179.9009, -16.4315),
                               (-179.9273, -16.4791)])
    result = projection.project_geometry(polygon, ccrs.PlateCarree())
    assert result.is_valid
    # Walking the seam in the wrong direction would take the ring around
    # most of the map.  Its image must stay in this short latitude band.
    vertices = shapely.get_coordinates(polygon)
    ys = projection.transform_points(ccrs.PlateCarree(), *vertices.T)[:, 1]
    assert result.bounds[1] >= ys.min() - projection.threshold
    assert result.bounds[3] <= ys.max() + projection.threshold
    assert _membership_errors(projection, polygon) == 0


@pytest.mark.parametrize('central_longitude', [-1.87499952, 200, 37.3])
def test_sliver_against_a_seam_of_a_rectangular_map(central_longitude):
    # A cell whose edge lies a fraction of a micro degree from the seam
    # leaves a sliver on one side of it.  The corner of the sliver on
    # the seam is also on the bottom of the map, and its image comes
    # back from PROJ on the other edge of a map that repeats in x.
    projection = ccrs.PlateCarree(central_longitude=central_longitude)
    seam = central_longitude + 180.0
    cell = shapely.box(seam - 11.25 + 4.8e-7, -91.25, seam + 4.8e-7, -79.84)
    result = projection.project_geometry(cell, ccrs.PlateCarree())
    expected = shapely.box(seam - 11.25, -90, seam, -79.84).area
    assert result.area == pytest.approx(expected, rel=1e-3)


@pytest.mark.parametrize('projection', [ccrs.PlateCarree(200),
                                        ccrs.Robinson(),
                                        ccrs.Robinson(central_longitude=37.3)],
                         ids=_label)
def test_line_across_a_seam_ends_on_both_edges(projection):
    import warnings

    seam = projection._built_boundary.declaration.outline[:, 0].max()
    line = shapely.LineString([(seam - 10, 0), (seam + 10, 5)])
    with warnings.catch_warnings():
        warnings.simplefilter('error', RuntimeWarning)
        result = projection.project_geometry(line, ccrs.PlateCarree())
    assert len(result.geoms) == 2
    # One piece ends on each edge of the map, exactly on the boundary.
    ends = shapely.points([g.coords[i] for g in result.geoms for i in (0, -1)])
    on_edge = shapely.distance(projection.boundary, ends) < 1e-6 * (
        projection.x_limits[1] - projection.x_limits[0])
    assert on_edge.sum() == 2
    xs = shapely.get_x(ends[on_edge])
    assert xs.min() < 0 < xs.max()


def test_edge_ending_on_a_pole_corner_of_a_geodetic_polygon():
    # An edge of a geodetic polygon that ends exactly on the corner of the
    # pole and the seam.  The projection draws the corner itself on the
    # top edge, but the geodesic arrives along another meridian, so the
    # edge is approached from inside rather than projected at its end.
    coords = [(260.625, 68.90383337092122), (360.0, 79.8556091996901),
              (360.0, 77.76848175458498), (0.0, 88.79068047337279),
              (210.0, 90.0), (135.0, 88.79068047337279),
              (260.625, 68.90383337092122)]
    result, reverse = [
        ccrs.PlateCarree().project_geometry(shapely.Polygon(c), ccrs.Geodetic())
        for c in (coords, coords[::-1])]
    # The ring passes through the north pole at a vertex, so it encloses
    # the pole whichever way round it goes.  Its step from (360, 77.8) to
    # (0, 88.8) runs up meridian 0, not round a parallel.  The area is the
    # one converged on by shrinking the threshold towards zero, which is
    # also that of the ring densified along its geodesics.
    assert result.is_valid and reverse.is_valid
    assert result.symmetric_difference(reverse).area < 1e-9
    assert result.area == pytest.approx(1316.28, rel=0.01)


INVERTED_DECLARATIONS = [
    ccrs.OSGB(), ccrs.OSNI(), ccrs.EuroPP(), ccrs.LambertZoneII(),
    ccrs.Gnomonic(), ccrs.Stereographic(), ccrs.Stereographic(central_longitude=180),
    ccrs.Orthographic(20, 40), ccrs.Orthographic(0, 90),
    ccrs.LambertAzimuthalEqualArea(), ccrs.LambertAzimuthalEqualArea(40, 50),
    ccrs.AzimuthalEquidistant(), ccrs.AzimuthalEquidistant(180, 0),
    ccrs.NearsidePerspective(20, 40), ccrs.NearsidePerspective(0, 90),
    ccrs.Geostationary(), ccrs.Geostationary(150),
]


@pytest.mark.parametrize('projection', INVERTED_DECLARATIONS,
                         ids=lambda p: f'{_label(p)}{p.proj4_params.get("lon_0", "")}')
def test_declaration_by_inversion_is_found(monkeypatch, projection):
    # A projection that asks to be declared by inverting its boundary has
    # a boundary its inverse can follow: every vertex inverts and every
    # chord converges.  Were it not, the region would quietly fall back
    # to the general inversion.
    def unexpected(self):
        pytest.fail('A declared region should not be inverted')

    monkeypatch.setattr(ClipRegion, '_inverted_boundary', unexpected)
    source = (_clip_source._clipping_crs_for(ccrs.PlateCarree(), projection)
              or ccrs.PlateCarree())
    region = ClipRegion(projection, source)
    assert region.faces and region.seams is not None
