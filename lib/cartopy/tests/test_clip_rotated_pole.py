# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
"""
Polygons moved into a rotated clipping system.

A lon/lat polygon drawn on a RotatedPole projection is first moved into the
rotated system, cut into faces there, and each face is kept by inverse
membership. An edge on the source antimeridian that passes through the
rotated pole lands on the rotated system's own seam, so the moved curve runs
along the layout edge and rounding puts it on either side. The faces must
still cover the layout.

With the pole at (0, 90) the rotated CRS shares its poles with the source,
where PROJ returns an arbitrary longitude, so the move leaves a source pole
edge unresolved. The layout closes it, as it does any gap outside the strip.
"""

import warnings

import numpy as np
import pytest
import shapely

from cartopy import _clip_source
import cartopy.crs as ccrs
from cartopy.tests.conftest import cached_natural_earth_union


PC = ccrs.PlateCarree()


def _seam_ring(right_x):
    """
    A whole-globe ring whose two antimeridian edges are sampled differently.

    The right edge has a vertex just above latitude 45, which is the rotated
    pole of ``RotatedPole(pole_latitude=45, pole_longitude=180)``, and the
    left edge has one on it, as in the 50m Natural Earth ocean.
    """
    right = np.r_[np.arange(-90, 45, 0.7031), 45.001025390625,
                  np.arange(45.7, 90, 0.7031)]
    left = np.arange(-90, 90, 1.0)[::-1] + 6e-14
    return shapely.Polygon(np.vstack([
        np.column_stack([np.full(len(right), right_x), right]),
        [[180, 90], [-180, 90]],
        np.column_stack([np.full(len(left), -180.0), left]),
    ]))


@pytest.mark.parametrize('right_x', [180.0, 180.00000000000006])
def test_whole_globe_ring_through_rotated_pole(right_x):
    projection = ccrs.RotatedPole(pole_latitude=45, pole_longitude=180)
    result = projection.project_geometry(_seam_ring(right_x), PC)
    assert result.is_valid
    # The move into the rotated CRS resamples to 1e-6 of its span, so the
    # curve through the rotated pole is known only to that distance along
    # the 360 degree top edge of the layout.
    assert result.area == pytest.approx(360 * 180, rel=1e-6)


@pytest.mark.parametrize('resolution', ['110m', '50m'])
@pytest.mark.parametrize('name', ['land', 'ocean'])
@pytest.mark.parametrize('pole', [(180, 45), (177.5, 37.5), (0, 90),
                                  (-100, 30)])
def test_feature_membership(pole, name, resolution):
    geometry = cached_natural_earth_union(name, resolution)
    projection = ccrs.RotatedPole(pole_longitude=pole[0],
                                  pole_latitude=pole[1])
    result = projection.project_geometry(geometry, PC)
    assert result.is_valid and not result.is_empty
    shapely.prepare(result)
    x, y = np.meshgrid(np.linspace(-180, 180, 181)[1:-1],
                       np.linspace(-90, 90, 91)[1:-1])
    xy = np.column_stack([x.ravel(), y.ravel()])
    ll = PC.transform_points(projection, *xy.T)[:, :2]
    truth = shapely.contains_xy(geometry, *ll.T)
    assert truth.any() and (~truth).any()
    mismatch = truth != shapely.contains_xy(result, *xy.T)
    # Points within the approximation budget of a boundary may fall either
    # way, with the same budgets as test_clip_region_features.py.
    near_source = shapely.dwithin(geometry.boundary,
                                  shapely.points(ll[mismatch]), 180e-6)
    near_output = shapely.dwithin(result.boundary,
                                  shapely.points(xy[mismatch]),
                                  projection.threshold)
    assert np.all(near_source | near_output)


@pytest.mark.parametrize('pole, src_crs', [((180, 45), PC),
                                           ((180, 20), ccrs.Geodetic())])
def test_cap_whose_seam_runs_through_its_middle(pole, src_crs):
    # With the rotated pole on the source antimeridian, the two seam edges
    # of the cap are moved onto one rotated meridian, which runs out and
    # back across the middle of the cap, and the cap is symmetric about
    # it, so the face's representative point lies on it.
    # In the source that point is on the seam, inside the cap all the same.
    projection = ccrs.RotatedPole(*pole)
    result = projection.project_geometry(shapely.box(-180, 60, 180, 90),
                                         src_crs)
    assert result.is_valid and not result.is_empty
    x, y = np.meshgrid(np.linspace(-180, 180, 181)[1:-1],
                       np.linspace(-90, 90, 91)[1:-1])
    xy = np.column_stack([x.ravel(), y.ravel()])
    lat = PC.transform_points(projection, *xy.T)[:, 1]
    clear = np.abs(lat - 60) > 0.01
    assert (lat[clear] > 60).any()
    np.testing.assert_array_equal(
        shapely.contains_xy(result, *xy[clear].T), lat[clear] > 60)


# Rotated poles that lie exactly on an edge of the boxes below: (40, 30)
# puts the rotated north pole on the parallel at 30 and the south pole on
# the one at -30, (40, 60) and (-140, -60) do the same at 60, (180, 20) and
# (0, 20) put the poles on the seam meridians of the band from -30 to 30,
# and (0, 20) also on a corner of the band from 20 to 50.
POLE_ON_EDGE = [(40, 30), (40, 60), (40, -30), (-140, -60), (180, 20),
                (0, 20), (-100, 30)]


@pytest.mark.parametrize('src_crs', [PC, ccrs.Geodetic()],
                         ids=['PlateCarree', 'Geodetic'])
@pytest.mark.parametrize('bounds', [(-180, -30, 180, 30), (-180, -90, 180, -60),
                                    (-180, 60, 180, 90), (-180, -60, 180, -30),
                                    (0, 20, 360, 50)])
@pytest.mark.parametrize('pole', POLE_ON_EDGE)
@pytest.mark.parametrize('reverse', [False, True])
def test_band_through_rotated_pole(pole, bounds, src_crs, reverse):
    # A band all the way round, whose edges pass through a pole of the
    # rotated system, is moved into that system with the edge running
    # along the pole there.  Both parallels of the box are whole turns,
    # so the region is every point between the two latitudes.
    projection = ccrs.RotatedPole(*pole)
    polygon = shapely.box(*bounds)
    if reverse:
        polygon = polygon.reverse()
    with warnings.catch_warnings():
        # The clip must not warn that it gave up on an edge.
        warnings.simplefilter('error', RuntimeWarning)
        result = projection.project_geometry(polygon, src_crs)
    assert result.is_valid and not result.is_empty
    x, y = np.meshgrid(np.linspace(-180, 180, 181)[1:-1],
                       np.linspace(-90, 90, 91)[1:-1])
    xy = np.column_stack([x.ravel(), y.ravel()])
    lat = PC.transform_points(projection, *xy.T)[:, 1]
    truth = (lat > bounds[1]) & (lat < bounds[3])
    clear = (np.abs(lat - bounds[1]) > 0.01) & (np.abs(lat - bounds[3]) > 0.01)
    assert truth.any() and (~truth).any()
    np.testing.assert_array_equal(
        shapely.contains_xy(result, *xy[clear].T), truth[clear])


@pytest.mark.parametrize('pole, coords', [
    ((40, 30), [(-180, 30), (180, 30)]),
    ((40, 30), [(0, 30), (90, 30)]),
    ((40, 30), [(-170, -30), (-100, -30)]),
    ((40, 60), [(-180, 60), (180, 60)]),
    ((0, 20), [(-90, 20), (90, 20)]),
    ((180, 20), [(180, -80), (180, 80)]),
    ((0, 20), [(180, -80), (180, 80)]),
])
def test_line_through_rotated_pole(pole, coords):
    # A line through a pole of the rotated system comes up one rotated
    # meridian and leaves down another, and is drawn along the pole, the
    # top or bottom edge of the map, between them.  It is one piece, or two
    # when the run along the pole crosses the map's seam.
    projection = ccrs.RotatedPole(*pole)
    with warnings.catch_warnings():
        # The clip must not warn that it gave up on an edge.
        warnings.simplefilter('error', RuntimeWarning)
        result = projection.project_geometry(shapely.LineString(coords), PC)
    ends = [shapely.get_coordinates(part)[[0, -1]] for part in result.geoms]
    assert len(ends) == 1 or (len(ends) == 2 and np.abs(np.concatenate(
        ends)[:, 0]).tolist().count(180) == 2)
    t = np.linspace(0, 1, 2001)[:, None]
    points = np.asarray(coords[0]) + t * np.subtract(coords[1], coords[0])
    xy = projection.transform_points(PC, *points.T)[:, :2]
    assert shapely.distance(result, shapely.points(xy)).max() < 1e-3
    # Every point drawn, the run along the pole included, is on the line.
    back = PC.transform_points(projection, *shapely.get_coordinates(result).T)
    line = shapely.LineString(coords)
    assert shapely.distance(line, shapely.points(back[:, :2])).max() < 1e-3
    # The run along the pole is half a turn of the map's top or bottom edge.
    # The steps counted also include the last of the approach to the pole,
    # where the rotated longitude of a curved line still turns a little.
    run = 0
    for part in result.geoms:
        xy = shapely.get_coordinates(part)
        at_pole = (np.abs(xy[:-1, 1]) > 89.99) & (np.abs(xy[1:, 1]) > 89.99)
        run += np.abs(np.diff(xy[:, 0]))[at_pole].sum()
    assert run == pytest.approx(180, abs=0.05)


def test_two_passes_along_the_source_seam_are_moved_alike():
    # The ocean runs up the antimeridian on one side of its plane and back
    # down it on the other, with different vertices on each pass and one
    # pass a rounding error off the seam, as in Natural Earth.  The two are
    # one curve on the globe.  They are moved to exactly the same vertices,
    # a whole number of turns apart, so that they cancel when the polygon
    # is rebuilt and leave no slivers between them.
    projection = ccrs.RotatedPole(177.5, 37.5)
    clip_crs = _clip_source._clipping_crs_for(PC, projection)
    nearly = np.nextafter(-180, 0)
    up = [[180, -60], [180, 0], [180, 60]]
    down = [[nearly, 60], [nearly, 20], [nearly, -60]]
    up, down = _clip_source._move_curves(
        _clip_source._source_curves([up, down], PC), PC, clip_crs, projection)
    assert len(up) > 4
    assert np.array_equal(up[:, 1], down[::-1, 1])
    assert not ((up[:, 0] - down[::-1, 0]) % 360).any()


@pytest.mark.parametrize('pole_latitude', [-90, 90])
@pytest.mark.parametrize('reverse', [False, True])
@pytest.mark.parametrize('start', range(4))
def test_band_from_any_vertex(pole_latitude, reverse, start):
    # Where the ring starts decides which turn of the rotated longitude it
    # is moved to.  Its copies have to meet to the last bit in every turn,
    # or the ring is left open and the band fills the map.
    projection = ccrs.RotatedPole(60, pole_latitude)
    corners = np.array([(180, -2.92), (180, 6.63), (-180, 6.63),
                        (-180, -2.92)])
    corners = np.roll(corners, start, axis=0)
    polygon = shapely.Polygon(corners[::-1] if reverse else corners)
    result = projection.project_geometry(polygon, PC)
    assert result.area == pytest.approx(360 * 9.55)
