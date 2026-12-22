# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
"""
Tests for projecting several geometries together.

Giving ``project_geometry`` a list of geometries shares the fixed cost
of moving, refining and resampling between them.  Each geometry must come
back exactly as it does when projected on its own.
"""

import numpy as np
import pytest
import shapely

from cartopy import _clip
import cartopy.crs as ccrs


def _geometries():
    rng = np.random.default_rng(0)
    geoms = []
    for _ in range(12):
        x, y = rng.uniform(-170, 150), rng.uniform(-75, 65)
        w, h = rng.uniform(1, 25, 2)
        geoms.append(shapely.box(x, y, x + w, y + h))
        geoms.append(shapely.LineString(
            np.column_stack([x + w * rng.uniform(0, 1, 6),
                             y + h * rng.uniform(0, 1, 6)])))
    # Geometries that cross the antimeridian of the source, with a hole,
    # in several parts, that are empty, and of kinds that are not batched.
    geoms += [
        shapely.box(150, -20, 180, 30),
        shapely.Polygon(shapely.box(-60, -30, 20, 40).exterior,
                        [shapely.box(-40, -10, -10, 20).exterior]),
        shapely.MultiPolygon([shapely.box(-175, 50, -150, 70),
                              shapely.box(100, -60, 140, -40)]),
        shapely.MultiLineString([[(-179, -10), (-120, 20)],
                                 [(10, 80), (60, 85), (170, 60)]]),
        shapely.LineString([(-180, 0), (180, 0)]),
        shapely.Polygon(),
        shapely.LineString(),
        shapely.Point(10, 20),
        shapely.LinearRing([(0, 0), (30, 0), (30, 30), (0, 0)]),
        shapely.GeometryCollection([shapely.box(0, 0, 5, 5),
                                    shapely.LineString([(0, 0), (9, 9)])]),
    ]
    return geoms


@pytest.mark.parametrize('source, projection', [
    (ccrs.PlateCarree(), ccrs.Robinson()),
    (ccrs.Geodetic(), ccrs.Robinson(20)),
    (ccrs.PlateCarree(), ccrs.RotatedPole(177.5, 37.5)),
    (ccrs.Geodetic(), ccrs.RotatedPole(177.5, 37.5)),
    (ccrs.RotatedPole(60, 40), ccrs.Mercator()),
    (ccrs.PlateCarree(), ccrs.InterruptedGoodeHomolosine()),
    (ccrs.Geodetic(), ccrs.Orthographic(10, 40)),
    (ccrs.PlateCarree(), ccrs.PlateCarree()),
], ids=lambda crs: type(crs).__name__)
def test_geometries_projected_together_match_one_at_a_time(source, projection):
    geoms = _geometries()
    together = projection.project_geometry(geoms, source)
    assert len(together) == len(geoms)
    for geom, drawn in zip(geoms, together):
        alone = projection.project_geometry(geom, source)
        assert drawn.geom_type == alone.geom_type
        assert shapely.to_wkb(drawn) == shapely.to_wkb(alone)


def test_polygon_groups_only_merge_within_a_group():
    # Two squares that share an edge are one polygon when they are parts
    # of one geometry and stay two when they are separate geometries.
    left, right = shapely.box(0, 0, 10, 10), shapely.box(10, 0, 20, 10)
    source, projection = ccrs.PlateCarree(), ccrs.Robinson()
    one, = _clip.project_polygon_groups([[left, right]], source, projection)
    assert len(one.geoms) == 1
    apart = _clip.project_polygon_groups([[left], [right]], source, projection)
    assert [len(drawn.geoms) for drawn in apart] == [1, 1]
    assert shapely.union_all(apart).equals(one)


def test_no_geometries():
    assert ccrs.Robinson().project_geometry([], ccrs.Geodetic()) == []


def test_any_sequence_of_geometries():
    # A tuple or an array of geometries gives a list, and the source
    # defaults as it does for one geometry.
    projection = ccrs.Robinson()
    geoms = [shapely.box(0, 0, 10, 10), shapely.LineString([(0, 0), (9, 9)])]
    expected = [projection.project_geometry(geom) for geom in geoms]
    for given in (tuple(geoms), np.array(geoms), iter(geoms)):
        drawn = projection.project_geometry(given)
        assert isinstance(drawn, list)
        assert drawn == expected
