# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
"""
Project random geometry and check properties that hold for any input.

The geometry is random but seeded, so a failure repeats.  Each test runs a
few seeds, and many more with ``--run-slow``.  A failure names its seed, and
the geometry can be rebuilt from that alone.
"""
import warnings

import numpy as np
import pytest
import shapely

from cartopy._clip import UnassembledRingError
import cartopy.crs as ccrs


PC = ccrs.PlateCarree()
SPHERE = ccrs.Globe(semimajor_axis=6.37e6, semiminor_axis=6.37e6,
                    ellipse=None)
# Seed 28 once drew two pieces of a polygon that crossed by rounding.
QUICK_SEEDS = (0, 1, 28)
SEEDS = [seed if seed in QUICK_SEEDS
         else pytest.param(seed, marks=pytest.mark.slow)
         for seed in range(60)]

# Each takes a central longitude and latitude.
PROJECTIONS = {
    'PlateCarree': lambda lon, lat: ccrs.PlateCarree(lon),
    'Robinson': lambda lon, lat: ccrs.Robinson(lon),
    'Mercator': lambda lon, lat: ccrs.Mercator(lon),
    'InterruptedGoodeHomolosine':
        lambda lon, lat: ccrs.InterruptedGoodeHomolosine(lon),
    'LambertConformal': lambda lon, lat: ccrs.LambertConformal(lon, 40),
    'NorthPolarStereo': lambda lon, lat: ccrs.NorthPolarStereo(lon),
    'Orthographic': ccrs.Orthographic,
    'Geostationary': lambda lon, lat: ccrs.Geostationary(lon),
    'AzimuthalEquidistant': ccrs.AzimuthalEquidistant,
    'TransverseMercator':
        lambda lon, lat: ccrs.TransverseMercator(lon, approx=False),
    'RotatedPole': ccrs.RotatedPole,
}

# The whole globe, drawn with areas in proportion to those on a sphere.
EQUAL_AREA = {
    'LambertCylindrical':
        lambda lon, lat: ccrs.LambertCylindrical(lon, globe=SPHERE),
    'EqualEarth': lambda lon, lat: ccrs.EqualEarth(lon, globe=SPHERE),
    'Mollweide': lambda lon, lat: ccrs.Mollweide(lon, globe=SPHERE),
    'Sinusoidal': lambda lon, lat: ccrs.Sinusoidal(lon, globe=SPHERE),
    'InterruptedGoodeHomolosine':
        lambda lon, lat: ccrs.InterruptedGoodeHomolosine(lon, globe=SPHERE),
    'LambertAzimuthalEqualArea':
        lambda lon, lat: ccrs.LambertAzimuthalEqualArea(lon, lat,
                                                        globe=SPHERE),
}


def random_centre(rng):
    """A map centre, on a round number as often as not."""
    centre = rng.uniform([-180, -90], [180, 90])
    if rng.random() < 0.5:
        centre = np.round(centre / 30) * 30
    return tuple(map(float, centre))


def random_star(rng, max_radius=70):
    """The vertices of a star-shaped ring, which never crosses itself."""
    n = rng.integers(4, 30)
    angle = (np.arange(n) + rng.uniform(0, 0.8, n)) * 2 * np.pi / n
    radius = rng.uniform(2, max_radius) * rng.uniform(0.5, 1, n)
    centre = rng.uniform([-180, -80], [180, 80])
    return centre + radius[:, None] * np.column_stack(
        [np.cos(angle), np.sin(angle)])


def random_polygon(rng):
    """A star, a box or a band all the way round, some reaching a pole."""
    kind = rng.integers(4)
    if kind == 0:
        south = rng.uniform(-90, 60)
        return shapely.box(-180, south, 180,
                           min(90, south + rng.uniform(5, 60)))
    if kind == 1:
        west, south = rng.uniform([-180, -90], [180, 80])
        north = 90 if rng.random() < 0.3 else rng.uniform(south + 1, 90)
        return shapely.box(west, south, west + rng.uniform(1, 200), north)
    ring = random_star(rng)
    ring[:, 1] = np.clip(ring[:, 1], -89.5, 89.5)
    polygon = shapely.Polygon(ring)
    if not polygon.is_valid:
        polygon = polygon.convex_hull
    if kind == 2:
        centre = polygon.representative_point()
        hole = centre.buffer(0.4 * centre.distance(polygon.exterior))
        polygon = shapely.Polygon(polygon.exterior, [hole.exterior])
    return polygon


def contains(polygon, lonlat):
    """Whether a polygon holds each point, in any turn of longitude."""
    return np.any([shapely.contains_xy(polygon, lonlat + [turn, 0])
                   for turn in (-360, 0, 360, 720)], axis=0)


def spill(result, projection):
    """
    The area drawn outside the map, as a fraction of the map's.  An edge
    that is drawn as a chord can leave the map by the threshold where the
    edge of the map is concave.
    """
    domain = projection.domain.buffer(projection.threshold)
    return result.difference(domain).area / domain.area


@pytest.mark.parametrize('seed', SEEDS)
@pytest.mark.parametrize('name', PROJECTIONS)
def test_every_point_is_on_the_right_side(name, seed):
    # A point of the map is inside the projected polygon exactly when its
    # longitude and latitude are inside the polygon.
    rng = np.random.default_rng(seed)
    projection = PROJECTIONS[name](*random_centre(rng))
    x0, x1 = projection.x_limits
    y0, y1 = projection.y_limits
    size = max(x1 - x0, y1 - y0)
    xy = rng.uniform([x0, y0], [x1, y1], (4000, 2))
    xy = xy[shapely.contains_xy(projection.domain.buffer(-1e-3 * size), xy)]
    lonlat = PC.transform_points(projection, *xy.T)[:, :2]
    back = projection.transform_points(PC, *lonlat.T)[:, :2]
    good = np.hypot(*(back - xy).T) < 1e-6 * size
    xy, lonlat = xy[good], lonlat[good]
    assert len(xy) > 500
    for _ in range(4):
        polygon = random_polygon(rng)
        result = projection.project_geometry(polygon, PC)
        assert result.is_valid, polygon.wkt
        assert spill(result, projection) < 1e-6, polygon.wkt
        # The drawn edge follows the true one to within the threshold.
        clear = ~shapely.dwithin(result.boundary, shapely.points(xy),
                                 2 * projection.threshold)
        wrong = shapely.contains_xy(result, xy) != contains(polygon, lonlat)
        assert not (wrong & clear).any(), polygon.wkt


@pytest.mark.parametrize('seed', SEEDS)
@pytest.mark.parametrize('name', EQUAL_AREA)
def test_equal_area(name, seed):
    # An equal-area map of the whole globe draws a polygon on the share of
    # the map that pyproj says it covers of the globe, wherever it is cut.
    # The threshold is a hundredth of the usual one, so that the area lost
    # to drawing curves as chords does not hide any other.
    rng = np.random.default_rng(seed)
    projection = EQUAL_AREA[name](*random_centre(rng))
    projection.threshold /= 100
    source = ccrs.Geodetic(globe=SPHERE)
    geod = source.get_geod()
    globe = 4 * np.pi * geod.a ** 2
    for _ in range(4):
        # Within reach of neither pole nor more than half the globe, where
        # the inside of a geodesic polygon is a matter of convention.
        ring = random_star(rng, max_radius=30)
        ring[:, 1] = np.clip(ring[:, 1], -80, 80)
        polygon = shapely.Polygon(ring)
        if not polygon.is_valid:
            continue
        expected = abs(geod.geometry_area_perimeter(polygon)[0]) / globe
        result = projection.project_geometry(polygon, source)
        assert result.is_valid, polygon.wkt
        share = result.area / projection.domain.area
        assert share == pytest.approx(expected, rel=1e-3), polygon.wkt


@pytest.mark.parametrize('seed', SEEDS)
@pytest.mark.parametrize('name', PROJECTIONS)
def test_start_and_direction_do_not_matter(name, seed):
    rng = np.random.default_rng(seed)
    projection = PROJECTIONS[name](*random_centre(rng))
    for _ in range(4):
        polygon = random_polygon(rng)
        ring = shapely.get_coordinates(polygon.exterior)[:-1]
        turned = np.roll(ring, rng.integers(len(ring)), axis=0)
        first = projection.project_geometry(polygon, PC)
        for other in (turned, turned[::-1]):
            second = projection.project_geometry(
                shapely.Polygon(other, polygon.interiors), PC)
            different = first.symmetric_difference(second).area
            assert different <= 1e-6 * projection.domain.area, polygon.wkt


def malformed(rng):
    """Rings of the kinds that turn up in real data but are not valid."""
    wild = random_star(rng)
    star = np.clip(wild, [-np.inf, -89], [np.inf, 89])
    x, y = star[0]
    inf, nan = star.copy(), star.copy()
    inf[1, 0] = np.inf
    nan[1] = np.nan
    return {
        'bow tie': [(x, y), (x + 9, y + 9), (x + 9, y), (x, y + 9)],
        'flat': [(x, y), (x + 9, y + 9), (x + 3, y + 3)],
        'one point': [(x, y)] * 4,
        'repeated vertices': np.repeat(star, 3, axis=0),
        'spike': np.insert(star, 1, [star[0] + 20, star[0]], axis=0),
        'traced twice': np.vstack([star, star]),
        'shuffled': rng.permutation(star),
        'turns away': star + [720, 0],
        'past the poles': wild * [1, 3],
        'not finite': inf,
        'missing': nan,
    }


@pytest.mark.filterwarnings('ignore::RuntimeWarning')
@pytest.mark.parametrize('seed', SEEDS)
@pytest.mark.parametrize('name', PROJECTIONS)
def test_malformed(name, seed):
    # Whatever it is given, a projection returns something that can be
    # drawn inside the map or says that it cannot.
    rng = np.random.default_rng(seed)
    projection = PROJECTIONS[name](*random_centre(rng))
    for kind, ring in malformed(rng).items():
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            polygon = shapely.Polygon(ring)
        for source in (PC, ccrs.Geodetic()):
            try:
                result = projection.project_geometry(polygon, source)
            except UnassembledRingError:
                assert kind in ('not finite', 'missing',
                                'past the poles'), polygon.wkt
                continue
            assert result.is_valid, (kind, polygon.wkt)
            assert spill(result, projection) < 1e-6, (kind, polygon.wkt)
