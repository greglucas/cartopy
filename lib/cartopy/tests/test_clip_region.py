# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
"""
Tests of clip regions built by inverting the domain boundary, the path a
projection without a declared region takes.

Such a region builds its faces from the inverted samples, so they are
clipped against and walked the same way as declared ones.  Each
projection is built both ways here and the two are compared by the
membership of projected features.
"""
from functools import cache

import numpy as np
import pytest
import shapely

import cartopy
from cartopy import _clip_region
from cartopy._clip_region import ClipRegion
import cartopy.crs as ccrs
import cartopy.io.shapereader as shpreader


class _InvertedClipRegion(ClipRegion):
    """A clip region built by inverting the boundary, declaration or not."""

    use_declaration = False


@pytest.fixture
def inverted(monkeypatch):
    """Build every clip region in the test by inversion."""
    monkeypatch.setattr(ClipRegion, 'use_declaration', False)


@cache
def _feature(name):
    name = f'ne_110m_{name}.shp'
    paths = [cartopy.config[key] / 'shapefiles' / 'natural_earth' / 'physical' / name
             for key in ['pre_existing_data_dir', 'data_dir']]
    path = next((path for path in paths if path.exists()), None)
    if path is None:
        pytest.skip(f'Cached Natural Earth {name} is unavailable')
    reader = shpreader.Reader(path)
    try:
        polygon = shapely.union_all(list(reader.geometries()))
    finally:
        reader.close()
    shapely.prepare(polygon)
    return polygon


INVERTED = {
    'PlateCarree_180': lambda: ccrs.PlateCarree(central_longitude=180),
    'Robinson': ccrs.Robinson,
    'Mollweide': ccrs.Mollweide,
    'LambertConformal': ccrs.LambertConformal,
    'NorthPolarStereo': ccrs.NorthPolarStereo,
    'Orthographic_0_45': lambda: ccrs.Orthographic(0, 45),
    'LambertAzimuthalEqualArea': ccrs.LambertAzimuthalEqualArea,
    'TransverseMercator': lambda: ccrs.TransverseMercator(15),
    'UTM': lambda: ccrs.UTM(30),
    'UTM_south': lambda: ccrs.UTM(30, southern_hemisphere=True),
    'RotatedPole': lambda: ccrs.RotatedPole(177.5, 37.5),
}


@pytest.mark.parametrize('name', ['land', 'ocean'])
@pytest.mark.parametrize('key', list(INVERTED))
def test_inverted_region_draws_features(inverted, key, name):
    """
    Grid points of the map whose inverse is in the feature are inside
    the projected feature, except within the projection threshold of
    either outline.
    """
    projection = INVERTED[key]()
    geometry = _feature(name)
    result = projection.project_geometry(geometry, ccrs.PlateCarree())
    region = _clip_region.clip_region_for(projection, ccrs.PlateCarree())
    assert region.faces and region.seams is not None
    assert result.is_valid and not result.is_empty
    x, y = np.meshgrid(np.linspace(*projection.x_limits, 67)[1:-1],
                       np.linspace(*projection.y_limits, 53)[1:-1])
    xy = np.column_stack([x.ravel(), y.ravel()])
    ll = ccrs.PlateCarree().transform_points(projection, *xy.T)[:, :2]
    back = projection.transform_points(ccrs.PlateCarree(), *ll.T)[:, :2]
    extent = max(np.ptp(projection.x_limits), np.ptp(projection.y_limits))
    keep = (np.isfinite(ll).all(axis=1)
            & (np.hypot(*(back - xy).T) < 1e-6 * extent)
            & (np.abs(ll[:, 1]) < 89.99)
            & shapely.contains_xy(projection.domain, *xy.T))
    xy, ll = xy[keep], ll[keep]
    truth = shapely.contains_xy(geometry, *ll.T)
    assert truth.any() and (~truth).any()
    mismatch = truth != shapely.contains_xy(result, *xy.T)
    near = (shapely.dwithin(geometry.boundary, shapely.points(ll[mismatch]),
                            180e-6)
            | shapely.dwithin(result.boundary, shapely.points(xy[mismatch]),
                              projection.threshold))
    assert near.all()


def test_seam_sides_are_drawn_on_their_own_edges(inverted):
    """
    Both edges of a Mollweide map invert to the antimeridian.  The part
    of a polygon east of it is drawn on the west edge of the map and the
    part west of it on the east edge.
    """
    projection = ccrs.Mollweide()
    result = projection.project_geometry(shapely.box(170, -10, 195, 10),
                                         ccrs.PlateCarree())
    west, east = sorted(result.geoms, key=lambda part: part.bounds[0])
    assert west.bounds[0] == pytest.approx(projection.x_limits[0], rel=1e-3)
    assert east.bounds[2] == pytest.approx(projection.x_limits[1], rel=1e-3)
    assert west.area == pytest.approx(1.5 * east.area, rel=0.05)


@pytest.mark.parametrize('emphasis', ['land', 'ocean'])
@pytest.mark.parametrize('longitude', [0, 180])
def test_declared_region_preserves_interruptions(monkeypatch, emphasis, longitude):
    def unexpected_inversion(self):
        pytest.fail('A declared geographic region should not be reinverted')

    monkeypatch.setattr(ClipRegion, '_inverted_boundary', unexpected_inversion)
    projection = ccrs.InterruptedGoodeHomolosine(
        central_longitude=longitude, emphasis=emphasis)
    region = ClipRegion(projection, ccrs.PlateCarree())
    x, y = np.meshgrid(np.linspace(-179, 179, 47), np.linspace(-89, 89, 31))
    xy = projection.transform_points(ccrs.PlateCarree(), x.ravel(), y.ravel())
    expected = shapely.contains_xy(projection.domain, xy[:, 0], xy[:, 1])
    assert np.array_equal(region.contains_xy(x.ravel(), y.ravel()), expected)
    # Each interruption is a slit in the face: no face holds a point of
    # it, and the faces hold the points just either side of it.
    cuts = projection._built_boundary.declaration.cuts
    assert len(cuts) == 4
    for cut in cuts:
        lon, lat = cut[len(cut) // 2]
        assert not region.contains_xy(lon, lat)
        assert region.contains_xy(lon - 1e-3, lat)
        assert region.contains_xy(lon + 1e-3, lat)


def test_a_boundary_that_inverts_to_a_line_covers_the_whole_plane():
    """
    Mollweide draws the whole globe, so its clip region is the source
    plane cut along the antimeridian.  The inverted samples put its edge a
    little inside that, most near the poles, where a chord of the drawn
    ellipse inverts to a longitude well off the antimeridian.
    """
    region = _InvertedClipRegion(ccrs.Mollweide(), ccrs.PlateCarree())
    assert len(region.faces) == 3
    assert sum(face.polygon.area for face in region.faces) == pytest.approx(
        3 * 360 * 180, rel=1e-4)


def test_a_line_keeps_the_samples_that_run_along_the_plane_edge():
    """
    A boundary through a pole runs along the top of the source plane.
    Those samples enclose nothing, so the clip region is the same shape
    without them, but they are where the clip parts the face's top edge,
    and it draws a piece of the map's edge by walking the outline between
    consecutive vertices of that edge.  With them gone the walk is a
    whole side of the map in one step and the ring comes out drawn the
    wrong way round: this disc came out at four times its area.
    """
    rotated = ccrs.RotatedPole(pole_longitude=177.5, pole_latitude=37.5)
    disc = shapely.segmentize(shapely.Point(0, 0).buffer(54.0, quad_segs=64),
                              0.45)
    target = ccrs.Mollweide()
    drawn = target.project_geometry(disc, rotated)
    # The same shape carried into longitude and latitude first, which
    # goes nowhere near the code above.
    same = target.project_geometry(
        ccrs.PlateCarree().project_geometry(disc, rotated),
        ccrs.PlateCarree())
    assert drawn.area == pytest.approx(same.area, rel=1e-6)


def test_inverted_polyline_endpoints_near_pole_share_exact_latitude():
    region = _InvertedClipRegion(ccrs.Mollweide(), ccrs.PlateCarree())
    # The x jump splits this inverse boundary into two pieces. Both endpoints
    # near the pole must use the same exact plane-edge latitude for noding.
    inv = np.array([[0.0, 89.98], [0.2, 89.98],
                    [30.0, 89.98], [30.2, 89.98]])
    lines = region._polylines(inv)
    assert len(lines) == 2
    assert lines[0][-1, 1] == lines[1][0, 1] == 90.0


def test_lambert_conformal_inverts_to_four_faces():
    """
    Lambert Conformal inverts to three sides of a rectangle: the short
    sides are the cut the cone is opened along, so the region has a
    face for each of its copies that reaches the layout.
    """
    region = _InvertedClipRegion(ccrs.LambertConformal(), ccrs.PlateCarree())
    assert len(region.faces) == 4


# -- tolerances that are distances in the source plane -----------------------

# A source whose plane is longitude and latitude, and two whose planes
# are the same cylinder measured in metres.  The same geometric question
# has to get the same answer in all three.
CYLINDERS = [ccrs.PlateCarree(), ccrs.Miller(), ccrs.LambertCylindrical()]


@pytest.mark.parametrize('src', CYLINDERS, ids=lambda c: type(c).__name__)
def test_rotated_pole_cut_is_found_in_every_source_plane(src):
    """
    The cut line of a rotated pole inverts to one curve that both sides
    of the map share, which polygonize leaves out of every face.  It is
    a seam whichever of the three planes the geometry is in, and it runs
    through the inside of a face, as a slit with the face on both sides.
    """
    rp = ccrs.RotatedPole(pole_longitude=177.5, pole_latitude=37.5)
    region = _InvertedClipRegion(rp, src)
    seams = region.seams
    middle = seams.first + 0.5 * seams.step
    across = 10 * region.seam_tol * np.column_stack(
        [-seams.step[:, 1], seams.step[:, 0]]) / seams.seg_len[:, None]
    assert not region.contains_xy(*middle.T).any()
    assert (region.contains_xy(*(middle + across).T)
            & region.contains_xy(*(middle - across).T)).any()


# -- a source with no declared bounds, and the clip-region cache ------------

def test_a_source_with_no_declared_bounds_does_not_crash():
    """
    A source CRS with no area of use raises NotImplementedError from its
    x_limits and y_limits, as Projection.x_limits documents when
    self.bounds is None.  The clip treats that as a source plane with no
    stated extent, as it treats a missing attribute, and does not let the
    error out of project_geometry.
    """
    src = ccrs.Projection('+proj=merc +datum=WGS84')
    with pytest.raises(NotImplementedError):
        src.x_limits
    box = shapely.box(-1e6, -1e6, 1e6, 1e6)
    projection = ccrs.Robinson()
    result = projection.project_geometry(box, src)
    # The missing bounds must not turn the valid source box into an empty
    # result or into a polygon spanning unrelated parts of the map.
    xy = projection.transform_points(src, np.array([0., 1e7]),
                                     np.array([0., 0.]))[:, :2]
    assert shapely.contains_xy(result, *xy[0])
    assert not shapely.contains_xy(result, *xy[1])


class _FakeSource(ccrs.Mercator):
    """A Mercator that overrides its limits from per-instance state.

    CRS.__eq__ and __hash__ only ever look at proj4_init, which
    Mercator.__init__() with no arguments gives the same value
    regardless of half_width, so two instances with different bounds
    compare and hash equal.
    """

    def __init__(self, half_width):
        self.half_width = half_width
        ccrs.Mercator.__init__(self)

    @property
    def x_limits(self):
        return (-self.half_width, self.half_width)

    @property
    def y_limits(self):
        return (-self.half_width, self.half_width)


def test_clip_region_cache_tells_apart_two_equal_sources_with_different_bounds():
    """
    Two source instances that compare equal (per CRS.__eq__) but declare
    different x_limits/y_limits get separate clip regions, just as a
    destination subclass with its own boundary does, rather than sharing
    one built for whichever was asked for first.
    """
    small = _FakeSource(1e6)
    large = _FakeSource(5e6)
    assert small == large
    assert hash(small) == hash(large)

    from cartopy._clip_region import clip_region_for
    assert clip_region_for(ccrs.Robinson(), small) is not clip_region_for(
        ccrs.Robinson(), large)


@pytest.mark.parametrize('reverse', [False, True])
@pytest.mark.parametrize('face, coords, expected', [
    (shapely.box(0, 0, 2, 2), [(-1, 1), (3, 1)],
     [[(0, 1), (2, 1)]]),
    (shapely.Polygon([(0, 0), (3, 0), (3, 3), (2, 3),
                      (2, 1), (1, 1), (1, 3), (0, 3)]),
     [(0.5, 2), (2.5, 2)], [[(0.5, 2), (1, 2)], [(2, 2), (2.5, 2)]]),
    (shapely.Polygon(shapely.box(0, 0, 6, 4).exterior,
                     [shapely.box(1, 1, 2, 3).exterior,
                      shapely.box(3, 1, 4, 3).exterior]),
     [(-1, 2), (7, 2)],
     [[(0, 2), (1, 2)], [(2, 2), (3, 2)], [(4, 2), (6, 2)]]),
    (shapely.box(0, 0, 2, 2), [(-1, 1), (3, 1), (-1, 1)],
     [[(0, 1), (2, 1)], [(2, 1), (0, 1)]]),
    (shapely.box(0, 0, 2, 2), [(-1, 1), (1, 3)], []),
])
def test_clip_segment_intervals(face, coords, expected, reverse):
    from cartopy._clip import _clip_line_to_face

    if reverse:
        coords = coords[::-1]
        expected = [points[::-1] for points in expected[::-1]]
    result = _clip_line_to_face(shapely.LineString(coords), face)
    assert len(result) == len(expected)
    for actual, points in zip(result, expected):
        np.testing.assert_array_equal(shapely.get_coordinates(actual), points)


def test_boundary_inverse_failure_is_explicit(monkeypatch):
    region = object.__new__(ClipRegion)
    region.inset_domain = shapely.box(-2, -2, 2, 2)
    monkeypatch.setattr(region, '_invert', lambda pts: (pts, np.zeros(len(pts), bool)))
    with pytest.raises(ValueError, match='no validated inverse'):
        region._invert_samples(np.array([[0., 0.], [1., 1.]]))


def test_geodesic_refinement_checks_symmetric_curvature():
    from cartopy._clip_source import _follow_curve

    source = ccrs.Geodetic()
    start, end = np.array([[-80., -60.], [80., 60.]])
    tolerance = 180e-6
    refined = _follow_curve(np.array([start, end]), source, tolerance)[0]
    geod = source.get_geod()
    azimuth, _, distance = geod.inv(*start, *end)
    lon, lat, _ = geod.fwd(np.full(5001, start[0]), np.full(5001, start[1]),
                           np.full(5001, azimuth), np.linspace(0, distance, 5001))
    assert len(refined) > 2
    assert np.all(shapely.dwithin(shapely.LineString(refined),
                                  shapely.points(lon, lat), 1.01 * tolerance))


def test_tolerances_are_fractions_of_their_own_coordinates():
    """
    The same region measured in degrees and in metres has the same
    tolerances as fractions of its own source plane, and the destination
    budget is a fraction of the map's extent.
    """
    rp = ccrs.RotatedPole(pole_longitude=177.5, pole_latitude=37.5)
    regions = [_InvertedClipRegion(rp, src) for src in CYLINDERS]
    shares = []
    for region in regions:
        width = region._layout_x[1] - region._layout_x[0]
        shares.append(region.seam_tol / width)
    np.testing.assert_allclose(shares, [shares[0]] * len(shares), rtol=1e-12)
    assert shares[0] == _clip_region._SEAM_FRACTION
    projection = ccrs.Robinson()
    assert (_clip_region._extent(projection)
            == max(np.ptp(projection.x_limits), np.ptp(projection.y_limits)))


# -- faces that stop short of their seams -----------------------------------

@pytest.mark.parametrize('projection', [
    ccrs.PlateCarree(), ccrs.Robinson(central_longitude=30),
    ccrs.InterruptedGoodeHomolosine(), ccrs.Orthographic(-40, 25),
    ccrs.NorthPolarStereo(), ccrs.LambertAzimuthalEqualArea(10, 40),
    ccrs.Geostationary(132.77), ccrs.LambertConformal(), ccrs.UTM(30),
], ids=lambda p: type(p).__name__)
def test_faces_stop_short_of_every_seam(projection):
    """
    No face holds a point of a seam, every face is whole, and the strip
    left out either side of the seams is as narrow as it is meant to be.
    """
    region = ClipRegion(projection, ccrs.PlateCarree())
    seams = region.seams
    middle = seams.first + 0.5 * seams.step
    assert not region.contains_xy(*middle.T).any()
    for face in region.faces:
        assert face.polygon.is_valid
    covered = region.geom
    assert covered.area > 0
    assert region.sliver.intersection(covered).area < 1e-9 * covered.area
    length = seams.seg_len.sum()
    assert shapely.area(region.sliver) < 2.5 * region.seam_tol * length


def _expected_box(projection, box):
    corners = np.array(box.exterior.coords)
    return shapely.Polygon(projection.transform_points(
        ccrs.PlateCarree(), *corners.T)[:, :2])


@pytest.mark.parametrize('projection', [ccrs.PlateCarree(), ccrs.Robinson(),
                                        ccrs.Mollweide(),
                                        ccrs.LambertCylindrical()],
                         ids=lambda p: type(p).__name__)
@pytest.mark.parametrize('size', [1e-5, 1e-3, 1e-1])
def test_small_polygon_against_the_pole_is_drawn(projection, size):
    """
    A polygon from a metre to ten kilometres across, against the pole, is
    drawn at its own size, not flattened onto the edge of the map.
    """
    box = shapely.box(20, 90 - size, 20 + size, 90)
    result = projection.project_geometry(box, ccrs.PlateCarree())
    assert result.is_valid
    assert result.area == pytest.approx(
        _expected_box(projection, box).area, rel=2e-2)


@pytest.mark.parametrize('projection', [ccrs.PlateCarree(), ccrs.Mercator(),
                                        ccrs.Miller()],
                         ids=lambda p: type(p).__name__)
@pytest.mark.parametrize('size', [1e-5, 1e-3, 1e-1])
def test_small_polygon_against_the_seam_is_drawn(projection, size):
    """
    A polygon from a metre to ten kilometres across, against a straight
    seam, is drawn at its own size.  Against a curved one it could only
    be as accurate as the boundary's own chords.
    """
    box = shapely.box(180 - size, 10, 180, 10 + size)
    result = projection.project_geometry(box, ccrs.PlateCarree())
    assert result.is_valid
    inside = shapely.box(180 - size, 10, 180 - 1e-9, 10 + size)
    assert result.area == pytest.approx(
        _expected_box(projection, inside).area, rel=1e-3)
    assert result.bounds[2] == projection.x_limits[1]


def test_edge_to_the_apex_of_a_conic_ends_near_it():
    """
    The north pole is one point of a Lambert Conformal map, at the apex of
    its boundary, and the map stretches without limit towards it.  A
    polygon that reaches the pole is drawn to within the accuracy of the
    boundary of the apex.
    """
    projection = ccrs.LambertConformal()
    apex = shapely.Point(projection.transform_points(
        ccrs.PlateCarree(), np.zeros(1), np.array([90.0]))[0, :2])
    result = projection.project_geometry(shapely.box(-100, 80, -90, 90),
                                         ccrs.PlateCarree())
    assert result.is_valid
    extent = max(np.ptp(projection.x_limits), np.ptp(projection.y_limits))
    assert result.distance(apex) < 2e-6 * extent


def test_line_along_a_cut_is_drawn_on_both_sides():
    """
    A meridian that an interruption of a Goode Homolosine runs along is
    the edge of the lobe on either side of it, and is drawn on both.
    """
    projection = ccrs.InterruptedGoodeHomolosine()
    line = shapely.LineString([(-40, 10), (-40, 80)])
    result = projection.project_geometry(line, ccrs.PlateCarree())
    assert len(result.geoms) == 2
    west, east = sorted(result.geoms, key=lambda part: part.bounds[0])
    assert west.bounds[2] < east.bounds[0]
    assert shapely.distance(projection.boundary, shapely.points(
        shapely.get_coordinates(result))).max() < 1e-6 * np.ptp(
            projection.x_limits)


def test_polygons_of_a_feature_are_projected_as_each_would_be():
    projection = ccrs.Robinson(central_longitude=150)
    polygons = [shapely.box(x, y, x + 15, y + 10)
                for x in range(-180, 180, 40) for y in (-80, -5, 70)]
    together = projection.project_geometry(shapely.MultiPolygon(polygons),
                                           ccrs.PlateCarree())
    apart = shapely.union_all([projection.project_geometry(
        polygon, ccrs.PlateCarree()) for polygon in polygons])
    assert together.is_valid
    assert together.symmetric_difference(apart).area < 1e-9 * apart.area


@pytest.mark.parametrize('projection', [
    ccrs.Robinson(central_longitude=150),
    ccrs.Orthographic(-40, 30),
    ccrs.InterruptedGoodeHomolosine(),
    ccrs.NorthPolarStereo(),
], ids=lambda projection: type(projection).__name__)
def test_lines_of_a_graticule_are_projected_as_each_would_be(projection):
    # The lines all reach the edge of the map, and some run along it, so
    # each is clipped. Their pieces are projected together.
    lines = [shapely.LineString(np.column_stack(
                 [np.full(50, x), np.linspace(-90, 90, 50)]))
             for x in range(-180, 181, 20)]
    lines += [shapely.LineString(np.column_stack(
                  [np.linspace(-180, 180, 50), np.full(50, y)]))
              for y in range(-90, 91, 30)]
    together = projection.project_geometry(lines, ccrs.PlateCarree())
    for line, drawn in zip(lines, together):
        assert drawn.equals_exact(
            projection.project_geometry(line, ccrs.PlateCarree()), 0)


@pytest.mark.parametrize('projection', [
    ccrs.Orthographic(-40, 30), ccrs.Gnomonic(40, 10),
    ccrs.NearsidePerspective(10, 40)], ids=type)
def test_line_meets_a_large_polygon_as_it_would_meet_all_of_it(projection):
    # A line is overlaid with only the part of a sliver or face around it.
    # Where it crosses an edge has to come out as against the whole
    # polygon, or the pieces either side of a seam would not meet.
    from cartopy._clip import _intersection_near, _normalise_line
    region = _clip_region.clip_region_for(projection, ccrs.PlateCarree())
    face = max(region.faces, key=lambda face: len(face.outline.first))
    polygons = [(region.sliver, region.sliver_guide),
                (face.polygon, face.guide)]
    assert all(guide is not None for _, guide in polygons)
    rng = np.random.default_rng(0)
    crossings = 0
    for _ in range(40):
        a, b = rng.uniform([-180, -90], [180, 90], (2, 2))
        line = shapely.LineString(_normalise_line(np.column_stack(
            [np.linspace(a[0], b[0], 30), np.linspace(a[1], b[1], 30)]),
            region, closed=False))
        for polygon, guide in polygons:
            near = _intersection_near(line, polygon, guide)
            whole = line.intersection(polygon)
            assert (near.is_empty and whole.is_empty
                    or near.equals_exact(whole, 0))
            crossings += not whole.is_empty
    assert crossings > 20


def test_line_that_touches_a_face_before_crossing_it():
    # The first segment of a line can touch a clip face without leaving a
    # piece inside it, which gives the next segment nothing to join.
    target = ccrs.ObliqueMercator()
    for longitude in (-150, -120, 120, 150):
        line = shapely.LineString(
            [(longitude, latitude) for latitude in np.linspace(-90, 90, 100)])
        assert not target.project_geometry(line, ccrs.PlateCarree()).is_empty
