# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.

import itertools
import time

import numpy as np
import pytest
import shapely

import cartopy._clip as clip
import cartopy._clip_source as clip_source
import cartopy.crs as ccrs
from .conftest import requires_spilhaus


class TestLineString:
    @requires_spilhaus
    @pytest.mark.parametrize('reverse', [False, True])
    def test_spilhaus_cut_keeps_separate_runs(self, reverse):
        source = ccrs.PlateCarree()
        target = ccrs.Spilhaus()
        coords = [(-84.91137488, 9.79599152), (-84.93555537, 9.76703348)]
        if reverse:
            coords.reverse()
        # The line crosses the cut, which the clip splits it at, so it is
        # drawn as two pieces without any unresolved interval.
        result = target.project_geometry(shapely.LineString(coords), source)
        assert len(result.geoms) == 2
        for part in result.geoms:
            xy = shapely.get_coordinates(part)
            assert np.isfinite(xy).all()
            assert np.linalg.norm(np.diff(xy, axis=0), axis=1).max() < 100_000

    def test_empty_input_gives_empty_output(self):
        # An empty LineString has no coordinates to unwrap and projects
        # to an empty result.
        projection = ccrs.Robinson()
        result = projection.project_geometry(shapely.LineString(),
                                             ccrs.Geodetic())
        assert result.is_empty

    def test_out_of_bounds(self):
        # A line reaching past the edge of a Transverse Mercator's usable
        # strip is clipped to the strip rather than drawn from PROJ's
        # finite but meaningless output beyond it.
        projection = ccrs.TransverseMercator(central_longitude=0, approx=True)
        edge = projection._built_boundary.declaration.outline[:, 0].max()
        inside, outside = edge / 2, edge * 4

        # For both start & end, a point inside the strip and one beyond it.
        start_points = [(inside, 0), (outside, 0)]
        end_points = [(inside + 1, 0), (outside + 1, 0)]

        for start, end in itertools.product(start_points, end_points):
            line_string = shapely.LineString([start, end])
            multi_line_string = projection.project_geometry(line_string)
            expected = 0 if start[0] > edge and end[0] > edge else 1
            assert len(multi_line_string.geoms) == expected, \
                f'Unexpected line when working from {start} to {end}'

    def test_simple_fragment_count(self):
        projection = ccrs.PlateCarree()

        tests = [
            ([(150, 0), (-150, 0)], 2),
            ([(10, 0), (90, 0), (180, 0), (-90, 0), (-10, 0)], 2),
            ([(-10, 0), (10, 0)], 1),
            ([(-45, 0), (45, 30)], 1),
        ]

        for coords, pieces in tests:
            line_string = shapely.LineString(coords)
            multi_line_string = projection.project_geometry(line_string)
            # from cartopy.tests.mpl import show
            # show(projection, multi_line_string)
            assert len(multi_line_string.geoms) == pieces

    def test_split(self):
        projection = ccrs.Robinson(170.5)
        line_string = shapely.LineString([(-10, 30), (10, 60)])
        multi_line_string = projection.project_geometry(line_string)
        # from cartopy.tests.mpl import show
        # show(projection, multi_line_string)
        assert len(multi_line_string.geoms) == 2

    @pytest.mark.parametrize('source', [ccrs.PlateCarree(), ccrs.Geodetic()])
    def test_line_on_the_seam_is_drawn_on_both_edges(self, source):
        # The 0 meridian is both edges of a map centred on 180, and a line
        # along it belongs to neither side more than the other.
        projection = ccrs.PlateCarree(central_longitude=180)
        line_string = shapely.LineString([(0, -89), (0, 89)])
        multi_line_string = projection.project_geometry(line_string, source)
        edges = sorted(line.coords[0][0] for line in multi_line_string.geoms)
        assert edges == [-180, 180]
        for line in multi_line_string.geoms:
            assert line.length == pytest.approx(178)

    def test_out_of_domain_efficiency(self):
        # Check we're efficiently dealing with lines that project
        # outside the map domain.
        # Because the south pole projects to an *enormous* circle
        # (radius ~ 1e23) this will take a *long* time to project if the
        # within-domain exactness criteria are used.
        line_string = shapely.LineString([(0, -90), (2, -90)])
        tgt_proj = ccrs.NorthPolarStereo()
        src_proj = ccrs.PlateCarree()
        cutoff_time = time.time() + 1
        tgt_proj.project_geometry(line_string, src_proj)
        assert time.time() < cutoff_time, 'Projection took too long'

    def test_multi_linestring_return_type(self):
        # Check that the return type of project_geometry is a MultiLineString
        # and not an empty list
        multi_line_string = ccrs.Mercator().project_geometry(
            shapely.MultiLineString(), ccrs.PlateCarree())
        assert isinstance(multi_line_string, shapely.MultiLineString)


class FakeProjection(ccrs.PlateCarree):
    def __init__(self, left_offset=0, right_offset=0):
        self.left_offset = left_offset
        self.right_offset = right_offset

        self._half_width = 180
        self._half_height = 90
        ccrs.PlateCarree.__init__(self)

    @property
    def boundary(self):
        # XXX Should this be a LinearRing?
        w, h = self._half_width, self._half_height
        return shapely.LineString([(-w + self.left_offset, -h),
                                   (-w + self.left_offset, h),
                                   (w - self.right_offset, h),
                                   (w - self.right_offset, -h),
                                   (-w + self.left_offset, -h)])


class TestBisect:
    # A bunch of tests to check the bisection algorithm is robust for a
    # variety of simple and/or pathological cases.

    @pytest.mark.parametrize('projection, source', [
        (ccrs.PlateCarree(), ccrs.PlateCarree()),
        (ccrs.Robinson(), ccrs.PlateCarree()),
        (FakeProjection(), ccrs.PlateCarree()),
    ])
    def test_repeated_point(self, projection, source):
        line_string = shapely.LineString([(10, 0), (10, 0)])
        multi_line_string = projection.project_geometry(line_string, source)
        assert isinstance(multi_line_string, shapely.MultiLineString)
        assert multi_line_string.is_empty

    def test_merge_lines_drops_zero_length_parts(self):
        first = shapely.LineString([(0, 0), (1, 0)])
        duplicate = shapely.LineString([(1, 0), (1, 0)])
        second = shapely.LineString([(1, 0), (2, 0)])
        merged = clip._merge_lines([first, duplicate, second])
        assert len(merged.geoms) == 1
        assert merged.geoms[0].length == 2
        assert clip._merge_lines([duplicate]).is_empty

    def test_interior_repeated_point(self):
        projection = FakeProjection()
        line_string = shapely.LineString([(0, 0), (10, 0), (10, 0), (20, 0)])
        multi_line_string = projection.project_geometry(line_string)
        assert len(multi_line_string.geoms) == 1
        assert len(multi_line_string.geoms[0].coords) == 4

    def test_circular_repeated_point(self):
        projection = FakeProjection()
        line_string = shapely.LineString([(0, 0), (360, 0)])
        multi_line_string = projection.project_geometry(line_string)
        assert multi_line_string.is_empty

    def test_full_longitude_turn_keeps_the_circle(self):
        source = ccrs.PlateCarree(central_longitude=180)
        target = ccrs.NorthPolarStereo(central_longitude=180)
        line = shapely.LineString([(-180, 0), (180, 0)])

        projected = target.project_geometry(line, source)
        radius = np.hypot(*target.transform_point(90, 0, source))

        assert len(projected.geoms) == 1
        assert projected.geoms[0].is_ring
        assert projected.bounds == pytest.approx(
            (-radius, -radius, radius, radius), abs=1e-7)

    def test_short(self):
        projection = FakeProjection()
        line_string = shapely.LineString([(0, 0), (1e-12, 0)])
        multi_line_string = projection.project_geometry(line_string)
        assert len(multi_line_string.geoms) == 1
        assert len(multi_line_string.geoms[0].coords) == 2

    def test_empty(self):
        projection = FakeProjection(right_offset=10)
        line_string = shapely.LineString([(175, 0), (175, 10)])
        multi_line_string = projection.project_geometry(line_string)
        assert len(multi_line_string.geoms) == 0

    def test_simple_run_in(self):
        projection = FakeProjection(right_offset=10)
        line_string = shapely.LineString([(160, 0), (175, 0)])
        multi_line_string = projection.project_geometry(line_string)
        assert len(multi_line_string.geoms) == 1
        assert len(multi_line_string.geoms[0].coords) == 2

    def test_simple_wrap(self):
        projection = FakeProjection()
        line_string = shapely.LineString([(160, 0), (-160, 0)])
        multi_line_string = projection.project_geometry(line_string)
        assert len(multi_line_string.geoms) == 2
        assert len(multi_line_string.geoms[0].coords) == 2
        assert len(multi_line_string.geoms[1].coords) == 2

    def test_simple_run_out(self):
        projection = FakeProjection(left_offset=10)
        line_string = shapely.LineString([(-175, 0), (-160, 0)])
        multi_line_string = projection.project_geometry(line_string)
        assert len(multi_line_string.geoms) == 1
        assert len(multi_line_string.geoms[0].coords) == 2

    def test_point_on_boundary(self):
        projection = FakeProjection()
        line_string = shapely.LineString([(180, 0), (-160, 0)])
        multi_line_string = projection.project_geometry(line_string)
        assert len(multi_line_string.geoms) == 1
        assert len(multi_line_string.geoms[0].coords) == 2

        # Add a small offset to the left-hand boundary to make things
        # even more pathological.
        projection = FakeProjection(left_offset=5)
        line_string = shapely.LineString([(180, 0), (-160, 0)])
        multi_line_string = projection.project_geometry(line_string)
        assert len(multi_line_string.geoms) == 1
        assert len(multi_line_string.geoms[0].coords) == 2

    def test_nan_start(self):
        # One end of this line is outside the strip the projection is usable
        # in, so the line is clipped there; what is drawn must still be
        # finite.
        projection = ccrs.TransverseMercator(central_longitude=-90,
                                             approx=False)
        line_string = shapely.LineString([(-40, 50), (-100, 30)])
        multi_line_string = projection.project_geometry(line_string)
        assert len(multi_line_string.geoms) == 1
        for line_string in multi_line_string.geoms:
            for coord in line_string.coords:
                assert not any(np.isnan(coord)), \
                    'Unexpected NaN in projected coords.'

    def test_nan_end(self):
        projection = ccrs.TransverseMercator(central_longitude=-90,
                                             approx=False)
        line_string = shapely.LineString([(-100, 30), (-40, 50)])
        multi_line_string = projection.project_geometry(line_string)
        # from cartopy.tests.mpl import show
        # show(projection, multi_line_string)
        assert len(multi_line_string.geoms) == 1
        for line_string in multi_line_string.geoms:
            for coord in line_string.coords:
                assert not any(np.isnan(coord)), \
                    'Unexpected NaN in projected coords.'

    @pytest.mark.filterwarnings(
        "ignore:invalid value encountered in linestrings:RuntimeWarning"
    )
    def test_nan_rectangular(self):
        # Make sure rectangular projections can handle invalid geometries
        projection = ccrs.Robinson()
        line_string = shapely.LineString([(0, 0), (1, 1), (np.nan, np.nan),
                                          (2, 2), (3, 3)])
        multi_line_string = projection.project_geometry(line_string,
                                                        ccrs.PlateCarree())
        assert len(multi_line_string.geoms) == 2


class TestMisc:
    def test_misc(self):
        projection = ccrs.TransverseMercator(central_longitude=-90,
                                             approx=False)
        line_string = shapely.LineString([(10, 50), (-10, 30)])
        multi_line_string = projection.project_geometry(line_string)
        # from cartopy.tests.mpl import show
        # show(projection, multi_line_string)
        for line_string in multi_line_string.geoms:
            for coord in line_string.coords:
                assert not any(np.isnan(coord)), \
                    'Unexpected NaN in projected coords.'

    def test_something(self):
        projection = ccrs.RotatedPole(pole_longitude=177.5,
                                      pole_latitude=37.5)
        line_string = shapely.LineString([(0, 0), (1e-14, 0)])
        multi_line_string = projection.project_geometry(line_string)
        assert len(multi_line_string.geoms) == 1
        assert len(multi_line_string.geoms[0].coords) == 2

    def test_global_boundary(self):
        linear_ring = shapely.LineString([(-180, -180), (-180, 180),
                                          (180, 180), (180, -180)])
        pc = ccrs.PlateCarree()
        merc = ccrs.Mercator()
        multi_line_string = pc.project_geometry(linear_ring, merc)
        assert len(multi_line_string.geoms) > 0

        # check the identity transform
        multi_line_string = merc.project_geometry(linear_ring, merc)
        assert len(multi_line_string.geoms) > 0


class TestGeodesic:
    # A geodetic edge means a great circle, but every step after the
    # source plane is normalised reads it as straight in longitude and
    # latitude.  Refining it with the projected-plane resampler alone is
    # not enough: Gnomonic draws every geodesic as a straight line, so
    # the resampler saw nothing to add and the clip cut the edge on the
    # planar chord, which runs twenty degrees of latitude away from the
    # great circle between London and Tokyo.
    london = (-0.08, 51.53)
    tokyo = (132.0, 43.17)

    def far_end(self, geometry):
        """Where the longest drawn piece ends."""
        part = max(geometry.geoms, key=lambda piece: piece.length)
        return np.asarray(part.coords)[-1]

    @pytest.mark.parametrize('projection', [
        ccrs.Gnomonic(), ccrs.Orthographic(), ccrs.OSGB(approx=False),
    ])
    @pytest.mark.filterwarnings(
        'error:Projection refinement limit reached:RuntimeWarning')
    def test_line_leaving_the_map_is_cut_in_the_right_place(self,
                                                            projection):
        # These are the three projections of test_global_map whose
        # London to Tokyo geodesic leaves the map, so where the drawn
        # line ends is where the clip cut it.  Cutting on the planar
        # chord instead of the great circle put that end 15 to 21 per
        # cent of the map's width away from the truth, which is the same
        # great circle densified in the source plane before it is
        # projected at all.
        geod = ccrs.Geodetic().get_geod()
        azimuth, _, distance = geod.inv(*self.london, *self.tokyo)
        n = 2001
        dense = np.column_stack(geod.fwd(
            np.full(n, self.london[0]), np.full(n, self.london[1]),
            np.full(n, azimuth), np.linspace(0, distance, n))[:2])
        truth = projection.project_geometry(shapely.LineString(dense),
                                            ccrs.Geodetic())

        result = projection.project_geometry(
            shapely.LineString([self.london, self.tokyo]), ccrs.Geodetic())

        width = projection.x_limits[1] - projection.x_limits[0]
        # Datum-operation boundaries can split a visible line into finite
        # runs. Its longest run need not contain the final map crossing.
        ends = np.asarray([part.coords[-1] for part in result.geoms])
        off = np.min(np.linalg.norm(ends - self.far_end(truth), axis=1))
        assert off < 0.01 * width

    def test_refined_vertices_lie_on_the_great_circle(self):
        from cartopy._clip_source import _refine_geodetic

        coords = np.array([self.london, self.tokyo])
        from cartopy._clip_region import clip_region_for

        region = clip_region_for(ccrs.Gnomonic(), ccrs.Geodetic())
        refined = _refine_geodetic(coords, region)

        assert len(refined) > 10
        geod = ccrs.Geodetic().get_geod()
        azimuth, _, distance = geod.inv(*self.london, *self.tokyo)
        truth = np.column_stack(geod.fwd(
            np.full(2001, self.london[0]), np.full(2001, self.london[1]),
            np.full(2001, azimuth), np.linspace(0, distance, 2001))[:2])
        for lon, lat in refined:
            off = np.hypot(truth[:, 0] - lon, truth[:, 1] - lat).min()
            assert off < 0.1, f'({lon:.2f}, {lat:.2f}) is {off:.2f} off'

    @pytest.mark.parametrize('line', [
        [(0.0, -60.0), (0.0, 60.0)],      # a meridian
        [(137.0, -10.0), (137.0, 70.0)],  # a meridian, not centred on 0
        [(-80.0, 0.0), (80.0, 0.0)],      # the equator
    ])
    def test_edges_already_straight_gain_no_vertices(self, line):
        from cartopy._clip_source import _follow_curve

        refined = _follow_curve(np.array(line), ccrs.Geodetic(), 0.05)[0]

        assert len(refined) == 2


def test_moved_line_stops_where_it_cannot_be_moved():
    # A line that leaves the disc of an orthographic source has no
    # position past the limb, which is at longitude 90 on the equator.
    source = ccrs.Orthographic()
    target = ccrs.Robinson()
    clip_crs = clip_source._clipping_crs_for(source, target)
    radius = source.globe.semimajor_axis or 6378137.0
    moved = clip_source._move_curve([[0., 0.], [2 * radius, 0.]], source, clip_crs,
                             target)
    finite = np.isfinite(moved).all(axis=1)
    assert finite[0] and not finite[-1]
    np.testing.assert_allclose(moved[finite][-1], [90, 0], atol=0.5)


@requires_spilhaus
def test_moved_ring_closes_over_a_stretch_that_stays_in_one_place():
    # PROJ's Spilhaus inverse fails in patches near two corners of the
    # square, where every point maps close to one point on the globe.
    source = ccrs.Spilhaus()
    clip_crs = clip_source._clipping_crs_for(source, ccrs.PlateCarree())
    x0, x1 = source.x_limits
    y0, y1 = source.y_limits
    ring = shapely.box(x0, y0, x0 + 0.2 * (x1 - x0), y0 + 0.2 * (y1 - y0))
    coords = shapely.get_coordinates(ring.exterior)
    assert not np.isfinite(clip_source._move_points(coords, source, clip_crs)).all()
    moved = clip_source._move_curve(coords, source, clip_crs, ccrs.PlateCarree())
    assert np.isfinite(moved).all()
    np.testing.assert_array_equal(moved[0], moved[-1])


class TestSymmetry:
    def test_curve(self):
        # Obtain a simple, curved path.
        projection = ccrs.PlateCarree()
        coords = [(-0.08, 51.53), (132.00, 43.17)]  # London to Vladivostock
        line_string = shapely.LineString(coords)
        multi_line_string = projection.project_geometry(line_string)

        # Compute the reverse path.
        line_string = shapely.LineString(coords[::-1])
        multi_line_string2 = projection.project_geometry(line_string)

        # Make sure that they generated the same points.
        # (Although obviously they will be in the opposite order!)
        assert len(multi_line_string.geoms) == 1
        assert len(multi_line_string2.geoms) == 1
        coords = multi_line_string.geoms[0].coords
        coords2 = multi_line_string2.geoms[0].coords
        np.testing.assert_allclose(coords, coords2[::-1],
                                   err_msg='Asymmetric curve generation')


@pytest.mark.parametrize('projection, endpoints', [
    (ccrs.Mercator(), [(0, -89), (0, 89)]),
    (ccrs.OSGB(), [(-10, 50), (10, 50)]),
])
def test_outside_endpoints_preserve_crossing(projection, endpoints):
    src = ccrs.PlateCarree()
    sparse = projection.project_geometry(shapely.LineString(endpoints), src)
    dense = projection.project_geometry(
        shapely.LineString(np.linspace(*endpoints, 101)), src)
    assert not sparse.is_empty
    assert sparse.hausdorff_distance(dense) <= projection.threshold
    reverse = projection.project_geometry(
        shapely.LineString(endpoints[::-1]), src)
    assert sparse.hausdorff_distance(reverse) <= projection.threshold


@pytest.mark.parametrize('source, target, coords', [
    (ccrs.Mercator(), ccrs.Mercator(), [(-2e6, 8e6), (2e6, 8e6)]),
    (ccrs.PlateCarree(20), ccrs.PlateCarree(), [(-20, 60), (20, 60)]),
    (ccrs.Mercator(), ccrs.Robinson(), [(-6e6, 7e6), (6e6, 9e6)]),
])
def test_original_straight_edge_survives_chart_movement(source, target, coords):
    line = shapely.LineString(coords)
    result = target.project_geometry(line, source)
    samples = np.linspace(*coords, 10001)
    expected = target.transform_points(source, *samples.T)[:, :2]
    assert shapely.distance(shapely.points(expected), result).max() <= target.threshold
    if source == target:
        assert result.equals(line)
    if isinstance(source, ccrs.PlateCarree):
        np.testing.assert_allclose(shapely.get_coordinates(result)[:, 1], 60)


def test_projected_gaps_are_not_joined(monkeypatch):
    import cartopy._clip as clip

    projected = np.array([[0., 0.], [1., 0.], [np.nan, np.nan],
                          [3., 0.], [4., 0.]])
    monkeypatch.setattr(clip, '_resample_curves', lambda *args: [projected])
    target = ccrs.Robinson()
    result = target.project_geometry(shapely.LineString([(0, 0), (4, 0)]),
                                     ccrs.PlateCarree())
    assert len(result.geoms) == 2
    assert not result.intersects(shapely.Point(2, 0))
