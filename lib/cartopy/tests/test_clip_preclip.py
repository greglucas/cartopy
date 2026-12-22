# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
"""
Tests for the approximation of source curves in the clipping CRS before
clipping.

A curve only needs to follow its original closely in the clipping CRS
where it can meet a face edge or cut.  Elsewhere it is clipped the same
either way, and the destination resampler follows the original curve.
"""

import numpy as np
import pytest
import shapely

from cartopy import _clip, _clip_source
from cartopy._clip_region import clip_region_for
import cartopy.crs as ccrs


GEODETIC = ccrs.Geodetic()


def _geodesic(start, end, n=2001):
    geod = GEODETIC.get_geod()
    azimuth, _, distance = geod.inv(*start, *end)
    lon, lat, _ = geod.fwd(np.full(n, start[0]), np.full(n, start[1]),
                           np.full(n, azimuth), np.linspace(0, distance, n))
    return np.column_stack([lon, lat])


def _reference(start, end, projection, n=3001):
    """The geodesic sampled densely, projected, split at map jumps."""
    xy = projection.transform_points(GEODETIC,
                                     *_geodesic(start, end, n).T)[:, :2]
    ok = np.isfinite(xy).all(axis=1)
    width = projection.x_limits[1] - projection.x_limits[0]
    jump = np.r_[False, np.abs(np.diff(xy[:, 0])) > width / 4]
    pieces, current = [], []
    for point, good, brk in zip(xy, ok, jump):
        if not good or brk:
            if len(current) > 1:
                pieces.append(current)
            current = []
        if good:
            current.append(point)
    if len(current) > 1:
        pieces.append(current)
    return shapely.MultiLineString(pieces).intersection(projection.domain)


def _distance(a, b):
    """The largest distance from a vertex of *a* to *b*."""
    points = shapely.points(shapely.get_coordinates(a))
    return shapely.distance(points, b).max()


class TestDensifyGeodesic:
    def test_edge_clear_of_outlines_is_left_whole(self):
        # A long geodesic inside the Robinson face, far from its edges.
        region = clip_region_for(ccrs.Robinson(), GEODETIC)
        coords = np.array([[-80.0, -30.0], [80.0, 30.0]])
        tree = region.outline_tree
        tol = _clip_source._geodesic_tol(region)

        truth = shapely.LineString(_geodesic(*coords, 20001))
        full = _clip_source._follow_curve(coords, GEODETIC, tol)[0]
        assert _distance(truth, shapely.LineString(coords)) > tol
        assert _distance(truth, shapely.LineString(full)) < tol
        np.testing.assert_array_equal(
            _clip_source._follow_curve(coords, GEODETIC, tol, tree=tree)[0], coords)

    def test_edge_meeting_a_face_edge_is_refined_to_tolerance(self):
        # PlateCarree(180) cuts a geodetic source along longitude 0.
        region = clip_region_for(ccrs.PlateCarree(180), GEODETIC)
        start, end = (-60.0, -40.0), (40.0, 50.0)
        tol = _clip_source._geodesic_tol(region)
        refined = _clip_source._refine_geodetic(np.array([start, end]), region)

        # Every vertex is a point of the geodesic.
        truth = shapely.LineString(_geodesic(start, end, 20001))
        assert _distance(shapely.LineString(refined), truth) < tol
        # Where the refined chord crosses longitude 0 is where the
        # geodesic does, to the clipping tolerance.
        i = np.flatnonzero(np.diff(np.sign(refined[:, 0])))[0]
        (x0, y0), (x1, y1) = refined[i], refined[i + 1]
        chord_lat = y0 + (y1 - y0) * (0 - x0) / (x1 - x0)
        dense = _geodesic(start, end, 200001)
        j = np.flatnonzero(np.diff(np.sign(dense[:, 0])))[0]
        assert abs(chord_lat - dense[j:j + 2, 1].mean()) < 2 * tol
        # Local preclipping needs less refinement than approximating the
        # entire source geodesic to the same tolerance.
        full = _clip_source._follow_curve(np.array([start, end]), GEODETIC, tol)[0]
        assert len(refined) < len(full)

    def test_only_split_edges_are_probed_again(self, monkeypatch):
        region = clip_region_for(ccrs.PlateCarree(180), GEODETIC)
        coords = np.array([[-60.0, -40.0], [40.0, 50.0]])
        sizes = []
        probes = _clip_source._geodesic_probes

        def counting(start, end, geod):
            sizes.append(len(start))
            return probes(start, end, geod)

        monkeypatch.setattr(_clip_source, '_geodesic_probes', counting)
        _clip_source._refine_geodetic(coords, region)
        # One edge first, then the two halves of each split edge.
        assert sizes[0] == 1
        assert all(size % 2 == 0 for size in sizes[1:])
        assert max(sizes) <= 4

    def test_line_across_the_antimeridian_keeps_its_vertices(self):
        # A line that crosses the antimeridian and comes back is refined
        # as one curve, and keeps the vertices it was given.
        region = clip_region_for(ccrs.Robinson(), GEODETIC)
        coords = np.array([[170.0, 0.0], [180.0, 1.0], [190.0, 2.0],
                           [180.0, 3.0], [170.0, 4.0]])
        refined = _clip_source._refine_geodetic(coords, region)
        for vertex in coords:
            assert np.any(np.all(np.isclose(refined, vertex), axis=1))


class TestLineIsClear:
    @pytest.mark.parametrize('projection, line, clear', [
        (ccrs.Robinson(), [(50, 0), (51, 1)], True),
        (ccrs.Robinson(), [(179, 0), (181, 1)], False),
        (ccrs.Robinson(), [(0, 89.99999), (10, 89.99999)], False),
        (ccrs.PlateCarree(180), [(-1, 0), (1, 1)], False),
        (ccrs.Orthographic(0, 45), [(0, 40), (1, 41)], True),
        (ccrs.Orthographic(0, 45), [(80, 0), (100, 1)], False),
        # Wholly on the far side, so in no face at all.
        (ccrs.Orthographic(0, 45), [(170, -40), (171, -41)], False),
    ])
    def test_geodetic(self, projection, line, clear):
        region = clip_region_for(projection, GEODETIC)
        assert _clip_source._lines_are_clear(
            [np.array(line, float)], GEODETIC, None, region)[0] == clear

    @pytest.mark.parametrize('source, lon, clear', [
        (ccrs.Mercator(), [10., 11.], True),
        (ccrs.Mercator(), [179.0, 179.9999], False),
        (ccrs.RotatedPole(177.5, 37.5), [10., 11.], True),
        (ccrs.RotatedGeodetic(177.5, 37.5), [10., 11.], True),
    ])
    def test_moved(self, source, lon, clear):
        projection = ccrs.Robinson()
        clip_crs = _clip_source._clipping_crs_for(source, projection)
        region = clip_region_for(projection, clip_crs)
        xy = source.transform_points(GEODETIC, np.array(lon),
                                     np.array([30., 31.]))[:, :2]
        assert _clip_source._lines_are_clear(
            [xy], source, clip_crs, region)[0] == clear

    @pytest.mark.parametrize('source, line', [
        (ccrs.Geodetic(), [(50, 0), (70, 10), (90, 5)]),
        (ccrs.Mercator(), [(5e6, 0), (5.1e6, 1e5)]),
        (ccrs.RotatedPole(177.5, 37.5), [(10, 0), (11, 1)]),
        (ccrs.RotatedGeodetic(177.5, 37.5), [(10, 0), (11, 1)]),
    ])
    def test_clear_line_is_resampled_from_its_source(self, source, line):
        projection = ccrs.Robinson()
        coords = np.array(line, float)
        result = projection.project_geometry(shapely.LineString(coords),
                                             source)
        expected = _clip._resample(coords, source, projection)
        assert len(result.geoms) == 1
        np.testing.assert_array_equal(result.geoms[0].coords, expected)


class TestAccuracy:
    LINES = [((-170 + 7 * k, -60 + k), (20 + 3 * k, 60 - k))
             for k in range(0, 50, 6)]

    @pytest.mark.parametrize('projection', [
        ccrs.Robinson(), ccrs.Orthographic(-30, 40), ccrs.PlateCarree(180),
        ccrs.LambertConformal()], ids=type)
    def test_geodetic_lines_follow_the_geodesic(self, projection):
        # Against a dense brute-force reference: the resampler's threshold
        # bounds the error inside a face, and the clip bounds it at a cut.
        worst = 0.0
        for start, end in self.LINES:
            result = projection.project_geometry(
                shapely.LineString([start, end]), GEODETIC)
            reference = _reference(start, end, projection)
            if reference.length == 0:
                assert result.length < projection.threshold
                continue
            dense = shapely.segmentize(result, projection.threshold / 8)
            worst = max(worst, _distance(reference, result),
                        _distance(dense, reference))
        assert worst < 1.2 * projection.threshold


class TestPolePassage:
    """
    Geodesics between ends half a turn of longitude apart run along their
    meridians over a pole, where the longitude jumps by half a turn.
    """
    LINES = [
        ((-60, 60), (120, 60)),
        ((10, 60), (-170, 60)),
        ((-60, -60), (120, -60)),
        # Over the north pole and on across the equator.
        ((-60, 60), (120, -50)),
        # Antipodes, where every meridian route is equally short.
        ((0, 0), (180, 0)),
        ((10, 20), (-170, -20)),
        # Just short of and just past half a turn, passing near the pole.
        ((-60, 60), (119.9, 60)),
        ((-60, 60), (120.1, -50)),
        # Ending at the pole, whose longitude is only a label.
        ((-60, 60), (120, 90)),
    ]

    @pytest.mark.parametrize('projection', [
        ccrs.Orthographic(-30, 40), ccrs.Mollweide(30),
        ccrs.NorthPolarStereo()], ids=type)
    @pytest.mark.parametrize('start, end', LINES)
    def test_line_follows_the_geodesic(self, projection, start, end):
        # Between antipodes the route PROJ returns from the end with the
        # lower longitude is followed, whichever way round the line is.
        reference = _reference(*sorted([start, end]), projection)
        for line in [(start, end), (end, start)]:
            result = projection.project_geometry(shapely.LineString(line),
                                                 GEODETIC)
            if reference.length == 0:
                assert result.length < projection.threshold
                continue
            dense = shapely.segmentize(result, projection.threshold / 8)
            assert _distance(reference, result) < 1.2 * projection.threshold
            assert _distance(dense, reference) < 1.2 * projection.threshold

    @pytest.mark.parametrize('start, end', LINES[:4] + LINES[5:6])
    def test_plate_carree_line_runs_along_the_pole(self, start, end):
        # Where the pole is the top or bottom edge of the map, the line
        # runs along its two meridians and the pole between them.
        result = ccrs.PlateCarree().project_geometry(
            shapely.LineString([start, end]), GEODETIC)
        x, y = shapely.get_coordinates(result).T
        on_meridian = np.isclose(x, start[0]) | np.isclose(x, end[0])
        assert np.all(on_meridian | (np.abs(y) == 90))
        assert {start, end} <= set(zip(x, y))

    def test_plate_carree_line_along_the_pole(self):
        # An edge along the pole goes the way it is written, and crosses
        # the antimeridian once, rather than going out and back.
        line = [(170, 60), (170, 90), (-170, 90), (-170, 60)]
        result = ccrs.PlateCarree().project_geometry(
            shapely.LineString(line), GEODETIC)
        assert result.length == pytest.approx(30 + 340 + 30)
        ring = ccrs.PlateCarree().project_geometry(
            shapely.LinearRing(line), GEODETIC)
        # Closed, the ring is the wedge across the antimeridian that its
        # geodesic bottom edge bounds, so its run along the pole is short.
        assert ring.length == pytest.approx(30 + 20 + 30 + 20, rel=1e-3)

    def test_latitude_rounded_past_the_pole(self):
        # Natural Earth writes the south pole as -90.00000000000003.
        rounded = [(170, -60), (180.00000000000014, -90.00000000000003),
                   (-180, -90.00000000000003), (-170, -60)]
        exact = [(170, -60), (180.00000000000014, -90), (-180, -90),
                 (-170, -60)]
        for projection in [ccrs.PlateCarree(), ccrs.SouthPolarStereo(),
                           ccrs.RotatedPole(pole_longitude=40,
                                            pole_latitude=30)]:
            for geometry in [shapely.LineString, shapely.LinearRing]:
                result, expected = [
                    projection.project_geometry(geometry(line), GEODETIC)
                    for line in (rounded, exact)]
                assert result.length > 0
                assert result.equals_exact(expected, 1e-6)


@pytest.mark.parametrize('scale', [0.1, 10, 179, 360])
def test_edges_judged_by_their_ends_are_not_near_outlines(scale):
    # The follower skips the probes of an edge whose box is clear of every
    # outline.  That box must hold the one the full check tests, which is
    # around the probes and widened by their offsets from the chord.
    rng = np.random.default_rng(int(scale * 10))
    n = 20000
    start = np.column_stack([rng.uniform(-180, 180, n),
                             rng.uniform(-90, 90, n)])
    start[:n // 4, 1] = 90 - 5 * rng.uniform(0, 1, n // 4) ** 4
    end = start + rng.uniform(-scale, scale, (n, 2))
    end[:, 1] = np.clip(end[:, 1], -90, 90)
    half_turn = np.abs(np.abs(end[:, 0] - start[:, 0]) - 180) < 1e-9
    start, end = start[~half_turn], end[~half_turn]

    samples = _clip_source._edge_samples(start, end, GEODETIC)[1]
    offsets = _clip_source._chord_offsets(samples[0], samples[-1],
                                          samples[1:-1]).max(axis=0)[:, None]
    lo, hi = np.minimum(start, end), np.maximum(start, end)
    pad = 3 * (hi - lo).sum(axis=1)[:, None]
    assert (samples.min(axis=0) - offsets >= lo - pad - 1e-9).all()
    assert (samples.max(axis=0) + offsets <= hi + pad + 1e-9).all()


@pytest.mark.parametrize('scale', [0.01, 0.2, 3])
@pytest.mark.parametrize('globe', [
    None, ccrs.Globe(semimajor_axis=1, semiminor_axis=0.9, ellipse=None)],
    ids=['wgs84', 'flattened'])
def test_short_geodesics_are_within_their_limit(scale, globe):
    # The follower skips the probes of an edge that is certain to stay
    # within the tolerance of its chord.  No probe of such an edge may be
    # further from the chord than that.
    source = ccrs.Geodetic(globe=globe)
    rng = np.random.default_rng(int(100 * scale))
    n = 20000
    start = np.column_stack([rng.uniform(-180, 180, n),
                             rng.uniform(-89.9, 89.9, n)])
    end = start + scale * rng.uniform(-1, 1, (n, 2))
    end[:, 1] = np.clip(end[:, 1], -90, 90)
    samples = _clip_source._edge_samples(start, end, source)[1]
    offsets = _clip_source._chord_offsets(samples[0], samples[-1],
                                          samples[1:-1]).max(axis=0)
    for tol in (1e-5, 1.8e-4, 1e-3):
        within = _clip_source._geodesics_within(start, end, tol)
        assert (offsets[within] <= tol).all()
    # The shortcut is of use: it passes the edges of detailed coastlines.
    if scale == 0.01:
        assert _clip_source._geodesics_within(start, end, 1.8e-4).mean() > 0.9


def test_outline_check_keeps_each_edge_its_own_answer():
    # An edge that cannot be moved is near, and must not shift the answers
    # of the edges after it.
    region = clip_region_for(ccrs.Robinson(), GEODETIC)
    far = np.array([[10.0, 10.0], [11.0, 11.0]])
    close = np.array([[179.0, 10.0], [181.0, 11.0]])
    samples = np.stack([np.linspace(*edge, 5) for edge in
                        (far, np.full((2, 2), np.nan), far, close, far)],
                       axis=1)
    near = _clip_source._near_outlines(region.outline_tree, samples,
                                       np.zeros((3, 5)), 1e-4)
    np.testing.assert_array_equal(near, [False, True, False, True, False])
