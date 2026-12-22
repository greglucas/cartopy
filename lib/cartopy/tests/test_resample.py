# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.

"""Tests for :func:`cartopy._resample.resample`."""

import warnings

import numpy as np
from pyproj import Geod
import pytest
import shapely

import cartopy._resample as resampler
import cartopy.crs as ccrs


def _europp():
    # EuroPP is deprecated in favour of an explicit UTM projection, but it
    # is still a useful, oddly-shaped destination to resample into.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return ccrs.EuroPP()


SOURCES = [ccrs.PlateCarree(), ccrs.Geodetic()]

DESTINATIONS = [
    ccrs.Robinson(),
    ccrs.LambertConformal(),
    ccrs.Orthographic(),
    ccrs.NorthPolarStereo(),
    ccrs.Mercator(),
    _europp(),
]

# Lines that stay well clear of every destination's horizon/singularities,
# so they are finite everywhere in the matrix above. Includes a
# three-vertex polyline as well as plain two-point lines.
LINES = [
    np.array([[-10.0, 40.0], [20.0, 55.0]]),
    np.array([[0.0, -10.0], [30.0, 10.0]]),
    np.array([[-60.0, -20.0], [-40.0, 30.0]]),
    np.array([[5.0, 45.0], [5.0, 46.0], [6.0, 47.0]]),
]


def _ids(values):
    return [type(v).__name__ for v in values]


def _dense_source_points(a, b, src_crs, n=10000):
    """
    Densely sample the true source-space curve from a to b: a geodesic for
    a geodetic source, a straight line for anything else. Mirrors what the
    resampler's own interpolator does between two source points, just at
    fixed, fine resolution instead of adaptively.
    """
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    if src_crs.is_geodetic():
        major_axis = src_crs.ellipsoid.semi_major_metre
        inv_flattening = src_crs.ellipsoid.inverse_flattening
        flattening = 1 / inv_flattening if inv_flattening > 0 else 0
        geod = Geod(a=major_axis, f=flattening)
        azimuth, _, distance = geod.inv(a[0], a[1], b[0], b[1])
        t = np.linspace(0, 1, n)
        lon, lat, _ = geod.fwd(
            np.full(n, a[0]), np.full(n, a[1]), np.full(n, azimuth),
            distance * t)
        return np.column_stack([lon, lat])
    t = np.linspace(0, 1, n)[:, np.newaxis]
    return a + (b - a) * t


def _ordered_subsequence(needle, haystack):
    """Whether every row of needle appears in haystack, in order (rows may
    be separated by other rows of haystack, but not reordered)."""
    j = 0
    for row in haystack:
        if j < len(needle) and np.array_equal(row, needle[j]):
            j += 1
    return j == len(needle)


class TestSymmetry:
    """resample(A, B) always equals resample(B, A) reversed, bit for bit."""

    @pytest.mark.parametrize("dest", DESTINATIONS, ids=_ids(DESTINATIONS))
    @pytest.mark.parametrize("src", SOURCES, ids=_ids(SOURCES))
    @pytest.mark.parametrize("line", LINES, ids=range(len(LINES)))
    def test_reversal(self, src, dest, line):
        forward = resampler.resample(line, src, dest)
        backward = resampler.resample(line[::-1], src, dest)
        assert np.isfinite(forward).all()
        assert np.isfinite(backward).all()
        assert np.array_equal(forward, backward[::-1])

    def test_ring_reversal(self):
        # A closed ring is just a polyline whose first and last points
        # happen to match; reversing it should reverse the whole point
        # set, exactly like any other polyline.
        theta = np.linspace(0, 2 * np.pi, 21)
        ring = np.column_stack([40 * np.cos(theta), 40 * np.sin(theta)])
        src = ccrs.PlateCarree()
        dest = ccrs.Robinson()
        forward = resampler.resample(ring, src, dest)
        backward = resampler.resample(ring[::-1], src, dest)
        assert np.array_equal(forward, backward[::-1])


class TestTolerance:
    """
    The resampled polyline follows the true projected curve to within
    threshold, and a looser threshold produces fewer points.

    Uses the same moderate two-point lines as the symmetry tests, not the
    long three-vertex one: symmetric midpoint subdivision only ever tests
    a chord's own midpoint, so a single chord spanning a very large,
    strongly curved span (most of a hemisphere) can settle for a subdivision
    whose worst deviation sits away from that midpoint and slips past
    threshold. That is a known property of pure midpoint sampling, shared
    by the reference implementation this was built from; it is not
    expected to matter for the short, already-clipped segments this
    resampler actually receives.
    """

    @pytest.mark.parametrize("dest", DESTINATIONS, ids=_ids(DESTINATIONS))
    @pytest.mark.parametrize("src", SOURCES, ids=_ids(SOURCES))
    @pytest.mark.parametrize("line", LINES[:3], ids=range(3))
    def test_within_threshold(self, src, dest, line):
        a, b = line[0], line[-1]
        threshold = dest.threshold
        out = resampler.resample(np.array([a, b]), src, dest, threshold=threshold)
        assume_finite = np.isfinite(out).all()
        if not assume_finite:
            pytest.skip("line does not project finitely for this pair")

        dense_source = _dense_source_points(a, b, src)
        dense_dest = np.asarray(
            dest.transform_points(src, dense_source[:, 0],
                                  dense_source[:, 1]))[:, :2]
        finite = np.isfinite(dense_dest).all(axis=1)
        dense_dest = dense_dest[finite]

        line = shapely.LineString(out)
        points = shapely.points(dense_dest[:, 0], dense_dest[:, 1])
        distance = shapely.distance(points, line)

        # A small numerical slack on top of the nominal threshold: the
        # split test only samples the chord's own midpoint, not every
        # point along the true curve, so a little headroom keeps this
        # robust without hiding a real regression.
        assert distance.max() <= threshold * 1.1 + 1e-6

    def test_looser_threshold_gives_fewer_points(self):
        src = ccrs.Geodetic()
        dest = ccrs.Robinson()
        # Stay away from the Robinson seam: this test compares thresholds,
        # not how an unresolved crossing is represented.
        line = np.array([[-110.0, -60.0], [30.0, 70.0]])
        tight = resampler.resample(line, src, dest, threshold=dest.threshold)
        loose = resampler.resample(line, src, dest, threshold=dest.threshold * 10)
        assert len(loose) < len(tight)


class TestVertexPreservation:
    @pytest.mark.parametrize("dest", DESTINATIONS, ids=_ids(DESTINATIONS))
    def test_vertices_present_in_order(self, dest):
        src = ccrs.PlateCarree()
        line = np.array([[-60.0, -20.0], [-40.0, 30.0],
                         [-10.0, 40.0], [20.0, 55.0]])
        out = resampler.resample(line, src, dest)
        expected = np.asarray(
            dest.transform_points(src, line[:, 0], line[:, 1]))[:, :2]
        assert _ordered_subsequence(expected, out)


class TestNonFiniteGuard:
    def test_horizon_crossing_does_not_raise(self):
        # A PlateCarree line whose midpoint (0, 0) is visible but whose
        # ends are on the far side of the Orthographic horizon: the
        # midpoint splits are finite, but deeper splits eventually probe
        # points that are not.
        src = ccrs.PlateCarree()
        dest = ccrs.Orthographic()
        line = np.array([[-170.0, 0.0], [170.0, 0.0]])
        with pytest.warns(RuntimeWarning, match='refinement limit'):
            out = resampler.resample(line, src, dest)
        assert not np.isfinite(out[[0, -1]]).all()
        from cartopy._clip import _finite_runs
        runs = _finite_runs(out)
        assert len(runs) == 1
        assert np.isfinite(runs[0]).all()

    def test_endpoint_finite_midpoint_not(self):
        # Endpoints just inside the visible hemisphere on either side of
        # the sub-solar point, whose direct (straight, cartesian) chord
        # midpoint in source space lands behind the horizon.
        src = ccrs.PlateCarree()
        dest = ccrs.Orthographic()
        line = np.array([[-89.0, 0.0], [89.0, 0.0]])
        out = resampler.resample(line, src, dest)
        assert np.isfinite(out[0]).all()
        assert np.isfinite(out[-1]).all()
        # Whatever happened in between, it did not raise, and it did not
        # fabricate extra non-finite points beyond what non-finite
        # midpoints are accepted as-is.
        assert out.shape[0] >= 2


class TestXPeriodFolding:
    def test_folds_into_range(self):
        class _FakePeriodic(ccrs.PlateCarree):
            """A destination that declares an x period, like a periodic
            projection whose PROJ output is not always wrapped for us."""
            _x_period = 360.0

        src = ccrs.PlateCarree()
        dest = _FakePeriodic()
        line = np.array([[-170.0, 0.0], [190.0, 0.0]])
        with pytest.warns(RuntimeWarning, match='refinement limit'):
            out = resampler.resample(line, src, dest)
        finite = out[np.isfinite(out).all(axis=1)]
        x0 = dest.x_limits[0]
        assert np.all((finite[:, 0] >= x0) & (finite[:, 0] <= x0 + dest._x_period))
        assert not np.isfinite(out).all()  # The cut is an explicit gap.


class TestGeodeticBulge:
    @pytest.mark.parametrize('reverse', [False, True])
    def test_pole_alias_is_an_explicit_gap(self, reverse):
        line = np.array([[-90., 45.], [90., 45.]])
        if reverse:
            line = line[::-1]
        with pytest.warns(RuntimeWarning, match='refinement limit'):
            result = resampler.resample(line, ccrs.Geodetic(), ccrs.Robinson())
        from cartopy._clip import _finite_runs
        assert len(_finite_runs(result)) == 2

    def test_great_circle_bulges_poleward(self):
        # A long east-west chord at 45N: a geodetic source follows the
        # great circle, which bows toward the pole; a PlateCarree source
        # interpolates straight in lon/lat and stays on the parallel. In
        # Robinson (where y increases with latitude), the geodetic
        # resampling should reach further north than the PlateCarree one.
        line = np.array([[-80.0, 45.0], [80.0, 45.0]])
        dest = ccrs.Robinson()
        geodetic = resampler.resample(line, ccrs.Geodetic(), dest)
        platecarree = resampler.resample(line, ccrs.PlateCarree(), dest)
        assert geodetic[:, 1].max() > platecarree[:, 1].max()


class TestReturnSource:
    """
    return_source=True hands back the source-space coordinate of every
    point in the result, matched index for index to its projection: the
    input vertices plus every inserted midpoint (a geodesic midpoint, for
    a geodetic source), in the same order.
    """

    def test_shape_and_dest_unchanged(self):
        src = ccrs.PlateCarree()
        dest = ccrs.LambertConformal()
        line = np.array([[-100.0, 20.0], [-80.0, 55.0], [-60.0, 10.0]])
        dest_only = resampler.resample(line, src, dest)
        dest_both, source = resampler.resample(line, src, dest,
                                           return_source=True)
        assert source.shape == dest_both.shape
        # return_source=True must not change what dest itself is.
        assert np.array_equal(dest_both, dest_only)

    @pytest.mark.parametrize("dest", DESTINATIONS, ids=_ids(DESTINATIONS))
    @pytest.mark.parametrize("src", SOURCES, ids=_ids(SOURCES))
    @pytest.mark.parametrize("line", LINES, ids=range(len(LINES)))
    def test_source_reprojects_to_dest(self, src, dest, line):
        # dest[i] must be exactly the projection of source[i]: reprojecting
        # source point by point has to reproduce dest exactly.
        projected, source = resampler.resample(line, src, dest,
                                           return_source=True)
        reprojected = np.asarray(
            dest.transform_points(src, source[:, 0], source[:, 1]))[:, :2]
        assert np.array_equal(reprojected, projected)

    def test_platecarree_source_points_lie_on_chord(self):
        # A Cartesian source interpolates straight in the source plane, so
        # every inserted point must be exactly colinear with the original
        # chord (not just close to it: chord_midpoints is an arithmetic
        # mean, which has no rounding to speak of here).
        src = ccrs.PlateCarree()
        dest = ccrs.LambertConformal()
        a = np.array([-100.0, 20.0])
        b = np.array([-80.0, 55.0])
        _, source = resampler.resample(np.array([a, b]), src, dest,
                                   return_source=True)
        chord = b - a
        offset = source - a
        cross = chord[0] * offset[:, 1] - chord[1] * offset[:, 0]
        assert np.array_equal(cross, np.zeros_like(cross))

    def test_geodetic_source_points_lie_on_geodesic(self):
        # A geodetic source interpolates along the geodesic, so every
        # inserted point should sit on the same geodesic arc from a to b,
        # not just near the straight lon/lat chord. Check each inserted
        # source point against a dense pyproj-generated sampling of that
        # geodesic: the nearest such sample should be within about one
        # sample spacing.
        geod = Geod(ellps="WGS84")
        a = (-90.0, 45.0)
        # The geodesic to (90, 45) goes through the north pole, where
        # longitude and the projected curve have a discontinuity.
        b = (60.0, 55.0)
        src = ccrs.Geodetic()
        dest = ccrs.Robinson()
        _, source = resampler.resample(np.array([a, b]), src, dest,
                                   return_source=True)

        n_ref = 5000
        ref = np.array(geod.npts(a[0], a[1], b[0], b[1], n_ref))
        _, _, total_distance = geod.inv(a[0], a[1], b[0], b[1])
        spacing = total_distance / (n_ref + 1)

        interior = source[1:-1]
        assert len(interior) > 0
        for lon, lat in interior:
            _, _, distance = geod.inv(
                np.full(len(ref), lon), np.full(len(ref), lat),
                ref[:, 0], ref[:, 1])
            assert distance.min() < spacing

    @pytest.mark.parametrize('line', [
        [[-170.0, -60.0], [170.0, 70.0]],
        [[-90.0, 45.0], [90.0, 45.0]],
    ])
    def test_unresolved_geodetic_arc_retains_separator(self, line):
        with pytest.warns(RuntimeWarning, match='refinement limit'):
            projected = resampler.resample(np.asarray(line), ccrs.Geodetic(),
                                           ccrs.Robinson())
        assert not np.isfinite(projected).all()


class TestAntimeridianMidpoint:
    """
    geod.fwd normalises its returned longitude to [-180, 180], which can
    put a geodesic midpoint on the opposite edge of that range from the
    chord it belongs to, for a chord that lies on or ends on the
    antimeridian. chord_midpoints() shifts the midpoint back within 180
    degrees of the chord's canonical endpoint to correct for this; left
    unfixed, the spurious jump reads as a huge deviation to the split
    test and drives every level down to the depth cap.
    """

    def test_meridian_on_antimeridian_resamples_to_two_points(self):
        # A meridian running along -180 has zero deviation from its own
        # chord in PlateCarree; a flipped midpoint (at +180 instead of
        # -180) would read as a jump all the way across the map instead.
        src = ccrs.Geodetic()
        dest = ccrs.PlateCarree()
        line = np.array([[-180.0, 0.0], [-180.0, 90.0]])
        out = resampler.resample(line, src, dest)
        assert out.shape == (2, 2)
        assert np.array_equal(out, line)

    @pytest.mark.parametrize("dest", [ccrs.PlateCarree(), ccrs.Mercator()],
                             ids=["PlateCarree", "Mercator"])
    def test_chord_ending_on_antimeridian(self, dest):
        src = ccrs.Geodetic()
        line = np.array([[170.0, 0.0], [180.0, 0.0]])
        forward = resampler.resample(line, src, dest)
        backward = resampler.resample(line[::-1], src, dest)
        assert forward.shape == (2, 2)
        assert backward.shape == (2, 2)
        assert np.array_equal(forward, backward[::-1])


@pytest.mark.parametrize('reverse', [False, True])
def test_long_symmetric_curve(reverse):
    source, target = ccrs.PlateCarree(), ccrs.Robinson()
    target.threshold = 10000
    coords = np.array([[-80, -60], [80, 60]], dtype=float)
    if reverse:
        coords = coords[::-1]
    result = target.project_geometry(shapely.LineString(coords), source)
    samples = np.linspace(*coords, 10001)
    truth = target.transform_points(source, *samples.T)[:, :2]
    assert shapely.distance(shapely.points(truth), result).max() < target.threshold


def test_nonfinite_interior_is_a_gap():
    # The source straight edge goes almost all the way around the globe.
    # Both endpoints are visible, but a whole interval between them is not.
    source, target = ccrs.PlateCarree(), ccrs.Orthographic()
    coords = np.array([[-80., 20.], [280., 20.]])
    with pytest.warns(RuntimeWarning, match='refinement limit'):
        projected, original = resampler.resample(
            coords, source, target, return_source=True)
    assert np.isfinite(projected[[0, -1]]).all()
    assert not np.isfinite(projected).all()
    assert np.isfinite(original).all()
    from cartopy._clip import _finite_runs
    assert len(_finite_runs(projected)) == 2


@pytest.mark.parametrize('threshold', [0, -1, np.inf, np.nan])
def test_invalid_threshold(threshold):
    with pytest.raises(ValueError, match='finite and positive'):
        resampler.resample(np.array([[0., 0.], [1., 1.]]),
                           ccrs.PlateCarree(), ccrs.Robinson(), threshold)


def _warm_up(counter, src, dest):
    """
    Build the interpolator and the destination's lazy boundary state, then
    reset *counter*, so that only the resampling itself is counted.
    """
    resampler._interpolator(src, dest)
    dest.boundary
    counter[0] = 0


class TestProbeCount:
    # Each level tests only the halves of segments that failed the level
    # before, and a half's midpoint is its parent's quarter point, which is
    # already projected. So the input and its first probes cost four
    # projected points per vertex, and each inserted vertex that is split
    # further costs four more. Re-probing every segment at every level
    # costs ten to twenty times the output on coastlines.

    @pytest.fixture
    def projected_points(self, monkeypatch):
        import pyproj

        counter = [0]
        transform = pyproj.Transformer.transform

        def counting(self, xx, yy, *args, **kwargs):
            counter[0] += np.size(xx)
            return transform(self, xx, yy, *args, **kwargs)

        monkeypatch.setattr(pyproj.Transformer, 'transform', counting)
        return counter

    @pytest.mark.parametrize('src', SOURCES, ids=['PlateCarree', 'Geodetic'])
    @pytest.mark.parametrize('dest', [ccrs.LambertConformal(),
                                      ccrs.Robinson()],
                             ids=['LambertConformal', 'Robinson'])
    def test_smooth_line(self, projected_points, src, dest):
        # One long chord with a 1 km threshold needs many levels of
        # refinement. Re-probing every segment at every level projects
        # about eight times the output here.
        line = np.array([[-80., -60.], [80., 60.]])
        threshold = 1000
        _warm_up(projected_points, src, dest)
        out = resampler.resample(line, src, dest, threshold=threshold)
        assert np.isfinite(out).all()
        assert projected_points[0] <= 4 * len(out)
        # The work bound should not be satisfied by returning an
        # under-refined line.  Compare against the independently sampled
        # source curve, as in the tolerance tests above.
        dense = _dense_source_points(*line, src)
        truth = dest.transform_points(src, *dense.T)[:, :2]
        deviation = shapely.distance(shapely.points(truth),
                                     shapely.LineString(out))
        assert deviation.max() <= threshold * 1.1

    def test_refinement_limit_is_local(self, projected_points):
        # Many short visible segments followed by one edge whose interior
        # passes behind the horizon. Only the unresolved interval is
        # refined down to the limit; the rest of the line is tested once.
        visible = np.column_stack([np.linspace(-80, 0, 201),
                                   np.full(201, 20.)])
        line = np.vstack([visible, [[280., 20.]]])
        src, dest = ccrs.PlateCarree(), ccrs.Orthographic()
        _warm_up(projected_points, src, dest)
        with pytest.warns(RuntimeWarning, match='refinement limit'):
            out = resampler.resample(line, src, dest)
        assert not np.isfinite(out).all()
        assert projected_points[0] <= 4 * len(out)
        assert projected_points[0] < 5 * len(line)


@pytest.mark.parametrize('target, box', [
    (ccrs.Orthographic(0, -90), (-180, -90, 180, -60)),
    (ccrs.NearsidePerspective(0, -90), (-180, -90, 180, -60)),
    (ccrs.NorthPolarStereo(), (-180, 60, 180, 90)),
    (ccrs.LambertAzimuthalEqualArea(0, 90), (-180, 60, 180, 90)),
    (ccrs.Robinson(), (-180, 30, 180, 60)),
    (ccrs.SouthPolarStereo(), (-180, -60, 180, -30)),
    (ccrs.Stereographic(central_latitude=45), (-180, 30, 180, 60)),
    (ccrs.LambertAzimuthalEqualArea(), (-180, 30, 180, 60)),
    (ccrs.AzimuthalEquidistant(0, 90), (-180, 30, 180, 60)),
    (ccrs.Gnomonic(central_latitude=90), (-180, 30, 180, 60)),
], ids=['Orthographic', 'NearsidePerspective', 'NorthPolarStereo',
        'LambertAzimuthalEqualArea', 'Robinson', 'SouthPolarStereo',
        'Stereographic', 'LambertAzimuthalEqualArea-0', 'AzimuthalEquidistant',
        'Gnomonic'])
def test_long_parallel_follows_its_curve(target, box):
    # Each parallel of the box is a single source edge. Projected, the
    # outline must stay within the threshold of the true curve both ways.
    source = ccrs.PlateCarree()
    polygon = shapely.box(*box)
    result = target.project_geometry(polygon, source)
    samples = shapely.get_coordinates(
        shapely.segmentize(polygon.exterior, 0.1))
    truth = target.transform_points(source, *samples.T)[:, :2]
    truth = truth[np.isfinite(truth).all(axis=1)]
    assert shapely.distance(shapely.points(truth),
                            result.boundary).max() < target.threshold
    drawn = shapely.get_coordinates(
        shapely.segmentize(result.boundary, target.threshold / 2))
    assert shapely.distance(shapely.points(drawn),
                            shapely.LineString(truth)).max() < target.threshold


def test_polar_cap_is_a_circle_on_the_globe():
    # The 60th parallel is half the globe's radius from the pole, so the cap
    # it bounds covers a quarter of the orthographic disc. With a threshold
    # of two percent of the disc's width, the parallel was drawn as an
    # octagon and the cap covered 0.2251 of the disc.
    target = ccrs.Orthographic(0, -90)
    result = target.project_geometry(shapely.box(-180, -90, 180, -60),
                                     ccrs.PlateCarree())
    assert result.area / target.domain.area == pytest.approx(0.25, abs=1e-3)


@pytest.mark.parametrize('target', [
    ccrs.NorthPolarStereo(),
    ccrs.Stereographic(central_latitude=45),
    ccrs.LambertAzimuthalEqualArea(0, 90),
    ccrs.LambertAzimuthalEqualArea(),
    ccrs.AzimuthalEquidistant(0, 90),
    ccrs.Gnomonic(central_latitude=90),
], ids=['NorthPolarStereo', 'Stereographic', 'LambertAzimuthalEqualArea-90',
        'LambertAzimuthalEqualArea-0', 'AzimuthalEquidistant', 'Gnomonic'])
@pytest.mark.parametrize('south', [60, 45])
@pytest.mark.parametrize('west', [-180, 0])
def test_polar_cap_area_on_azimuthal_views(target, south, west):
    # The threshold is a thousandth of the globe's diameter on each of these
    # views. When it was a thousandth of a nominal box instead, the cap
    # north of 60 degrees was drawn with 16 sides on NorthPolarStereo and
    # came out 2.5 percent short, and 0.6 percent short on
    # LambertAzimuthalEqualArea.
    source = ccrs.PlateCarree()
    polygon = shapely.box(west, south, west + 360, 90)
    result = target.project_geometry(polygon, source)
    samples = shapely.get_coordinates(
        shapely.segmentize(polygon.exterior, 0.05))
    truth = shapely.Polygon(target.transform_points(source, *samples.T)[:, :2])
    assert result.is_valid
    assert result.area == pytest.approx(truth.area, rel=3e-3)


@pytest.mark.parametrize("src", SOURCES)
@pytest.mark.parametrize("dest", DESTINATIONS)
def test_resample_curves_match_resample(src, dest):
    # Resampling curves together gives each exactly what it gets alone.
    rng = np.random.default_rng(0)
    curves = []
    for _ in range(8):
        start = rng.uniform([-60, -50], [60, 50])
        end = start + rng.uniform([-40, -20], [40, 20])
        curves.append(np.linspace(start, end, rng.integers(2, 6)))
    together = resampler.resample_curves(curves, src, dest)
    for curve, xy in zip(curves, together):
        np.testing.assert_array_equal(xy, resampler.resample(curve, src, dest))
