# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.

import numpy as np
import pytest
import shapely

import cartopy.crs as ccrs


@pytest.mark.parametrize('reverse', [False, True])
def test_even_odd_crossings_keep_self_intersections(reverse):
    from cartopy._clip import _ray_crossings

    ring = np.array([(0., 0.), (2., 2.), (0., 2.), (2., 0.), (0., 0.)])
    if reverse:
        ring = ring[::-1]
    ring.flags.writeable = False
    points = np.array([(1., .25), (1., 1.75), (.25, 1.), (3., 1.)])
    assert np.array_equal(_ray_crossings(ring, points) % 2, [1, 1, 0, 0])
    twice = np.concatenate([ring, ring[1:]])
    assert not (_ray_crossings(twice, points) % 2).any()


@pytest.mark.parametrize('holes', [
    # A bow tie hole is repaired on its own.
    [[(0, 0), (2, 2), (2, 0), (0, 2)]],
    # Overlapping holes need the whole polygon repaired.
    [[(0, 0), (2, 0), (2, 2), (0, 2)], [(1, 1), (3, 1), (3, 3), (1, 3)]],
    # A hole outside the shell is too.
    [[(6, 6), (7, 6), (7, 7), (6, 7)]],
])
def test_repair_polygon_matches_whole_repair(holes):
    from cartopy._clip import _repair_polygon

    shell = [(-5, -5), (5, -5), (5, 5), (-4, 0)]
    polygon = shapely.Polygon(shell, holes)
    repaired = shapely.union_all(_repair_polygon(polygon))
    expected = shapely.make_valid(polygon, method='structure')
    assert repaired.is_valid
    assert shapely.symmetric_difference(repaired, expected).area == 0


_SQUARE = [(0, 0), (10, 0), (10, 10), (0, 10)]


@pytest.mark.parametrize('rings', [
    # A shell with an island in a lake.
    [_SQUARE, [(2, 2), (8, 2), (8, 8), (2, 8)], [(4, 4), (6, 4), (6, 6), (4, 6)]],
    # Holes that touch each other and the shell at single points.
    [_SQUARE, [(0, 5), (3, 3), (3, 7)], [(3, 3), (6, 1), (6, 4)]],
    # Rings that cross, which have to be noded.
    [_SQUARE, [(5, 5), (15, 5), (15, 15), (5, 15)]],
    # A ring that touches itself, as one drawn along a cut does.
    [[(0, 0), (10, 0), (10, 10), (5, 0), (0, 10)]],
])
def test_fill_even_odd_matches_noded_fill(rings):
    from cartopy._clip import _fill_even_odd, _fill_noded

    rings = [np.array(r, dtype=float) for r in rings]
    filled = _fill_even_odd(rings)
    expected = _fill_noded([np.vstack([r, r[:1]]) for r in rings])
    assert filled.is_valid
    assert shapely.symmetric_difference(filled, expected).area == 0
    # Drawing fills holes by their winding, so they run against their shell.
    for polygon in shapely.get_parts(filled):
        assert not polygon.exterior.is_ccw
        assert all(hole.is_ccw for hole in polygon.interiors)


@pytest.mark.parametrize('second_hole, nests', [
    ([(3, 3), (6, 1), (6, 4)], True),
    # Touching the shell as well, the holes would cut the shell's interior
    # apart, which a polygon cannot hold.
    ([(3, 3), (6, 0), (7, 3)], False),
])
def test_fill_nested_takes_single_point_touches(second_hole, nests):
    from cartopy._clip import _fill_nested

    rings = [_SQUARE, [(0, 5), (3, 3), (3, 7)], second_hole]
    closed = [np.array(r + r[:1], dtype=float) for r in rings]
    assert (_fill_nested(closed) is not None) == nests


@pytest.mark.parametrize('reverse', [False, True])
def test_even_odd_crossings_ignore_a_line_out_and_back(reverse):
    # A square with a line from its edge to its centre and back.  Points on
    # that line, whichever way it runs, are inside as the rest of the
    # square is, since the ring runs along the line once each way.
    from cartopy._clip import _ray_crossings

    ring = np.array([(-1., -1.), (0., -1.), (0., 0.), (0., -1.), (1., -1.),
                     (1., 1.), (-1., 1.), (-1., -1.)])
    if reverse:
        ring = ring[::-1]
    points = np.array([(0., -0.5), (0., -0.999), (0.5, -0.5), (0., 0.5)])
    assert (_ray_crossings(ring, points) % 2 == 1).all()


class TestBoundary:
    def test_no_polygon_boundary_reversal(self):
        # Check that polygons preserve their clockwise or counter-clockwise
        # ordering when they are attached to the boundary.
        # Failure to do so will result in invalid polygons (their boundaries
        # cross-over).
        polygon = shapely.Polygon([(-10, 30), (10, 60), (10, 50)])
        projection = ccrs.Robinson(170.5)
        multi_polygon = projection.project_geometry(polygon)
        for polygon in multi_polygon.geoms:
            assert polygon.is_valid

    def test_polygon_boundary_attachment(self):
        # Check the polygon is attached to the boundary even when no
        # intermediate point for one of the crossing segments would normally
        # exist.
        polygon = shapely.Polygon([(-10, 30), (10, 60), (10, 50)])
        projection = ccrs.Robinson(170.6)
        # This will raise an exception if the polygon/boundary intersection
        # fails.
        projection.project_geometry(polygon)

    def test_out_of_bounds(self):
        # Geometry reaching past the edge of a Transverse Mercator's usable
        # strip is clipped to the strip.  The projection is only itself
        # within a limited distance of its central meridian, and PROJ keeps
        # returning finite numbers well past that, so the clip is what
        # keeps the far side from being drawn as if it were real.
        projection = ccrs.TransverseMercator(central_longitude=0,
                                             approx=True)
        edge = projection._built_boundary.declaration.outline[:, 0].max()
        inside, outside = edge / 2, edge * 4

        polys = [
            # All inside the strip.
            ([(inside, -1), (inside, 1), (inside + 1, 1), (inside + 1, -1)],
             1),
            # One corner beyond it.
            ([(inside, -1), (inside, 1), (outside, 1), (inside + 1, -1)], 1),
            # A whole edge beyond it.
            ([(inside, -1), (inside, 1), (outside, 1), (outside, -1)], 1),
            # Entirely beyond it.
            ([(outside, -1), (outside, 1), (outside + 1, 1),
              (outside + 1, -1)], 0),
        ]

        for coords, expected_polys in polys:
            polygon = shapely.Polygon(coords)
            multi_polygon = projection.project_geometry(polygon)
            assert len(multi_polygon.geoms) == expected_polys


class TestMisc:
    def test_empty_input_gives_empty_output(self):
        # An empty Polygon has no exterior coordinates to unwrap and
        # projects to an empty result.  A GeometryCollection mixing real
        # and empty geometries, which shapely.intersection/difference
        # chains routinely produce, keeps its empty members empty.
        projection = ccrs.Robinson()
        geodetic = ccrs.Geodetic()
        assert projection.project_geometry(
            shapely.Polygon(), geodetic).is_empty

        collection = shapely.GeometryCollection([
            shapely.LineString([(0.0, 0.0), (10.0, 10.0)]),
            shapely.LineString(),
            shapely.Polygon(),
        ])
        result = projection.project_geometry(collection, geodetic)
        line, empty_line, empty_polygon = result.geoms
        assert not line.is_empty
        assert empty_line.is_empty
        assert empty_polygon.is_empty

    def test_half_period_steps_do_not_encircle_a_pole(self):
        # Two steps of exactly half a turn, out and back, have no short way
        # round.  They are taken in opposite directions, so the ring has no
        # net sweep and is not closed through a pole.
        from cartopy._clip_source import _unwrap_ring

        coords = np.array([[0.0, 0.0], [180.0, 10.0], [0.0, 20.0], [0.0, 0.0]])
        unwrapped, sweep = _unwrap_ring(coords, 360.0)
        assert sweep == 0
        np.testing.assert_array_equal(unwrapped[:, 0], [0, 180, 0, 0])

    def test_misc(self):
        projection = ccrs.TransverseMercator(central_longitude=-90,
                                             approx=False)
        polygon = shapely.Polygon([(-10, 30), (10, 60), (10, 50)])
        projection.project_geometry(polygon)

    def test_small(self):
        projection = ccrs.Mercator()
        polygon = shapely.Polygon([
            (-179.7933201090486079, -16.0208822567412312),
            (-180.0000000000000000, -16.0671326636424396),
            (-179.9173693847652942, -16.5017831356493616),
        ])
        multi_polygon = projection.project_geometry(polygon)
        assert len(multi_polygon.geoms) == 1
        # The edge across the corner may keep a collinear vertex where it
        # was resampled from its middle; the ring is still the triangle.
        exterior = shapely.simplify(multi_polygon.geoms[0].exterior, 0,
                                    preserve_topology=False)
        assert len(exterior.coords) == 4

    def test_band_drawn_in_a_rotated_system(self):
        # A band drawn in a rotated pole's own coordinates sweeps a whole
        # turn of that system's longitude, so moving it to plain longitude
        # and latitude folds it and leaves chords of a whole turn behind.
        # Taking those for boundary loses the southern half of the band.
        # See the latitude range below against a brute force grid.
        projection = ccrs.RotatedPole(pole_longitude=180.0,
                                      pole_latitude=36.0,
                                      central_rotated_longitude=-106.0)
        y0, y1 = -2.3865372395480557, 48.29788507605751
        band = shapely.Polygon([(-180.0, y0), (180.0, y0),
                                (180.0, y1), (-180.0, y1)])

        result = ccrs.PlateCarree().project_geometry(band, projection)

        x, y = np.meshgrid(np.linspace(-180.0, 180.0, 401),
                           np.linspace(y0, y1, 201))
        truth = ccrs.PlateCarree().transform_points(projection, x.ravel(),
                                                    y.ravel())
        assert result.bounds[1] == pytest.approx(np.nanmin(truth[:, 1]),
                                                 abs=1.0)

    def test_former_infloop_case(self):
        # test a polygon which used to get stuck in an infinite loop
        # see https://github.com/SciTools/cartopy/issues/60
        coords = [(260.625, 68.90383337092122), (360.0, 79.8556091996901),
                  (360.0, 77.76848175458498), (0.0, 88.79068047337279),
                  (210.0, 90.0), (135.0, 88.79068047337279),
                  (260.625, 68.90383337092122)]
        geom = shapely.Polygon(coords)

        target_projection = ccrs.PlateCarree()
        source_crs = ccrs.Geodetic()

        multi_polygon = target_projection.project_geometry(geom, source_crs)
        # check the result is non-empty
        assert not multi_polygon.is_empty

    @pytest.mark.parametrize('proj',
                             [ccrs.InterruptedGoodeHomolosine, ccrs.Mollweide])
    def test_infinite_loop_bounds(self, proj):
        # test a polygon which used to get stuck in an infinite loop but is now
        # erroneously clipped.
        # see https://github.com/SciTools/cartopy/issues/1131

        # These names are for IGH; effectively the same for Mollweide.
        bottom = [0., 70.]
        right = [0., 90.]
        top = [-180., 90.]
        left = [-180., 70.]
        verts = np.array([
            bottom,
            right,
            top,
            left,
            bottom,
        ])
        bad_path = shapely.Polygon(verts)

        target = proj()
        source = ccrs.PlateCarree()

        projected = target.project_geometry(bad_path, source)

        # When transforming segments was broken, the resulting path did not
        # close, and either filled most of the domain, or a smaller portion
        # than it should. Check that the bounds match the individual points at
        # the expected edges.
        projected_left = target.transform_point(left[0], left[1], source)
        assert projected.bounds[0] == pytest.approx(projected_left[0],
                                                    rel=target.threshold)
        projected_bottom = target.transform_point(bottom[0], bottom[1], source)
        assert projected.bounds[1] == pytest.approx(projected_bottom[1],
                                                    rel=target.threshold)
        projected_right = target.transform_point(right[0], right[1], source)
        assert projected.bounds[2] == pytest.approx(projected_right[0],
                                                    rel=target.threshold,
                                                    abs=1e-8)
        projected_top = target.transform_point(top[0], top[1], source)
        assert projected.bounds[3] == pytest.approx(projected_top[1],
                                                    rel=target.threshold)

    def test_3pt_poly(self):
        projection = ccrs.OSGB(approx=True)
        polygon = shapely.Polygon([(-1000, -1000),
                                   (-1000, 200000),
                                   (200000, -1000)])
        multi_polygon = projection.project_geometry(polygon,
                                                    ccrs.OSGB(approx=True))
        assert len(multi_polygon.geoms) == 1
        # The edge across the corner may keep a collinear vertex where it
        # was resampled from its middle; the ring is still the triangle.
        exterior = shapely.simplify(multi_polygon.geoms[0].exterior, 0,
                                    preserve_topology=False)
        assert len(exterior.coords) == 4

    def test_self_intersecting_exterior(self):
        poly = shapely.Polygon([(10, 0), (30, 0), (30, 20), (31, 19), (10, 19)])
        pc_0 = ccrs.PlateCarree(central_longitude=0)
        pc_180 = ccrs.PlateCarree(central_longitude=180)

        projected = pc_0.project_geometry(poly, pc_180)

        # The self-intersection at (30, 19) encloses a small triangle
        # touching the main rectangle at one point.  Structure repair
        # preserves both faces as separate valid polygons.
        assert len(projected.geoms) == 2
        assert all(part.is_valid and not part.interiors
                   for part in projected.geoms)
        assert sorted(part.area for part in projected.geoms) == pytest.approx(
            [0.5, 380.0])

    def test_self_intersecting_1(self):
        # Geometry comes from a matplotlib contourf (see #537)
        wkt = ('POLYGON ((366.22000122 -9.71489298, '
               '366.73212393 -9.679999349999999, '
               '366.77412634 -8.767753000000001, '
               '366.17762962 -9.679999349999999, '
               '366.22000122 -9.71489298), '
               '(366.22000122 -9.692636309999999, '
               '366.32998657 -9.603356099999999, '
               '366.74765799 -9.019999500000001, '
               '366.5094086 -9.63175386, '
               '366.22000122 -9.692636309999999))')
        geom = shapely.from_wkt(wkt)
        source, target = ccrs.RotatedPole(198.0, 39.25), ccrs.EuroPP()
        projected = target.project_geometry(geom, source)
        # Before handling self intersecting interiors, the area would be
        # approximately 13262233761329.
        area = projected.area
        assert 2.2e9 < area < 2.3e9, \
            f'Got area {area}, expecting ~2.2e9'

    def test_self_intersecting_2(self):
        # Geometry comes from a matplotlib contourf (see #509)
        wkt = ('POLYGON ((343 20, 345 23, 342 25, 343 22, '
               '340 25, 341 25, 340 25, 343 20), (343 21, '
               '343 22, 344 23, 343 21))')
        geom = shapely.from_wkt(wkt)
        source = target = ccrs.RotatedPole(193.0, 41.0)
        projected = target.project_geometry(geom, source)
        # Before handling self intersecting interiors, the area would be
        # approximately 64808.
        assert 7.9 < projected.area < 8.1

    def test_tiny_point_between_boundary_points(self):
        # Geometry comes from #259.
        target = ccrs.Orthographic(0, -75)
        source = ccrs.PlateCarree()
        wkt = 'POLYGON ((132 -40, 133 -6, 125.3 1, 115 -6, 132 -40))'
        geom = shapely.from_wkt(wkt)

        target = ccrs.Orthographic(central_latitude=90., central_longitude=0)
        source = ccrs.PlateCarree()
        projected = target.project_geometry(geom, source)
        area = projected.area
        # Only a sliver of the polygon shows above the horizon, not the
        # whole disk (about 1.2e14).  Dense sampling gives about 7.8e7.
        # The sliver is far thinner than the resampling threshold, so only
        # its order of magnitude is checked.
        assert 1e7 < area < 1e9, \
            f'Got area {area}, expecting a sliver of order 1e8'

    def test_same_points_on_boundary_1(self):
        source = ccrs.PlateCarree()
        target = ccrs.PlateCarree(central_longitude=180)

        geom = shapely.Polygon([(-20, -20), (20, -20), (20, 20), (-20, 20)],
                               [[(-10, 0), (0, 20), (10, 0), (0, -20)]])
        projected = target.project_geometry(geom, source)

        assert abs(1200 - projected.area) < 1e-5

    def test_same_points_on_boundary_2(self):
        source = ccrs.PlateCarree()
        target = ccrs.PlateCarree(central_longitude=180)

        geom = shapely.Polygon([(-20, -20), (20, -20), (20, 20), (-20, 20)],
                               [[(0, 0), (-10, 10), (0, 20), (10, 10)],
                                [(0, 0), (10, -10), (0, -20), (-10, -10)]])
        projected = target.project_geometry(geom, source)

        assert abs(1200 - projected.area) < 1e-5

    def test_project_degenerate_poly(self):
        # Tests for the same bug as test_attach_short_loop.
        # This test calls only the public API, but will cause a
        # segmentation fault when it fails.
        # Geometry comes from a matplotlib contourf.
        polygon = shapely.from_wkt(
            'POLYGON (('
            '178.9687499944748 70.625, '
            '179.0625 71.875, '
            '180.9375 71.875, '
            '179.0625 71.875, '
            '177.1875 71.875, '
            '178.9687499944748 70.625))')

        source = ccrs.PlateCarree()
        target = ccrs.PlateCarree()
        # Before fixing, this would cause a segmentation fault.
        polygons = target.project_geometry(polygon, source)
        assert isinstance(polygons, shapely.MultiPolygon)

    def test_full_width_band_not_inverted(self):
        # A polygon spanning exactly ±180° longitude creates a projected ring
        # with a degenerate self-intersecting "tail" at the ±180 seam.
        # Shapely's is_ccw is unreliable for such rings; the shoelace signed
        # area must be used instead so the ring is classified correctly as an
        # interior (not an exterior) ring. See GH-2483.
        north_tropic = shapely.Polygon(
            [(-180, 0), (180, 0), (180, 20), (-180, 20)])
        proj = ccrs.Orthographic(central_longitude=0.0, central_latitude=90.0)
        result = proj.project_geometry(north_tropic, ccrs.PlateCarree())

        # Convert points we expect to be inside vs out and check the
        # containment of the result.
        src = ccrs.PlateCarree()
        inside_band = shapely.Point(proj.transform_point(0, 10, src))
        outside_band = shapely.Point(proj.transform_point(0, 45, src))
        assert result.contains(inside_band), \
            '(0°E, 10°N) should be inside the projected tropical band'
        assert not result.contains(outside_band), \
            '(0°E, 45°N) should be outside the projected tropical band'


class TestBoundaryRun:
    # Where a ring runs along the edge of the region a projection can
    # draw, the map's own edge is drawn between its vertices, and which
    # way round that goes is read from the projection of each source
    # edge's midpoint.  Near the ends of such a run that reading is not
    # reliable: the region's edge is only as good a preimage of the map's
    # edge as the inversion that built it, so a midpoint can sit on the
    # region's edge while its image sits well off the map's.  Taking the
    # wrong way round there draws the whole way round the map, which
    # turns the ring inside out; the band below came out as 0.05 per
    # cent of the map instead of 87.
    @pytest.mark.parametrize('azimuth', [0.0, 30.0, 45.0, 60.0, 90.0])
    def test_band_is_not_turned_inside_out(self, azimuth):
        projection = ccrs.ObliqueMercator(central_longitude=0.0,
                                          central_latitude=0.0,
                                          azimuth=azimuth)
        band = shapely.box(-180.0, -60.0, 180.0, 60.0)

        result = projection.project_geometry(band, ccrs.PlateCarree())

        domain = projection.domain
        x0, y0, x1, y1 = domain.bounds
        x, y = (a.ravel() for a in
                np.meshgrid(np.linspace(x0, x1, 202)[1:-1],
                            np.linspace(y0, y1, 102)[1:-1]))
        inside = shapely.contains_xy(domain, x, y)
        x, y = x[inside], y[inside]
        lonlat = ccrs.PlateCarree().transform_points(projection, x, y)
        truth = shapely.contains_xy(band, lonlat[:, 0], lonlat[:, 1])

        wrong = shapely.contains_xy(result, x, y) != truth
        assert wrong.mean() < 0.01


class TestProjectedSource:
    # Geometry drawn in a projected system, rather than in longitude and
    # latitude, reaches the pipeline through the move into the clipping
    # CRS.  Both faults below dropped a region whole, and neither was
    # visible to a sweep that only projects from a geodetic source.

    @staticmethod
    def _wrong_fraction(geom, src_crs, projection):
        """How much of the map disagrees with a pointwise ground truth."""
        domain = projection.domain
        x0, y0, x1, y1 = domain.bounds
        x, y = (a.ravel() for a in
                np.meshgrid(np.linspace(x0, x1, 242)[1:-1],
                            np.linspace(y0, y1, 122)[1:-1]))
        inside = shapely.contains_xy(domain, x, y)
        x, y = x[inside], y[inside]
        back = src_crs.transform_points(projection, x, y)
        finite = np.isfinite(back[:, 0]) & np.isfinite(back[:, 1])
        x, y, back = x[finite], y[finite], back[finite]
        truth = shapely.contains_xy(geom, back[:, 0], back[:, 1])
        result = projection.project_geometry(geom, src_crs)
        return float(np.mean(shapely.contains_xy(result, x, y) != truth))

    # A ring drawn round the pole of a rotated system comes back from the
    # move as a curve whose ends are a whole turn apart, and the copies of
    # it that tile the source plane have to join to cut it in two.  The
    # two ends that meet are reached by different arithmetic, so they
    # could differ in the last bit; a gap of that size was enough that it
    # was never cut and the disc was dropped whole.  Radii below 39
    # degrees always worked, since the region excludes the pole there.
    @pytest.mark.parametrize('radius', [20.0, 39.0, 45.0, 54.0, 65.0, 80.0])
    def test_disc_round_a_rotated_pole_survives(self, radius):
        rotated = ccrs.RotatedPole(pole_longitude=177.5, pole_latitude=37.5)
        disc = shapely.Point(0.0, 0.0).buffer(radius, quad_segs=64)

        assert self._wrong_fraction(disc, rotated,
                                    ccrs.PlateCarree()) < 0.01

    # A region carried in from another system touches the map edge
    # wherever it left one side of the map and came back on the other, and
    # GEOS reads each of those as a self-intersection.  Repairing that by
    # linework returns a collection with no polygon in it, so the region
    # was dropped rather than clipped.  It only bites when the target's
    # seam does not line up with the map edge, which is why the same
    # disc into a PlateCarree centred on zero always worked.
    @pytest.mark.parametrize('projection', [
        ccrs.PlateCarree(),
        ccrs.PlateCarree(central_longitude=180),
        ccrs.Mollweide(),
        ccrs.NorthPolarStereo(),
    ])
    def test_large_region_from_an_oblique_source_survives(self, projection):
        oblique = ccrs.ObliqueMercator(central_longitude=0.0,
                                       central_latitude=0.0, azimuth=45.0)
        width = oblique.x_limits[1] - oblique.x_limits[0]
        height = oblique.y_limits[1] - oblique.y_limits[0]
        centre = shapely.Point(0.5 * sum(oblique.x_limits),
                               0.5 * sum(oblique.y_limits))
        disc = centre.buffer(0.3 * min(width, height), quad_segs=64)

        assert self._wrong_fraction(disc, oblique, projection) < 0.01


class TestSeam:
    # The seam of a map, in source coordinates, is central_longitude + 180.
    # A quad with an edge within a rounding of it has two possible images.
    # Its vertices on the seam are drawn at their declared position on the
    # side of the face they were clipped against, never projected, and a
    # quad a rounding west of the seam still has to be clipped.  An eleven
    # degree quad that took the wrong image came out as the whole map.
    seams = [-1.87499952, 23.416461120287536, -4.638766728140492,
             -0.8498784700926549, -19.460662763846457]

    def assert_quad_is_itself(self, central, x0):
        projection = ccrs.PlateCarree(central_longitude=central)
        quad = shapely.Polygon([(x0, 45.0), (x0 + 11.25, 45.0),
                                (x0 + 11.25, 56.25), (x0, 56.25)])

        result = projection.project_geometry(quad, ccrs.PlateCarree())

        widest = max(p.bounds[2] - p.bounds[0] for p in result.geoms)
        assert widest < 12.0, f'a part spans {widest:.1f} degrees'
        assert result.area == pytest.approx(quad.area, rel=1e-3)

    @pytest.mark.parametrize('straddle', [1e-9, 1e-7, 1e-3, 1.0, 5.0])
    @pytest.mark.parametrize('central', seams)
    def test_quad_straddling_the_seam(self, central, straddle):
        self.assert_quad_is_itself(central, central + 180.0 - straddle)

    @pytest.mark.parametrize('central', seams)
    def test_quad_a_rounding_west_of_the_seam(self, central):
        self.assert_quad_is_itself(
            central, float(np.nextafter(central + 180.0, -np.inf)))

    @pytest.mark.parametrize('central', seams)
    def test_quad_straddling_the_seam_reaches_both_edges(self, central):
        # The two pieces of a straddling quad lie against opposite edges
        # of the map, and each has to reach its edge exactly.  A vertex on
        # the seam is stepped off it before projection so that PROJ cannot
        # put it on the wrong edge, and that step has to go across the
        # seam.  A step in any other direction leaves the vertex short of
        # the edge its piece belongs against, which draws a hairline gap
        # down both sides of the map.
        projection = ccrs.PlateCarree(central_longitude=central)
        seam = central + 180.0
        quad = shapely.Polygon([(seam - 5.0, 45.0), (seam + 5.0, 45.0),
                                (seam + 5.0, 56.25), (seam - 5.0, 56.25)])

        result = projection.project_geometry(quad, ccrs.PlateCarree())

        assert len(result.geoms) == 2
        x0, x1 = projection.x_limits
        west = min(p.bounds[0] for p in result.geoms)
        east = max(p.bounds[2] for p in result.geoms)
        assert west == pytest.approx(x0, abs=1e-8)
        assert east == pytest.approx(x1, abs=1e-8)
        assert result.area == pytest.approx(quad.area, rel=1e-9)


class TestQuality:
    def setup_class(self):
        projection = ccrs.RotatedPole(pole_longitude=177.5,
                                      pole_latitude=37.5)
        polygon = shapely.Polygon([
            (177.5, -57.38460319),
            (180.1, -57.445077),
            (175.0, -57.19913331),
        ])
        self.multi_polygon = projection.project_geometry(polygon)
        # from cartopy.tests.mpl import show
        # show(projection, self.multi_polygon)

    def test_split(self):
        # Start simple ... there should be two projected polygons.
        assert len(self.multi_polygon.geoms) == 2

    def test_repeats(self):
        # Make sure we don't have repeated points at the boundary, because
        # they mess up the linear extrapolation to the boundary.

        # Make sure there aren't any repeated points.
        xy = np.array(self.multi_polygon.geoms[0].exterior.coords)
        same = (xy[1:] == xy[:-1]).all(axis=1)
        assert not any(same), 'Repeated points in projected geometry.'

    def test_symmetry(self):
        # Make sure the number of points added on the way towards the
        # boundary is similar to the number of points added on the way away
        # from the boundary.

        # Identify all the contiguous sets of non-boundary points.
        xy = np.array(self.multi_polygon.geoms[0].exterior.coords)
        boundary = np.logical_or(xy[:, 1] == 90, xy[:, 1] == -90)
        regions = (boundary[1:] != boundary[:-1]).cumsum()
        regions = np.insert(regions, 0, 0)

        # For each region, check if the number of increasing steps is roughly
        # equal to the number of decreasing steps.
        for i in range(int(boundary[0]), regions.max(), 2):
            indices = np.where(regions == i)
            x = xy[indices, 0]
            delta = np.diff(x)
            num_incr = np.count_nonzero(delta > 0)
            num_decr = np.count_nonzero(delta < 0)
            assert abs(num_incr - num_decr) < 3, 'Too much asymmetry.'


class PolygonTests:
    def _assert_bounds(self, bounds, x1, y1, x2, y2, delta=1):
        assert abs(bounds[0] - x1) < delta
        assert abs(bounds[1] - y1) < delta
        assert abs(bounds[2] - x2) < delta
        assert abs(bounds[3] - y2) < delta


class TestWrap(PolygonTests):
    # Test that Plate Carree projection "does the right thing"(tm) with
    # source data that extends outside the [-180, 180] range.
    def test_plate_carree_no_wrap(self):
        proj = ccrs.PlateCarree()
        poly = shapely.box(0, 0, 10, 10)
        multi_polygon = proj.project_geometry(poly, proj)
        # Check the structure
        assert len(multi_polygon.geoms) == 1
        # Check the rough shape
        polygon = multi_polygon.geoms[0]
        self._assert_bounds(polygon.bounds, 0, 0, 10, 10)

    def test_plate_carree_partial_wrap(self):
        proj = ccrs.PlateCarree()
        poly = shapely.box(170, 0, 190, 10)
        multi_polygon = proj.project_geometry(poly, proj)
        # Check the structure
        assert len(multi_polygon.geoms) == 2
        # Check the rough shape
        poly1, poly2 = multi_polygon.geoms
        # The order of these polygons is not guaranteed, so figure out
        # which is appropriate
        if 170.0 not in poly1.bounds:
            poly1, poly2 = poly2, poly1
        self._assert_bounds(poly1.bounds, 170, 0, 180, 10)
        self._assert_bounds(poly2.bounds, -180, 0, -170, 10)

    def test_plate_carree_wrap(self):
        proj = ccrs.PlateCarree()
        poly = shapely.box(200, 0, 220, 10)
        multi_polygon = proj.project_geometry(poly, proj)
        # Check the structure
        assert len(multi_polygon.geoms) == 1
        # Check the rough shape
        polygon = multi_polygon.geoms[0]
        self._assert_bounds(polygon.bounds, -160, 0, -140, 10)


def ring(minx, miny, maxx, maxy, ccw):
    box = shapely.box(minx, miny, maxx, maxy, ccw=ccw)
    return np.array(box.exterior.coords)


class TestHoles(PolygonTests):
    def test_simple(self):
        proj = ccrs.PlateCarree()
        poly = shapely.Polygon(ring(-40, -40, 40, 40, True),
                               [ring(-20, -20, 20, 20, False)])
        multi_polygon = proj.project_geometry(poly)
        # Check the structure
        assert len(multi_polygon.geoms) == 1
        assert len(multi_polygon.geoms[0].interiors) == 1
        # Check the rough shape
        polygon = multi_polygon.geoms[0]
        self._assert_bounds(polygon.bounds, -40, -47, 40, 47)
        self._assert_bounds(polygon.interiors[0].bounds, -20, -21, 20, 21)

    def test_wrapped_poly_simple_hole(self):
        proj = ccrs.PlateCarree(-150)
        poly = shapely.Polygon(ring(-40, -40, 40, 40, True),
                               [ring(-20, -20, 20, 20, False)])
        multi_polygon = proj.project_geometry(poly)
        # Check the structure
        assert len(multi_polygon.geoms) == 2

        poly1, poly2 = multi_polygon.geoms
        # The order of these polygons is not guaranteed, so figure out
        # which is appropriate
        if not len(poly1.interiors) == 1:
            poly1, poly2 = poly2, poly1

        assert len(poly1.interiors) == 1
        assert len(poly2.interiors) == 0
        # Check the rough shape
        self._assert_bounds(poly1.bounds, 110, -47, 180, 47)
        self._assert_bounds(poly1.interiors[0].bounds, 130, -21, 170, 21)
        self._assert_bounds(poly2.bounds, -180, -43, -170, 43)

    def test_wrapped_poly_wrapped_hole(self):
        proj = ccrs.PlateCarree(-180)
        poly = shapely.Polygon(ring(-40, -40, 40, 40, True),
                               [ring(-20, -20, 20, 20, False)])
        multi_polygon = proj.project_geometry(poly)
        # Check the structure
        assert len(multi_polygon.geoms) == 2
        assert len(multi_polygon.geoms[0].interiors) == 0
        assert len(multi_polygon.geoms[1].interiors) == 0
        # Check the rough shape; the order of the pieces is not guaranteed.
        east, west = sorted(multi_polygon.geoms, key=lambda p: p.bounds[0])
        self._assert_bounds(west.bounds, 140, -47, 180, 47)
        self._assert_bounds(east.bounds, -180, -47, -140, 47)

    def test_inverted_poly_simple_hole(self):
        proj = ccrs.NorthPolarStereo()
        poly = shapely.Polygon([(0, 0), (-90, 0), (-180, 0), (-270, 0)],
                               [[(0, -30), (90, -30), (180, -30), (270, -30)]])
        multi_polygon = proj.project_geometry(poly)
        # Check the structure
        assert len(multi_polygon.geoms) == 1
        assert len(multi_polygon.geoms[0].interiors) == 1
        # Check the rough shape
        polygon = multi_polygon.geoms[0]
        self._assert_bounds(polygon.bounds, -2.4e7, -2.4e7, 2.4e7, 2.4e7, 1e6)
        self._assert_bounds(polygon.interiors[0].bounds,
                            - 1.2e7, -1.2e7, 1.2e7, 1.2e7, 1e6)

    def test_inverted_poly_multi_hole(self):
        # Adapted from 1149
        proj = ccrs.LambertAzimuthalEqualArea(
            central_latitude=45, central_longitude=-100)
        poly = shapely.Polygon([(-180, -80), (180, -80), (180, 90), (-180, 90)],
                               [[(-50, -50), (-50, 0), (0, 0), (0, -50)]])
        multi_polygon = proj.project_geometry(poly)
        # Should project to single polygon with multiple holes
        assert len(multi_polygon.geoms) == 1
        assert len(multi_polygon.geoms[0].interiors) >= 2

    def test_inverted_poly_merged_holes(self):
        proj = ccrs.LambertAzimuthalEqualArea(central_latitude=-90)
        pc = ccrs.PlateCarree()
        poly = shapely.Polygon([(-180, -80), (180, -80), (180, 90), (-180, 90)],
                               [[(-50, 60), (-50, 80), (0, 80), (0, 60)],
                                [(-50, 81), (-50, 85), (0, 85), (0, 81)]])
        # Smoke test that nearby holes do not cause side location conflict
        proj.project_geometry(poly, pc)

    def test_inverted_poly_clipped_hole(self):
        proj = ccrs.NorthPolarStereo()
        poly = shapely.Polygon([(0, 0), (-90, 0), (-180, 0), (-270, 0)],
                               [[(-135, -60), (-45, -60), (45, -60), (135, -60)]])
        multi_polygon = proj.project_geometry(poly)
        # Check the structure
        assert len(multi_polygon.geoms) == 1
        assert len(multi_polygon.geoms[0].interiors) == 1
        # Check the rough shape
        polygon = multi_polygon.geoms[0]
        self._assert_bounds(polygon.bounds, -5.0e7, -5.0e7, 5.0e7, 5.0e7, 1e6)
        self._assert_bounds(polygon.interiors[0].bounds,
                            - 1.2e7, -1.2e7, 1.2e7, 1.2e7, 1e6)
        assert abs(polygon.area - 7.31e15) < 1e13

    def test_inverted_poly_removed_hole(self):
        proj = ccrs.NorthPolarStereo(globe=ccrs.Globe(ellipse='WGS84'))
        poly = shapely.Polygon([(0, 0), (-90, 0), (-180, 0), (-270, 0)],
                               [[(-135, -75), (-45, -75), (45, -75), (135, -75)]])
        multi_polygon = proj.project_geometry(poly)
        # Check the structure
        assert len(multi_polygon.geoms) == 1
        assert len(multi_polygon.geoms[0].interiors) == 1
        # Check the rough shape
        polygon = multi_polygon.geoms[0]
        self._assert_bounds(polygon.bounds, -5.0e7, -5.0e7, 5.0e7, 5.0e7, 1e6)
        self._assert_bounds(polygon.interiors[0].bounds,
                            - 1.2e7, -1.2e7, 1.2e7, 1.2e7, 1e6)
        assert abs(polygon.area - 7.34e15) < 1e13

    def test_multiple_interiors(self):
        exterior = ring(0, 0, 12, 12, True)
        interiors = [ring(1, 1, 2, 2, False), ring(1, 8, 2, 9, False)]

        poly = shapely.Polygon(exterior, interiors)

        target = ccrs.PlateCarree()
        source = ccrs.Geodetic()

        assert len(list(target.project_geometry(poly, source).geoms)) == 1

    def test_small_patch_antimeridian_regression(self):
        """
        Test for regression where small patches near antimeridian would
        incorrectly fill the entire globe instead of appearing as small patches.
        """
        # Test data from the original bug report - a tiny patch near Antarctica
        # that crosses the antimeridian
        coords = np.array([
            [-180.00020734, -63.53838840],
            [-179.93611911, -63.61745971],
            [-179.77001049, -63.62512738],
            [-179.67109735, -63.55616224],
            [-179.74190981, -63.49385818],
            [-179.91362571, -63.48807984],
            [-180.00020734, -63.53838840],
            [-180.00020734, -63.53838840],
        ])

        patch = shapely.Polygon(coords)
        proj = ccrs.PlateCarree()

        # Project the geometry
        projected = proj.project_geometry(patch, proj)

        # The patch straddles the antimeridian by 0.0002 degrees, so the
        # correct result is the patch plus a sliver on the far edge.  Neither
        # may fill the globe, and together they keep the patch's area.
        assert abs(projected.area - patch.area) < 1e-6
        for piece in projected.geoms:
            bounds = piece.bounds
            assert bounds[2] - bounds[0] < 1.0
            assert bounds[3] - bounds[1] < 1.0


@pytest.mark.parametrize('source', [ccrs.Mercator(), ccrs.PlateCarree(20)])
def test_projected_identity_polygon(source):
    box = (shapely.box(-2e6, 7e6, 2e6, 8e6)
           if isinstance(source, ccrs.Mercator) else shapely.box(-20, 50, 20, 60))
    result = source.project_geometry(box, source)
    assert result.equals(box)


def test_shifted_plate_carree_polygon_keeps_parallels():
    result = ccrs.PlateCarree().project_geometry(
        shapely.box(-20, 50, 20, 60), ccrs.PlateCarree(20))
    assert result.symmetric_difference(shapely.box(0, 50, 40, 60)).area < 1e-10


def test_polygon_assembly_rejects_unresolved_intervals():
    from cartopy._clip import _clean_projected

    ring = np.array([[0., 0.], [1., 0.], [np.nan, np.nan], [0., 0.]])
    with pytest.raises(ValueError, match='unresolved or non-finite'):
        _clean_projected(ring, 3)


def test_projected_global_frame_preserves_long_edge_winding():
    source = ccrs.Robinson()
    target = ccrs.PlateCarree()
    polygon = source.domain.buffer(-source.threshold)
    result = target.project_geometry(polygon, source)
    assert result.is_valid
    # The long top/bottom source-plane edges span nearly a full longitude
    # turn. Endpoint-only unwrapping selected the complementary short arc.
    lon, lat = np.meshgrid(np.linspace(-175, 175, 51), np.linspace(-85, 85, 41))
    points = source.transform_points(target, lon.ravel(), lat.ravel())[:, :2]
    expected = shapely.contains_xy(polygon, *points.T)
    np.testing.assert_array_equal(shapely.contains_xy(result, lon.ravel(), lat.ravel()),
                                   expected)


@pytest.mark.parametrize('projection', [
    ccrs.PlateCarree(), ccrs.Robinson(), ccrs.Mollweide(),
    ccrs.NorthPolarStereo()], ids=type)
def test_geodetic_edge_over_a_pole(projection):
    # The first edge's ends are half a turn of longitude apart, so its
    # geodesic runs over the north pole along their meridians.  The ring
    # only touches the pole, so either orientation gives the same region,
    # and that is the region of a ring whose edge passes just beside the
    # pole.
    ring = [(-60, 60), (120, 60), (150, 40), (-90, 40)]
    near = [(-60, 60), (120.01, 60), (150, 40), (-90, 40)]
    forward, reverse, beside = [
        projection.project_geometry(shapely.Polygon(r), ccrs.Geodetic())
        for r in (ring, ring[::-1], near)]
    assert forward.is_valid and reverse.is_valid
    area = projection.domain.area
    assert forward.symmetric_difference(reverse).area < 1e-9 * area
    assert forward.symmetric_difference(beside).area < 1e-3 * area
    assert 0.003 * area < forward.area < 0.2 * area


POLE_EDGE_PROJECTIONS = [
    ccrs.PlateCarree(), ccrs.Robinson(), ccrs.Orthographic(0, -90),
    ccrs.SouthPolarStereo(),
    ccrs.RotatedPole(pole_longitude=40, pole_latitude=30),
    ccrs.InterruptedGoodeHomolosine()]


def _contains_lonlat(result, projection, lon, lat):
    xy = projection.transform_points(ccrs.PlateCarree(), np.asarray(lon, float),
                                     np.asarray(lat, float))[:, :2]
    return shapely.contains_xy(result, *xy.T)


@pytest.mark.parametrize('projection', POLE_EDGE_PROJECTIONS, ids=type)
def test_geodetic_ring_along_a_pole_encloses_it(projection):
    # A box reaching the south pole runs along the pole from one longitude
    # to the other.  That edge has no length on the globe, and it is what
    # makes the ring enclose the pole, whichever way round it goes.  The
    # first ring is written as Natural Earth writes Antarctica, with its
    # pole and seam rounded a few ulps out of range.
    coast = [(lon, -70.0) for lon in np.arange(-180, 190, 10.0)]
    coast[-1] = (180.00000000000014, -70.0)
    antarctica = coast + [(180.00000000000014, -90.00000000000003),
                          (-180.0, -90.00000000000003)]
    lon, lat = np.meshgrid(np.linspace(-175, 175, 36), [-85, -75, -65, -45])
    lon, lat = lon.ravel(), lat.ravel()
    for ring, edge in [(antarctica, -70), (antarctica[::-1], -70),
                       (shapely.box(-180, -90, 180, -60).exterior.coords, -60),
                       (shapely.box(-180, -90, 180, -60, ccw=False)
                        .exterior.coords, -60)]:
        result = projection.project_geometry(shapely.Polygon(ring),
                                             ccrs.Geodetic())
        assert result.is_valid
        np.testing.assert_array_equal(
            _contains_lonlat(result, projection, lon, lat), lat < edge)


@pytest.mark.parametrize('pole, projection', [
    *((-90, p) for p in POLE_EDGE_PROJECTIONS),
    (90, ccrs.PlateCarree()), (90, ccrs.Robinson()),
    (90, ccrs.NorthPolarStereo()),
    (90, ccrs.RotatedPole(pole_longitude=40, pole_latitude=30)),
    (90, ccrs.InterruptedGoodeHomolosine())],
    ids=lambda v: v if isinstance(v, int) else type(v).__name__)
def test_geodetic_ring_through_a_pole_encloses_it(pole, projection):
    # The ring runs round three quarters of the parallel at 60 degrees,
    # then along one meridian to the pole and back out along another.
    # Passing through the pole at a vertex is a run along it, as for an
    # edge along the pole, so the ring encloses the sector of the cap on
    # the pole's side whichever way round it goes and wherever it starts.
    # The last ring gives the pole a longitude outside the sector.
    sign = np.sign(pole)
    ring = [(0, 60 * sign), (90, 60 * sign), (180, 60 * sign),
            (-90, 60 * sign), (-45, pole)]
    labelled = ring[:-1] + [(120, pole)]
    lon, lat = np.meshgrid([-135, -60, -30, 45, 135, 175], [75, 85, 45])
    lon, lat = lon.ravel(), lat.ravel() * sign
    expected = (np.abs(lat) > 70) & ~((lon > -90) & (lon < 0))
    for ring in [ring, ring[::-1], ring[-1:] + ring[:-1],
                 ring[::-1][-1:] + ring[::-1][:-1], labelled]:
        result = projection.project_geometry(shapely.Polygon(ring),
                                             ccrs.Geodetic())
        assert result.is_valid
        np.testing.assert_array_equal(
            _contains_lonlat(result, projection, lon, lat), expected)


@pytest.mark.parametrize('src_crs', [ccrs.Geodetic(),
                                     ccrs.RotatedGeodetic(30, 40)], ids=type)
@pytest.mark.parametrize('projection', [ccrs.Robinson(),
                                        ccrs.RotatedPole(30, 40)], ids=type)
def test_geodetic_polygon_with_no_area_is_empty(projection, src_crs):
    # Two of the three vertices are the pole, so the triangle is a line
    # on the globe, whether or not it has to be moved to be clipped.
    polygon = shapely.Polygon([(79.5, 90), (74.2, 90), (124.8, 65.2)])
    assert projection.project_geometry(polygon, src_crs).is_empty


@pytest.mark.parametrize('projection', POLE_EDGE_PROJECTIONS, ids=type)
def test_geodetic_wedge_to_a_pole(projection):
    # A ring that reaches the pole at a vertex without going round it is a
    # wedge, whatever longitude its pole vertex is given.
    lon, lat = [-100, 45, 135], [-75, -75, -75]
    for pole_lon in [0, 45, 170, -100]:
        ring = [(0, -60), (90, -60), (pole_lon, -90)]
        for coords in [ring, ring[::-1]]:
            result = projection.project_geometry(shapely.Polygon(coords),
                                                 ccrs.Geodetic())
            assert result.is_valid
            np.testing.assert_array_equal(
                _contains_lonlat(result, projection, lon, lat),
                [False, True, False])


@pytest.mark.parametrize('projection', [
    ccrs.PlateCarree(), ccrs.Robinson(), ccrs.NorthPolarStereo(),
    ccrs.RotatedPole(pole_longitude=40, pole_latitude=30),
    ccrs.InterruptedGoodeHomolosine()], ids=type)
def test_geodetic_whole_turn_between_latitudes_is_a_meridian(projection):
    # The step from (0, 70) to (360, 60) is a whole turn of longitude, but
    # its ends are two places on meridian 0, so it runs down that meridian
    # rather than round the parallel at either end.  The ring then goes
    # west along 60 degrees to meridian 120 and up it through the pole, so
    # it is the sector from 120 round to 360 north of about 60 degrees,
    # whichever way round it goes.
    ring = [(0, 90), (0, 70), (360, 60), (240, 60), (120, 60)]
    lon, lat = np.meshgrid([-150, -90, -10, 60, 170], [80, 50])
    lon, lat = lon.ravel(), lat.ravel()
    expected = (lat == 80) & (lon != 60)
    results = [projection.project_geometry(shapely.Polygon(r), ccrs.Geodetic())
               for r in (ring, ring[::-1])]
    for result in results:
        assert result.is_valid
        np.testing.assert_array_equal(
            _contains_lonlat(result, projection, lon, lat), expected)


@pytest.mark.parametrize('projection', POLE_EDGE_PROJECTIONS, ids=type)
def test_geodetic_ring_along_a_pole_closes_across_the_seam(projection):
    # The top edge of this box is a geodesic, which crosses the
    # antimeridian the short way.  So the ring is a thin wedge across the
    # antimeridian, and the edge along the pole runs across it too rather
    # than round the pole, which would make the ring encircle the pole.
    # The wedge is the same as a hole in a band.
    wedge = shapely.box(-179, -90, 179, -60)
    band = shapely.Polygon(shapely.box(-180, -90, 180, 0).exterior,
                           [shapely.box(-179, -90, 179, -80).exterior])
    lon = [179.5, -179.5, 0, 90, -90]
    for polygon, lat in [(wedge, -75), (band, -85)]:
        result = projection.project_geometry(polygon, ccrs.Geodetic())
        assert result.is_valid
        inside = _contains_lonlat(result, projection, lon, [lat] * len(lon))
        in_wedge = polygon is wedge
        np.testing.assert_array_equal(
            inside, [in_wedge, in_wedge, not in_wedge, not in_wedge,
                     not in_wedge])
    area = projection.project_geometry(wedge, ccrs.Geodetic()).area
    assert area < 0.01 * projection.domain.area


@pytest.mark.parametrize('projection', POLE_EDGE_PROJECTIONS, ids=type)
def test_geodetic_hole_across_the_seam_of_a_band(projection):
    # The hole's edges cross the antimeridian the short way, so it reaches
    # past the ends of the band it is in and has to be cut from both.
    hole = [(170, -50), (-170, -50), (-170, -40), (170, -40)]
    for ring in [hole, hole[::-1]]:
        polygon = shapely.Polygon(shapely.box(-180, -60, 180, 0).exterior,
                                  [ring])
        result = projection.project_geometry(polygon, ccrs.Geodetic())
        assert result.is_valid
        np.testing.assert_array_equal(
            _contains_lonlat(result, projection, [175, -175, 0, 90],
                             [-45] * 4),
            [False, False, True, True])


@pytest.mark.parametrize('projection', [
    ccrs.PlateCarree(), ccrs.PlateCarree(central_longitude=90),
    ccrs.Robinson(central_longitude=90), ccrs.InterruptedGoodeHomolosine()],
    ids=['PlateCarree', 'PlateCarree90', 'Robinson90', 'IGH'])
def test_polygon_all_the_way_round_is_whole(projection):
    # A cap closed through a pole, and a longitude and latitude box from
    # -180 to 180, have their two ends on one meridian.  Where that is not
    # the map's seam, the polygon is still one region there, not two
    # pieces that meet along it.  The last ring has many vertices, whose
    # longitudes summed step by step would not come back exactly to the
    # meridian the ring started on.
    lon = np.linspace(-180, 180, 1001)
    wavy = list(zip(lon, -60 + 5 * np.sin(np.radians(3 * lon))))
    wavy += [(180, -90), (-180, -90)]
    # The cap round the north pole is wound eastward, as a ring that stays
    # clear of the poles says which cap it bounds by its direction.  The
    # others are the same region whichever way round they go.
    box = shapely.box(-180, -90, 180, -60).exterior.coords
    band = shapely.box(-180, -30, 180, 30).exterior.coords
    cases = [
        ([(0, 60), (120, 60), (-120, 60)], ccrs.Geodetic(), 85),
        (box, ccrs.PlateCarree(), -85), (box[::-1], ccrs.PlateCarree(), -85),
        (band, ccrs.PlateCarree(), 0), (band[::-1], ccrs.PlateCarree(), 0),
        (wavy, ccrs.Geodetic(), -85), (wavy[::-1], ccrs.Geodetic(), -85),
    ]
    lon, lat = np.meshgrid(np.linspace(-175, 175, 36), [-85, -45, 0, 45, 85])
    lon, lat = lon.ravel(), lat.ravel()
    for ring, src_crs, inside in cases:
        result = projection.project_geometry(shapely.Polygon(ring), src_crs)
        assert result.is_valid
        np.testing.assert_array_equal(
            _contains_lonlat(result, projection, lon, lat), lat == inside)


@pytest.mark.parametrize('projection', [
    ccrs.PlateCarree(central_longitude=90), ccrs.Orthographic(-100, 35),
    ccrs.NorthPolarStereo(), ccrs.SouthPolarStereo()], ids=type)
def test_polygon_all_the_way_round_whatever_its_ends(projection):
    # A cap closed through a pole has its ends on the meridian its ring
    # starts from, so starting the ring at another vertex moves them.  The
    # region is the same, and it is whole wherever its ends are, including
    # in a view with no seam, where the parts of a cap near the edge of the
    # map are clipped apart at its ends.
    area = projection.domain.area
    for ring in [[(0, 60), (120, 60), (-120, 60)],
                 [(0, -60), (-120, -60), (120, -60)]]:
        results = [projection.project_geometry(
            shapely.Polygon(ring[k:] + ring[:k]), ccrs.Geodetic())
            for k in range(3)]
        for result in results:
            assert result.is_valid
            assert result.symmetric_difference(results[0]).area < 1e-9 * area
    for x0 in [-180, -100, 0]:
        band = shapely.box(x0, -30, x0 + 360, 30)
        assert projection.project_geometry(band, ccrs.PlateCarree()).is_valid


@pytest.mark.parametrize('projection, polygon, src_crs', [
    (ccrs.Orthographic(0, 90), shapely.box(0, -60, 360, 90), ccrs.Geodetic()),
    (ccrs.Orthographic(0, 90),
     shapely.Polygon([(0, -60), (120, -60), (-120, -60)]), ccrs.Geodetic()),
    (ccrs.Orthographic(0, 90), shapely.box(0, -60, 360, 90),
     ccrs.PlateCarree()),
    (ccrs.LambertAzimuthalEqualArea(), shapely.box(0, -90, 360, -20),
     ccrs.PlateCarree()),
    (ccrs.Stereographic(), shapely.box(0, -30, 360, 30), ccrs.PlateCarree()),
], ids=['cap', 'ring', 'box', 'LAEA', 'Stereographic'])
def test_polygon_all_the_way_round_in_a_view_without_a_seam(
        projection, polygon, src_crs):
    # With no seam in the view, the two ends of a polygon that goes all the
    # way round meet as a line along one meridian and back, and here that
    # line runs through the middle of the map.  It has no width, and the
    # region is filled on both sides of it.  The first three are the whole
    # visible hemisphere, the others the same region as when the polygon's
    # ends are at 180 degrees.
    result = projection.project_geometry(polygon, src_crs)
    assert result.is_valid
    x0, _, x1, _ = polygon.bounds
    turned = shapely.transform(polygon, lambda xy: xy - [x0 + 180, 0])
    expected = projection.project_geometry(turned, src_crs)
    assert expected.area > 0.3 * projection.domain.area
    assert (result.symmetric_difference(expected).area
            < 1e-9 * projection.domain.area)


@pytest.mark.parametrize(('bounds', 'area', 'parts'), [
    ((365, 5, 375, 15), 175, 1),  # Overlap after longitude wrapping.
    ((380, 10, 390, 20), 200, 2),  # A shared point is allowed.
    ((400, 0, 410, 10), 200, 2),  # Disjoint components stay separate.
])
def test_multipolygon_components_after_wrapping(bounds, area, parts):
    source = shapely.MultiPolygon([
        shapely.box(10, 0, 20, 10), shapely.box(*bounds)])
    assert source.is_valid
    projection = ccrs.PlateCarree()
    result = projection.project_geometry(source, projection)
    assert result.geom_type == 'MultiPolygon'
    assert result.is_valid
    assert result.area == area
    assert len(result.geoms) == parts


@pytest.mark.parametrize('projection', [
    ccrs.PlateCarree(180),
    ccrs.LambertConformal(),
    ccrs.AzimuthalEquidistant(),
    ccrs.Robinson(170),
], ids=['PlateCarree180', 'LambertConformal', 'AzEq', 'Robinson170'])
def test_polygon_cut_at_a_seam_across_the_map_is_whole(projection):
    # The cap is cut at the seam of the rotated system, which runs across
    # these maps, so its pieces share an edge there and are joined.
    cap = shapely.Polygon([(-180, 80), (180, 80), (180, 90), (-180, 90)])
    result = projection.project_geometry(cap, ccrs.RotatedPole(177.5, 37.5))
    assert result.is_valid
    assert len(result.geoms) == 1


@pytest.mark.parametrize('projection', [ccrs.PlateCarree(), ccrs.Mercator()],
                         ids=['PlateCarree', 'Mercator'])
def test_vertex_just_inside_the_seam_keeps_its_place(projection):
    # The polygon crosses the seam and comes back to a vertex a few metres
    # short of it, which must not be moved onto the edge of the map.
    tip = (180 - 1e-4, 15)
    polygon = shapely.Polygon([(170, 10), (185, 10), (185, 12), tip,
                               (185, 18), (185, 20), (170, 20)])
    result = projection.project_geometry(polygon, ccrs.PlateCarree())
    xy = projection.transform_point(*tip, ccrs.PlateCarree())
    assert shapely.distance(result.boundary, shapely.Point(xy)) == 0


def test_empty_multipolygon():
    projection = ccrs.PlateCarree()
    result = projection.project_geometry(shapely.MultiPolygon(), projection)
    assert result.geom_type == 'MultiPolygon'
    assert result.is_empty


@pytest.mark.parametrize('src_crs', [ccrs.PlateCarree(), ccrs.Geodetic()],
                         ids=['PlateCarree', 'Geodetic'])
@pytest.mark.parametrize('projection', [
    ccrs.Robinson(), ccrs.Orthographic(), ccrs.RotatedPole(177.5, 37.5),
], ids=['Robinson', 'Orthographic', 'RotatedPole'])
def test_bow_tie_with_no_net_area_is_kept(projection, src_crs):
    # The two halves of a symmetric bow tie are wound opposite ways, so
    # their signed areas cancel.
    bow_tie = shapely.Polygon([(-20, -20), (20, 20), (20, -20), (-20, 20)])
    assert bow_tie.area == 0
    result = projection.project_geometry(bow_tie, src_crs)
    halves = projection.project_geometry(shapely.MultiPolygon([
        [[(-20, -20), (0, 0), (-20, 20)]], [[(20, 20), (0, 0), (20, -20)]],
    ]), src_crs)
    assert result.is_valid
    assert result.area == pytest.approx(halves.area, rel=1e-3)


@pytest.mark.parametrize('src_crs', [ccrs.PlateCarree(), ccrs.Geodetic()],
                         ids=['PlateCarree', 'Geodetic'])
@pytest.mark.parametrize('geometry_type', [shapely.Polygon, shapely.LinearRing])
def test_ring_with_a_vertex_that_is_not_finite(geometry_type, src_crs):
    ring = geometry_type([(0, 0), (10, 0), (np.nan, np.nan), (0, 10)])
    with pytest.raises(ValueError, match='not finite'):
        ccrs.Robinson().project_geometry(ring, src_crs)
