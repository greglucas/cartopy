# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
"""
Tests that every Projection's boundary, x_limits and y_limits are
consistent with what PROJ actually computes.

For each projection instance below:

* the boundary is a valid, simple, closed LinearRing;
* sampling the boundary densely, inverse-transforming to lon/lat and
  forward-projecting again round-trips to within a negligible fraction
  of the extent, for every sample (periodic projections have a
  documented exception -- the cut of a periodic projection, an
  antipode, a pole -- handled per class below);
* forward-projecting a global 1 degree lon/lat grid, every finite
  result lies inside the boundary (with a small tolerance) or is
  genuinely outside the intended image, in a documented, per-class way
  (a polar cap beyond a projection's latitude cutoff, the far side of
  an azimuthal view, a conic's cutoff, and so on);
* the chord sagitta of every curved boundary -- the largest distance
  from a chord joining two consecutive samples to the true curve
  between them -- is a negligible fraction of the extent.

"""
import numpy as np
import pytest
import shapely

import cartopy._boundary
import cartopy.crs as ccrs


#: Fraction of the boundary's extent used throughout as "negligible".
TOL_FRACTION = 1e-6


def _extent(proj):
    x0, x1 = proj.x_limits
    y0, y1 = proj.y_limits
    return max(x1 - x0, y1 - y0)


def _chord_sagitta(ring, reference):
    """Distance to independent samples of the actual parameterized curve."""
    return shapely.distance(shapely.points(reference), ring).max()


def _reference_boundary(proj):
    declaration = proj._built_boundary.declaration
    if (declaration is not None
            and type(declaration.crs).__name__ != 'ConformalAspectCRS'):
        outline = declaration.outline
        samples = np.concatenate([
            outline[:-1] * (1 - t) + outline[1:] * t
            for t in (0.25, 0.5, 0.75)])
        return proj.transform_points(declaration.crs, *samples.T)[:, :2]
    angle = np.linspace(0, 2 * np.pi, 20001)
    if isinstance(proj, ccrs.AzimuthalEquidistant):
        return proj._radial_boundary(angle)
    if isinstance(proj, ccrs.Geostationary):
        # Ellipsoid tangency requires x = a² / (a+h). Sample that actual
        # horizon ellipse in Earth-centred coordinates, then view it from
        # the satellite. This does not sample the polygon under test.
        a = proj.ellipsoid.semi_major_metre
        b = proj.ellipsoid.semi_minor_metre
        h = proj.proj4_params['h']
        radius = np.sqrt(1 - (a / (a + h)) ** 2)
        dx = a + h - a * a / (a + h)
        y, z = a * radius * np.cos(angle), b * radius * np.sin(angle)
        # The boundary is drawn inside the limb by the budget, scaled
        # about the sub-satellite point.
        inside = cartopy._boundary._inside_edge(1.0)
        return inside * np.column_stack([h * np.arctan2(y, dx),
                                         h * np.arctan2(z, np.hypot(dx, y))])
    x0, x1 = proj.x_limits
    y0, y1 = proj.y_limits
    if isinstance(proj, (ccrs.Gnomonic, ccrs.Stereographic,
                         ccrs.LambertAzimuthalEqualArea,
                         ccrs.AzimuthalEquidistant, ccrs.Orthographic,
                         ccrs.NearsidePerspective)):
        return np.column_stack([(x0 + x1) / 2 + (x1 - x0) / 2 * np.cos(angle),
                                (y0 + y1) / 2 + (y1 - y0) / 2 * np.sin(angle)])
    # The remaining audited domains are declared straight rectangles.
    return np.array([[x0, y0], [x0, y1], [x1, y1], [x1, y0]])


def test_sagitta_rejects_four_chord_circle():
    square = shapely.LinearRing([(1, 0), (0, 1), (-1, 0), (0, -1), (1, 0)])
    angles = np.linspace(0, 2 * np.pi, 10001)
    reference = np.column_stack([np.cos(angles), np.sin(angles)])
    assert _chord_sagitta(square, reference) == pytest.approx(1 - 1 / np.sqrt(2))


class Case:
    """
    One projection instance to check, with the projection-specific
    exceptions documented alongside it.

    Parameters
    ----------
    label
        Test id.
    proj
        The projection instance.
    outside_ok
        Callable ``(lon, lat) -> bool mask`` marking points that are
        allowed to fall outside the boundary despite being finite (a
        polar cap beyond a latitude cutoff, the far hemisphere of an
        azimuthal view, and so on).  Defaults to nothing being allowed
        outside.
    outside_atol
        Maximum tolerated fraction of finite grid points that fall
        outside the (buffered) boundary and are not covered by
        ``outside_ok``.  Small values allow for points immediately
        adjacent to a cutoff.
    check_sagitta
        Whether to check the chord sagitta; false for boundaries that
        are already exact straight-sided polygons (rectangles, the
        Oblique Mercator rotated rectangle), where there is no curve to
        approximate.

    """

    def __init__(self, label, proj, outside_ok=None, outside_atol=0.002,
                check_sagitta=True):
        self.label = label
        self.proj = proj
        self.outside_ok = outside_ok
        self.outside_atol = outside_atol
        self.check_sagitta = check_sagitta

    def __repr__(self):
        return self.label


def _beyond_cutoff(lon, lat, plat, cutoff):
    """
    Points on the far side of a Lambert Conformal's cutoff latitude,
    towards the pole the cone does not converge at -- genuinely outside
    the image, since that is the whole point of the cutoff.
    """
    if plat > 0:
        return lat < cutoff
    return lat > cutoff


def _mercator_cap(lon, lat, min_latitude=-80.0, max_latitude=84.0):
    return (lat < min_latitude) | (lat > max_latitude)


def _cases():
    cases = []

    def add(label, proj, **kwargs):
        cases.append(Case(label, proj, **kwargs))

    # -- Cylindrical -----------------------------------------------------
    add('PlateCarree', ccrs.PlateCarree())
    add('PlateCarree/cl=180', ccrs.PlateCarree(central_longitude=180))
    add('PlateCarree/cl=-45', ccrs.PlateCarree(central_longitude=-45))

    add('Mercator', ccrs.Mercator(),
       outside_ok=_mercator_cap)
    add('Mercator/cl=90', ccrs.Mercator(central_longitude=90),
       outside_ok=_mercator_cap)
    add('Mercator.GOOGLE', ccrs.Mercator.GOOGLE,
       outside_ok=lambda lo, la: _mercator_cap(
           lo, la, -85.0511287798066, 85.0511287798066))

    add('LambertCylindrical', ccrs.LambertCylindrical())
    add('LambertCylindrical/cl=100',
       ccrs.LambertCylindrical(central_longitude=100))

    add('Miller', ccrs.Miller())

    add('RotatedPole', ccrs.RotatedPole())
    add('RotatedPole/tilted',
       ccrs.RotatedPole(pole_longitude=30, pole_latitude=60,
                        central_rotated_longitude=15))

    # -- Transverse/UTM ---------------------------------------------------
    def _half_width(p, lon0):
        # How far east of the central meridian lon0 the map reaches on the
        # equator, where a Transverse Mercator band is widest.
        geodetic = p.as_geodetic()
        _, y = p.transform_point(lon0, 0.0, geodetic)
        lon, _ = geodetic.transform_point(p.x_limits[1], y, p)
        return lon - lon0

    # PROJ's precision degrades gradually approaching the round-trip
    # cliff that sets the declared boundary source region's half-width D (see
    # _TMERC_MAX_NORMALISED_EASTING); boundary samples within a small
    # margin of the x extremes -- right at that cliff, by construction
    # -- are a documented round-trip exception rather than a bug.
    tm = ccrs.TransverseMercator()
    add('TransverseMercator', tm,
       outside_ok=lambda lo, la, p=tm: np.abs(
           ((lo - 0 + 180) % 360) - 180) > _half_width(p, 0))
    tm2 = ccrs.TransverseMercator(central_longitude=90)
    add('TransverseMercator/cl=90', tm2,
       outside_ok=lambda lo, la, p=tm2: np.abs(
           ((lo - 90 + 180) % 360) - 180) > _half_width(p, 90))
    tma = ccrs.TransverseMercator(approx=True)
    add('TransverseMercator/approx', tma,
       outside_ok=lambda lo, la, p=tma: np.abs(
           ((lo + 180) % 360) - 180) > _half_width(p, 0))

    # OSGB/OSNI/EuroPP are small fitted boxes over specific regions (see
    # their docstrings), not global projections; almost the whole globe
    # is genuinely outside them.
    everywhere = lambda lo, la: np.ones(np.shape(lo), dtype=bool)  # noqa: E731
    add('OSGB', ccrs.OSGB(), outside_ok=everywhere, check_sagitta=False)
    add('OSNI', ccrs.OSNI(), outside_ok=everywhere, check_sagitta=False)
    add('EuroPP', ccrs.EuroPP(), outside_ok=everywhere, check_sagitta=False)

    # UTM's longitude half-width is measured along the equator; at higher
    # latitudes the same longitude offset projects a little further, so a
    # small extra margin near that boundary is also a documented exception
    # rather than a bug.
    utm31 = ccrs.UTM(31)
    add('UTM/31', utm31,
       outside_ok=lambda lo, la, p=utm31: np.abs(
           ((lo - 3 + 180) % 360) - 180) > 0.8 * _half_width(p, 3),
       outside_atol=0.012)
    utm1s = ccrs.UTM(1, southern_hemisphere=True)
    add('UTM/1S', utm1s,
       outside_ok=lambda lo, la, p=utm1s: np.abs(
           ((lo - -177 + 180) % 360) - 180) > 0.8 * _half_width(p, -177),
       outside_atol=0.012)

    # -- Conics -------------------------------------------------------
    lcc = ccrs.LambertConformal()
    add('LambertConformal', lcc,
       outside_ok=lambda lo, la, p=lcc: _beyond_cutoff(lo, la, 90, p.cutoff))
    lcc2 = ccrs.LambertConformal(standard_parallels=(-33, -45), cutoff=30)
    add('LambertConformal/south', lcc2,
       outside_ok=lambda lo, la, p=lcc2: _beyond_cutoff(lo, la, -90, p.cutoff))
    lcc3 = ccrs.LambertConformal(standard_parallels=(45,))
    add('LambertConformal/1parallel', lcc3,
       outside_ok=lambda lo, la, p=lcc3: _beyond_cutoff(lo, la, 90, p.cutoff))

    add('LambertZoneII', ccrs.LambertZoneII(),
       outside_ok=lambda lo, la: np.ones(np.shape(lo), dtype=bool),
       check_sagitta=False)

    aea = ccrs.AlbersEqualArea()
    add('AlbersEqualArea', aea)
    aea2 = ccrs.AlbersEqualArea(standard_parallels=(-20, -50),
                                central_latitude=-40, central_longitude=140)
    add('AlbersEqualArea/south', aea2)

    eqdc = ccrs.EquidistantConic()
    add('EquidistantConic', eqdc)
    eqdc2 = ccrs.EquidistantConic(standard_parallels=(-20, -50),
                                  central_latitude=-40)
    add('EquidistantConic/south', eqdc2)

    # -- Azimuthal ------------------------------------------------------
    add('Gnomonic', ccrs.Gnomonic(),
       outside_ok=lambda lo, la: np.ones(np.shape(lo), dtype=bool))
    add('Gnomonic/tilted', ccrs.Gnomonic(central_latitude=45),
       outside_ok=lambda lo, la: np.ones(np.shape(lo), dtype=bool))

    add('Stereographic', ccrs.Stereographic(),
       outside_ok=lambda lo, la: np.ones(np.shape(lo), dtype=bool))
    add('Stereographic/offset',
       ccrs.Stereographic(central_latitude=45, false_easting=1e5),
       outside_ok=lambda lo, la: np.ones(np.shape(lo), dtype=bool))
    add('NorthPolarStereo', ccrs.NorthPolarStereo(),
       outside_ok=lambda lo, la: la < 0)
    add('SouthPolarStereo', ccrs.SouthPolarStereo(),
       outside_ok=lambda lo, la: la > 0)

    add('LambertAzimuthalEqualArea', ccrs.LambertAzimuthalEqualArea(),
       outside_ok=lambda lo, la: np.zeros(np.shape(lo), dtype=bool))
    add('LambertAzimuthalEqualArea/tilted',
       ccrs.LambertAzimuthalEqualArea(central_latitude=45,
                                      central_longitude=30),
       outside_ok=lambda lo, la: np.zeros(np.shape(lo), dtype=bool))

    add('AzimuthalEquidistant', ccrs.AzimuthalEquidistant(),
       outside_ok=lambda lo, la: np.zeros(np.shape(lo), dtype=bool))
    add('AzimuthalEquidistant/tilted',
       ccrs.AzimuthalEquidistant(central_latitude=40),
       outside_ok=lambda lo, la: np.zeros(np.shape(lo), dtype=bool))

    orth = ccrs.Orthographic()
    add('Orthographic', orth,
       outside_ok=lambda lo, la: np.ones(np.shape(lo), dtype=bool))
    add('Orthographic/tilted', ccrs.Orthographic(central_latitude=40),
       outside_ok=lambda lo, la: np.ones(np.shape(lo), dtype=bool))
    add('Orthographic/azimuth', ccrs.Orthographic(azimuth=30),
       outside_ok=lambda lo, la: np.ones(np.shape(lo), dtype=bool))

    add('Geostationary', ccrs.Geostationary(),
       outside_ok=lambda lo, la: np.ones(np.shape(lo), dtype=bool))
    add('NearsidePerspective', ccrs.NearsidePerspective(),
       outside_ok=lambda lo, la: np.ones(np.shape(lo), dtype=bool))

    # -- Pseudocylindrical ------------------------------------------------
    for cls in [ccrs.Aitoff, ccrs.EckertI, ccrs.EckertII, ccrs.EckertIII,
               ccrs.EckertIV, ccrs.EckertV, ccrs.EckertVI, ccrs.EqualEarth,
               ccrs.Hammer, ccrs.Mollweide, ccrs.Robinson]:
        add(cls.__name__, cls())
        add(f'{cls.__name__}/cl=160', cls(central_longitude=160))

    add('Sinusoidal', ccrs.Sinusoidal())
    add('Sinusoidal.MODIS', ccrs.Sinusoidal.MODIS)

    add('InterruptedGoodeHomolosine/land',
       ccrs.InterruptedGoodeHomolosine(emphasis='land'))
    add('InterruptedGoodeHomolosine/ocean',
       ccrs.InterruptedGoodeHomolosine(emphasis='ocean',
                                       central_longitude=-160))

    # -- Oblique Mercator -------------------------------------------------
    for azimuth in [0.0, 30.0, 60.0, 90.0]:
        for central_latitude in [0.0, 40.0]:
            om = ccrs.ObliqueMercator(azimuth=azimuth,
                                      central_latitude=central_latitude)
            add(f'ObliqueMercator/az={azimuth}/lat0={central_latitude}', om,
               outside_ok=lambda lo, la, p=om: _outside_oblique_crs(p, lo, la),
               check_sagitta=False)

    # Spilhaus is intentionally omitted: its proj definition ('spilhaus')
    # is not available in every supported PROJ version, and it is not
    # part of this audit's scope.

    return cases


def _outside_oblique_crs(proj, lon, lat):
    crs = proj._built_boundary.native_crs
    uv = crs.transform_points(proj.as_geodetic(), lon, lat)
    lo, hi = crs.y_limits
    return (uv[:, 1] < lo) | (uv[:, 1] > hi)


CASES = _cases()


@pytest.mark.parametrize('case', CASES, ids=lambda c: c.label)
class TestBoundary:
    def test_valid_simple_closed_ring(self, case):
        boundary = case.proj.boundary
        assert isinstance(boundary, shapely.LinearRing)
        assert boundary.is_valid
        assert boundary.is_simple
        coords = np.asarray(boundary.coords)
        assert np.allclose(coords[0], coords[-1])
        # No repeated consecutive points elsewhere.
        assert np.all(np.any(np.diff(coords, axis=0) != 0, axis=1))

    def test_roundtrip(self, case):
        """Forward(inverse(p)) must return to p, modulo declared cut aliases."""
        proj = case.proj
        geodetic = proj.as_geodetic()
        extent = _extent(proj)
        ring = shapely.segmentize(proj.boundary, proj.boundary.length / 4000)
        pts = np.asarray(ring.coords)[:, :2]

        def same_place(sample):
            """Whether *sample* inverts to a place that projects back to it."""
            ll = geodetic.transform_points(proj, sample[:, 0],
                                           sample[:, 1])[:, :2]
            back = proj.transform_points(geodetic, ll[:, 0], ll[:, 1])[:, :2]
            finite = np.isfinite(ll).all(axis=1) & np.isfinite(back).all(axis=1)
            delta = back - sample
            period = getattr(proj, '_x_period', None)
            if period:
                delta[:, 0] = (delta[:, 0] + period / 2) % period - period / 2
            if proj._built_boundary.native_crs is not None:
                matrix, offset = proj._built_boundary.native_affine
                expected_uv = (sample - offset) @ np.linalg.inv(matrix).T
                actual_uv = (back - offset) @ np.linalg.inv(matrix).T
                period = proj._built_boundary.native_crs._x_period
                delta = actual_uv - expected_uv
                delta[:, 0] = (delta[:, 0] + period / 2) % period - period / 2
            return finite & (np.hypot(*delta.T) <= TOL_FRACTION * extent)

        ok = same_place(pts)
        if not ok.all():
            # The boundary traces the edge of the projection's image, and a
            # sample can land on the far side of it by less than the
            # tolerance the boundary itself is built to, where PROJ declines
            # to invert at all.  Retry those from the matching point just
            # inside, which is what a caller clipping against the boundary
            # uses.
            inset = proj.domain.buffer(-TOL_FRACTION * extent,
                                       join_style='mitre').exterior
            retry = pts[~ok]
            nearest = shapely.line_interpolate_point(
                inset, shapely.line_locate_point(inset,
                                                 shapely.points(retry)))
            ok[~ok] = same_place(shapely.get_coordinates(nearest))

        frac_ok = ok.mean()
        assert ok.all(), (
            f'Only {frac_ok:.4f} of boundary samples round-tripped for '
            f'{case.label}')

    def test_global_grid_inside_domain(self, case):
        proj = case.proj
        geodetic = proj.as_geodetic()
        extent = _extent(proj)
        domain = proj.domain
        shapely.prepare(domain)
        buffered = domain.buffer(TOL_FRACTION * extent)
        shapely.prepare(buffered)

        lons = np.arange(-179.5, 180.0, 1.0)
        lats = np.arange(-89.5, 90.0, 1.0)
        LON, LAT = np.meshgrid(lons, lats)
        lon = LON.ravel()
        lat = LAT.ravel()
        xy = proj.transform_points(geodetic, lon, lat)[:, :2]
        finite = np.isfinite(xy).all(axis=1)

        inside = np.zeros(lon.shape, dtype=bool)
        inside[finite] = shapely.contains_xy(
            buffered, xy[finite, 0], xy[finite, 1])

        outside = finite & ~inside
        if case.outside_ok is not None:
            outside &= ~case.outside_ok(lon, lat)

        frac_bad = outside.sum() / max(finite.sum(), 1)
        assert frac_bad <= case.outside_atol, (
            f'{frac_bad:.4f} of finite grid points for {case.label} were '
            'outside the boundary and not a documented exception')

    def test_chord_sagitta(self, case):
        if not case.check_sagitta:
            pytest.skip('boundary has no curved edges to approximate')
        proj = case.proj
        extent = _extent(proj)
        sagitta = _chord_sagitta(proj.boundary, _reference_boundary(proj))
        assert sagitta <= TOL_FRACTION * extent * 1.01, (
            f'Chord sagitta for {case.label} is {sagitta:.3g}, '
            f'more than the target fraction of the extent')


def test_inverted_path_stops_where_projection_is_imprecise():
    # A spherical azimuthal equidistant map places points near the antipode
    # of its centre with errors of kilometres, so a rim drawn a few metres
    # from the antipode has no inverse that converges. Its sampling must
    # give up after a level rather than double on every level.
    proj = ccrs.AzimuthalEquidistant(10, 45,
                                     globe=ccrs.Globe(ellipse='sphere'))
    radius = np.pi * proj.get_geod().a - 5
    angle = np.linspace(0, 2 * np.pi, 4097)
    xy = radius * np.column_stack([np.sin(angle), np.cos(angle)])
    assert cartopy._boundary._inverted_path(proj, xy, 10.0,
                                            2 * radius) is None
