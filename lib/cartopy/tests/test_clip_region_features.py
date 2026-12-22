# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
"""Independent membership tests for the clip-region pipeline.

These tests use cached Natural Earth data and skip when it is absent.
They compare projected interiors with inverse-transformed source membership,
excluding only points within the declared approximation budgets of boundaries.
"""

from functools import partial

import numpy as np
from packaging.version import parse as parse_version
import pyproj
import pytest
import shapely

import cartopy.crs as ccrs
from cartopy.tests.conftest import cached_natural_earth_union


proj_version = parse_version(pyproj.proj_version_str)


@pytest.fixture(scope='module', params=['land', 'ocean'])
def feature(request):
    return cached_natural_earth_union(request.param, '110m')


def _projection_cases():
    """Projections for the membership matrix, as (id, factory) pairs."""
    cases = [
        (cls.__name__, cls) for cls in [
            ccrs.Aitoff, ccrs.EckertI, ccrs.EckertII, ccrs.EckertIII,
            ccrs.EckertIV, ccrs.EckertV, ccrs.EckertVI, ccrs.EqualEarth,
            ccrs.Gnomonic, ccrs.Hammer, ccrs.LambertConformal,
            ccrs.LambertCylindrical, ccrs.LambertZoneII, ccrs.Miller,
            ccrs.Mollweide, ccrs.NorthPolarStereo, ccrs.Orthographic,
            ccrs.PlateCarree, ccrs.Robinson, ccrs.SouthPolarStereo,
            ccrs.Stereographic, ccrs.AzimuthalEquidistant,
        ]
    ]
    cases += [
        ('PlateCarree_180', partial(ccrs.PlateCarree, central_longitude=180)),
        ('InterruptedGoodeHomolosine',
         partial(ccrs.InterruptedGoodeHomolosine, emphasis='land')),
        ('InterruptedGoodeHomolosine_ocean',
         partial(ccrs.InterruptedGoodeHomolosine, emphasis='ocean')),
        ('Mercator', partial(ccrs.Mercator, min_latitude=-85, max_latitude=85)),
        ('OSGB', partial(ccrs.OSGB, approx=True)),
        ('RotatedPole', partial(ccrs.RotatedPole, pole_latitude=45,
                                pole_longitude=180)),
        ('TransverseMercator', partial(ccrs.TransverseMercator, approx=False)),
        ('ObliqueMercator_default', partial(ccrs.ObliqueMercator, azimuth=0.)),
        ('ObliqueMercator_rotated', partial(ccrs.ObliqueMercator, azimuth=90.,
                                            central_latitude=-22)),
    ]
    if hasattr(ccrs, 'Spilhaus') and proj_version >= parse_version('9.6.0'):
        cases.append(('Spilhaus', ccrs.Spilhaus))
    # Off-centre variants of the azimuthal and perspective families.
    centres = {
        ccrs.Orthographic: [(20, 40), (-100, 30), (179, -60)],
        ccrs.NearsidePerspective: [(20, 40), (-100, 30), (0, 90)],
        ccrs.AzimuthalEquidistant: [(10, 60), (-100, -30), (180, 0)],
        ccrs.LambertAzimuthalEqualArea: [(40, 50), (-100, -30), (180, 0)],
        ccrs.Stereographic: [(20, 40), (-100, -30), (180, 0)],
    }
    for cls, points in centres.items():
        for lon, lat in points:
            cases.append((f'{cls.__name__}_{lon}_{lat}',
                          partial(cls, central_longitude=lon,
                                  central_latitude=lat)))
    return cases


_ALL = ('110m', '50m', '10m')

# These six ran at every resolution before the matrix was widened, so they
# keep doing so by default. Other projections run 50m and 10m only with
# --run-slow.
_ALWAYS_ALL_RESOLUTIONS = {'PlateCarree_180', 'Robinson', 'Mollweide',
                           'Orthographic', 'NorthPolarStereo',
                           'LambertConformal'}


# Guard against hangs. pytest-timeout is not a test dependency, so the mark
# is only applied when the plugin is installed. The thread method is used
# because a hang inside GEOS never returns to the interpreter, so a signal
# based timeout would not fire. The limits allow for a loaded parallel run,
# where a single 10m ocean case can take a few minutes.
try:
    import pytest_timeout  # noqa: F401
except ImportError:
    _TIMEOUTS = {}
else:
    _TIMEOUTS = {resolution: [pytest.mark.timeout(seconds, method='thread')]
                 for resolution, seconds in [('110m', 60), ('50m', 300),
                                             ('10m', 900)]}


def _membership_params():
    params = []
    for case_id, factory in _projection_cases():
        for name in ['land', 'ocean', 'coastline']:
            for resolution in _ALL:
                marks = list(_TIMEOUTS.get(resolution, []))
                if resolution != '110m' and case_id not in _ALWAYS_ALL_RESOLUTIONS:
                    marks.append(pytest.mark.slow)
                params.append(pytest.param(
                    factory, name, resolution, marks=marks,
                    id=f'{case_id}-{name}-{resolution}'))
    return params


def _check_membership(name, geometry, target, source):
    """
    Check a projected feature against inverse-transformed source membership.

    Polygons are sampled on a grid over the target domain. Each sample is
    inverted to the source and its membership in the source geometry is
    compared with its membership in the projected result. Disagreements are
    allowed only within the approximation budgets of either boundary.
    Coastlines are checked by projecting sampled source vertices and
    requiring them to lie on the projected lines.

    """
    result = target.project_geometry(geometry, source)
    assert result.is_valid and not result.is_empty
    shapely.prepare(result)
    if name == 'coastline':
        coords = shapely.get_coordinates(geometry)
        coords = coords[np.linspace(0, len(coords) - 1, 1024, dtype=int)]
        xy = target.transform_points(source, *coords.T)[:, :2]
        finite = np.isfinite(xy).all(axis=1)
        xy = xy[finite]
        inside = shapely.contains_xy(target.domain, *xy.T)
        edge = shapely.dwithin(target.domain.boundary, shapely.points(xy),
                              target.threshold)
        checked = xy[inside & ~edge]
        # A valid but empty sample would otherwise satisfy the all() below.
        assert len(checked), 'no source coastline vertices inside the map'
        assert shapely.dwithin(result, shapely.points(checked),
                               target.threshold).all()
    else:
        x, y = np.meshgrid(np.linspace(*target.x_limits, 67)[1:-1],
                           np.linspace(*target.y_limits, 53)[1:-1])
        xy = np.column_stack([x.ravel(), y.ravel()])
        ll = source.transform_points(target, *xy.T)[:, :2]
        # Drop samples whose inverse does not round trip, since their
        # source membership is not a reliable reference.
        back = target.transform_points(source, *ll.T)[:, :2]
        extent = max(np.ptp(target.x_limits), np.ptp(target.y_limits))
        # Also drop samples at the poles. The 50m land data stops about
        # 0.001 degrees short of the south pole, so a sample there is outside
        # the source polygon although Antarctica covers the pole.
        inside = (np.isfinite(ll).all(axis=1)
                  & (np.hypot(*(back - xy).T) < 1e-6 * extent)
                  & (np.abs(ll[:, 1]) < 89.99)
                  & shapely.contains_xy(target.domain, *xy.T))
        xy, ll = xy[inside], ll[inside]
        truth = shapely.contains_xy(geometry, *ll.T)
        # Both outcomes must be exercised: otherwise a lost or full-map
        # polygon could pass without the comparison testing membership.
        assert truth.any() and (~truth).any(), (
            'the inverse grid must sample both the feature and its complement')
        mismatch = truth != shapely.contains_xy(result, *xy.T)
        near_source = shapely.dwithin(geometry.boundary,
                                      shapely.points(ll[mismatch]), 180e-6)
        near_output = shapely.dwithin(result.boundary,
                                      shapely.points(xy[mismatch]), target.threshold)
        assert np.all(near_source | near_output), (
            f'{np.sum(~(near_source | near_output))} interior points disagree')


# An internal refinement warning on valid input is a clipping bug, so it is
# an error here.
@pytest.mark.filterwarnings(
    'error:Projection refinement limit reached:RuntimeWarning')
@pytest.mark.parametrize('factory, name, resolution', _membership_params())
def test_feature_projection_membership(factory, name, resolution):
    geometry = cached_natural_earth_union(name, resolution)
    _check_membership(name, geometry, factory(), ccrs.PlateCarree())


@pytest.mark.parametrize('centre', [(0, 0), (30, 0), (0, 40), (0, -40),
                                    (120, 60), (-161.07, 54.55), (179, 0)])
@pytest.mark.parametrize('azimuth', [0, 15, 30, 45, 60, 89.999, 90,
                                     105, 120, 135, 150, 180])
@pytest.mark.filterwarnings(
    'error:Projection refinement limit reached:RuntimeWarning')
def test_oblique_feature_interiors(feature, centre, azimuth):
    source = ccrs.PlateCarree()
    target = ccrs.ObliqueMercator(central_longitude=centre[0],
                                 central_latitude=centre[1], azimuth=azimuth)
    result = target.project_geometry(feature, source)
    assert result.is_valid
    crs = target._built_boundary.native_crs
    u, v = np.meshgrid(np.linspace(*crs.x_limits, 103)[1:-1],
                       np.linspace(*crs.y_limits, 79)[1:-1])
    uv = np.column_stack([u.ravel(), v.ravel()])
    matrix, offset = target._built_boundary.native_affine
    xy = uv @ matrix.T + offset
    ll = source.transform_points(crs, *uv.T)[:, :2]
    truth = shapely.contains_xy(feature, *ll.T)
    actual = shapely.contains_xy(result, *xy.T)
    assert truth.any() and (~truth).any(), (
        'the native grid must sample both the feature and its complement')
    mismatch = np.flatnonzero(actual != truth)
    if len(mismatch):
        near_source = shapely.dwithin(feature.boundary,
                                      shapely.points(ll[mismatch]), 180e-6)
        near_output = shapely.dwithin(result.boundary,
                                      shapely.points(xy[mismatch]), target.threshold)
        assert np.all(near_source | near_output), (
            f'{np.sum(~(near_source | near_output))} interior points disagree')
