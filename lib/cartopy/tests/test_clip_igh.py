# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
"""
Clipping against the interruptions of InterruptedGoodeHomolosine.

The declared clip region of an interrupted projection is the whole
longitude range, with each interruption a cut of no width from the pole to
the equator whose two sides are drawn as the edges of the two lobes.
Geometry is split along a cut, or traced along it and back where the cut
does not split it, and each way along it is drawn from its own side.

These tests use cached Natural Earth data and skip when it is absent.
"""

import warnings

import numpy as np
import pytest
import shapely

from cartopy._clip_region import clip_region_for
import cartopy.crs as ccrs
from cartopy.tests.conftest import cached_natural_earth, cached_natural_earth_union


CENTRAL_LONGITUDES = [0, -160, 30, 179]
EMPHASES = ['land', 'ocean']


@pytest.fixture(scope='module', params=[
    (name, resolution) for name in ['land', 'ocean']
    for resolution in ['110m', '50m']])
def polygon_feature(request):
    return cached_natural_earth_union(*request.param)


@pytest.fixture(scope='module')
def coastlines():
    return cached_natural_earth('coastline', '110m')


@pytest.mark.parametrize('emphasis', EMPHASES)
@pytest.mark.parametrize('lon0', CENTRAL_LONGITUDES)
def test_interruptions_are_slits(emphasis, lon0):
    projection = ccrs.InterruptedGoodeHomolosine(central_longitude=lon0,
                                                 emphasis=emphasis)
    interrupted = {'land': [(-40, 1), (80, -1), (-20, -1), (-100, -1)],
                   'ocean': [(-90, 1), (60, 1), (90, -1), (-60, -1)]}
    region = clip_region_for(projection, ccrs.PlateCarree())
    # The faces are whole copies of the longitude range: an interruption
    # takes a slit out of a face, of no area to speak of.
    for face in region.faces:
        assert face.polygon.area == pytest.approx(360 * 180)
    for lon, pole in interrupted[emphasis]:
        lon = lon0 + (lon + 180) % 360 - 180
        # The slit runs from the pole to the equator and no further.
        assert not region.contains_xy(lon, 45 * pole)
        assert region.contains_xy(lon - 1e-3, 45 * pole)
        assert region.contains_xy(lon + 1e-3, 45 * pole)
        assert region.contains_xy(lon, -45 * pole)


@pytest.mark.parametrize('emphasis', EMPHASES)
@pytest.mark.parametrize('lon0', CENTRAL_LONGITUDES)
def test_polygon_features(polygon_feature, emphasis, lon0):
    source = ccrs.PlateCarree()
    target = ccrs.InterruptedGoodeHomolosine(central_longitude=lon0,
                                             emphasis=emphasis)
    with warnings.catch_warnings():
        warnings.simplefilter('error', RuntimeWarning)
        result = target.project_geometry(polygon_feature, source)
    assert result.is_valid and not result.is_empty
    shapely.prepare(result)
    x, y = np.meshgrid(np.linspace(*target.x_limits, 91)[1:-1],
                       np.linspace(*target.y_limits, 47)[1:-1])
    xy = np.column_stack([x.ravel(), y.ravel()])
    ll = source.transform_points(target, *xy.T)[:, :2]
    inside = (np.isfinite(ll).all(axis=1)
              & shapely.contains_xy(target.domain, *xy.T))
    xy, ll = xy[inside], ll[inside]
    truth = shapely.contains_xy(polygon_feature, *ll.T)
    assert truth.any() and (~truth).any()
    mismatch = truth != shapely.contains_xy(result, *xy.T)
    near_source = shapely.dwithin(polygon_feature.boundary,
                                  shapely.points(ll[mismatch]), 180e-6)
    near_output = shapely.dwithin(result.boundary,
                                  shapely.points(xy[mismatch]), target.threshold)
    assert np.all(near_source | near_output), (
        f'{np.sum(~(near_source | near_output))} interior points disagree')


@pytest.mark.parametrize('emphasis', EMPHASES)
@pytest.mark.parametrize('lon0', CENTRAL_LONGITUDES)
def test_coastlines(coastlines, emphasis, lon0):
    source = ccrs.PlateCarree()
    target = ccrs.InterruptedGoodeHomolosine(central_longitude=lon0,
                                             emphasis=emphasis)
    with warnings.catch_warnings():
        warnings.simplefilter('error', RuntimeWarning)
        results = [target.project_geometry(line, source) for line in coastlines]
    lengths = shapely.length(np.concatenate(
        [shapely.get_parts(r) for r in results if not r.is_empty]))
    assert len(lengths), 'no coastline was drawn'
    assert (lengths > 0).all()


@pytest.mark.parametrize('emphasis', EMPHASES)
@pytest.mark.parametrize('polygon, src_crs', [
    (shapely.box(-150, -60, 150, 60), ccrs.PlateCarree()),
    (shapely.Polygon([(-100, 0), (0, -70), (100, 0), (0, 70)]),
     ccrs.PlateCarree()),
    (shapely.Polygon([(-120, -50), (120, -50), (0, 60)]), ccrs.Geodetic()),
])
def test_polygon_across_interruptions_stays_inside_the_map(polygon, src_crs,
                                                           emphasis):
    # One straight edge crosses each interruption at a single point of the
    # cut, and is drawn down one side of the gap and up the other, not
    # straight across it.
    projection = ccrs.InterruptedGoodeHomolosine(emphasis=emphasis)
    result = projection.project_geometry(polygon, src_crs)
    assert result.is_valid and not result.is_empty
    outside = result.difference(projection.domain.buffer(1))
    assert outside.area < 1e-9 * result.area


def test_ocean_feature_draws():
    import matplotlib.pyplot as plt

    import cartopy.feature as cfeature

    cached_natural_earth('ocean', '110m')
    ax = plt.axes(projection=ccrs.InterruptedGoodeHomolosine())
    ax.add_feature(cfeature.OCEAN)
    ax.set_global()
    try:
        ax.figure.canvas.draw()
    finally:
        plt.close(ax.figure)


def test_edge_across_an_interruption_ends_on_both_sides():
    # The top edge of the hole crosses the cut at 40W.  Its two ends reach
    # the cut at one point of the globe, which the map draws twice, once on
    # each side of the gap.
    projection = ccrs.InterruptedGoodeHomolosine()
    domain = projection.domain.buffer(projection.threshold)
    hole = shapely.box(-50, -10, -30, 10)
    result = projection.project_geometry(
        shapely.box(-80, -30, 0, 40).difference(hole), ccrs.PlateCarree())
    assert domain.covers(result)
    ring = shapely.LinearRing([(-40, 10), (-30, -10), (-50, -10)])
    assert domain.covers(projection.project_geometry(ring,
                                                     ccrs.PlateCarree()))
