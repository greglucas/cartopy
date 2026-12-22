# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
"""
Drawing skips a geometry whose projected ring cannot be assembled, warns
once, and keeps the other geometries. ``project_geometry`` stays strict.
"""

import warnings

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pytest
import shapely

from cartopy._clip import UnassembledRingError, _clean_projected
import cartopy.crs as ccrs


SKIP_MESSAGE = 'could not be projected'


def _box(x0, y0, size=10):
    return shapely.box(x0, y0, x0 + size, y0 + size)


@pytest.fixture
def failing_projection(monkeypatch):
    """
    A Robinson projection whose ``project_geometry`` raises
    `UnassembledRingError` for any geometry that touches the bad box.
    """
    bad = _box(100, 20)
    original = ccrs.Robinson.project_geometry

    def project_geometry(self, geometry, src_crs=None):
        if geometry.intersects(bad):
            raise UnassembledRingError('forced failure')
        return original(self, geometry, src_crs)

    monkeypatch.setattr(ccrs.Robinson, 'project_geometry', project_geometry)
    return ccrs.Robinson(), bad


def _skip_warnings(record):
    return [w for w in record if SKIP_MESSAGE in str(w.message)]


def test_exception_is_a_value_error():
    assert issubclass(UnassembledRingError, ValueError)
    ring = np.array([[0, 0], [1, 0], [np.nan, np.nan], [0, 1], [0, 0]])
    with pytest.raises(UnassembledRingError):
        _clean_projected(ring, 3)


def test_add_geometries_skips_failed_geometry(failing_projection):
    proj, bad = failing_projection
    good = [_box(-100, -20), _box(0, 0)]
    geoms = [good[0], bad, good[1]]

    # The projection itself stays strict.
    with pytest.raises(UnassembledRingError):
        proj.project_geometry(bad, ccrs.PlateCarree())

    fig = plt.figure()
    ax = fig.add_subplot(projection=proj)
    artist = ax.add_geometries(geoms, ccrs.PlateCarree(),
                               array=np.arange(len(geoms)))
    with warnings.catch_warnings(record=True) as record:
        warnings.simplefilter('always')
        fig.canvas.draw()
    skipped = _skip_warnings(record)
    assert len(skipped) == 1
    assert '(100, 20, 110, 30)' in str(skipped[0].message)
    assert issubclass(skipped[0].category, UserWarning)

    # One path per geometry keeps the array mapping aligned; only the
    # failing geometry is empty.
    paths = artist.get_paths()
    assert [len(p.vertices) > 0 for p in paths] == [True, False, True]

    # The failure is cached, so later draws do not warn again.
    with warnings.catch_warnings(record=True) as record:
        warnings.simplefilter('always')
        fig.canvas.draw()
    assert _skip_warnings(record) == []
    plt.close(fig)


def test_multipart_geometry_keeps_good_parts(failing_projection):
    proj, bad = failing_projection
    multi = shapely.MultiPolygon([_box(-100, -20), bad, _box(0, 0)])

    fig = plt.figure()
    ax = fig.add_subplot(projection=proj)
    artist = ax.add_geometries([multi], ccrs.PlateCarree())
    with warnings.catch_warnings(record=True) as record:
        warnings.simplefilter('always')
        fig.canvas.draw()
    assert len(_skip_warnings(record)) == 1

    (path,) = artist.get_paths()
    expected = shapely.union_all([
        proj.project_geometry(_box(-100, -20), ccrs.PlateCarree()),
        proj.project_geometry(_box(0, 0), ccrs.PlateCarree())])
    np.testing.assert_allclose(path.get_extents().extents, expected.bounds)
    plt.close(fig)


def test_transformed_patch_skips_failed_geometry(failing_projection):
    proj, bad = failing_projection
    fig = plt.figure()
    ax = fig.add_subplot(projection=proj)
    ax.set_global()
    # Adding a patch already transforms its path for autoscaling, so the
    # warning can come from there rather than from the draw.
    with warnings.catch_warnings(record=True) as record:
        warnings.simplefilter('always')
        good = ax.add_patch(mpatches.Rectangle(
            (-100, -20), 10, 10, transform=ccrs.PlateCarree()))
        failed = ax.add_patch(mpatches.Rectangle(
            (100, 20), 10, 10, transform=ccrs.PlateCarree()))
        fig.canvas.draw()
    assert len(_skip_warnings(record)) == 1

    def drawn_vertices(patch):
        transform = patch.get_transform() - ax.transData
        return transform.transform_path(patch.get_path()).vertices

    assert len(drawn_vertices(good)) > 0
    with pytest.warns(UserWarning, match=SKIP_MESSAGE):
        assert len(drawn_vertices(failed)) == 0
    plt.close(fig)


@pytest.mark.parametrize('error', [ValueError, RuntimeError])
def test_other_errors_are_not_swallowed(monkeypatch, error):
    def project_geometry(self, geometry, src_crs=None):
        raise error('unrelated')

    monkeypatch.setattr(ccrs.Robinson, 'project_geometry', project_geometry)
    fig = plt.figure()
    ax = fig.add_subplot(projection=ccrs.Robinson())
    ax.add_geometries([_box(0, 0)], ccrs.PlateCarree())
    with pytest.raises(error, match='unrelated'):
        fig.canvas.draw()
    plt.close(fig)


def test_geometries_are_projected_together(monkeypatch):
    from cartopy import _clip
    import cartopy.mpl.path as cpath

    calls = []
    original = _clip.project_geometries

    def project_geometries(geoms, src_crs, projection):
        calls.append(len(geoms))
        return original(geoms, src_crs, projection)

    monkeypatch.setattr(_clip, 'project_geometries', project_geometries)
    geoms = [_box(-100, -20), _box(0, 0), _box(100, 20)]
    fig = plt.figure()
    ax = fig.add_subplot(projection=ccrs.Robinson())
    artist = ax.add_geometries(geoms, ccrs.PlateCarree())
    fig.canvas.draw()
    fig.canvas.draw()
    # One call for all three, and none once their paths are cached.
    assert calls == [3]
    proj = ax.projection
    for geom, path in zip(geoms, artist.get_paths()):
        alone = proj.project_geometry(geom, ccrs.PlateCarree())
        np.testing.assert_array_equal(
            path.vertices, cpath.shapely_to_path(alone).vertices)
    plt.close(fig)


def test_one_failure_among_geometries_projected_together(monkeypatch):
    # When the geometries cannot all be projected in one go they are
    # projected one by one, and only the failing one is dropped.
    from cartopy import _clip_source

    bad = _box(100, 20)
    original = _clip_source._normalise_polygon

    def normalise(polygon, *args):
        if polygon.equals(bad):
            raise UnassembledRingError('forced failure')
        return original(polygon, *args)

    monkeypatch.setattr(_clip_source, '_normalise_polygon', normalise)
    geoms = [_box(-100, -20), bad, _box(0, 0)]
    fig = plt.figure()
    ax = fig.add_subplot(projection=ccrs.Robinson())
    artist = ax.add_geometries(geoms, ccrs.PlateCarree())
    with warnings.catch_warnings(record=True) as record:
        warnings.simplefilter('always')
        fig.canvas.draw()
    assert len(_skip_warnings(record)) == 1
    sizes = [len(path.vertices) for path in artist.get_paths()]
    assert sizes[1] == 0 and sizes[0] > 0 and sizes[2] > 0
    plt.close(fig)


def test_polygon_with_a_vertex_that_is_not_finite_is_skipped():
    fig = plt.figure()
    ax = fig.add_subplot(projection=ccrs.Robinson())
    ax.set_global()
    bad = shapely.Polygon([(0, 0), (10, 0), (np.nan, np.nan), (0, 10)])
    artist = ax.add_geometries([bad, _box(-100, -20)], ccrs.PlateCarree())
    ax.fill([0, 10, np.nan, 0], [0, 0, np.nan, 10],
            transform=ccrs.PlateCarree())
    with pytest.warns(UserWarning, match=SKIP_MESSAGE):
        fig.canvas.draw()
    assert [len(path.vertices) > 0 for path in artist.get_paths()] == [
        False, True]
