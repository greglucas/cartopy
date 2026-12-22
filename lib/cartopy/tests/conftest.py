# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
from functools import cache

from packaging.version import parse as parse_version
import pyproj
import pytest
import shapely

import cartopy
import cartopy.io.shapereader as shpreader


_HAS_PYKDTREE = True
_HAS_SCIPY = True

try:
    import pykdtree  # noqa: F401
except ImportError:
    _HAS_PYKDTREE = False

try:
    import scipy  # noqa: F401
except ImportError:
    _HAS_SCIPY = False

requires_scipy = pytest.mark.skipif(
    not _HAS_SCIPY,
    reason="scipy is required")
requires_pykdtree = pytest.mark.skipif(
    not _HAS_PYKDTREE,
    reason="pykdtree is required")
_HAS_PYKDTREE_OR_SCIPY = _HAS_PYKDTREE or _HAS_SCIPY


requires_spilhaus = pytest.mark.skipif(
    parse_version(pyproj.proj_version_str) < parse_version('9.6.0'),
    reason='Spilhaus requires PROJ >= 9.6.0')


def cached_natural_earth(name, resolution, category='physical'):
    """
    Return the geometries of a Natural Earth shapefile already on disk.

    The test is skipped when the file has not been downloaded, so tests that
    use this never touch the network.

    """
    name = f'ne_{resolution}_{name}.shp'
    paths = [cartopy.config[key] / 'shapefiles' / 'natural_earth' / category / name
             for key in ['pre_existing_data_dir', 'data_dir']]
    path = next((path for path in paths if path.exists()), None)
    if path is None:
        pytest.skip(f'Cached Natural Earth {name} is unavailable')
    reader = shpreader.Reader(path)
    try:
        return list(reader.geometries())
    finally:
        reader.close()


@cache
def cached_natural_earth_union(name, resolution):
    """The union of a cached physical Natural Earth layer, prepared."""
    geometry = shapely.union_all(cached_natural_earth(name, resolution))
    shapely.prepare(geometry)
    return geometry


def pytest_addoption(parser):
    parser.addoption('--run-slow', action='store_true', default=False,
                     help='run tests marked as slow')


def pytest_configure(config):
    # Register additional markers.
    config.addinivalue_line('markers',
                            'natural_earth: mark tests that use Natural Earth '
                            'data, and the network, if not cached.')
    config.addinivalue_line('markers',
                            'network: mark tests that use the network.')
    config.addinivalue_line('markers',
                            'slow: mark slow tests, which only run with '
                            '--run-slow.')


def pytest_collection_modifyitems(config, items):
    if config.getoption('--run-slow'):
        return
    skip_slow = pytest.mark.skip(reason='slow test, use --run-slow to run')
    for item in items:
        if 'slow' in item.keywords:
            item.add_marker(skip_slow)
