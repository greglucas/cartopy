# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.

import shapely

import cartopy.crs as ccrs
import cartopy.io.shapereader as shpreader


class NaturalEarth:
    """Project a whole Natural Earth layer."""

    params = [
        ('PlateCarree', 'Robinson', 'InterruptedGoodeHomolosine',
         'LambertConformal', 'NorthPolarStereo', 'Orthographic',
         'RotatedPole'),
        ('land', 'ocean', 'coastline'),
        ('110m', '50m'),
    ]
    param_names = ['projection', 'layer', 'resolution']

    def setup(self, projection, layer, resolution):
        reader = shpreader.Reader(shpreader.natural_earth(
            resolution=resolution, category='physical', name=layer))
        self.geometry = shapely.GeometryCollection(list(reader.geometries()))
        central_longitude = 40
        if projection == 'RotatedPole':
            self.projection = ccrs.RotatedPole(177.5, 37.5)
        else:
            self.projection = getattr(ccrs, projection)(central_longitude)
        # The work done once for each projection is timed by FirstUse.
        self.projection.project_geometry(shapely.box(0, 0, 1, 1))

    def time_project(self, projection, layer, resolution):
        self.projection.project_geometry(self.geometry)


class FirstUse:
    """Create a projection and project one small polygon with it."""

    params = ['PlateCarree', 'Robinson', 'InterruptedGoodeHomolosine',
              'LambertConformal', 'NorthPolarStereo', 'Orthographic',
              'Geostationary', 'RotatedPole']
    param_names = ['projection']

    def setup(self, projection):
        self.box = shapely.box(0, 0, 1, 1)

    def time_first_use(self, projection):
        getattr(ccrs, projection)().project_geometry(self.box)
