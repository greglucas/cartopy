Development version
===================

Geodetic coordinates
--------------------

* ``CRS.as_geodetic`` now gives longitude then latitude in degrees, with
  longitude from Greenwich, for every CRS, while keeping the CRS's datum.
  Before, EPSG and other pyproj-built CRSs could give latitude first or
  other units, for example grads from the Paris meridian for
  ``cartopy.crs.epsg(27572)`` and ``LambertZoneII``. The cursor readout
  and ``set_extent`` without a CRS on those maps now use degrees.
* The cursor readout of a ``RotatedPole`` map now shows the true longitude
  and latitude of the point after its rotated coordinates, as every other
  projection does, instead of the rotated longitude and latitude labelled
  N and E.
* Default gridlines, longitude and latitude tick labels and
  ``GeoAxes.get_extent`` in a geodetic CRS now use the map's own datum for
  EPSG and other pyproj-built projections, the same system the cursor
  readout shows, instead of a default WGS84 globe.
* ``GeoAxes.tissot`` measures its circles on the map's own ellipsoid instead
  of always on WGS84, so on a spherical map they show exactly the
  projection's distortion.
