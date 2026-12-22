Development version
===================

Geometry projection
-------------------

* Geometry is now clipped to the part of the globe a projection can draw
  before it is projected, and edges that run along the map boundary are
  drawn on the boundary itself. Projected polygons and lines are more
  accurate at seams, horizons and interruptions, most visibly for
  Transverse Mercator, Oblique Mercator, Interrupted Goode Homolosine,
  Rotated Pole, Spilhaus and the azimuthal projections, and a line that
  leaves and re-enters the map keeps every visible piece.
  Geometry within about a tenth of a metre of a seam is drawn on the
  map's edge there.
* Projection boundaries are built to a common accuracy, and some are
  corrected: UTM ``y_limits`` now run from pole to pole, Stereographic
  applies its false easting and northing to the boundary once instead of
  twice, and Transverse Mercator is limited to the region that PROJ inverts
  accurately (a zone around the central meridian with ``approx=True``).
  Domains, automatic extents and rendered images can change slightly.
* ``GeoAxes.set_extent`` with a geodetic or default CRS now uses parallels
  and meridians as the extent edges instead of geodesics, so the extent
  reaches the requested latitudes exactly. For example, the top of a
  Mercator map set to 60°N is now exactly 60°N.
  A full 360° longitude extent also retains the complete polar or azimuthal
  disk when its two edge meridians project to the same location.
* ``Projection.project_geometry`` raises a ``ValueError`` when a projected
  ring cannot be assembled across an interval that could not be resolved.
  When features and patches are drawn, only the failing geometry is
  skipped, and one warning gives the source bounds of what was skipped.
* ``Projection.project_geometry`` also takes a list of geometries and
  returns a list with the result for each. The geometries are projected
  together, which is 1.5 to 3 times faster than one call for each when
  there are many small ones, such as land, lakes, coastlines and rivers.
  Each result is exactly what its geometry gives on its own.
* The geometries of a feature are projected together in this way when the
  feature is first drawn. A projection subclass with its own
  ``project_geometry`` is still asked for each geometry.
* Shapely 2.1 and GEOS 3.11 are now required.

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

Deprecations
------------

* The ``cartopy.trace`` module is deprecated and will be removed in a future
  release. Cartopy no longer uses it.
