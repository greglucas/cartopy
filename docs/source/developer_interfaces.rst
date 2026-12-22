.. _cartopy_developer_interfaces:

Cartopy developer interfaces
============================

Cartopy exposes several interfaces to help make it easier to add new
functionality quickly and easily.

..
    Feature API
    -----------
    TODO

    Image API
    ---------
    TODO


Data/Download API
-----------------

In order to keep the size of a cartopy release low, the majority of data is
not included as standard. This means that, when developing new features, it is
often necessary to provide interfaces which can acquire data from external
sources (normally via HTTP). The :class:`~cartopy.io.Downloader` class
has been designed to make this process as easy as possible for developers to
extend, whilst still making it possible for users to configure in their own
way.


An example of specialising this class can be found in
:mod:`cartopy.io.shapereader.NEShpDownloader` which enables the downloading of
zipped shapefiles from the `<https://www.naturalearthdata.com>`_ website. All
known subclasses of :class:`~cartopy.io.Downloader` are listed below for
reference:

   * :class:`cartopy.io.shapereader.NEShpDownloader`
   * :class:`cartopy.io.srtm.SRTMDownloader`


Raster images
-------------

The abstraction between retrieval and visualisation of raster data means
that the :class:`cartopy.io.RasterSource` class exists to retrieve an image
(given sufficient context of projection, extent, resolution etc.) while in the
matplotlib interface the
:class:`cartopy.mpl.slippy_image_artist.SlippyImageArtist`
class feeds the appropriate information to the
:class:`~cartopy.io.RasterSource` and visualises it on a map.
The orchestration in Matplotlib is made more convenient
to the user of a :class:`~cartopy.mpl.geoaxes.GeoAxes` through the
:class:`~cartopy.mpl.geoaxes.GeoAxes.add_raster` method. Anything which exposes
the ``validate_projection`` and ``fetch_raster`` methods in the form described
in :class:`~cartopy.io.RasterSource` can be used as a slippy maps source in
this way.


.. currentmodule:: cartopy.mpl.slippy_image_artist

The :class:`SlippyImageArtist` class
provides panning and zooming of image sources which are able to
re-retrieve data (such as that from a web service) for efficient and
interactive visualisation. Generally the SlippyImageArtist is a developer's
interface, with users often creating a
:class:`SlippyImageArtist` instance through
the GeoAxes' :meth:`~cartopy.mpl.geoaxes.GeoAxes.add_raster` method.


.. _cartopy_geometry_projection:

Projecting geometry
-------------------

:meth:`cartopy.crs.Projection.project_geometry` takes a shapely geometry in
a source coordinate system and returns it in a projection's coordinates. It
is what draws every feature, patch and line on a map. This section walks
through how it works, using Natural Earth land and coastlines so that you
can see where each piece ends up.

Projecting each vertex on its own is not enough. On the Robinson map below,
centred on 180°, the map's left and right edges are both the 0° meridian.
Afro-Eurasia is the one land polygon that crosses that meridian. Projected
vertex by vertex, its edges that cross 0° are drawn straight across the
whole map:

.. plot::

   import matplotlib.pyplot as plt
   import numpy as np
   import shapely

   import cartopy.crs as ccrs
   import cartopy.feature as cfeature

   pc = ccrs.PlateCarree()
   robinson = ccrs.Robinson(central_longitude=180)
   land = shapely.get_parts(list(cfeature.LAND.with_scale('110m').geometries()))
   afro_eurasia = max(land, key=lambda polygon: polygon.area)

   fig = plt.figure(figsize=(10, 3.2))
   ax = fig.add_subplot(1, 2, 1, projection=robinson)
   ax.set_global()
   ax.coastlines(color='0.6', linewidth=0.5)
   xy = robinson.transform_points(pc, *np.asarray(afro_eurasia.exterior.coords).T)
   ax.fill(xy[:, 0], xy[:, 1], transform=ax.transData, color='tab:red', alpha=0.4)
   ax.set_title('Each vertex projected on its own')

   ax = fig.add_subplot(1, 2, 2, projection=robinson)
   ax.set_global()
   ax.coastlines(color='0.6', linewidth=0.5)
   ax.add_geometries([afro_eurasia], pc, color='tab:green', alpha=0.4)
   ax.set_title('project_geometry')
   fig.tight_layout()

``project_geometry`` gets this right in three steps:

1. Work out the **clip region**: the part of the source plane that the
   projection draws, and the seams it is cut along.
2. **Clip** the geometry to the clip region, in the source plane, so every
   piece lies where the projection is continuous.
3. **Project** each clipped piece edge by edge. An edge along the clip
   region's outline is drawn along the map's edge. Every other edge is
   **resampled**: its vertices are projected and points are added wherever
   a straight edge in the source becomes a curve on the map.

Points skip all of this and are simply transformed.


Step 1: the clip region
^^^^^^^^^^^^^^^^^^^^^^^

A projection draws only part of the globe, and it draws that part with cuts:
the seam of a cylindrical map, the horizon of a view from space, the
interruptions of a Goode homolosine. The clip region is that part, described
in the source plane. Its outline is what the map's boundary is the image of,
so a cut such as the seam is part of the outline, drawn once on each side of
the map.

Here are three clip regions in longitude and latitude, with the outline in
red, next to the maps they draw:

.. plot::

   import matplotlib.pyplot as plt
   import numpy as np
   import shapely

   import cartopy.crs as ccrs
   import cartopy.feature as cfeature
   from cartopy._clip_region import clip_region_for

   pc = ccrs.PlateCarree()
   coast = list(cfeature.COASTLINE.with_scale('110m').geometries())
   cases = [
       ('Robinson, centred on 180°: the seam at 0°',
        ccrs.Robinson(central_longitude=180)),
       ('Orthographic: the horizon',
        ccrs.Orthographic(central_longitude=-40, central_latitude=25)),
       ('Interrupted Goode homolosine: the interruptions',
        ccrs.InterruptedGoodeHomolosine()),
   ]

   fig = plt.figure(figsize=(10, 9))
   for row, (title, projection) in enumerate(cases):
       region = clip_region_for(projection, pc)
       ax = fig.add_subplot(3, 2, 2 * row + 1)
       for line in coast:
           ax.plot(*line.xy, color='0.6', linewidth=0.5)
       for face in region.faces:
           ax.fill(*face.polygon.exterior.xy, color='tab:blue', alpha=0.15)
           ax.plot(*face.polygon.exterior.xy, color='tab:red', linewidth=1.5)
       ax.set_xlim(-180, 180)
       ax.set_ylim(-90, 90)
       ax.set_aspect('equal')
       ax.set_title(title, fontsize=9)

       ax = fig.add_subplot(3, 2, 2 * row + 2, projection=projection)
       ax.set_global()
       ax.coastlines(color='0.6', linewidth=0.5)
       ax.spines['geo'].set_edgecolor('tab:red')
       ax.spines['geo'].set_linewidth(1.5)
   fig.tight_layout()

* For Robinson centred on 180°, the region is the band from 0° to 360°.
  Its copies one turn away meet it at 0°, which is the seam: the left edge
  of the map on one side and the right edge on the other.
* For the orthographic view, the region is the visible hemisphere, which
  is round on the globe but not in longitude and latitude.
* For the interrupted Goode homolosine, each interruption is a cut: a slit
  in the region, far too narrow to see, whose two sides are drawn as the
  edges of the two lobes it separates.

The region stops a very short way inside every seam, cut and horizon:
about a tenth of a metre on the ground. A point exactly on a seam belongs
to both edges of the map, and the projection may draw it on either, but
every point of the region is on one side of every seam and is drawn in one
place.

Most projections build their boundary as the image of a simple outline in
longitude and latitude in ``Projection._build_boundary``, and hand that
outline to the clip region directly: the whole-globe rectangle for a world
map, a band around the central meridian for a transverse Mercator, the lobes
and interruptions for the Goode homolosine. Projections whose boundary is a
horizon, or a rectangle fitted to one country, find the outline by inverting
their boundary once. Either way the region is built once per projection and
source coordinate system and then reused.

Step 2: clipping
^^^^^^^^^^^^^^^^

The geometry is clipped to the clip region with shapely, in the source
plane. Afro-Eurasia is clipped at the seam of the Robinson map into a
western piece and an eastern piece, and each piece is then projected to its
own side of the map. For the orthographic view, all land beyond the horizon
is removed before anything is projected:

.. plot::

   import matplotlib.pyplot as plt
   import shapely

   import cartopy.crs as ccrs
   import cartopy.feature as cfeature
   from cartopy._clip_region import clip_region_for

   pc = ccrs.PlateCarree()
   coast = list(cfeature.COASTLINE.with_scale('110m').geometries())
   land = shapely.get_parts(list(cfeature.LAND.with_scale('110m').geometries()))
   afro_eurasia = max(land, key=lambda polygon: polygon.area)
   colors = ['tab:orange', 'tab:green', 'tab:purple']
   cases = [
       ('Afro-Eurasia at the seam', ccrs.Robinson(central_longitude=180),
        [afro_eurasia]),
       ('Land at the horizon',
        ccrs.Orthographic(central_longitude=-40, central_latitude=25), land),
   ]

   fig = plt.figure(figsize=(10, 6))
   for row, (title, projection, polygons) in enumerate(cases):
       region = clip_region_for(projection, pc)
       ax = fig.add_subplot(2, 2, 2 * row + 1)
       for line in coast:
           ax.plot(*line.xy, color='0.6', linewidth=0.5)
       for face, color in zip(region.faces, colors):
           ax.plot(*face.polygon.exterior.xy, color='tab:red', linewidth=1)
           for piece in shapely.get_parts(shapely.intersection(
                   polygons, face.polygon)):
               for part in shapely.get_parts(piece):
                   ax.fill(*part.exterior.xy, color=color, alpha=0.6)
       ax.set_xlim(-180, 180)
       ax.set_ylim(-90, 90)
       ax.set_aspect('equal')
       ax.set_title(f'{title}: clipped in the source plane', fontsize=9)

       ax = fig.add_subplot(2, 2, 2 * row + 2, projection=projection)
       ax.set_global()
       ax.coastlines(color='0.6', linewidth=0.5)
       for face, color in zip(region.faces, colors):
           pieces = shapely.intersection(polygons, face.polygon)
           ax.add_geometries(pieces, pc, color=color, alpha=0.6)
       ax.set_title('... and drawn on the map', fontsize=9)
   fig.tight_layout()

A polygon that goes all the way round, such as Antarctica or a band of
latitude, has its two ends on one meridian. When that meridian is not a
seam of the map, as for Antarctica on a map centred on 180° or in a polar
view, the pieces at the two ends meet again on the map. They are joined
there after they have been projected.

Some projections are clipped in a coordinate system of their own, in which
their seam is a straight line. A rotated pole map is clipped in its rotated
longitude and latitude, where its seam is the rotated 180° meridian. The
geometry is moved into that system first, and then clipped against a plain
rectangle. Antarctica is the land the seam of this rotated grid crosses:

.. plot::

   import matplotlib.pyplot as plt
   import numpy as np
   import shapely

   import cartopy.crs as ccrs
   import cartopy.feature as cfeature

   pc = ccrs.PlateCarree()
   rotated_pole = ccrs.RotatedPole(pole_longitude=177.5, pole_latitude=37.5)
   rotated = rotated_pole._built_boundary.clip_crs
   coast = list(cfeature.COASTLINE.with_scale('110m').geometries())
   land = shapely.get_parts(list(cfeature.LAND.with_scale('110m').geometries()))
   antarctica = min(land, key=lambda polygon: polygon.centroid.y)

   fig = plt.figure(figsize=(10, 3.4))
   ax = fig.add_subplot(1, 2, 1)
   for line in coast:
       xy = rotated.transform_points(pc, *np.asarray(line.coords).T)[:, :2]
       # Break the line where it crosses the seam, rather than drawing it
       # across the plane.
       jump = np.abs(np.diff(xy[:, 0])) > 180
       xy = np.insert(xy, np.flatnonzero(jump) + 1, np.nan, axis=0)
       color = 'tab:purple' if line.intersects(antarctica) else '0.6'
       ax.plot(xy[:, 0], xy[:, 1], color=color, linewidth=0.8)
   ax.plot([-180, -180, 180, 180, -180], [-90, 90, 90, -90, -90],
           color='tab:red', linewidth=1.5)
   ax.set_xlim(-185, 185)
   ax.set_ylim(-92, 92)
   ax.set_aspect('equal')
   ax.set_title('Coastlines in rotated longitude and latitude', fontsize=9)

   ax = fig.add_subplot(1, 2, 2, projection=rotated_pole)
   ax.set_global()
   ax.coastlines(color='0.6', linewidth=0.5)
   ax.add_geometries([antarctica], pc, color='tab:purple', alpha=0.6)
   ax.spines['geo'].set_edgecolor('tab:red')
   ax.set_title('Antarctica, drawn at both edges', fontsize=9)
   fig.tight_layout()

A geometry given in geodetic coordinates, whose edges are geodesics, needs
extra care near the outline and the poles:

* Edges are first sampled finely enough near the outline that the clip lands
  in the right place. A straight chord between two vertices can be on the
  other side of a seam from the geodesic it stands for.
* A geodesic that reaches a pole, such as one between points half a turn of
  longitude apart, runs up one meridian, along the pole, and down the other.
  On the source plane the pole is the top or bottom edge.
* The longitude of a vertex at a pole is only a label, so an edge between two
  longitudes of the same pole also runs along the pole.
* A ring through a pole, such as a longitude and latitude box that reaches
  one, is closed through that pole and encloses it whichever way round it
  goes.
* A ring that goes round a pole without reaching it divides the globe into
  two caps, and the one on its left is the inside. An exterior that goes
  eastward encloses the north pole, and one that goes westward the south
  pole. Holes go the other way round.
* A step of a whole turn of longitude, such as from 0° to 360°, runs round a
  parallel when both ends are at the same latitude. Between two different
  latitudes it runs along the meridian.

Moving a geometry into another system and following geodesics both add
vertices, and one routine, ``cartopy._clip_source._follow_curve``, does it
for both. An edge is halved until the points a quarter, a half and three
quarters of the way along the original curve lie within a millionth of
the size of the clip region from the straight edge that stands for it.
This is the test the resampler of step 3 uses, applied before the clip in
the system the geometry is clipped in. The resampler applies it after the
clip, on the map.

Step 3: projecting each piece
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A clipped piece has two kinds of edge, and each is projected its own way.

**Edges inside the region are resampled.** The resampler,
:func:`cartopy._resample.resample`, keeps every vertex and adds points
between them where a straight edge in the source plane curves on the map. An
edge is split until the projected points a quarter, a half and three quarters
of the way along it lie within the projection's ``threshold`` of the chord.
The 45th parallel from 100°W to 20°E is two vertices in longitude and
latitude, and a curve on the orthographic view:

.. plot::

   import matplotlib.pyplot as plt
   import numpy as np

   import cartopy.crs as ccrs
   import cartopy._resample

   pc = ccrs.PlateCarree()
   globe = ccrs.Orthographic(central_longitude=-40, central_latitude=25)
   line = np.array([[-100.0, 45.0], [20.0, 45.0]])
   xy, source = cartopy._resample.resample(line, pc, globe, return_source=True)

   fig = plt.figure(figsize=(10, 3.6))
   ax = fig.add_subplot(1, 2, 1, projection=pc)
   ax.set_extent([-130, 50, 0, 80], crs=pc)
   ax.coastlines(color='0.6', linewidth=0.5)
   ax.plot(*source.T, 'o', color='tab:red', markersize=3, transform=pc)
   ax.plot(*line.T, 'o-', color='tab:blue', transform=pc)
   ax.set_title('Source: two vertices, points added in red', fontsize=9)

   ax = fig.add_subplot(1, 2, 2, projection=globe)
   ax.set_global()
   ax.coastlines(color='0.6', linewidth=0.5)
   ax.plot(*xy.T, 'o', color='tab:red', markersize=3, transform=ax.transData)
   ax.plot(*xy[[0, -1]].T, 'o', color='tab:blue', transform=ax.transData)
   ax.plot(*xy.T, color='tab:blue', transform=ax.transData)
   ax.set_title(f'Map: {len(xy) - 2} points added along the curve', fontsize=9)
   fig.tight_layout()

If part of an edge cannot be resolved, for instance because it runs to a
point the projection cannot compute, the resampler leaves a gap there and
warns, rather than joining the two sides with a straight line.

**Edges along a seam are drawn along the map's edge.** A clipped piece
ends just inside the seam, so each of its vertices there is projected as
it is. Its image is then moved on by the little the region stops short
by, which is measured by projecting one more point as far again inside,
and put on the nearest point of the map's boundary. An edge between two
such vertices is drawn along the boundary itself, with the boundary's own
vertices. This keeps land clipped at the horizon flush with the edge
of the globe, and each half of Greenland, which the northern interruption of
the Goode homolosine runs through, on its own lobe. The edges drawn along the
boundary are in red:

.. plot::

   import matplotlib.pyplot as plt
   import shapely

   import cartopy.crs as ccrs
   import cartopy.feature as cfeature

   pc = ccrs.PlateCarree()
   land = shapely.get_parts(list(cfeature.LAND.with_scale('110m').geometries()))
   greenland = max((polygon for polygon in land
                    if polygon.intersects(shapely.Point(-40, 72))),
                   key=lambda polygon: polygon.area)
   cases = [
       ('Land clipped at the horizon',
        ccrs.Orthographic(central_longitude=-40, central_latitude=25), land),
       ('Greenland at the interruption', ccrs.InterruptedGoodeHomolosine(),
        [greenland]),
   ]

   fig = plt.figure(figsize=(10, 4.4))
   for column, (title, projection, polygons) in enumerate(cases):
       ax = fig.add_subplot(1, 2, column + 1, projection=projection)
       ax.coastlines(color='0.6', linewidth=0.5)
       ax.spines['geo'].set_edgecolor('0.7')
       drawn = shapely.union_all(
           [projection.project_geometry(polygon, pc) for polygon in polygons])
       ax.add_geometries([drawn], projection, color='tab:green', alpha=0.5)
       # The edges of the drawn land that lie on the map's boundary.
       tolerance = 1e-6 * (projection.x_limits[1] - projection.x_limits[0])
       on_edge = shapely.intersection(drawn.boundary,
                                      projection.boundary.buffer(tolerance))
       ax.add_geometries([on_edge], projection, facecolor='none',
                         edgecolor='tab:red', linewidth=3, zorder=3)
       if column == 1:
           x0, y0, x1, y1 = drawn.buffer(5e5).bounds
           ax.set_extent([x0, x1, y0, y1], crs=projection)
       else:
           ax.set_global()
       ax.set_title(title, fontsize=9)
   fig.tight_layout()


Where the code lives
^^^^^^^^^^^^^^^^^^^^

These modules are internal, and their names and behaviour can change
without notice:

* ``cartopy._boundary``: what a projection's boundary is built from, and
  the helpers that build it.
* ``cartopy._clip_region``: step 1, the clip region of a projection and a
  source coordinate system.
* ``cartopy._clip_source``: the start of step 2, which moves a geometry
  into the system it is clipped in, puts it on the source plane, and adds
  the vertices that keep its edges on their original curves there.
* ``cartopy._clip``: the rest of steps 2 and 3, including drawing along
  the map's edge, and putting the projected pieces back together into
  lines and polygons.  ``project_geometries`` is what
  ``project_geometry`` calls for a list of geometries.  It projects them
  together, sharing the fixed cost of each step between them, and gives
  each the result it would have on its own.  Drawing a feature uses it.
* ``cartopy._resample``: the resampling of step 3.
* ``cartopy._clip_crs``: the coordinate systems a few projections are
  clipped in instead of longitude and latitude.

The tests that check the whole process against an independent answer,
whether each point of the map should be inside the projected geometry, are
in ``lib/cartopy/tests/test_clip_region_features.py``.
