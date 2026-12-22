# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
"""
Extra functionality that is primarily intended for developers, providing support for
transforming between Shapely geometries and Matplotlib paths.

See also `Shapely Geometric Objects
<https://shapely.readthedocs.io/en/latest/manual.html#geometric-objects>`_
and `Matplotlib Path API <https://matplotlib.org/stable/api/path_api.html>`_.

"""

import warnings

from matplotlib.path import Path
import numpy as np
import shapely

from cartopy._clip import UnassembledRingError
import cartopy.crs


def _ensure_path_closed(path):
    """
    Method to ensure that a path contains only closed sub-paths.

    Parameters
    ----------
    path
        A :class:`matplotlib.path.Path` instance.

    Returns
    -------
    path
        A :class:`matplotlib.path.Path` instance with only closed polygons.

    """
    # Split path into potential sub-paths and close all polygons
    # (explicitly disable path simplification applied in to_polygons)
    should_simplify = path.should_simplify
    try:
        path.should_simplify = False
        polygons = path.to_polygons()
    finally:
        path.should_simplify = should_simplify

    if len(polygons) == 0:
        return Path(np.empty((0, 2)))

    codes, vertices = [], []
    for poly in polygons:
        vertices.extend([poly[0], *poly])
        codes.extend([Path.MOVETO, *[Path.LINETO] * (len(poly) - 1), Path.CLOSEPOLY])

    return Path(vertices, codes)


def _path_segments(path, **kwargs):
    """
    Create an array of vertices and a corresponding array of codes from a
    :class:`matplotlib.path.Path`.

    Parameters
    ----------
    path
        A :class:`matplotlib.path.Path` instance.

    Other Parameters
    ----------------
    kwargs
        See `matplotlib.path.Path.iter_segments` for details of the keyword
        arguments.

    Returns
    -------
    vertices, codes
        A (vertices, codes) tuple, where vertices is a numpy array of
        coordinates, and codes is a numpy array of matplotlib path codes.
        See :class:`matplotlib.path.Path` for information on the types of
        codes and their meanings.

    """
    pth = path.cleaned(**kwargs)
    return pth.vertices[:-1, :], pth.codes[:-1]


def shapely_to_path(shape):
    """
    Create a :class:`matplotlib.path.Path` object that describes a shape.

    Parameters
    ----------
    shape
        One of the following Shapely objects:

        - :class:`shapely.Point`,
        - :class:`shapely.LineString`,
        - :class:`shapely.LinearRing`,
        - :class:`shapely.Polygon`,
        - :class:`shapely.MultiPoint`,
        - :class:`shapely.MultiPolygon`,
        - :class:`shapely.MultiLineString`,
        - :class:`shapely.GeometryCollection`.

    Returns
    -------
    path
        :class:`matplotlib.path.Path`

    """
    if shape.is_empty:
        return Path(np.empty([0, 2]))
    elif isinstance(shape, shapely.LinearRing):
        return Path(shapely.get_coordinates(shape), closed=True)
    elif isinstance(shape, (shapely.LineString, shapely.Point)):
        return Path(shapely.get_coordinates(shape))
    elif isinstance(shape, shapely.Polygon):
        rings = [shape.exterior, *shape.interiors]
        # Shapely rings include the closing duplicate point, so len(ring.coords)
        # gives the number of vertices contributed by each ring.
        counts = np.fromiter((len(ring.coords) for ring in rings), dtype=np.intp,
                             count=len(rings))
        vertices = shapely.get_coordinates(shape)
        codes = np.full(len(vertices), Path.LINETO, dtype=Path.code_type)
        starts = np.cumsum(counts) - counts
        codes[starts] = Path.MOVETO
        codes[starts + counts - 1] = Path.CLOSEPOLY
        return Path(vertices, codes)
    elif isinstance(shape, (shapely.MultiPolygon, shapely.GeometryCollection,
                            shapely.MultiLineString, shapely.MultiPoint)):
        return Path.make_compound_path(*[shapely_to_path(geom) for geom in shape.geoms])
    else:
        raise ValueError(f'Unsupported shape type {type(shape)}.')


def _project_for_drawing(projection, geom, src_crs, skipped):
    """
    Project *geom* for drawing, leaving out the parts that cannot be projected.

    `~cartopy.crs.Projection.project_geometry` raises `UnassembledRingError`
    when a projected ring would have to be joined across a gap. Drawing
    should not fail because of one such geometry, so the failing geometry
    is dropped and its source bounds are appended to *skipped*. A multi-part
    geometry is retried one part at a time, so only the failing parts are
    dropped. Report the skipped bounds with `_warn_skipped`.
    """
    try:
        return projection.project_geometry(geom, src_crs)
    except UnassembledRingError:
        parts = getattr(geom, 'geoms', None)
        if parts is None:
            skipped.append(geom.bounds)
            return shapely.GeometryCollection()
        return shapely.GeometryCollection([
            _project_for_drawing(projection, part, src_crs, skipped)
            for part in parts])


_PROJECT_GEOMETRY = cartopy.crs.Projection.project_geometry


def _project_all_for_drawing(projection, geoms, src_crs, skipped):
    """
    Project each of *geoms* as `_project_for_drawing` does.

    The geometries are projected together, which is much quicker than one
    at a time.  If one of them cannot be projected they are projected one
    by one, so that only the failing parts are dropped.
    """
    # A projection with a project_geometry of its own may not take a list,
    # so it is asked for each geometry.
    own = getattr(projection.project_geometry, '__func__', None)
    if own is _PROJECT_GEOMETRY:
        try:
            return projection.project_geometry(geoms, src_crs)
        except UnassembledRingError:
            pass
    return [_project_for_drawing(projection, geom, src_crs, skipped)
            for geom in geoms]


def _warn_skipped(skipped, projection):
    """Warn once about the geometries that `_project_for_drawing` dropped."""
    if not skipped:
        return
    bounds = ', '.join(
        '({:.6g}, {:.6g}, {:.6g}, {:.6g})'.format(*b) for b in skipped[:5])
    if len(skipped) > 5:
        bounds += f' and {len(skipped) - 5} more'
    warnings.warn(
        f'{len(skipped)} geometry part(s) could not be projected to '
        f'{type(projection).__name__} and were not drawn, because a ring has '
        'a vertex that is not finite or could not be assembled across an '
        'unresolved interval. Source bounds (minx, miny, maxx, maxy): '
        f'{bounds}.')


def path_to_shapely(path):
    """
    Create a Shapely geometric object from a :class:`matplotlib.path.Path`.

    Parameters
    ----------
    path
        A :class:`matplotlib.path.Path` instance.

    Returns
    -------
    Geometry
        One of the following Shapely objects:

        - :class:`shapely.Polygon`,
        - :class:`shapely.LineString`
        - :class:`shapely.Point`,
        - :class:`shapely.MultiPolygon`
        - :class:`shapely.MultiLineString`
        - :class:`shapely.MultiPoint`
        - :class:`shapely.GeometryCollection`.

    """
    # Convert path into numpy array of vertices (and associated codes)
    path_verts, path_codes = _path_segments(path, curves=False)

    # Split into subarrays such that each subarray consists of connected
    # line segments based on the start of each one being marked by a
    # matplotlib MOVETO code.
    verts_split_inds = np.where(path_codes == Path.MOVETO)[0]
    verts_split = np.split(path_verts, verts_split_inds)
    codes_split = np.split(path_codes, verts_split_inds)

    # Iterate through the vertices generating a list of
    # (external_poly, [internal_polygons]) tuples for the polygons and separate
    # lists for linestrings and points.
    points = []
    linestrings = []
    polygon_bits = []
    for path_verts, path_codes in zip(verts_split, codes_split):
        if len(path_verts) == 0:
            continue

        if path_codes[-1] == Path.CLOSEPOLY:
            path_verts[-1, :] = path_verts[0, :]

        verts_same_as_first = np.isclose(path_verts[0, :], path_verts[1:, :],
                                         rtol=1e-10, atol=1e-13)
        verts_same_as_first = np.logical_and.reduce(verts_same_as_first,
                                                    axis=1)

        if all(verts_same_as_first):
            points.append(shapely.Point(path_verts[0, :]))
        elif not (path_verts.shape[0] >= 4 and path_codes[-1] == Path.CLOSEPOLY):
            linestrings.append(shapely.LineString(path_verts))
        else:
            geom = shapely.Polygon(path_verts[:-1, :])
            # If geom is a Polygon and is contained within the last geom in
            # polygon_bits, it usually needs to be an interior to that geom (e.g. a
            # lake within a land mass).  Sometimes there is a further geom within
            # this interior (e.g. an island in a lake, or some instances of
            # contours).  This needs to be a new external geom in polygon_bits.
            if (len(polygon_bits) > 0 and polygon_bits[-1][0].contains(geom.exterior)):
                if any(internal.contains(geom) for internal in polygon_bits[-1][1]):
                    polygon_bits.append((geom, []))
                else:
                    polygon_bits[-1][1].append(geom)
            else:
                polygon_bits.append((geom, []))

    # Convert each (external_polygon, [internal_polygons]) pair into a
    # a shapely Polygon that encapsulates the internal polygons.
    polygons = []
    for external_poly, internal_polys in polygon_bits:
        if internal_polys:
            exteriors = [geom.exterior for geom in internal_polys]
            geom = shapely.Polygon(external_poly.exterior, exteriors)
        else:
            geom = external_poly

        polygons.append(geom)

    # Remove any zero area Polygons
    def not_zero_poly(geom):
        return (not geom.is_empty and geom.area != 0)

    polygons = list(filter(not_zero_poly, polygons))

    # Figure out what type of object to return
    if not polygons:
        if not linestrings:
            if not points:
                # No geometries.  Return an empty point
                return shapely.Point()
            elif len(points) > 1:
                return shapely.MultiPoint(points)
            else:
                return points[0]
        elif not points:
            if len(linestrings) > 1:
                return shapely.MultiLineString(linestrings)
            else:
                return linestrings[0]
    else:
        if not linestrings and not points:
            if len(polygons) > 1:
                return shapely.MultiPolygon(polygons)
            else:
                return polygons[0]

    # If we got to here, we have at least two types of geometry, so return
    # a geometry collection.
    return shapely.GeometryCollection(polygons + linestrings + points)
