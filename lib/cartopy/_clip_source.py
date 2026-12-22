# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
"""
Prepare a source geometry for clipping (the first half of step 2 of
"Projecting geometry" in the developer documentation).
:mod:`cartopy._clip` clips and projects what this module returns.

Moving.  If the projection is clipped in another system (its boundary's
``clip_crs``, or its geodetic system for a source that is not plain
longitude and latitude), the geometry's curves are moved into that system
and a polygon is rebuilt there by inverse membership.

Normalising.  The geometry is put on the source plane's universal cover:
geodetic edges take the shorter longitude interval, and a ring that winds
around a pole is closed through it.

Following.  One function, :func:`_follow_curve`, adds the vertices that
keep straight edges in the clipping system close to the original curve.
It is used for the move, where the curve is the source edge seen from
another system, and for geodetic edges, where the curve is the geodesic.
"""

import numpy as np
import shapely

from cartopy._boundary import _halves, _insert_after, _wrap
from cartopy._clip_region import (
    _CURVE_FRACTION,
    _plane_offset,
    _shift_into_base_period,
    _source_plane,
    _tile_range,
)
import cartopy._resample


class UnassembledRingError(ValueError):
    """
    A ring could not be assembled because it crosses an unresolved or
    non-finite interval, either after projection or when it is moved into
    the clipping CRS.

    Raised by :meth:`cartopy.crs.Projection.project_geometry`. The drawing
    code catches it to skip the one geometry instead of failing the draw,
    and ``GeoAxes.get_extent`` falls back to the whole target domain.
    """


# -- moving a geometry into the clipping system ------------------------------

def _clipping_crs_for(src_crs, projection):
    """Return the cached clipping CRS, or None to keep source coordinates.

    The key includes the source class and plane because PROJ equality does
    not distinguish interpolation semantics or custom source limits."""
    cache = projection._derived('clip.crs_for', dict)
    key = (type(src_crs), src_crs, _source_plane(src_crs))
    try:
        return cache[key]
    except KeyError:
        crs = _find_clipping_crs(src_crs, projection)
        if crs is not None and crs.is_geodetic():
            # A geometry moved into a geodetic system has been sampled
            # finely enough there that its edges are straight in that
            # system's longitude and latitude.  A projection defined by a
            # geographic system, as PlateCarree is, joins its points that
            # way rather than by geodesics.
            from cartopy.crs import Projection
            crs = Projection(crs)
        cache[key] = crs
        return crs


def _find_clipping_crs(src_crs, projection):
    """Work out the clipping system, which :func:`_clipping_crs_for` caches."""
    if not src_crs.is_geodetic() and src_crs == projection:
        return None
    clip_crs = projection._built_boundary.clip_crs
    if clip_crs is not None:
        return clip_crs if clip_crs != src_crs else None
    # A longitude and latitude source that is the projection's geodetic
    # system up to a change of prime meridian keeps its edges straight
    # there, so it can be clipped as it is.
    geodetic = projection.as_geodetic()
    if (_source_plane(src_crs).lonlat
            and _plane_offset(src_crs, geodetic) is not None):
        return None
    return geodetic


def _lines_are_clear(curves, src_crs, clip_crs, region):
    """
    Whether each source polyline lies inside one face of *region* and its
    curve stays clear of every face outline, so that it can be
    resampled from the source directly with no clipping.

    *clip_crs* is the system *region* is in, or None for the source
    itself.  Clear edges share their vertices, so if the first vertex is
    in a face every edge lies in that face or a periodic copy of it.  The
    edges of all the lines are tested together.
    """
    tree = region.outline_tree
    if tree is None or not curves:
        return np.zeros(len(curves), dtype=bool)
    tol = (_geodesic_tol(region) if clip_crs is None
           else _move_tol(_source_plane(clip_crs)))
    curves = [_split_winding_edges(coords, src_crs) for coords in curves]
    start = np.vstack([coords[:-1] for coords in curves])
    end = np.vstack([coords[1:] for coords in curves])
    counts = [len(coords) - 1 for coords in curves]
    first = np.cumsum([0, *counts[:-1]])
    probe = np.isfinite(start).all(axis=1) & np.isfinite(end).all(axis=1)
    # An edge that is not finite or that comes near an outline stops its
    # line being clear.
    blocked = ~probe
    if clip_crs is None:
        # Speed shortcut: most geodesics are clear without finding their
        # probes.
        probe[probe] = _boxes_near_outlines(tree, start[probe], end[probe],
                                            tol)
    origin = start.copy()
    if probe.any():
        samples = _edge_samples(start[probe], end[probe], src_crs,
                                clip_crs)[1]
        offsets = _chord_offsets(samples[0], samples[-1], samples[1:-1])
        blocked[probe] = _near_outlines(tree, samples, offsets, tol)
        origin[probe] = samples[0]
    blocked = np.bincount(np.repeat(np.arange(len(curves)), counts),
                          weights=blocked, minlength=len(curves)) > 0
    return ~blocked & region.contains_xy(*origin[first].T)


def _move_curve(coords, src_crs, clip_crs, projection):
    """Move one ring or line into *clip_crs*, as :func:`_move_curves` does."""
    return _move_curves(_source_curves([coords], src_crs), src_crs, clip_crs,
                        projection)[0]


def _source_curves(curves, src_crs):
    """
    Copies of the rings or lines of one geometry, ready for
    :func:`_move_curves`.
    """
    curves = [np.array(coords, dtype=np.float64)[:, :2] for coords in curves]
    if src_crs.is_geodetic():
        # A latitude past a pole is read as the pole, as in
        # _unwrap_geodetic.
        for coords in curves:
            np.clip(coords[:, 1], -90, 90, out=coords[:, 1])
    elif _source_plane(src_crs).period:
        curves = _share_seam_vertices(curves, _source_plane(src_crs))
    return curves


def _move_curves(curves, src_crs, clip_crs, projection):
    """
    Move rings or lines from :func:`_source_curves` into *clip_crs*, with
    vertices added so that each follows its original curve there.

    The moved x is unwrapped, so a curve that crosses the seam of the
    clipping system runs on continuously.  A stretch that cannot be moved
    comes back as non-finite vertices, which separate the finite runs.
    """
    curves = [_split_winding_edges(coords, src_crs) for coords in curves]
    moved = _follow_curves(curves, src_crs,
                           _move_tol(_source_plane(clip_crs)), clip_crs)
    return [_join_moved_curve(
        run, len(coords) > 1 and np.array_equal(coords[0], coords[-1]),
        clip_crs, projection) for coords, run in zip(curves, moved)]


# How far from the seam of its plane, as a fraction of the period, a vertex
# can be and still be meant to lie on it.
_SEAM_ROUNDING = 1e-12


def _share_seam_vertices(curves, plane):
    """
    Give the edges that run along the seam of a periodic source the
    vertices of every other edge that runs along it.

    A polygon that goes all the way round, such as the ocean, runs up the
    seam on one side of its plane and back down it on the other.  The two
    passes are one curve on the globe, and they are moved to the same
    vertices only if they are split at the same places.  Then they cancel
    when the moved polygon is rebuilt, and are not left as a chain of
    slivers between two approximations of one curve.  Vertices within
    rounding of the seam are put on it.
    """
    low, period = plane.x_limits[0], plane.period
    reach = _SEAM_ROUNDING * period
    on_seam, ys = {}, []
    for k, coords in enumerate(curves):
        x = coords[:, 0]
        if low + reach < x.min() and x.max() < low + period - reach:
            continue
        seam = low + period * np.round((x - low) / period)
        near = np.abs(x - seam) <= reach
        x[near] = seam[near]
        edges = np.flatnonzero(near[:-1] & near[1:] & (seam[:-1] == seam[1:]))
        on_seam[k] = edges
        ys += [coords[edges, 1], coords[edges + 1, 1]]
    if not ys:
        return curves
    ys = np.unique(np.concatenate(ys))
    for k, edges in on_seam.items():
        coords = curves[k]
        y0, y1 = coords[edges, 1], coords[edges + 1, 1]
        first = np.searchsorted(ys, np.minimum(y0, y1), side='right')
        last = np.searchsorted(ys, np.maximum(y0, y1), side='left')
        after, extra = [], []
        for i, a, b, down in zip(edges, first, last, y1 < y0):
            inner = ys[a:b][::-1] if down else ys[a:b]
            after += [i] * len(inner)
            extra += [(coords[i, 0], y) for y in inner]
        curves[k] = _insert_after(coords, np.array(after, dtype=int),
                                  np.reshape(extra, (-1, 2)))
    return curves


def _join_moved_curve(moved, closed, clip_crs, projection):
    """
    Make one curve of the vertices :func:`_follow_curve` moved: leave out
    the stretches that could not be moved where that cannot be seen,
    unwrap x along each run, and close a ring that came through whole.
    """
    period = _source_plane(clip_crs).period
    finite = np.isfinite(moved).all(axis=1)
    if closed and finite.any() and not finite.all():
        # Start the ring after a stretch that could not be moved, so that
        # every such stretch lies between two vertices that could.
        start = np.flatnonzero(finite[1:] & ~finite[:-1])[0] + 1
        moved = np.vstack([moved[start:-1], moved[:start + 1]])
        finite = np.isfinite(moved).all(axis=1)
    if not finite.all():
        # A stretch that cannot be moved is left out when the map draws
        # its two ends within the projection's threshold of each other,
        # so that nothing of it would be seen.
        starts, stops = np.flatnonzero(
            np.diff(np.r_[True, finite, True])).reshape(-1, 2).T
        inner = (starts > 0) & (stops < len(moved))
        starts, stops = starts[inner], stops[inner]
        drawn = _project_points(moved[np.r_[starts - 1, stops]], clip_crs,
                                projection).reshape(2, -1, 2)
        unseen = np.hypot(*(drawn[1] - drawn[0]).T) <= projection.threshold
        keep = np.ones(len(moved), bool)
        for start, stop in zip(starts[unseen], stops[unseen]):
            keep[start:stop] = False
        moved, finite = moved[keep], finite[keep]
    if period:
        runs = np.flatnonzero(np.diff(np.r_[False, finite, False]))
        for start, stop in runs.reshape(-1, 2):
            # Each vertex gains whole periods only, so two passes along
            # one curve a turn apart stay exactly a period apart.
            x = moved[start:stop, 0]
            x[1:] -= period * np.cumsum(np.round(np.diff(x) / period))
    if closed and finite[0] and finite[-1]:
        # A closed ring ends where it starts, a whole number of turns on.
        turns = round((moved[-1, 0] - moved[0, 0]) / period) if period else 0
        moved[-1] = moved[0] + [turns * (period or 0), 0]
    return moved


def _move_tol(plane):
    """How closely a moved curve follows its original in the clipping CRS."""
    return _CURVE_FRACTION * min(plane.x_limits[1] - plane.x_limits[0],
                                 plane.y_limits[1] - plane.y_limits[0])


def _split_winding_edges(coords, src_crs):
    """
    Halve planar edges of a periodic source until each spans less than
    half the source period.

    A planar edge can wind a complete turn.  Endpoints alone identify
    longitude only modulo the period, so the winding is exposed before
    the edge's image is unwrapped: each source interval must fit in an
    open semicircle.
    """
    plane = _source_plane(src_crs)
    if plane.period and not src_crs.is_geodetic():
        while True:
            wide = np.abs(np.diff(coords[:, 0])) >= plane.period / 2
            if plane.lonlat:
                # An edge between two longitudes of one pole is a point.
                y = coords[:, 1]
                wide &= ~((np.abs(y[:-1]) == 90) & (y[:-1] == y[1:]))
            split = np.flatnonzero(wide)
            if not len(split):
                break
            coords = _insert_after(coords, split,
                                   (coords[split] + coords[split + 1]) / 2)
    return coords


def _move_polygon_to_clip_crs(polygon, curves, src_crs, clip_crs):
    """
    Express a polygon in the system the projection is clipped in, given
    its rings moved there by :func:`_move_curves`.

    Moving the vertices alone does not work: edges along a pole or along
    the source system's seam belong to that system and do not survive the
    move.  So only the curves are moved, they are polygonized with the
    layout of the new system, and a face is kept when a point inside it
    lies inside the original polygon, tested in the original system.
    """
    clip_plane = _source_plane(clip_crs)
    x_limits, y_limits = clip_plane.x_limits, clip_plane.y_limits
    # Speed shortcut: rings that come through whole, without winding and
    # clear of the edges of the new plane, are the rings of the polygon
    # there.  Only a polygon that reaches a pole or the seam of the new
    # system has to be rebuilt.
    if all(len(curve) > 3 and np.isfinite(curve).all()
           and np.array_equal(curve[0], curve[-1])
           and x_limits[0] < curve[:, 0].min() and curve[:, 0].max() < x_limits[1]
           and y_limits[0] < curve[:, 1].min() and curve[:, 1].max() < y_limits[1]
           for curve in curves):
        moved = shapely.Polygon(curves[0], curves[1:])
        if moved.is_valid:
            return moved
    lines = _tiled_lines(curves, clip_plane)
    if not lines:
        return shapely.Polygon()
    layout = shapely.box(x_limits[0], y_limits[0], x_limits[1], y_limits[1])
    noded = shapely.unary_union([layout.exterior, *lines])
    faces = _parts(shapely.polygonize([noded]), 'Polygon')
    # A curve along the layout edge, such as a source antimeridian through
    # the pole of the clipping CRS, is on the edge only up to rounding, so
    # a face belongs to the layout when its representative point does.
    faces = [face for face in faces
             if layout.contains(face.representative_point())]
    if not faces:
        return shapely.Polygon()
    inside = _drawn_in(polygon, faces, src_crs, clip_crs)
    keep = [face for face, ok in zip(faces, inside) if ok]
    return shapely.union_all(keep) if keep else shapely.Polygon()


def _drawn_in(polygon, faces, src_crs, clip_crs):
    """
    Whether each face in *clip_crs* is a part of *polygon*, tested in the
    polygon's own system at a point inside the face.
    """
    reps = shapely.get_coordinates(
        [face.representative_point() for face in faces])
    back = src_crs.transform_points(clip_crs, reps[:, 0], reps[:, 1])[:, :2]
    period = _source_plane(src_crs).period
    shapely.prepare(polygon)
    inside = np.zeros(len(faces), bool)
    finite = np.isfinite(back).all(axis=1)
    # The point may have come back in any copy of a periodic source.
    for offset in (0.0,) if not period else (-period, 0.0, period):
        test = np.nonzero(finite & ~inside)[0]
        if not len(test):
            break
        # A point on the polygon's boundary counts as inside.  A polygon
        # all the way round meets its copies one period on either side,
        # and a face's representative point can lie on the seam between
        # them when the two seam edges have been moved onto one line,
        # which runs out and back across the face.
        inside[test] |= shapely.intersects_xy(
            polygon, back[test, 0] + offset, back[test, 1])
    return inside


def _tiled_lines(curves, plane):
    """
    The moved rings of a polygon as lines, with every periodic copy that
    reaches the clipping system's *plane*.
    """
    lines = []
    for curve in curves:
        finite = np.isfinite(curve).all(axis=1)
        if not finite.all():
            # A stretch that could not be moved can be left open where it
            # ends on or outside the edge of the new plane, since the
            # layout closes it there.  One that ends inside the plane
            # leaves the polygon without a known shape.
            ends = finite & (np.r_[False, ~finite[:-1]]
                             | np.r_[~finite[1:], False])
            if np.any(ends & (curve[:, 1] > plane.y_limits[0])
                      & (curve[:, 1] < plane.y_limits[1])):
                raise UnassembledRingError(
                    'Cannot move polygon into clipping CRS: part of a ring '
                    'has no position there')
        for run in _finite_runs(curve):
            if len(run) < 2:
                continue
            if plane.period:
                k0, k1 = _tile_range(run[:, 0], plane.x_limits, plane.period)
                lines.extend(shapely.LineString(_shifted(
                    run, plane.period * k)) for k in range(k0, k1 + 1))
            else:
                lines.append(shapely.LineString(run))
    return lines


class _UnbuiltClipRegion:
    """
    Stands in for a :class:`~cartopy._clip_region.ClipRegion` when none has been built,
    for the functions that normalise a geometry and only need to know the
    two systems involved and the shape of the source plane, never the
    faces.  It has no faces of its own (``faces`` is always empty), so
    the normalising functions accept either one interchangeably.
    """

    faces = ()
    outline_tree = None

    def __init__(self, src_crs, projection):
        self.src_crs = src_crs
        self.projection = projection
        (self.lonlat, self.period, self.src_x_limits,
         self.src_y_limits) = _source_plane(src_crs)


# -- putting a geometry on the source plane ----------------------------------

def _normalise_polygons(polygons, region):
    """:func:`_normalise_polygon` for each of several polygons."""
    if not region.src_crs.is_geodetic():
        return [_normalise_polygon(polygon, region) for polygon in polygons]
    # All the rings are refined together, which saves the fixed cost of a
    # call for each small polygon and for each hole of a polygon such as
    # the ocean.
    rings, sweeps = [], []
    for polygon in polygons:
        for ring in (polygon.exterior, *polygon.interiors):
            coords, sweep = _unwrap_geodetic(shapely.get_coordinates(ring),
                                             region, True)
            rings.append(coords)
            sweeps.append(sweep)
    rings = _refine_geodesics(rings, region)
    out = []
    start = 0
    for polygon in polygons:
        stop = start + 1 + len(polygon.interiors)
        out.append(_normalise_polygon(polygon, region, rings[start:stop],
                                      sweeps[start:stop]))
        start = stop
    return out


def _normalise_polygon(polygon, region, rings=None, sweeps=None):
    """
    Return *polygon* as a planar polygon on the source universal cover.

    The rings of a geodetic polygon are given unwrapped and refined as
    *rings*, with their longitude *sweeps*.  A geodetic ring that winds
    around a pole is closed through it.  Which pole that is follows the
    ring's direction, by the convention that the inside is on the ring's
    left.
    """
    ext = shapely.get_coordinates(polygon.exterior)
    geodetic = region.src_crs.is_geodetic()
    if geodetic:
        ext, *inner = rings
        if abs(sweeps[0]) > region.period / 2:
            # The ring winds around a pole, and the region on its left
            # is the inside.
            ext = _close_through_pole(ext, sweeps[0])
    x0, x1 = ext[:, 0].min(), ext[:, 0].max()
    shift = _shift_into_base_period(x0, x1, region)
    if not geodetic and not shift:
        # Holes within the exterior's span are neither moved nor
        # subtracted below, so the polygon is already normal.
        hx0, _, hx1, _ = shapely.bounds(list(polygon.interiors)).T
        if (hx0 >= x0).all() and (hx1 <= x1).all():
            return polygon
    ext = _shifted(ext, shift)
    centre = 0.5 * (ext[:, 0].min() + ext[:, 0].max())
    holes = []
    wide_holes = []
    for i, hole in enumerate(polygon.interiors):
        winds = wide = False
        if geodetic:
            hc, sweep = inner[i], sweeps[i + 1]
            winds = abs(sweep) > region.period / 2
            if winds:
                # A hole is wound the other way, so its inside is on its
                # right.
                hc = _close_through_pole(hc, -sweep)
        else:
            hc = shapely.get_coordinates(hole)
        if region.period:
            # Place the hole in the exterior's period.
            hx = 0.5 * (hc[:, 0].min() + hc[:, 0].max())
            hc = _shifted(hc, region.period * np.round(
                (centre - hx) / region.period))
            # A hole in a band all the way round can cross the band's seam
            # and reach past its ends.
            wide = (hc[:, 0].min() < ext[:, 0].min()
                    or hc[:, 0].max() > ext[:, 0].max())
        (wide_holes if winds or wide else holes).append(hc)
    result = shapely.Polygon(ext, holes)
    if wide_holes:
        # A hole that winds around a pole is a strip, and like one that
        # crosses a band's seam it may reach past the exterior, so it is
        # subtracted rather than nested, along with its periodic copies.
        strips = [shapely.Polygon(_shifted(h, k * region.period))
                  for h in wide_holes for k in (-1, 0, 1)]
        result = shapely.make_valid(result).difference(
            shapely.union_all(strips))
    return result


def _normalise_line(coords, region, closed=True):
    """Return a ring or line as a polyline on the source universal cover."""
    coords = np.asarray(coords, dtype=np.float64)[:, :2]
    if region.src_crs.is_geodetic():
        coords = _refine_geodetic(_unwrap_geodetic(coords, region, closed)[0],
                                  region)
    return _shifted(coords, _shift_into_base_period(
        coords[:, 0].min(), coords[:, 0].max(), region))


def _unwrap_geodetic(coords, region, closed):
    """
    Put a geodetic ring or line on the source universal cover.

    Longitude is unwrapped along the curve so that it runs on continuously
    across the antimeridian, and the poles its edges reach are drawn in.
    The edges still have to be refined along their geodesics.  Returns the
    coordinates and the curve's net longitude sweep.
    """
    # Rounding in some data puts a pole a few ulps past 90 degrees, such as
    # -90.00000000000003 in Natural Earth's Antarctica.  No latitude lies
    # beyond a pole, and the geodesic library has no path to such a point,
    # so it is read as the pole, as PROJ reads it.
    coords = np.column_stack([coords[:, 0], np.clip(coords[:, 1], -90, 90)])
    if closed:
        # Start a ring at its first vertex off the poles, so that where it
        # passes through a pole lies between two of its edges.
        start = np.argmax(np.abs(coords[:, 1]) != 90)
        coords = np.vstack([coords[start:-1], coords[:start + 1]])
    lon, lat = coords.T
    if (np.abs(lat) < 90).all() and (np.abs(np.diff(lon)) < 179).all():
        # Speed shortcut: most curves reach no pole and have no step to
        # unwrap, so the rest of this function would leave them as they are.
        return coords, lon[-1] - lon[0]
    if closed:
        coords = _step_along_parallels(coords)
    poles = _poles_reached(coords, region.src_crs)
    coords, sweep = _unwrap_ring(coords, region.period)
    lat = coords[:, 1]
    along = (poles != 0) & (lat[:-1] == lat[1:])
    # A vertex at a pole between two edges off it, where the ring comes in
    # along one meridian and leaves along another.
    through = np.abs(lat[1:-1]) == 90
    through &= (lat[:-2] != lat[1:-1]) & (lat[2:] != lat[1:-1])
    passes = np.flatnonzero(along | np.r_[False, through])
    if closed and len(passes) and abs(sweep) > region.period / 2:
        # A ring that reaches a pole passes through it rather than winding
        # around it.  An edge between two longitudes of the pole has no
        # length on the globe and says the ring runs along the pole there.
        # A single vertex at the pole does the same between the meridian
        # the ring arrives on and the one it leaves on, and the longitude
        # given for that vertex is only a label.  Either way the ring is
        # already closed through that pole, and the run along it is
        # whatever returns the ring to its start.  This is how a longitude
        # and latitude ring such as Antarctica's, with an edge from
        # (180, -90) to (-180, -90), encloses a pole, whichever way round
        # it goes.  Closing through a pole by the ring's direction instead
        # could pick the other pole.
        i = passes[0]
        coords[i + 1:, 0] -= sweep
        sweep = 0.0
        if not along[i]:
            # Put the label on the run, and draw both meridians to it.
            coords[i, 0] = 0.5 * (coords[i - 1, 0] + coords[i + 1, 0])
    return _insert_pole_vertices(coords, poles), sweep


def _step_along_parallels(coords):
    """
    Replace every edge of a ring that is a whole turn of longitude at one
    latitude by one degree steps along that parallel.

    The two ends of such an edge are the same point on the globe, so the
    edge is read as the full parallel, which is not a geodesic.
    """
    lon, lat = coords.T
    full = np.flatnonzero((np.abs(np.diff(lon)) == 360)
                          & (lat[:-1] == lat[1:]) & (np.abs(lat[:-1]) != 90))
    if not len(full):
        return coords
    steps = np.linspace(coords[full], coords[full + 1], 361)[1:-1]
    return _insert_after(coords, np.repeat(full, 359),
                         steps.transpose(1, 0, 2).reshape(-1, 2))


def _poles_reached(coords, src_crs):
    """
    For each edge, the latitude of the pole its geodesic reaches, or 0 for
    an edge that reaches neither pole.

    An edge reaches a pole when one of its ends is at it, or when its
    ends are half a turn of longitude apart and the geodesic between them
    runs along their meridians over the pole.  An edge with both ends at
    the same pole runs along it.
    """
    lat = coords[:, 1]
    at_pole = np.abs(lat) == 90
    d = _wrap(np.diff(coords[:, 0]), 360.0)
    poles = np.where(at_pole[:-1] & ~at_pole[1:], lat[:-1], 0.0)
    poles = np.where(at_pole[1:] & ~at_pole[:-1], lat[1:], poles)
    poles = np.where(at_pole[:-1] & (lat[:-1] == lat[1:]), lat[:-1], poles)
    half = np.flatnonzero((d == -180) & ~at_pole[:-1] & ~at_pole[1:])
    if len(half):
        # PROJ takes the meridian route between ends half a turn apart on
        # a spherical or oblate earth.  Between antipodes every meridian
        # route is equally short, and PROJ heads for the pole on the
        # starting end's side of the equator, or for the north pole from
        # the equator.  The walk starts from the end with the lower
        # longitude, as it does in the destination resampler, so a line
        # and its reverse take the same route.  A geodesic that does not
        # run along a meridian, as between antipodes on a prolate earth,
        # passes neither pole.
        start, end = coords[half], coords[half + 1]
        lo, hi = np.where((end[:, 0] < start[:, 0])[:, None],
                          [end, start], [start, end])
        azimuth, _, _ = src_crs.get_geod().inv(lo[:, 0], lo[:, 1],
                                               hi[:, 0], hi[:, 1])
        poles[half] = np.where(azimuth % 180 == 0,
                               np.where(np.abs(azimuth) < 90, 90.0, -90.0),
                               0.0)
    return poles


def _insert_pole_vertices(coords, poles):
    """
    Draw the pole as part of every edge whose geodesic reaches it.

    *coords* are unwrapped, and *poles* is :func:`_poles_reached` of them
    before unwrapping.  Such a geodesic arrives at the pole along its
    start's meridian and leaves along its end's, and the longitude given
    for a vertex at the pole is only a label.  On the source plane the pole
    is the whole top or bottom edge, so the edge runs up its start's
    meridian, along the pole to its end's meridian, and down that.
    """
    idx = np.flatnonzero(poles)
    if not len(idx):
        return coords
    out = []
    last = 0
    for i in idx:
        pole = poles[i]
        (x0, y0), (x1, y1) = coords[i], coords[i + 1]
        extra = [[x0, pole]] if y0 != pole else []
        if y1 != pole:
            extra.append([x1, pole])
        out.extend([coords[last:i + 1], np.reshape(extra, (-1, 2))])
        last = i + 1
    out.append(coords[last:])
    return np.vstack(out)


def _unwrap_ring(coords, period):
    """
    Unwrap x along a ring or line with the short-way rule.

    A step along a pole edge, with both ends at |y| = 90, is kept as
    given rather than wrapped.  Returns the unwrapped coordinates and
    the net x sweep.
    """
    x = coords[:, 0].copy()
    y = coords[:, 1]
    d = np.diff(x)
    at_pole = (np.abs(y[:-1]) == 90) & (np.abs(y[1:]) == 90)
    wrapped = _wrap(d, period)
    d = np.where(at_pole, d, wrapped)

    # A step of exactly half a period has no short way round: the two
    # choices are equally long, and the rule above always picks the same
    # one.  Where that choice is free, take the one that leaves the ring
    # with the least total sweep, so a ring that runs out and back is not
    # mistaken for one that encircles a pole
    # (test_half_period_steps_do_not_encircle_a_pole).
    free = ~at_pole & (np.abs(wrapped) == period / 2)
    if free.any():
        fixed = d[~free].sum()
        n = int(free.sum())
        counts = np.arange(n + 1)
        totals = fixed + (period / 2) * (2 * counts - n)
        positive = int(counts[np.argmin(np.abs(totals))])
        signs = np.where(np.arange(n) < positive, 1.0, -1.0)
        d = d.copy()
        d[free] = signs * period / 2

    # Each vertex only gains whole periods on its own longitude, rather
    # than being the running sum of the steps, which drifts over a long
    # ring.  So a ring that goes round comes back exactly whole periods
    # from its start, and its two ends lie on one meridian exactly.
    x[1:] += period * np.round((x[0] + np.cumsum(d) - x[1:]) / period)
    out = coords.copy()
    out[:, 0] = x
    return out, x[-1] - x[0]


def _close_through_pole(coords, sweep):
    """Close a ring that winds around a pole through the pole on its left."""
    pole = 90.0 if sweep > 0 else -90.0
    return np.vstack([coords,
                      [[coords[-1, 0], pole], [coords[0, 0], pole]]])


# -- following the original curve in the clipping system -------------------

def _refine_geodetic(coords, region):
    """
    Add vertices to an unwrapped geodetic polyline so that its straight
    edges follow their geodesics wherever they come near a face outline.
    """
    return _refine_geodesics([coords], region)[0]


def _refine_geodesics(curves, region):
    """:func:`_refine_geodetic` for several polylines."""
    # The face outlines are indexed around the base longitude period.
    shifts = [_shift_into_base_period(coords[:, 0].min(), coords[:, 0].max(),
                                      region) for coords in curves]
    refined = _follow_curves(
        [_shifted(coords, shift) for coords, shift in zip(curves, shifts)],
        region.src_crs, _geodesic_tol(region), tree=region.outline_tree)
    if not all(np.isfinite(curve).all() for curve in refined):
        raise UnassembledRingError('Geodesic refinement limit reached')
    return [_shifted(curve, -shift) for curve, shift in zip(refined, shifts)]


def _geodesic_tol(region):
    """
    How closely a chord must follow its geodesic in this region's
    clipping CRS.

    The window is the smaller side of the largest face the region covers,
    which is the scale over which the projection draws.  A region with no
    faces, which is a source system geometry only passes through, is
    treated as global.
    """
    try:
        return region._geodesic_tol
    except AttributeError:
        pass
    span = 180.0
    if region.faces:
        x0, y0, x1, y1 = shapely.bounds(
            [face.polygon for face in region.faces]).T
        span = np.minimum(x1 - x0, y1 - y0).max()
    tol = region._geodesic_tol = _CURVE_FRACTION * span
    return tol


# An edge is halved at most this many times, which takes one that is half
# the globe long down to a few metres.
_MAX_HALVINGS = 20


def _follow_curves(curves, src_crs, tol, clip_crs=None, tree=None):
    """
    :func:`_follow_curve` for several polylines, returning the vertices of
    each in the clipping system.

    They are followed in one batch, kept apart by a non-finite vertex,
    which saves the fixed cost of a call for each small ring.
    """
    if not curves:
        return []
    stacked = []
    for coords in curves:
        stacked += [coords, [[np.nan, np.nan]]]
    moved, where = _follow_curve(np.vstack(stacked), src_crs, tol, clip_crs,
                                 tree)
    out = []
    start = 0
    for coords in curves:
        stop = start + len(coords)
        out.append(moved[where[start]:where[stop - 1] + 1])
        start = stop + 1
    return out


def _follow_curve(coords, src_crs, tol, clip_crs=None, tree=None):
    """
    Add vertices to a source polyline until the straight edges between
    them in the clipping system stay within *tol* of the original curve.

    The edges of a geodetic source are geodesics, and those of any other
    are straight.  The clipping system is *clip_crs*, or the source's own
    plane if that is None.  An edge is halved while one of its three
    probes, the points a quarter, half and three quarters of the way along
    it, lies further than *tol* from its chord.  With a *tree* from
    ``ClipRegion.outline_tree`` only edges that can come near a face
    outline are halved: the others are clipped the same as their curves
    would be, and the destination resampler follows the curve between
    the vertices that are kept.

    Returns the vertices in the clipping system, and where each vertex
    of *coords* is among them.  A point that cannot be moved there is not
    finite, and an edge that still fails after ``_MAX_HALVINGS`` has a
    non-finite vertex put in its middle.
    """
    moved = coords if clip_crs is None else _move_points(coords, src_crs,
                                                         clip_crs)
    period = _source_plane(clip_crs).period if clip_crs is not None else None
    finite = np.isfinite(coords).all(axis=1)
    active = np.flatnonzero(finite[:-1] & finite[1:])
    if clip_crs is None and src_crs.is_geodetic():
        # Speed shortcut: a short edge is within *tol* of its geodesic
        # without finding its probes, which are costly on a geodesic.
        active = active[~_geodesics_within(coords[active],
                                           coords[active + 1], tol)]
    if tree is not None:
        # Speed shortcut: most edges are far from every outline, and their
        # probes, which are costly to find on a geodesic, are not needed.
        active = active[_boxes_near_outlines(
            tree, coords[active], coords[active + 1], tol)]
    where = np.arange(len(coords))
    for level in range(_MAX_HALVINGS + 1):
        if not len(active):
            return moved, where
        start, end = coords[active], coords[active + 1]
        source, samples = _edge_samples(start, end, src_crs, clip_crs)
        offsets = _chord_offsets(samples[0], samples[-1], samples[1:-1])
        bad = (offsets > tol).any(axis=0)
        movable = np.isfinite(samples).all(axis=2).sum(axis=0)
        if (movable < 5).any():
            # An edge with points that cannot be moved is halved to find
            # where the curve stops, until those that can be are within
            # *tol* of each other.  One with no such point is left alone.
            spread = (np.fmax.reduce(samples)
                      - np.fmin.reduce(samples)).max(axis=1)
            bad |= (movable == 1) | ((movable < 5) & (spread > tol))
        if period:
            # The x of an edge this long is not known from its ends.
            bad |= np.abs(samples[-1, :, 0] - samples[0, :, 0]) > period / 2
        if src_crs.is_geodetic():
            # An edge between two longitudes of one pole is a point.
            bad &= ~((np.abs(start[:, 1]) == 90) & (start[:, 1] == end[:, 1]))
        if tree is not None and bad.any():
            bad[bad] = _near_outlines(tree, samples[:, bad], offsets[:, bad],
                                      tol)
        split = active[bad]
        where += np.searchsorted(split, where)
        if level == _MAX_HALVINGS:
            return _insert_after(moved, split,
                                 np.full((len(split), 2), np.nan)), where
        coords = _insert_after(coords, split, source[2, bad])
        moved = _insert_after(moved, split, samples[2, bad])
        # Every other edge is final.
        active = _halves(split)


def _move_points(coords, src_crs, clip_crs):
    """Points of the source in *clip_crs*, not finite where they have none."""
    from cartopy.crs import _get_transformer_from_crs
    x = coords[..., 0].ravel()
    plane = _source_plane(src_crs)
    if plane.period:
        # A point on the seam is moved from one side of it, so that two
        # passes along the seam are moved to exactly the same points.
        low = plane.x_limits[0]
        x = np.where(x == low + plane.period, low, x)
    x, y = _get_transformer_from_crs(src_crs, clip_crs).transform(
        x, coords[..., 1].ravel(), errcheck=False)
    period = _source_plane(clip_crs).period
    if period:
        # Adding a period to x can round off its last bits, and then the
        # copies of a ring that should meet miss each other and leave it
        # open.  Without those bits, whole periods are added exactly.
        grid = np.spacing(4 * period)
        x = grid * np.round(x / grid)
    moved = np.stack([x, y], axis=-1).reshape(coords.shape)
    moved[~np.isfinite(moved).all(axis=-1)] = np.nan
    return moved


def _edge_samples(start, end, src_crs, clip_crs=None):
    """
    The start of each edge, its three probes and its end, as two arrays
    of shape (5, n, 2): in the source, and in *clip_crs*.  They are the
    same array if *clip_crs* is None.  In a periodic clipping system x
    runs on continuously from the start of each edge.
    """
    if src_crs.is_geodetic():
        probes = _geodesic_probes(start, end, src_crs.get_geod())
    else:
        middle = (start + end) / 2
        probes = np.stack([(start + middle) / 2, middle, (middle + end) / 2])
    source = np.concatenate([start[None], probes, end[None]])
    if clip_crs is None:
        return source, source
    samples = _move_points(source, src_crs, clip_crs)
    period = _source_plane(clip_crs).period
    if period:
        # Whole periods only, so a point keeps its exact x in its turn.
        x = samples[..., 0]
        turns = np.nan_to_num(np.round(np.diff(x, axis=0) / period))
        x[1:] -= period * np.cumsum(turns, axis=0)
    return source, samples


_PROBE_FRACTIONS = np.array([0.25, 0.5, 0.75])


def _geodesic_probes(start, end, geod):
    """
    The points a quarter, half and three quarters of the way along the
    geodesic of each edge, as an array of shape (3, n, 2).  Longitude runs
    on continuously from the edge's start.

    The geodesic is walked from the end with the lower longitude, so an
    edge and its reverse are given exactly the same points.
    """
    swap = ((end[:, 0] < start[:, 0])
            | ((end[:, 0] == start[:, 0]) & (end[:, 1] < start[:, 1])))
    first = np.where(swap[:, None], end, start)
    last = np.where(swap[:, None], start, end)
    azimuth, _, distance = geod.inv(first[:, 0], first[:, 1],
                                    last[:, 0], last[:, 1])
    fractions = np.where(swap, 1 - _PROBE_FRACTIONS[:, None],
                         _PROBE_FRACTIONS[:, None])
    lon, lat, _ = geod.fwd(np.tile(first[:, 0], 3), np.tile(first[:, 1], 3),
                           np.tile(azimuth, 3), (fractions * distance).ravel())
    lon = lon.reshape(3, -1)
    lon = start[:, 0] + _wrap(lon - start[:, 0], 360.0)
    return np.stack([lon, lat.reshape(3, -1)], axis=-1)


def _chord_offsets(start, end, probes):
    """How far each probe lies from its edge's chord, shape (3, n)."""
    along = end - start
    square = (along * along).sum(axis=1)
    step = np.clip(((probes - start) * along).sum(axis=-1)
                   / np.where(square > 0, square, 1.0), 0.0, 1.0)
    return np.linalg.norm(probes - (start + step[..., None] * along), axis=-1)


def _geodesics_within(start, end, tol):
    """
    Whether each geodesic edge is certain to stay within *tol* degrees of
    its chord in longitude and latitude, judged from its ends alone.

    Seen as latitude against longitude, a geodesic on a sphere bends by at
    most ``sin(lat) * cos(lat) + 2 * tan(lat) * slope ** 2``, and a curve
    leaves its chord by at most an eighth of its bend times its width
    squared.  That gives the limit below, which is doubled to allow for
    the flattening of the globe and for the slope changing along the edge.
    """
    width, height = np.abs(end - start).T
    with np.errstate(over='ignore'):
        steep = np.tan(np.radians(np.maximum(np.abs(start[:, 1]),
                                             np.abs(end[:, 1]))))
        limit = np.radians(width ** 2 / 16 + steep * height ** 2 / 4)
    return 2 * limit <= tol


def _boxes_near_outlines(tree, start, end, tol):
    """
    Whether each geodesic edge could pass :func:`_near_outlines`, judged
    from its ends alone.

    A geodesic stays between the longitudes of its ends, and leaves their
    latitudes by less than the longitude between them.  So the box
    :func:`_near_outlines` tests lies within the box around the ends
    widened by three times the edge's width and height together.  That
    also holds for an edge given the long way round, whose geodesic goes
    the other way, since its box is then wider than half a turn.
    """
    lo, hi = np.minimum(start, end), np.maximum(start, end)
    pad = np.maximum(3 * (hi - lo).sum(axis=1), tol)[:, None]
    boxes = shapely.box(*(lo - pad).T, *(hi + pad).T)
    near = np.zeros(len(boxes), dtype=bool)
    near[tree.query(boxes, predicate='intersects')[0]] = True
    return near


def _near_outlines(tree, samples, offsets, tol):
    """
    Whether each edge's curve can come near a face outline.

    *samples* holds each edge's start, its three probes and its end, shape
    (5, n, 2), and *offsets* the probes' distances from the chord.  The
    curve is taken to lie within the box around its samples, widened by
    the largest probe offset and never by less than *tol*.  That is the
    sampled error model the chord test itself uses: a curve that departs
    further from its chord between the probes than at them is resolved
    by neither.  An edge with a sample that is not finite is always near.
    """
    pad = np.maximum(offsets.max(axis=0), tol)[:, None]
    lo = samples.min(axis=0) - pad
    hi = samples.max(axis=0) + pad
    near = ~np.isfinite(lo.sum(axis=1) + hi.sum(axis=1))
    finite = np.flatnonzero(~near)
    boxes = shapely.box(*lo[finite].T, *hi[finite].T)
    near[finite[tree.query(boxes, predicate='intersects')[0]]] = True
    return near


# -- small helpers -----------------------------------------------------------

def _project_points(coords, src_crs, projection):
    """Project vertices without inserting any, as the resampler does."""
    return cartopy._resample.project(coords, src_crs, projection)


def _shifted(coords, shift):
    """Move coordinates by a whole number of source periods, or not at all."""
    return coords + [shift, 0.0] if shift else coords


def _parts(geom, geom_type):
    """
    The non-degenerate parts of *geom* of the given type.

    A ring that crosses itself, such as a bow tie, can have no net area
    and still enclose some, so only a valid polygon is judged by its area.
    """
    if geom.is_empty:
        return []
    parts = [geom] if geom.geom_type == geom_type else [
        g for g in getattr(geom, 'geoms', []) if g.geom_type == geom_type]
    if geom_type == 'Polygon':
        return [g for g in parts
                if g.area > 0 or not (g.is_empty or g.is_valid)]
    return [g for g in parts if not g.is_empty]


def _finite_runs(coords):
    """Split coordinates at non-finite vertices, dropping those vertices."""
    ok = np.isfinite(coords).all(axis=1)
    if ok.all():
        return [coords]
    idx = np.nonzero(ok)[0]
    if not len(idx):
        return []
    runs = np.split(idx, np.nonzero(np.diff(idx) != 1)[0] + 1)
    return [coords[run] for run in runs if len(run) >= 2]
