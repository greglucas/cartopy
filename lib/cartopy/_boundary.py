# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
"""
Projection boundaries and the source outlines they are drawn from.

A projection's boundary is the edge of its map.  Most projections in
:mod:`cartopy.crs` draw it as the image of a simple outline in longitude
and latitude: a rectangle for a whole-globe map, a band around the central
meridian for a Transverse Mercator, a polar cap for a conic.  When a
projection knows that outline it declares it (:class:`Declaration`), and
:mod:`cartopy._clip_region` clips geometry against the outline in the
source plane instead of rediscovering it by inverting the boundary.

This module holds the pieces those projections share:

* :class:`Boundary`, what a projection's boundary build returns;
* :class:`Declaration`, the declared outline;
* sampling helpers that make a drawn boundary follow the true edge to
  within :data:`_SAGITTA_FRACTION` of the map's extent;
* :func:`lonlat_path`, the boundary of a projection whose edge is the
  image of a longitude and latitude polyline;
* :func:`inverse_declaration`, the declaration of a projection whose
  boundary sits where the projection is one to one, found by inverting it.

Nothing here imports the rest of cartopy, so :mod:`cartopy.crs` and the
clipping modules can all depend on it.
"""

from dataclasses import dataclass
import math
from typing import NamedTuple

import numpy as np
import shapely


# How far a drawn boundary may depart from the true edge of the
# projection's image, as a fraction of the projection's extent.  Every
# curved or adaptively sampled boundary is built dense enough to stay
# within it; a boundary on a limb or antipode is drawn this far inside the
# edge; and the clip uses the same distance to decide that a projected
# point lies on the boundary (see cartopy._clip_region).
_SAGITTA_FRACTION = 1e-6


# -- small array helpers -----------------------------------------------------

def _wrap(d, period):
    """
    Take *d* the short way round a plane that repeats every *period*.

    The result lies in ``[-period / 2, period / 2)``, so a difference of
    exactly half a period comes back as minus half a period.  A whole
    number of periods in *d* is removed, so a step that really is a
    whole period or more has to be recognised before wrapping.
    """
    return (d + period / 2) % period - period / 2


def _insert_after(values, after, extra):
    """
    Splice *extra* into *values*, ``extra[k]`` following ``values[after[k]]``.

    *after* must be sorted ascending, as the output of :func:`numpy.nonzero`
    is.
    """
    out = np.empty((len(values) + len(after), values.shape[1]))
    inserted = after + 1 + np.arange(len(after))
    keep = np.ones(len(out), bool)
    keep[inserted] = False
    out[keep] = values
    out[inserted] = extra
    return out


def _halves(split):
    """
    The edges that halving makes, by the index of their first vertex.

    *split* holds the edges of a polyline that :func:`_insert_after` has
    just put a middle vertex into.  Edge ``split[k]`` now starts at
    ``split[k] + k`` and its other half follows it.
    """
    first = split + np.arange(len(split))
    return np.column_stack([first, first + 1]).ravel()


def _extent(projection):
    """The larger side of the projection's domain, as a scale for it."""
    x0, x1 = projection.x_limits
    y0, y1 = projection.y_limits
    return max(x1 - x0, y1 - y0)


# -- what a boundary build returns -------------------------------------------

class Declaration(NamedTuple):
    """
    The part of a source system that a projection draws, as the
    projection's own constructor built its boundary from it.

    Attributes
    ----------
    crs
        The system the region is declared in.
    ring
        The coordinates of the boundary drawn from the outline.  A
        declaration is used only while the projection's boundary still
        has exactly these coordinates.
    outline
        The outline of the region as an (N, 2) closed polyline in *crs*.
        The projection draws it as the map's boundary, and a periodic
        copy of the region is a separate face.
    pole
        If set, the outline is instead an open curve that runs a whole
        period in x, and the region lies between it and this latitude.
        Its periodic copies join into one face.
    hole
        If true, the region is instead the whole plane except the inside
        of the outline and its periodic copies, all in one face.
    cuts
        Curves inside the region that the projection is cut along, each
        an (N, 2) polyline, such as the interruptions of a Goode
        Homolosine.  The two sides of a cut are drawn apart, as two
        stretches of the map's boundary.
    """

    crs: object
    ring: np.ndarray
    outline: np.ndarray
    pole: float | None = None
    hole: bool = False
    cuts: tuple = ()


@dataclass(frozen=True)
class Boundary:
    """
    A projection's boundary and what the clip needs to know about it.

    A projection builds this once, on first use (see
    ``Projection._built_boundary``).  Every field but the limits is
    optional.

    Attributes
    ----------
    ring
        The boundary as a clockwise shapely LinearRing, or ``None`` if the
        projection's class draws its own.
    x_limits, y_limits
        The extent of the map, or ``None`` if the class gives its own.
    threshold
        The projection's default resampling threshold, or ``None`` for the
        class default.
    declaration
        The :class:`Declaration` the boundary was drawn from, or ``None``.
    clip_crs
        The system geometry is clipped in, when that is not ordinary
        longitude and latitude, or ``None``.
    native_crs, native_affine
        A source system that maps onto the map by an affine transform, as
        ``(matrix, offset)``, or ``None``.
    """

    ring: shapely.LinearRing | None = None
    x_limits: tuple | None = None
    y_limits: tuple | None = None
    threshold: float | None = None
    declaration: Declaration | None = None
    clip_crs: object = None
    native_crs: object = None
    native_affine: tuple | None = None

    @classmethod
    def around(cls, points, **fields):
        """A boundary through *points*, with limits from their extent."""
        points = np.asarray(points, dtype=float)
        mins = np.min(points, axis=0)
        maxs = np.max(points, axis=0)
        return cls(ring=shapely.LinearRing(points),
                   x_limits=(mins[0], maxs[0]), y_limits=(mins[1], maxs[1]),
                   **fields)


NO_BOUNDARY = Boundary()


# -- sampling a boundary to the sagitta budget -------------------------------

def _n_for_sagitta(radius, sagitta):
    """
    Number of equal-angle steps around a circle of the given radius so
    that each chord's largest distance from the curve does not exceed
    the given absolute sagitta.

    """
    if radius <= 0 or sagitta <= 0:
        return 8
    cos_half = max(1.0 - sagitta / radius, -1.0)
    half_angle = math.acos(cos_half) if cos_half < 1.0 else 1e-8
    return max(8, math.ceil(math.pi / half_angle))


def _inside_edge(radius):
    """
    A boundary radius moved inside the edge of a projection's image by the
    boundary's own accuracy, the sagitta budget of its extent.

    For a map whose edge is a limb or the image of the antipode, no point
    of the edge itself has an inverse PROJ computes.  Drawn this far
    inside, every point of the boundary has one, and the boundary still
    departs from the true edge by no more than the budget every boundary
    is held to.
    """
    return radius * (1 - 2 * _SAGITTA_FRACTION)


def _ellipse_boundary(semimajor=2, semiminor=1, easting=0, northing=0, n=None):
    """
    Define a projection boundary using an ellipse.

    This type of boundary is used by several projections.  If ``n`` is
    not given, enough points are used that the chord sagitta is a
    negligible fraction of the ellipse's extent.

    """
    if n is None:
        extent = 2 * max(semimajor, semiminor)
        n = _n_for_sagitta(extent / 2, _SAGITTA_FRACTION * extent)
        # Round up to a whole number of quarter turns, so that the four
        # ends of the axes are samples and the boundary reaches the
        # semimajor and semiminor distances exactly.
        n = 4 * -(-(n - 1) // 4) + 1

    t = np.linspace(0, -2 * np.pi, n)  # Clockwise boundary.
    coords = np.vstack([semimajor * np.cos(t), semiminor * np.sin(t)])
    coords += ([easting], [northing])
    return coords


def _point_segment_distance(p, a, b):
    """
    Perpendicular distance from each point in ``p`` to the line through
    the corresponding points in ``a`` and ``b``.

    This is used to measure a chord's sagitta: how far the true curve
    (evaluated at the chord's midpoint parameter) strays from the
    straight chord joining its endpoints.  Since the midpoint parameter
    always lies between the endpoints' parameters, distance to the
    infinite line is the same as distance to the segment.

    """
    ab = b - a
    length = np.hypot(ab[:, 0], ab[:, 1])
    length = np.where(length == 0, 1, length)
    cross = ab[:, 0] * (p[:, 1] - a[:, 1]) - ab[:, 1] * (p[:, 0] - a[:, 0])
    return np.abs(cross) / length


def _densify_curves(forward, count, sagitta_fraction=_SAGITTA_FRACTION,
                    max_depth=20):
    """
    Add samples along several smooth curves until the chords joining
    consecutive samples of each stay within *sagitta_fraction* of that
    curve's extent of the true curve.

    Each curve is parameterised from 0 to 1 and keeps its own tolerance.
    A chord out of tolerance is halved, and each level of refinement makes
    one call to ``forward`` for the middles of the chords just made.

    Parameters
    ----------
    forward: callable
        Maps a 1-D array of curve indices and a 1-D array of parameter
        values to an (N, 2) array of points on those curves.
    count: int
        The number of curves.

    Returns
    -------
    curve, t, points
        The curve index, parameter value and point of every sample,
        ordered by curve and then by parameter.

    """
    curve = np.repeat(np.arange(count), 2)
    t = np.tile([0.0, 1.0], count)
    p = np.asarray(forward(curve, t), dtype=float)
    ends = p.reshape(count, 2, 2)
    finite = np.isfinite(ends).all(axis=(1, 2))
    with np.errstate(invalid='ignore'):
        extent = np.ptp(ends, axis=1).max(axis=1)
    extent = np.where(finite & (extent != 0), extent, 1.0)
    tol = sagitta_fraction * extent
    # The chords still to test, by the index of their first sample.
    active = np.arange(0, 2 * count, 2)
    for _ in range(max_depth):
        mid_t = 0.5 * (t[active] + t[active + 1])
        mid_p = forward(curve[active], mid_t)
        d = _point_segment_distance(mid_p, p[active], p[active + 1])
        bad = np.isfinite(d) & (d > tol[curve[active]])
        split = active[bad]
        if not len(split):
            break
        curve = np.insert(curve, split + 1, curve[split])
        t = np.insert(t, split + 1, mid_t[bad])
        p = _insert_after(p, split, mid_p[bad])
        # Every other chord is final.
        active = _halves(split)
    return curve, t, p


def _densify_lonlat_path(projection, lons, lats,
                         sagitta_fraction=_SAGITTA_FRACTION):
    """
    The image of a coarse longitude and latitude polyline, densified.

    Each edge (linear in longitude and latitude between two consecutive
    coarse vertices) is densified independently, so a meridian, a
    parallel or a diagonal edge are all handled the same way: the edge
    is subdivided until its projected image's chords stay within
    ``sagitta_fraction`` of the projected extent of the true projected
    curve.  A degenerate edge (both endpoints project to the same
    point, as happens at a pole) is left as a single step.

    Returns one ``(lonlat, xy)`` pair of (N, 2) arrays per coarse edge,
    each ending on the first sample of the next, as
    :func:`_ring_from_edges` takes them.
    """
    lons = np.asarray(lons, dtype=float)
    lats = np.asarray(lats, dtype=float)
    geodetic = projection.as_geodetic()
    lon0, dlon = lons[:-1], np.diff(lons)
    lat0, dlat = lats[:-1], np.diff(lats)

    def forward(edge, t):
        lo = lon0[edge] + t * dlon[edge]
        la = lat0[edge] + t * dlat[edge]
        return projection.transform_points(geodetic, lo, la)[:, :2]

    edge, t, xy = _densify_curves(forward, len(lons) - 1, sagitta_fraction)
    # Each edge's last sample is the next edge's first; keep it only on
    # the final edge.
    keep = np.ones(len(edge), dtype=bool)
    keep[:-1] = edge[:-1] == edge[1:]
    keep[-1] = True
    edge, t, xy = edge[keep], t[keep], xy[keep]
    lonlat = np.column_stack([lon0[edge] + t * dlon[edge],
                              lat0[edge] + t * dlat[edge]])
    starts = np.searchsorted(edge, np.arange(len(lons)))
    # The last edge ends on its own last sample.
    starts[-1] -= 1
    return [(lonlat[a:b + 1], xy[a:b + 1])
            for a, b in zip(starts[:-1], starts[1:])]


def _ring_from_edges(edges):
    """
    A closed boundary ring from consecutive edges, each a pair of source
    and projected samples that ends where the next begins, and the source
    outline it is the image of.

    A degenerate edge (both ends at a pole, for instance) can leave a
    projected point repeated; the repeat is dropped so the ring has no
    zero-length segment.
    """
    outline = np.vstack([edges[0][0][:1]] + [src[1:] for src, _ in edges])
    xy = np.vstack([edges[0][1][:1]] + [dst[1:] for _, dst in edges])
    keep = np.ones(len(xy), dtype=bool)
    keep[1:] = np.any(np.diff(xy, axis=0) != 0, axis=1)
    ring = xy[keep]
    if not np.array_equal(ring[0], ring[-1]):
        ring = np.vstack([ring, ring[:1]])
    return ring, outline


def _bisect(within, lo, hi, iterations=60):
    """
    Largest value in ``[lo, hi]`` for which ``within`` is true, assuming
    ``within(lo)`` is true and ``within`` is false beyond some threshold
    in ``[lo, hi]``.

    """
    for _ in range(iterations):
        mid = 0.5 * (lo + hi)
        if within(mid):
            lo = mid
        else:
            hi = mid
    return lo


# -- boundaries built from a declared outline --------------------------------

def _declare(projection, xy, outline, crs=None):
    """
    The declaration of a projection whose boundary *xy* is the image of
    *outline*, given in *crs* (by default the projection's own geodetic
    system).
    """
    return Declaration(
        crs if crs is not None else projection.as_geodetic(),
        np.asarray(xy, dtype=float), np.asarray(outline, dtype=float))


def box_declaration(projection, ring, lons, lats, crs=None):
    """
    The declaration of a rectangular map, whose boundary *ring* has four
    corners that are the images of the corners of the box *lons*, *lats*
    (each a closed five-vertex path) in *crs*.
    """
    return _declare(projection, np.asarray(ring.coords),
                    np.column_stack([lons, lats]), crs)


def lonlat_path(projection, lons, lats, **fields):
    """
    The boundary drawn through the image of the closed longitude and
    latitude path *lons*, *lats*, each edge densified along its own true
    image, and declared as that path.
    """
    points, outline = _ring_from_edges(
        _densify_lonlat_path(projection, lons, lats))
    return Boundary.around(points,
                           declaration=_declare(projection, points, outline),
                           **fields)


# -- declarations found by inverting the boundary ----------------------------

def _inverted_path(projection, xy, reference, extent):
    """
    The source curve of the boundary polyline *xy*, found by inverting it.

    A straight boundary segment is a curve in the source.  It is sampled
    until the image of the middle of each source chord is within the
    sagitta budget of the map's *extent* of the boundary, the test the
    boundaries built forward from a source path are held to.  Longitude runs on
    continuously from within half a turn of *reference*.  Returns ``None``
    if a sample does not invert, if the sampling does not converge, or if
    two consecutive samples are more than a quarter turn apart.

    Halving the chords of a smooth curve shrinks their largest offset
    about fourfold, so the sampling is taken not to converge as soon as
    one level of refinement fails to shrink it at all.  That is what
    happens where the projection has lost its precision, and it stops the
    sampling doubling on every level.
    """
    geodetic = projection.as_geodetic()

    def inverse(t):
        k = np.minimum(np.floor(t).astype(np.intp), len(xy) - 2)
        point = xy[k] + (t - k)[:, None] * (xy[k + 1] - xy[k])
        ll = geodetic.transform_points(projection, point[:, 0],
                                       point[:, 1])[:, :2]
        ll[:, 0] = reference + _wrap(ll[:, 0] - reference, 360.0)
        return ll

    tol = _SAGITTA_FRACTION * extent
    index = np.arange(len(xy), dtype=float)
    ll = inverse(index)
    # The chords still to test, by the index of their first sample.
    active = np.arange(len(xy) - 1)
    worst = np.inf
    for _ in range(20):
        if not np.isfinite(ll).all():
            return None
        step = ll[active + 1] - ll[active]
        mid = ll[active] + 0.5 * np.column_stack([_wrap(step[:, 0], 360.0),
                                                  step[:, 1]])
        img = projection.transform_points(geodetic, mid[:, 0],
                                          mid[:, 1])[:, :2]
        k = np.minimum(np.floor(index[active]).astype(np.intp), len(xy) - 2)
        off = _point_segment_distance(img, xy[k], xy[k + 1])
        bad = ~(off <= tol)
        if not bad.any():
            break
        # A midpoint that does not project counts as infinitely far off.
        previous, worst = worst, np.nan_to_num(off[bad], nan=np.inf).max()
        if not worst < previous:
            return None
        split = active[bad]
        t = 0.5 * (index[split] + index[split + 1])
        index = np.insert(index, split + 1, t)
        ll = _insert_after(ll, split, inverse(t))
        # Every other chord is final.
        active = _halves(split)
    else:
        return None
    step = _wrap(np.diff(ll[:, 0]), 360.0)
    if np.abs(step).max() > 90.0:
        return None
    ll[1:, 0] = ll[0, 0] + np.cumsum(step)
    return ll


def inverse_declaration(projection):
    """
    The declaration of a projection whose domain is the image of one
    closed curve on the globe, found by inverting its boundary once.

    The projection states this by setting ``_declared_by_inversion``: its
    boundary lies where it is computable and one to one, such as the
    shrunken horizon of an orthographic map.

    If the inverted curve closes on itself in longitude, the region is
    its inside when that holds the middle of the map and its outside
    otherwise.  If it runs once round the globe, the region is the side
    that holds the middle of the map, up to that side's pole.  Returns
    ``None`` for any other curve, for instance one through a pole.
    """
    if not getattr(projection, '_declared_by_inversion', False):
        return None
    geodetic = projection.as_geodetic()
    xy = shapely.get_coordinates(projection.boundary)
    centre = np.asarray(projection.domain.centroid.coords)[0]
    middle = geodetic.transform_points(projection, centre[:1],
                                       centre[1:])[0, :2]
    ll = _inverted_path(projection, xy, middle[0], _extent(projection))
    if ll is None:
        return None
    turn = ll[-1, 0] - ll[0, 0]
    if abs(turn) < 180.0:
        middle[0] += 360.0 * np.round(
            (0.5 * (ll[:, 0].min() + ll[:, 0].max()) - middle[0]) / 360.0)
        inside = shapely.Polygon(ll).contains(shapely.Point(middle))
        return Declaration(geodetic, xy, ll, hole=not inside)
    if not np.isclose(abs(turn), 360.0):
        return None
    # The middle is on the pole's side of the curve where the curve
    # passes nearest its meridian.
    k = np.argmin(np.abs(((ll[:, 0] - middle[0]) + 180.0) % 360.0 - 180.0))
    pole = 90.0 if middle[1] > ll[k, 1] else -90.0
    return Declaration(geodetic, xy, ll, pole=pole)
