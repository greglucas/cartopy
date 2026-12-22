# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
#
# cython: embedsignature=True
# cython: freethreading_compatible = True

"""
Adaptive resampling of source curves into a projection.

Source edges are straight in a projected CRS and geodesics in a geodetic
CRS.  Each edge is subdivided until its projected midpoint and quarter
points lie within a threshold of the straight chord between its projected
ends.  This bounds the error at the probes, not everywhere along an
arbitrary transform.

A point PROJ cannot place comes back non-finite, and an interval that is
still unresolved at the level limit gets a non-finite separator and a
RuntimeWarning.  Callers keep the finite runs apart and never assemble a
ring across a separator.
"""
from functools import lru_cache

cimport cython
from libc.math cimport NAN, fabs, isfinite

import warnings

import numpy as np


ctypedef struct Point:
    double x
    double y


cdef class Interpolator:
    """
    Turns a pair of source-space points into a projected midpoint.

    A fresh :class:`Interpolator` is built once per (source CRS,
    destination projection) pair by :func:`_interpolator` and reused for
    every line resampled between them.
    """
    cdef object affine
    cdef readonly transformer
    cdef bint to_180
    # Horizontal period of the destination plane, or 0 if the destination
    # is not periodic. PROJ does not always wrap its output into the
    # declared strip, so periodic projections declare ``_x_period`` and
    # projected x is folded back into range here.
    cdef double x_period
    cdef double x_min

    def __cinit__(self):
        self.to_180 = False
        self.x_period = 0
        self.x_min = 0

    cdef void init(self, src_crs, dest_crs) except *:
        # Through cartopy's transformer cache, so resampling shares one
        # PROJ pipeline with every other transform between the same two
        # systems.  Imported here because cartopy.crs imports this module.
        from cartopy.crs import _get_transformer_from_crs
        edge = getattr(dest_crs, '_built_boundary', None)
        self.affine = (edge.native_affine
                       if edge is not None and src_crs == edge.native_crs
                       else None)
        self.transformer = _get_transformer_from_crs(src_crs, dest_crs)
        self.to_180 = (
            self.transformer.name == "noop" and
            getattr(src_crs, "_x_period", None) == 360.0
        )
        x_period = getattr(dest_crs, "_x_period", None)
        if x_period:
            self.x_period = x_period
            self.x_min = dest_crs.x_limits[0]

    cdef double[:, :] project_points(self, double[:, :] src_xy) except *:
        """
        Batch-project an (N, 2) array of source coordinates.

        Uses ``errcheck=False``, so a point PROJ cannot place comes back as
        inf rather than raising. Refinement retains gaps between finite runs.
        """
        src = np.asarray(src_xy)
        if self.affine is not None:
            matrix, offset = self.affine
            return src @ matrix.T + offset

        xx, yy = self.transformer.transform(src[:, 0], src[:, 1],
                                            errcheck=False)

        result = np.empty((len(xx), 2), dtype=np.float64)
        result[:, 0] = xx
        result[:, 1] = yy

        if self.to_180:
            # Only wrap finite values; inf % 360 is nan and must be excluded.
            wrap = np.isfinite(result[:, 0]) & (
                (result[:, 0] > 180) | (result[:, 0] < -180))
            result[wrap, 0] = ((result[wrap, 0] + 180) % 360) - 180

        if self.x_period > 0:
            wrap = np.isfinite(result[:, 0]) & (
                (result[:, 0] < self.x_min) |
                (result[:, 0] > self.x_min + self.x_period))
            result[wrap, 0] = self.x_min + (
                (result[wrap, 0] - self.x_min) % self.x_period)

        return result

    cdef double[:, :] chord_midpoints(self, double[:, :] a,
                                      double[:, :] b) except *:
        """
        Return the source-space midpoint of each (a[i], b[i]) pair.

        Must be symmetric under swapping a and b, so that resampling a line
        from either end produces the same points.
        """
        raise NotImplementedError


cdef class CartesianInterpolator(Interpolator):
    """Interpolates straight in the source plane."""

    cdef double[:, :] chord_midpoints(self, double[:, :] a,
                                      double[:, :] b) except *:
        # The arithmetic mean is exact for a straight source line, and is
        # symmetric under swapping a and b because float addition is
        # commutative.
        cdef Py_ssize_t i, n = a.shape[0]
        result = np.empty((n, 2), dtype=np.float64)
        cdef double[:, :] res = result
        for i in range(n):
            res[i, 0] = (a[i, 0] + b[i, 0]) * 0.5
            res[i, 1] = (a[i, 1] + b[i, 1]) * 0.5
        return res


cdef class SphericalInterpolator(Interpolator):
    """Interpolates along the geodesic, for geodetic source coordinates."""
    cdef object geod

    cdef void init(self, src_crs, dest_crs) except *:
        Interpolator.init(self, src_crs, dest_crs)
        self.geod = src_crs.get_geod()

    cdef double[:, :] chord_midpoints(self, double[:, :] a,
                                      double[:, :] b) except *:
        # geod.inv/geod.fwd are not symmetric under swapping their start and
        # end points (each walks the geodesic from its own first argument),
        # so pick a canonical, order-independent endpoint to walk from
        # here. That way a chord and its reverse always ask the geodesic
        # for the same walk, and get back the same midpoint bit for bit.
        cdef Py_ssize_t i, n = a.shape[0]
        lo = np.empty((n, 2), dtype=np.float64)
        hi = np.empty((n, 2), dtype=np.float64)
        cdef double[:, :] lo_v = lo
        cdef double[:, :] hi_v = hi
        for i in range(n):
            if (a[i, 0] < b[i, 0] or
                    (a[i, 0] == b[i, 0] and a[i, 1] <= b[i, 1])):
                lo_v[i, 0] = a[i, 0]
                lo_v[i, 1] = a[i, 1]
                hi_v[i, 0] = b[i, 0]
                hi_v[i, 1] = b[i, 1]
            else:
                lo_v[i, 0] = b[i, 0]
                lo_v[i, 1] = b[i, 1]
                hi_v[i, 0] = a[i, 0]
                hi_v[i, 1] = a[i, 1]

        azim, _, dist = self.geod.inv(lo[:, 0], lo[:, 1], hi[:, 0], hi[:, 1])
        mid_lon, mid_lat, _ = self.geod.fwd(
            lo[:, 0], lo[:, 1], azim, dist * 0.5)

        # geod.fwd normalises its longitude to [-180, 180], which can put
        # the midpoint of a chord on or ending at the antimeridian on the
        # opposite edge from the chord, and the split test would then
        # subdivide it to the depth limit.  Shift the midpoint by whole
        # turns to within 180 degrees of the canonical endpoint.  That
        # endpoint depends only on the unordered pair, so the result
        # stays symmetric.
        mid_lon = mid_lon + 360.0 * np.round((lo[:, 0] - mid_lon) / 360.0)

        result = np.empty((n, 2), dtype=np.float64)
        result[:, 0] = mid_lon
        result[:, 1] = mid_lat
        return result


# Largest number of times a single source segment may be halved while
# searching for a smooth enough approximation.
cdef int MAX_DEPTH = 16


cdef bint _needs_split(const Point &a, const Point &b, const Point &probe,
                       double threshold, double fraction) noexcept nogil:
    """Whether *probe* lies further than *threshold* from its chord point."""
    cdef double dx = probe.x - ((1 - fraction) * a.x + fraction * b.x)
    cdef double dy = probe.y - ((1 - fraction) * a.y + fraction * b.y)
    return dx * dx + dy * dy > threshold * threshold


cdef unsigned char[:] _compute_split(double[:, :] pa, double[:, :] pb,
                                     double[:, :] probes, double threshold,
                                     double period):
    """Check three probes and periodic continuity in one pass per chord."""
    cdef Py_ssize_t i, j, n = pa.shape[0]
    split_arr = np.zeros(n, dtype=np.uint8)
    cdef unsigned char[:] split = split_arr
    cdef Point a, b, m
    cdef bint finite_a, finite_b, finite_m
    cdef double fraction
    for i in range(n):
        finite_a = isfinite(pa[i, 0]) and isfinite(pa[i, 1])
        finite_b = isfinite(pb[i, 0]) and isfinite(pb[i, 1])
        a.x, a.y = pa[i, 0], pa[i, 1]
        b.x, b.y = pb[i, 0], pb[i, 1]
        if period > 0 and fabs(b.x - a.x) > period / 2:
            split[i] = 1
            continue
        for j in range(3):
            m.x, m.y = probes[i + j * n, 0], probes[i + j * n, 1]
            finite_m = isfinite(m.x) and isfinite(m.y)
            if not (finite_a and finite_b and finite_m):
                if finite_a or finite_b or finite_m:
                    split[i] = 1
                    break
            else:
                fraction = 0.5 if j == 0 else (0.25 if j == 1 else 0.75)
                if _needs_split(a, b, m, threshold, fraction):
                    split[i] = 1
                    break
    return split


# Large enough for the source and projection pairs of a multi-panel figure,
# since each interpolator builds a PROJ transformer.  Bounded so that the
# cache does not keep projections alive indefinitely.
@lru_cache(maxsize=32)
def _interpolator_for(src_kind, dest_kind, src_crs, dest_projection):
    # The interpolator for the pair; see _interpolator for the key.

    cdef Interpolator interpolator
    if src_crs.is_geodetic():
        interpolator = SphericalInterpolator()
    else:
        interpolator = CartesianInterpolator()
    interpolator.init(src_crs, dest_projection)
    return interpolator


def _interpolator(src_crs, dest_projection):
    """
    The interpolator for a source system and a destination projection.

    The pair of systems does not identify the interpolator on its own.  Two
    systems PROJ describes the same way compare and hash equal, and
    RotatedGeodetic and RotatedPole are exactly that: one says its edges are
    geodesics and the other says they are straight, and they would otherwise
    share a cache entry and take whichever answer was asked for first.  What
    separates them is their class, so that is what the key is made of.
    """
    return _interpolator_for(type(src_crs), type(dest_projection),
                             src_crs, dest_projection)


def project(coords, src_crs, dest_projection):
    """
    Project an (N, 2) array of source coordinates without inserting any.

    Each point is projected exactly as :func:`resample` projects its input
    vertices, so a point given here and the same point given as a vertex to
    :func:`resample` come back identical. A point PROJ cannot place comes
    back non-finite.
    """
    cdef Interpolator interpolator = _interpolator(src_crs, dest_projection)
    coords = np.ascontiguousarray(np.asarray(coords, dtype=np.float64)[:, :2])
    return np.asarray(interpolator.project_points(coords))


@cython.boundscheck(False)
@cython.wraparound(False)
cdef double[:, :] _cartesian_probes(double[:, :] pts, bint include_input):
    """Build planar midpoint/quarter probes in one allocation."""
    cdef Py_ssize_t n = pts.shape[0] - 1
    cdef Py_ssize_t offset = pts.shape[0] if include_input else 0
    cdef Py_ssize_t i, j
    cdef double midpoint
    cdef double[:, :] batch = np.empty((offset + 3 * n, 2), dtype=np.float64)
    for i in range(offset):
        batch[i, 0], batch[i, 1] = pts[i, 0], pts[i, 1]
    for i in range(n):
        for j in range(2):
            midpoint = (pts[i, j] + pts[i + 1, j]) * 0.5
            batch[offset + i, j] = midpoint
            batch[offset + n + i, j] = (pts[i, j] + midpoint) * 0.5
            batch[offset + 2 * n + i, j] = (midpoint + pts[i + 1, j]) * 0.5
    return batch


def resample(coords, src_crs, dest_projection, threshold=None,
            return_source=False):
    """
    Adaptively approximate a source curve using three chord-error probes.

    Every input vertex is projected and kept; extra points are inserted
    between consecutive vertices, by symmetric midpoint subdivision, until
    the straight line between each pair of resampled points would not
    visibly depart from the true projected curve. *coords* is treated as
    an ordinary polyline; a closed ring is not special-cased, so its first
    and last points are each resampled and returned like any other vertex.

    Parameters
    ----------
    coords : array_like
        An (N, 2) array of source coordinates.
    src_crs : cartopy.crs.CRS
        The coordinate system *coords* is expressed in.
    dest_projection : cartopy.crs.Projection
        The projection to resample into.
    threshold : float, optional
        The largest distance, in destination units, a projected probe may
        lie from the matching point of its chord.  Because the probe is
        compared with a point at the same fraction along the chord, a jump
        along the chord also fails.  Defaults to
        ``dest_projection.threshold``.
    return_source : bool, optional
        If True, also return the source-space coordinate of every point in
        the result: the input vertices plus every inserted midpoint (a
        geodesic midpoint, for a geodetic source), in the same order as
        the destination array.  Defaults to False.

    Returns
    -------
    numpy.ndarray or tuple of numpy.ndarray
        By default, an (M, 2) float64 array of projected destination
        coordinates, in the same order as *coords*. Non-finite rows delimit
        intervals which cannot be drawn. After 16 subdivision levels, any
        remaining unresolved intervals receive non-finite separators and a
        RuntimeWarning. Callers must split lines there and reject incomplete
        polygon rings.

        If *return_source* is True, a ``(dest, source)`` tuple instead:
        *dest* as above, and the matching (M, 2) array of source
        coordinates, such that ``dest[i]`` is the projection of
        ``source[i]``.

    """
    xy, src, _ = _resample_keyed(coords, src_crs, dest_projection, threshold)
    return (xy, src) if return_source else xy


def resample_curves(curves, src_crs, dest_projection):
    """
    Resample several curves into a projection in one batch.

    Each curve comes back exactly as :func:`resample` would return it on
    its own; batching only saves the fixed cost of a call per curve.
    """
    coords = np.vstack(curves)
    ends = np.cumsum([len(c) for c in curves])
    # The segments joining one curve to the next are never subdivided, so
    # every inserted point sorts between two vertices of one curve.
    xy, _, keys = _resample_keyed(coords, src_crs, dest_projection, None,
                                  ends[:-1] - 1)
    cuts = ends[:-1]
    if keys is not None:
        cuts = np.searchsorted(keys, cuts * 2.0 ** (MAX_DEPTH + 1))
    return np.split(xy, cuts)


def _resample_keyed(coords, src_crs, dest_projection, threshold,
                    breaks=None):
    """
    The work of :func:`resample`, also returning the sorted position keys
    of the output points, or None if no point was inserted.  The segments
    numbered in *breaks* are never subdivided.
    """
    cdef:
        Interpolator interpolator
        double[:, :] a_src, b_src, a_dst, b_dst, mid_src, quarter_src
        double[:, :] quarter_dest, probes, added, dst, new_probes
        double[:, :] pair_a, pair_b
        double[:] keys, new_keys, out_keys
        double[:, :] out_src, out_dst
        unsigned char[:] split
        double span, half
        Py_ssize_t level, n_active, n_split, c, i, j, k

    coords = np.ascontiguousarray(coords, dtype=np.float64)
    if coords.ndim != 2 or coords.shape[1] != 2:
        raise ValueError("coords must be an (N, 2) array")
    if threshold is None:
        threshold = dest_projection.threshold
    if not np.isfinite(threshold) or threshold <= 0:
        raise ValueError("threshold must be finite and positive")

    interpolator = _interpolator(src_crs, dest_projection)

    pts_arr = coords
    # Exact affine/no-op paths need no probes. Other paths project input
    # vertices and first-level probes together in one Transformer call.
    xy_arr = None
    if (pts_arr.shape[0] < 2 or interpolator.affine is not None
            or interpolator.transformer.name == 'noop'):
        xy_arr = np.asarray(interpolator.project_points(pts_arr))

    if pts_arr.shape[0] < 2:
        return xy_arr, pts_arr, None

    if isinstance(interpolator, CartesianInterpolator) and (
            interpolator.affine is not None or (
                interpolator.transformer.name == 'noop'
                and np.array_equal(xy_arr, pts_arr))):
        return xy_arr, pts_arr, None

    # Level 0 probes every input segment. Input vertices that still need
    # projecting share the one batch with the probes.
    n_segments = len(pts_arr) - 1
    include_input = xy_arr is None
    input_size = len(pts_arr) if include_input else 0
    if isinstance(interpolator, CartesianInterpolator):
        batch = np.asarray(_cartesian_probes(pts_arr, include_input))
        mid_src = batch[input_size:input_size + n_segments]
        quarter_src = batch[input_size + n_segments:]
    else:
        mid_src = interpolator.chord_midpoints(pts_arr[:-1], pts_arr[1:])
        quarter_src = interpolator.chord_midpoints(
            np.vstack([pts_arr[:-1], mid_src]),
            np.vstack([mid_src, pts_arr[1:]]))
        arrays = [mid_src, quarter_src]
        if include_input:
            arrays.insert(0, pts_arr)
        batch = np.vstack(arrays)
    projected = np.asarray(interpolator.project_points(batch))
    # The quarter probes become the halves' midpoints if their segment
    # splits.
    quarter_dest = projected[input_size + n_segments:]
    if include_input:
        xy_arr = projected[:input_size]
    probes = projected[input_size:]

    # The active set holds the segments still to be tested at this level.
    # Row i of each array describes one segment: its endpoints in both
    # planes, its midpoint and quarter points in the source plane, and its
    # probes projected into the destination, stacked as all midpoints then
    # all first quarters then all third quarters. A segment that passes is
    # final: its endpoints and probes would be the same at every later
    # level, so it is never tested again. A segment that fails is replaced
    # by its two halves, whose midpoints are its quarter points, already
    # projected. Only the halves' own quarter points are new, so each
    # inserted vertex costs at most four projected points.
    a_src, b_src = pts_arr[:-1], pts_arr[1:]
    a_dst, b_dst = xy_arr[:-1], xy_arr[1:]
    # Each output point has a position key that sorts it into place: input
    # vertex i sits at i * span, and a midpoint sits halfway between its
    # segment's endpoints. The span leaves room for MAX_DEPTH + 1 halvings,
    # and every key is an integer small enough to be exact in a double.
    span = 2.0 ** (MAX_DEPTH + 1)
    half = span / 4
    inserted = []
    keys_out = None
    for level in range(MAX_DEPTH + 1):
        n_active = probes.shape[0] // 3
        split = _compute_split(a_dst, b_dst, probes, threshold,
                               interpolator.x_period)
        if level == 0 and breaks is not None:
            for i in breaks:
                split[i] = 0
        n_split = 0
        for i in range(n_active):
            n_split += split[i]
        if n_split == 0:
            break
        if level == 0:
            keys = np.arange(n_active, dtype=np.float64) * span + span / 2
        if level == MAX_DEPTH:
            # An unresolved interval becomes a gap, never an accepted
            # chord.
            for i in range(n_active):
                if split[i]:
                    probes[i, 0] = NAN
                    probes[i, 1] = NAN
            warnings.warn("Projection refinement limit reached; unresolved "
                          "intervals are represented by non-finite separators",
                          RuntimeWarning, stacklevel=2)

        # Record the inserted midpoints as rows of key, source, destination.
        added_arr = np.empty((n_split, 5), dtype=np.float64)
        added = added_arr
        k = 0
        for i in range(n_active):
            if split[i]:
                added[k, 0] = keys[i]
                added[k, 1] = mid_src[i, 0]
                added[k, 2] = mid_src[i, 1]
                added[k, 3] = probes[i, 0]
                added[k, 4] = probes[i, 1]
                k += 1
        inserted.append(added_arr)
        if level == MAX_DEPTH:
            break

        # Replace each failed segment by its two halves: rows below c are
        # first halves (start to midpoint, probed at the first quarter) and
        # rows from c are second halves (midpoint to end, probed at the
        # third quarter). pair_a stacks the halves' start points and
        # midpoints, pair_b their midpoints and end points, so their chord
        # midpoints are the halves' quarter points in the probe order.
        c = n_split
        # One allocation holds every array of the next level.
        halves = np.empty((20 * c, 2), dtype=np.float64)
        pair_a, pair_b = halves[:4 * c], halves[4 * c:8 * c]
        dst, new_probes = halves[8 * c:12 * c], halves[12 * c:18 * c]
        new_keys = halves[18 * c:, 0]
        k = 0
        for i in range(n_active):
            if not split[i]:
                continue
            new_keys[k] = keys[i] - half
            new_keys[c + k] = keys[i] + half
            for j in range(2):
                pair_a[k, j] = a_src[i, j]
                pair_a[c + k, j] = mid_src[i, j]
                pair_a[2 * c + k, j] = quarter_src[i, j]
                pair_a[3 * c + k, j] = quarter_src[n_active + i, j]
                pair_b[k, j] = quarter_src[i, j]
                pair_b[c + k, j] = quarter_src[n_active + i, j]
                pair_b[2 * c + k, j] = mid_src[i, j]
                pair_b[3 * c + k, j] = b_src[i, j]
                dst[k, j] = a_dst[i, j]
                dst[c + k, j] = probes[i, j]
                dst[2 * c + k, j] = probes[i, j]
                dst[3 * c + k, j] = b_dst[i, j]
                new_probes[k, j] = quarter_dest[i, j]
                new_probes[c + k, j] = quarter_dest[n_active + i, j]
            k += 1
        keys = new_keys
        half /= 2
        a_src, mid_src = pair_a[:2 * c], pair_a[2 * c:]
        b_src = pair_b[2 * c:]
        a_dst, b_dst = dst[:2 * c], dst[2 * c:]
        probes = new_probes
        quarter_src = interpolator.chord_midpoints(pair_a, pair_b)
        quarter_dest = interpolator.project_points(quarter_src)
        probes[2 * c:, :] = quarter_dest

    if inserted:
        # Gather the input vertices and every inserted point, then put
        # them in key order.
        n_out = len(pts_arr) + sum(len(block) for block in inserted)
        out_keys_arr = np.empty(n_out, dtype=np.float64)
        out_src_arr = np.empty((n_out, 2), dtype=np.float64)
        out_dst_arr = np.empty((n_out, 2), dtype=np.float64)
        out_keys, out_src, out_dst = out_keys_arr, out_src_arr, out_dst_arr
        a_src, a_dst = pts_arr, xy_arr
        for i in range(a_src.shape[0]):
            out_keys[i] = i * span
            for j in range(2):
                out_src[i, j] = a_src[i, j]
                out_dst[i, j] = a_dst[i, j]
        k = a_src.shape[0]
        for added in inserted:
            for i in range(added.shape[0]):
                out_keys[k] = added[i, 0]
                for j in range(2):
                    out_src[k, j] = added[i, 1 + j]
                    out_dst[k, j] = added[i, 3 + j]
                k += 1
        order = np.argsort(out_keys_arr)
        pts_arr, xy_arr = out_src_arr[order], out_dst_arr[order]
        keys_out = out_keys_arr[order]

    return xy_arr, pts_arr, keys_out


@cython.boundscheck(False)
@cython.wraparound(False)
def ray_crossings(const double[:, :] ring, const double[:, :] points):
    """
    Count ring crossings for each point, using O(points) working memory.

    Each edge is taken from its lower end to its upper end, whichever way
    the ring runs along it, so an edge that the ring runs along and back,
    such as a line out to a pole and back, is crossed twice or not at all,
    even by the ray from a point on it.
    """
    if ring.shape[1] != 2 or points.shape[1] != 2:
        raise ValueError('ring and points must have shape (N, 2)')
    cdef Py_ssize_t i, j, count
    cdef double px, py, x0, y0, x1, y1, side
    result = np.zeros(points.shape[0], dtype=np.intp)
    cdef Py_ssize_t[:] crossings = result
    with nogil:
        for i in range(points.shape[0]):
            px, py = points[i, 0], points[i, 1]
            count = 0
            for j in range(ring.shape[0] - 1):
                x0, y0 = ring[j, 0], ring[j, 1]
                x1, y1 = ring[j + 1, 0], ring[j + 1, 1]
                if (y0 > py) != (y1 > py):
                    if y1 < y0:
                        x0, y0, x1, y1 = x1, y1, x0, y0
                    side = (x1 - x0) * (py - y0) - (px - x0) * (y1 - y0)
                    if side > 0:
                        count += 1
            crossings[i] = count
    return result
