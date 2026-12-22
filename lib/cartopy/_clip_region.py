# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
"""
Clip regions: the part of a source coordinate system that a projection can
draw.

A projection maps only part of the globe onto its map, and it maps that part
with cuts (the antimeridian of a cylindrical map, the seam of a conic, the
horizon of an azimuthal view).  The *clip region* is the part of the source
plane that the projection maps finitely and continuously into its domain.
Its boundary is the inverse image of the domain boundary, and every cut is
part of that boundary because both sides of a cut land on the domain edge.

Geometry is approximated and clipped in the source plane before projection.
The region is a list of faces, one per continuously projected part, and
the seams: the curves the projection is cut along, which are the parts of
the face outlines that the map draws on its boundary, and the cuts through
the faces.  Each face stops a very short way inside its seams, so that
every point of it is strictly on one side of every seam and the projection
draws it in one place.  A cut is a slit in its face.  The clip draws
geometry that runs along such an outline by walking the map's boundary,
and puts a vertex on it on the boundary.

Building a clip region is a one-off per (projection, source CRS) pair.  A
projection normally declares the source region its boundary was built from
(:class:`Declaration`), and the faces are its periodic copies.  A
projection without a declaration takes the inversion fallback:

1. Densify the domain boundary and invert it into the source plane.  A
   sample the projection cannot round-trip is retried on the boundary
   moved inside by the sagitta budget.  Any segment whose inverted ends
   are far apart is subdivided, so a collapsed pole vertex becomes a short
   smooth arc.
2. Node the inverted boundary, its periodic copies and the layout rectangle
   of the source plane, polygonize, and keep the faces whose interiors
   project into the domain.  All the inverted linework is a seam; where it
   runs through a face it is a cut.
"""

from functools import cached_property
from typing import NamedTuple

import numpy as np
import shapely

from cartopy._boundary import (
    _SAGITTA_FRACTION,
    _extent,
    _insert_after,
    _wrap,
    inverse_declaration,
)


# -- error budgets ----------------------------------------------------------
#
# Every tolerance the clip compares against is one of three budgets, each a
# fraction of a scale in the coordinates it is compared in.
#
# _SAGITTA_FRACTION, of the projection's extent, in destination units: how
#     far a drawn domain boundary may depart from the true edge of the
#     projection's image.  Boundaries are densified to it (cartopy._boundary,
#     where it is defined).
# _CURVE_FRACTION, of the span of a face or of a source plane, in source
#     units: how far a polyline standing for a source curve (a geodesic, or
#     a curve moved into the clipping CRS) may depart from that curve.
# _SEAM_FRACTION, of the width of the source plane, in source units: how
#     far the faces stop short of the seams, cuts and limbs.  A point this
#     far inside a seam is on one side of it whatever rounding GEOS and
#     PROJ add, so it is far above double rounding of the source
#     coordinates, and it is far below the curve budget, so that the
#     strip left out is narrower than any curve is known to.  On a
#     longitude and latitude plane it is about a tenth of a metre.
_CURVE_FRACTION = 1e-6
_SEAM_FRACTION = 1e-9
assert 1e3 * np.finfo(float).eps < _SEAM_FRACTION <= 1e-3 * _CURVE_FRACTION

# A face or sliver with at least this many edges is indexed, so that a line
# is overlaid with only the part of it nearby.  An overlay with a polygon of
# about this many edges takes as long as finding that part.
_MANY_EDGES = 4000

# -- inversion fallback only ------------------------------------------------
#
# A projection with no declaration has its boundary inverted and noded.
# These govern that build and nothing else.
#
# Allowed round-trip error, as a fraction of the extent, for a boundary
# sample to count as computable.  A sample that fails is retried on the
# boundary moved inside by the sagitta budget.
_ROUNDTRIP_TOL = 1e-3
# Largest step in source units allowed between consecutive inverted samples
# before the boundary segment between them is subdivided.
_MAX_STEP_DEG = 3.0
_MAX_REFINE_DEPTH = 12
# The grid, in degrees, a longitude and latitude arrangement is noded on.
_GRID_SIZE_DEG = 1e-9
# How near a pole, in degrees, the end of an inverted boundary polyline
# has to fall before it is placed on the pole itself, so the faces either
# side of a boundary through a pole meet at one vertex.
_POLE_SNAP_DEG = 0.05


# -- the source plane --------------------------------------------------------

class SourcePlane(NamedTuple):
    """
    What the clip needs to know about the plane a geometry is drawn in.

    Attributes
    ----------
    lonlat
        Whether the plane is longitude and latitude-like: a 360 unit wide
        strip between poles at the top and bottom.
    period
        The width after which the plane repeats, or ``None`` if it does
        not repeat.
    x_limits, y_limits
        The extent of the plane, or ``None`` if the system does not say.
    """

    lonlat: bool
    period: float | None
    x_limits: tuple | None
    y_limits: tuple | None


def _source_plane(src_crs):
    """The :class:`SourcePlane` of a source coordinate system."""
    if src_crs.is_geodetic():
        return SourcePlane(True, 360.0, (-180.0, 180.0), (-90.0, 90.0))
    try:
        x_limits = src_crs.x_limits
        y_limits = src_crs.y_limits
    except (AttributeError, NotImplementedError):
        return SourcePlane(False, None, None, None)
    if x_limits is None or y_limits is None:
        return SourcePlane(False, None, None, None)
    x_limits = tuple(x_limits)
    y_limits = tuple(y_limits)
    lonlat = (src_crs.is_geographic and x_limits[1] - x_limits[0] == 360
              and y_limits == (-90, 90))
    period = getattr(src_crs, '_x_period', None)
    if period is None and lonlat:
        period = 360.0
    return SourcePlane(lonlat, period, x_limits, y_limits)


def _plane_offset(src_crs, crs):
    """
    The x offset from the plane of *crs* to the plane of *src_crs*, or
    ``None`` if the two planes differ by more than a translation in x.

    Two longitude and latitude systems on the same datum that differ only
    in prime meridian are the same plane shifted.
    """
    from cartopy.crs import _get_transformer_from_crs

    if _get_transformer_from_crs(src_crs, crs).name == 'noop':
        return 0.0
    if not (_source_plane(src_crs).lonlat and _source_plane(crs).lonlat):
        return None
    if (src_crs.coordinate_operation is not None
            or crs.coordinate_operation is not None):
        return None
    a = src_crs.datum.to_json_dict()
    b = crs.datum.to_json_dict()
    a.pop('prime_meridian', None)
    b.pop('prime_meridian', None)
    if a != b:
        return None
    return float(src_crs.transform_points(
        crs, np.array([0.0]), np.array([0.0]))[0, 0])


def _shift_into_base_period(x_lo, x_hi, plane):
    """
    How far something spanning *x_lo* to *x_hi* has to move for its centre
    to lie in the source system's own period, which is the one PROJ
    accepts source x in.  Zero for a source plane that does not repeat.
    *plane* has the ``period`` and ``src_x_limits`` of a clip region.
    """
    if not plane.period:
        return 0.0
    centre = 0.5 * (x_lo + x_hi)
    return -plane.period * np.floor(
        (centre - plane.src_x_limits[0]) / plane.period)


def _tile_range(x, x_limits, period):
    """
    The whole periods by which a curve spanning *x* can be shifted and
    still reach *x_limits*, as inclusive bounds.  A copy that stops short
    of the limits by no more than rounding counts as reaching them.
    """
    return (int(np.ceil((x_limits[0] - x.max()) / period - _SEAM_FRACTION)),
            int(np.floor((x_limits[1] - x.min()) / period + _SEAM_FRACTION)))


# -- the clip region ---------------------------------------------------------

class Face:
    """
    One part of a clip region, which the projection draws continuously.

    Parameters
    ----------
    polygon
        The face as a shapely Polygon in source coordinates, wound so that
        it is on the left of its outline.
    shift
        The x translation that moves the face into the source system's own
        period, or ``None`` for a face wider than a period, each piece of
        which is moved on its own.
    seams
        The :class:`_Curve` of the region's seams, or ``None`` if it has
        none.
    seam_tol
        How far the face stops short of the seams.
    """

    def __init__(self, polygon, shift, seams=None, seam_tol=0.0):
        self.polygon = _prepared(polygon)
        self.shift = shift
        self.seam_tol = seam_tol
        self._seams = seams

    @cached_property
    def outline(self):
        """The face's outline as a :class:`_Curve`."""
        return _Curve(self.polygon.boundary)

    @cached_property
    def drawn(self):
        """
        Whether each segment of the outline follows a seam, a cut or a
        limb, and so is drawn on the map's boundary.
        """
        drawn = np.zeros(len(self.outline.first), dtype=bool)
        if self._seams is not None:
            # A segment that follows a seam is seam_tol from it.
            middles = self.outline.first + 0.5 * self.outline.step
            drawn[self._seams.tree.query(
                shapely.points(middles), predicate='dwithin',
                distance=1.5 * self.seam_tol)[0]] = True
        return drawn

    @property
    def guide(self):
        """
        An index over the edges of the face, as a guide to them (see
        :func:`cartopy._clip._intersection_near`), or ``None`` if it has
        too few edges to need one.
        """
        return (self.outline.tree if len(self.outline.first) >= _MANY_EDGES
                else None)

    def _on_outline(self, points):
        """
        The pairs of a point and a drawn segment of the outline that the
        point lies on, as two index arrays.
        """
        if not self.drawn.any():
            return np.empty(0, np.intp), np.empty(0, np.intp)
        point, segment = self.outline.tree.query(
            shapely.points(points), predicate='dwithin',
            distance=0.1 * self.seam_tol)
        keep = self.drawn[segment] & (self.outline.seg_len[segment] > 0)
        return point[keep], segment[keep]

    def on_boundary(self, points):
        """
        Whether each point lies on a part of the outline that is drawn on
        the map's boundary.
        """
        on = np.zeros(len(points), dtype=bool)
        on[self._on_outline(points)[0]] = True
        return on

    def inward(self, points):
        """
        For each point on a drawn part of the outline, the step from it
        into the face that is ``seam_tol`` further from the seam the
        outline follows.  At a corner of the outline that is ``seam_tol``
        further from both seams.  Zero for any other point.
        """
        point, segment = self._on_outline(points)
        along = (self.outline.step[segment]
                 / self.outline.seg_len[segment][:, None])
        total = np.zeros((len(points), 2))
        count = np.zeros(len(points))
        np.add.at(total, point, np.column_stack([-along[:, 1], along[:, 0]]))
        np.add.at(count, point, 1)
        square = (total * total).sum(axis=1)
        # One normal gives a step of seam_tol along it.  Two give the
        # step to where the two lines moved in by seam_tol meet.
        scale = np.divide(count * self.seam_tol, square,
                          out=np.zeros(len(points)), where=square > 1e-6)
        return scale[:, None] * total


def clip_region_for(projection, src_crs):
    """
    The clip region for drawing from *src_crs* into *projection*, built
    once per source system and kept with the projection.

    The key holds the class of the source, since PROJ equality does not
    tell RotatedPole from RotatedGeodetic, and its plane, since equality
    ignores custom limits.
    """
    cache = projection._derived('clip_region.regions', dict)
    key = (type(src_crs), src_crs, _source_plane(src_crs))
    try:
        return cache[key]
    except KeyError:
        region = cache[key] = ClipRegion(projection, src_crs)
        return region


class ClipRegion:
    """
    The region of *src_crs* that *projection* maps into its domain.

    Parameters
    ----------
    projection
        The destination :class:`cartopy.crs.Projection`.
    src_crs
        The source :class:`cartopy.crs.CRS`.

    Attributes
    ----------
    faces
        The clip region as a list of :class:`Face`, one for each part that
        is projected continuously.  For a periodic source they cover three
        periods centred on the origin.  Each face stops
        ``seam_tol`` short of every seam, cut and limb, so the projection
        draws every point of it in one place.  A cut is a slit in its face.
    seam_tol
        How far, in source units, the faces stop short of the seams.
    seams
        The seams, cuts and limbs themselves, as one indexed
        :class:`_Curve`, or ``None`` if there are none.  ``sliver`` is the
        prepared strip ``seam_tol`` either side of them, which no face
        covers.
    period
        The source x period (360 for a geodetic source, the source
        projection's ``_x_period`` otherwise), or ``None`` if the source is
        not periodic.
    """

    # Whether to use a projection's declared region when it has one.  The
    # tests of the inversion fallback turn it off.
    use_declaration = True

    def __init__(self, projection, src_crs):
        self.projection = projection
        self.src_crs = src_crs
        (self.lonlat, self.period, self.src_x_limits,
         self.src_y_limits) = _source_plane(src_crs)
        self._extent = _extent(projection)
        self._set_layout()
        # Whether the source is the projection's native plane, which maps
        # onto the destination by an affine transform.
        self.native = src_crs == projection._built_boundary.native_crs
        declaration = None if self.native else self._declaration()
        self.sliver = self.seams = None
        if self.native:
            self.faces = self._native_faces()
        else:
            if declaration is not None:
                faces, seams, shifts = self._declared_faces(*declaration)
            else:
                faces, seams, shifts = self._inverted_faces()
            self.seam_tol = _SEAM_FRACTION * (self._layout_x[1]
                                              - self._layout_x[0])
            self.faces = self._inset_faces(faces, seams, shifts)
        self._bounds = [face.polygon.bounds for face in self.faces]

    # Each of these indexes is only built if something asks for it, since a
    # map often needs only some of them.

    @cached_property
    def geom(self):
        """The union of the faces, for point queries."""
        return _prepared_union([face.polygon for face in self.faces])

    @cached_property
    def outline_tree(self):
        """
        An index over the segments of every face outline, or ``None`` for
        a region without faces.  They are the only curves the clip compares
        geometry with, so an edge whose curve stays clear of all of them
        lies in the same face whether it is drawn as its chord or as its
        curve.
        """
        return _outline_tree([face.polygon for face in self.faces])

    @cached_property
    def inset_domain(self):
        """The projection's domain moved in by the sagitta budget."""
        return _prepared(self.projection.domain.buffer(
            -_SAGITTA_FRACTION * self._extent, join_style='mitre'))

    def _inset_faces(self, faces, seams, shifts):
        """
        Move the polygons *faces* in from the curves the projection is cut
        along, and return them as :class:`Face` objects.

        *seams* are the parts of the face outlines that are drawn on the
        map's boundary, and the cuts through the faces.  They are widened
        by ``seam_tol`` and removed from the faces.  Every point of what is
        left is strictly on one side of every seam, cut and limb, so the
        projection draws it in one place.  A cut becomes a slit.  The
        other parts of an outline, such as a pole that is a point inside
        the map, stay where they are.
        """
        tol = self.seam_tol
        # GEOS can fill a closed curve that it is given as an open line.
        seams = [shapely.LinearRing(line.coords)
                 if line.geom_type == 'LineString' and line.is_closed
                 else line for line in seams]
        sliver = shapely.union_all(shapely.buffer(
            seams, tol, cap_style='flat', join_style='mitre'))
        self.seams = _Curve(shapely.MultiLineString(
            [shapely.LineString(line.coords) for line in seams]))
        out = []
        for face, shift in zip(faces, shifts):
            inset = shapely.difference(face, sliver)
            if inset.area < face.area - 4 * tol * face.length:
                raise ValueError(
                    'Cannot build a clip region: a face was lost when it '
                    'was moved in from its seams')
            out.extend(
                Face(shapely.orient_polygons(part), shift, self.seams, tol)
                for part in shapely.get_parts(inset)
                if part.geom_type == 'Polygon' and part.area > 0)
        self.sliver = _prepared(sliver)
        return out

    @property
    def sliver_guide(self):
        """
        An index of segments near every edge of ``sliver`` (see
        :func:`cartopy._clip._intersection_near`), or ``None`` if the
        sliver has too few edges to need one.  The sliver is drawn round
        the seams, a few ``seam_tol`` from them, so the seams are its guide.
        """
        if (self.sliver is None
                or shapely.get_num_coordinates(self.sliver) < _MANY_EDGES):
            return None
        return self.seams.tree

    # -- queries ------------------------------------------------------------

    def window(self, x0, x1):
        """The clip region's faces that overlap source x in ``[x0, x1]``."""
        return [face for face, (left, _, right, _) in zip(
            self.faces, self._bounds) if left <= x1 and right >= x0]

    def contains_xy(self, x, y):
        return shapely.contains_xy(self.geom, np.asarray(x, float),
                                   np.asarray(y, float))

    # -- the source plane and the projection --------------------------------

    def _set_layout(self):
        """
        Set the rectangle of the source plane the clip region is built
        inside.

        A source system with no declared limits leaves it undecided;
        :meth:`_inverted_faces` then sizes it from the inverted boundary.
        """
        if self.src_x_limits is None:
            self._layout_x = self._layout_y = None
        elif self.period:
            x0, x1 = self.src_x_limits
            self._layout_x = (x0 - self.period, x1 + self.period)
            self._layout_y = self.src_y_limits
        else:
            self._layout_x = self.src_x_limits
            self._layout_y = self.src_y_limits

    def _forward(self, x, y):
        return self.projection.transform_points(
            self.src_crs, np.asarray(x, float), np.asarray(y, float))[:, :2]

    def _inverse(self, x, y):
        return self.src_crs.transform_points(
            self.projection, np.asarray(x, float),
            np.asarray(y, float))[:, :2]

    def _in_base_period(self, xy):
        """
        Source points moved into the base period.

        Tiled copies are copies by definition; PROJ need not accept
        source x outside the base period.
        """
        if not self.period:
            return xy
        x0 = self.src_x_limits[0]
        xy = np.asarray(xy, float).copy()
        xy[:, 0] = x0 + np.mod(xy[:, 0] - x0, self.period)
        return xy

    def _in_domain(self, x, y):
        """Whether source points project into the inset domain."""
        x, y = self._in_base_period(np.column_stack([x, y])).T
        xy = self._forward(x, y)
        ok = np.isfinite(xy).all(axis=1)
        out = np.zeros(len(xy), bool)
        out[ok] = shapely.contains_xy(self.inset_domain, xy[ok, 0], xy[ok, 1])
        return out

    # -- a native plane -----------------------------------------------------

    def _native_faces(self):
        """
        The faces of the projection's native plane: its extent and the
        copies either side of it, each moved onto the extent to be drawn.
        """
        x0, x1 = self.src_x_limits
        y0, y1 = self.src_y_limits
        return [Face(shapely.box(x0 + k * self.period, y0,
                                 x1 + k * self.period, y1), None)
                for k in (-1, 0, 1)]

    # -- a declared region --------------------------------------------------

    def _declaration(self):
        """
        The projection's declaration and the x offset from its plane to the
        source plane, or ``None`` if there is none this region can use.
        """
        if (not self.use_declaration or not self.period
                or self._layout_x is None):
            return None
        ring = shapely.get_coordinates(self.projection.boundary)
        decl = self.projection._built_boundary.declaration
        if decl is None or not np.array_equal(decl.ring, ring):
            # None was made, or a subclass has drawn a different boundary
            # from the one its parent declared.
            decl = self.projection._derived(
                'clip_region.inverse_declaration',
                lambda: inverse_declaration(self.projection))
        if decl is None or not np.array_equal(decl.ring, ring):
            return None
        offset = _plane_offset(self.src_crs, decl.crs)
        if offset is None:
            return None
        return decl, offset

    def _declared_faces(self, decl, offset):
        """
        The faces of a declared region, their seams, and the x shift each
        face is drawn with.

        Each copy of an ordinary region is its own face, with the whole of
        its outline and its cuts as seams.  The vertices that are exactly
        collinear with their neighbours, which a meridian side is made of,
        are dropped first: they bend nothing and slow every overlay.
        """
        ring, *cuts = (
            shapely.get_coordinates(shapely.simplify(shapely.LineString(
                curve + [offset, 0.0]), 0))
            for curve in (decl.outline, *decl.cuts))
        if decl.pole is not None:
            return self._declared_strip(ring, decl.pole)
        if decl.hole:
            return self._declared_holes(ring)
        faces, seams, shifts = [], [], []
        for k in self._copies(ring):
            move = [k * self.period, 0.0]
            faces.append(shapely.Polygon(ring + move))
            seams.append(shapely.LinearRing(ring + move))
            seams.extend(shapely.LineString(cut + move) for cut in cuts)
            shifts.append(-k * self.period)
        return faces, seams, shifts

    def _copies(self, coords):
        """
        The periodic copies of a curve that reach into the layout, as
        whole numbers of periods.  A copy that only touches the edge of
        the layout adds nothing inside it and is left out.
        """
        left, right = coords[:, 0].min(), coords[:, 0].max()
        k0 = int(np.floor((self._layout_x[0] - right) / self.period)) + 1
        k1 = int(np.ceil((self._layout_x[1] - left) / self.period)) - 1
        return range(k0, k1 + 1)

    def _declared_strip(self, side, pole):
        """
        The one face between a side that runs a whole period and a pole,
        made of the side's copies joined end to end.  Only the side is a
        seam: the pole is a point inside the map.
        """
        turn = np.sign(side[-1, 0] - side[0, 0])
        copies = sorted(self._copies(side), key=lambda k: turn * k)
        side = np.vstack([side[:1] + [copies[0] * self.period, 0.0]]
                         + [side[1:] + [k * self.period, 0.0] for k in copies])
        face = shapely.Polygon(np.vstack(
            [side, [[side[-1, 0], pole], [side[0, 0], pole]]]))
        return [face], [shapely.LineString(side)], [None]

    def _declared_holes(self, ring):
        """
        The one face that is the whole plane less the inside of a closed
        side and its copies.  Only the holes are seams.
        """
        holes = [ring + [k * self.period, 0.0] for k in self._copies(ring)]
        x0 = min(self._layout_x[0], *(hole[:, 0].min() for hole in holes))
        x1 = max(self._layout_x[1], *(hole[:, 0].max() for hole in holes))
        y0, y1 = self._layout_y
        face = shapely.Polygon(shapely.box(x0, y0, x1, y1).exterior, holes)
        return [face], [shapely.LinearRing(hole) for hole in holes], [None]

    # -- a region found by inverting the boundary ---------------------------

    def _inverted_faces(self):
        """
        The faces of a region found by inverting the domain boundary,
        their seams, and the x shift each face is drawn with.

        The inverted linework is noded with the layout and polygonized,
        and the faces that project into the domain are kept.  All of the
        linework is a seam: where it runs through a kept face rather than
        along its edge it is a cut.
        """
        lines = self._polylines(self._inverted_boundary())
        if self._layout_x is None:
            xs = np.concatenate([s[:, 0] for s in lines])
            ys = np.concatenate([s[:, 1] for s in lines])
            pad = 0.1 * max(np.ptp(xs), np.ptp(ys))
            self._layout_x = (xs.min() - pad, xs.max() + pad)
            self._layout_y = (ys.min() - pad, ys.max() + pad)
        copies = [0] if not self.period else None
        seams = [shapely.LineString(line + [k * self.period, 0.0] if k
                                    else line)
                 for line in lines for k in (copies or self._copies(line))]
        faces = self._polygonize(seams)
        shifts = []
        for face in faces:
            x0, _, x1, _ = face.bounds
            wide = self.period and x1 - x0 > self.period
            shifts.append(None if wide
                          else _shift_into_base_period(x0, x1, self))
        return faces, seams, shifts

    def _invert(self, pts):
        """Inverse-transform boundary samples; flag those that round-trip."""
        ll = self._inverse(pts[:, 0], pts[:, 1])
        back = self._forward(ll[:, 0], ll[:, 1])
        ok = np.isfinite(ll).all(axis=1) & np.isfinite(back).all(axis=1)
        dx = back[:, 0] - pts[:, 0]
        period = getattr(self.projection, '_x_period', None)
        if period:
            # A point on the seam may come back on the other edge.
            dx = _wrap(dx, period)
        err = np.hypot(dx, back[:, 1] - pts[:, 1])
        ok &= err < _ROUNDTRIP_TOL * self._extent
        return ll, ok

    def _invert_samples(self, pts):
        """
        Invert boundary samples.  A sample PROJ cannot round-trip is moved
        onto the inset boundary, the sagitta budget inside the exact one,
        and tried again.  Returns the samples, some of which may have
        moved, and their inverses.
        """
        inv, ok = self._invert(pts)
        if not ok.all():
            pts = pts.copy()
            inset = _Curve(self.inset_domain.exterior)
            pts[~ok] = inset.nearest(pts[~ok])[1]
            inv, ok = self._invert(pts)
        if not ok.all():
            raise ValueError("Projection boundary has samples with no validated "
                             "inverse; cannot build a clip region")
        return pts, inv

    def _inverted_boundary(self):
        """
        The inverses of samples of the domain boundary, as an (N, 2) array.

        Samples are taken on the exact boundary first, so straight seams and
        corners invert exactly.  A sample PROJ cannot round-trip there is
        moved onto the inset boundary.  The samples are then refined until
        no two consecutive inverses are far apart in the source plane.
        """
        ring = self.projection.boundary
        ring = shapely.segmentize(ring, ring.length / 400)
        pts = np.asarray(ring.coords)[:, :2].copy()
        pts, inv = self._invert_samples(pts)
        for _ in range(_MAX_REFINE_DEPTH):
            # Subdividing the boundary segment between two samples that
            # invert far apart turns a boundary vertex that collapses to a
            # pole into a short smooth arc.
            idx = np.flatnonzero(self._source_steps(inv)[1] > self._max_step())
            if not len(idx):
                break
            mid, mid_inv = self._invert_samples(0.5 * (pts[idx] + pts[idx + 1]))
            pts = _insert_after(pts, idx, mid)
            inv = _insert_after(inv, idx, mid_inv)
        return inv

    def _max_step(self):
        if self.lonlat:
            return _MAX_STEP_DEG
        fx = self._layout_x
        return 0.01 * (fx[1] - fx[0]) if fx else 0.01 * self._extent

    def _wrap_delta(self, d):
        return _wrap(d, self.period) if self.period else d

    def _source_steps(self, inv):
        """
        The x steps between consecutive source samples, taken the short way
        round for a periodic source, and the larger of the x and y steps in
        absolute value.
        """
        dx = self._wrap_delta(np.diff(inv[:, 0]))
        return dx, np.maximum(np.abs(dx), np.abs(np.diff(inv[:, 1])))

    def _polylines(self, inv):
        """
        Join consecutive inverted samples into polylines on the universal
        cover, breaking only at the large jumps that remain (a boundary that
        passes through a pole).
        """
        x = inv[:, 0]
        y = inv[:, 1]
        d, step = self._source_steps(inv)
        xu = np.concatenate([[x[0]], x[0] + np.cumsum(d)])
        breaks = list(np.nonzero(step > self._max_step())[0])
        lines = []
        start = 0
        for b in breaks + [len(xu) - 1]:
            seg = np.column_stack([xu[start:b + 1], y[start:b + 1]])
            if len(seg) >= 2:
                if self.lonlat:
                    # Endpoints within _POLE_SNAP_DEG of a pole share its
                    # exact latitude, so adjacent faces meet at one vertex.
                    for k in (0, -1):
                        if abs(seg[k, 1]) > 90 - _POLE_SNAP_DEG:
                            seg[k, 1] = np.sign(seg[k, 1]) * 90
                lines.append(seg)
            start = b + 1
        return lines

    def _polygonize(self, seams):
        """
        Polygonize the laid out seams against the layout, and return the
        faces that project into the domain.
        """
        x0, x1 = self._layout_x
        y0, y1 = self._layout_y
        grid = _GRID_SIZE_DEG if self.lonlat else None
        noded = shapely.unary_union(
            [shapely.box(x0, y0, x1, y1).exterior, *seams], grid_size=grid)
        # The inverted boundary parts the faces that project into the
        # domain from those that do not, so one point inside each face
        # tells them apart.
        faces = shapely.get_parts(shapely.polygonize([noded]))
        inside = shapely.get_coordinates(shapely.point_on_surface(faces))
        return list(faces[self._in_domain(inside[:, 0], inside[:, 1])])


def _outline_tree(polygons):
    """An index over the segments of the outlines of *polygons*."""
    if not polygons:
        return None
    parts = shapely.get_parts(shapely.boundary(polygons))
    coords, index = shapely.get_coordinates(parts, return_index=True)
    same = index[:-1] == index[1:]
    return shapely.STRtree(shapely.linestrings(
        np.stack([coords[:-1][same], coords[1:][same]], axis=1)))


# -- the domain boundary and other indexed curves ----------------------------

def _domain_boundary(projection):
    """
    The :class:`_DomainBoundary` of *projection*, built once and shared by
    every clip region and clip of that projection.
    """
    return projection._derived('clip_region.domain_boundary',
                               lambda: _DomainBoundary(projection))


class _DomainBoundary:
    """
    The domain boundary of a projection as something to walk along.

    A position is a distance along the boundary from its first vertex.
    Positions are not wrapped: a position one perimeter further on is the
    same point reached after one more lap, so the walk between two
    positions has a definite length and direction.
    """

    def __init__(self, projection):
        self.curve = _Curve(projection.boundary)
        self.xy = shapely.get_coordinates(projection.boundary)
        self.count = len(self.xy) - 1
        self.cum = np.concatenate([[0.0], np.cumsum(self.curve.seg_len)])
        self.perimeter = self.cum[-1]

    def position(self, index):
        """
        The positions of boundary points given by unwrapped vertex index.
        A fractional index is that far along the segment from the vertex.
        """
        lap, rest = np.divmod(np.asarray(index, dtype=np.float64), self.count)
        k = np.minimum(rest.astype(np.intp), self.count - 1)
        frac = rest - k
        return (lap * self.perimeter + self.cum[k]
                + frac * (self.cum[k + 1] - self.cum[k]))

    def _split(self, at):
        """Lap, segment and fraction along it of each position."""
        at = np.asarray(at, dtype=np.float64)
        lap = np.floor(at / self.perimeter)
        k, frac = self._segment(at - lap * self.perimeter)
        return lap.astype(np.intp), k, frac

    def _segment(self, rest):
        """Segment and fraction along it of each position within a lap."""
        k = np.clip(np.searchsorted(self.cum, rest, side='right') - 1,
                    0, self.count - 1)
        length = self.cum[k + 1] - self.cum[k]
        frac = np.clip((rest - self.cum[k])
                       / np.where(length > 0, length, 1.0), 0.0, 1.0)
        return k, frac

    def point(self, at):
        """The boundary points at the given positions; NaN at NaN."""
        at = np.asarray(at, dtype=np.float64)
        k, frac = self._segment(
            at - np.floor(at / self.perimeter) * self.perimeter)
        return self.xy[k] + frac[:, None] * (self.xy[k + 1] - self.xy[k])

    def walk(self, at):
        """
        The boundary from each position in *at* to the next: the points at
        those positions with the boundary's own vertices between them.
        """
        points = self.point(at)
        inner = self.between(at[:-1], at[1:])
        out = []
        for i, vertices in enumerate(inner):
            out.append(points[i:i + 1])
            out.append(vertices)
        out.append(points[-1:])
        return np.vstack(out)

    def between(self, a, b):
        """
        For each pair of positions, the boundary vertices strictly between
        them, in order from *a* to *b*.
        """
        lo, hi = np.minimum(a, b), np.maximum(a, b)
        lap_lo, k_lo, _ = self._split(lo)
        lap_hi, k_hi, _ = self._split(hi)
        # Unwrapped vertex numbers: the first after lo, the last before hi.
        first = lap_lo * self.count + k_lo + 1
        last = lap_hi * self.count + k_hi
        at_last = self.position(last)
        last = np.where(at_last >= hi, last - 1, last)
        out = []
        for lo_vertex, hi_vertex, forward in zip(first, last, b >= a):
            if hi_vertex < lo_vertex:
                out.append(self.xy[:0])
                continue
            pts = self.xy[np.arange(lo_vertex, hi_vertex + 1) % self.count]
            out.append(pts if forward else pts[::-1])
        return out


class _Curve:
    """
    A polyline indexed by segment for batched nearest-point queries.
    """

    def __init__(self, geom):
        pieces, cum, total = [], [], 0.0
        for part in getattr(geom, 'geoms', [geom]):
            coords = shapely.get_coordinates(part)
            if len(coords) < 2:
                continue
            lengths = np.hypot(*np.diff(coords, axis=0).T)
            pieces.append(coords)
            cum.append(total + np.concatenate([[0.0], np.cumsum(lengths)]))
            total += lengths.sum()
        if not pieces:
            pieces, cum = [np.zeros((2, 2))], [np.zeros(2)]
        # One entry per segment: where it starts, where it goes, and how
        # far along the whole curve its start lies.
        self.first = np.vstack([c[:-1] for c in pieces])
        self.step = np.vstack([np.diff(c, axis=0) for c in pieces])
        self.cum = np.concatenate([c[:-1] for c in cum])
        self.seg_len = np.hypot(self.step[:, 0], self.step[:, 1])
        self.tree = shapely.STRtree(shapely.linestrings(
            np.stack([self.first, self.first + self.step], axis=1)))

    def nearest(self, xy):
        """
        For each point, its distance along the curve and the nearest point
        on the curve.  Points that are not finite get a position of zero.
        """
        xy = np.asarray(xy, dtype=np.float64)
        ok = np.isfinite(xy).all(axis=1)
        seg = np.zeros(len(xy), dtype=np.intp)
        seg[ok] = self.tree.nearest(shapely.points(xy[ok]))
        first, step, length = self.first[seg], self.step[seg], self.seg_len[seg]
        along = np.zeros(len(xy))
        along[ok] = ((xy[ok] - first[ok]) * step[ok]).sum(axis=1)
        square = length ** 2
        frac = np.clip(along / np.where(square > 0, square, 1.0), 0.0, 1.0)
        return self.cum[seg] + frac * length, first + frac[:, None] * step


# -- small helpers -----------------------------------------------------------

def _prepared(geom):
    """Prepare *geom* for repeated point and predicate queries."""
    shapely.prepare(geom)
    return geom


def _prepared_union(geoms):
    """The prepared union of *geoms*, or ``None`` if there are none."""
    return _prepared(shapely.union_all(geoms)) if geoms else None
