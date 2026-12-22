# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
"""
Project shapely geometries by clipping them against a projection's clip
region, which :mod:`cartopy._clip_region` builds (step 1 of "Projecting
geometry" in the developer documentation).  This module does the rest:

Step 2, clipping.  :mod:`cartopy._clip_source` first moves the geometry
into the system the projection is clipped in, if that is not the source,
and puts it on the source plane's universal cover.  It is then clipped
against the faces of the clip region.  Each piece keeps its face and the
x shift that moves it into the window its projection is evaluated in.

Step 3, projecting each piece.  The faces stop just short of every seam,
cut and limb, so every vertex of a piece is projected as it is.  Edges of
a piece that run along a face outline the map draws on its boundary are
drawn by walking the boundary; the other edges are resampled by
:mod:`cartopy._resample`.  A vertex on such an outline is put on the
boundary, after its image is moved on by what the face stops short by.

Finally a clipped polygon's projected rings are filled even-odd, and the
projected pieces of a line are joined where they meet.  A line whose curve
stays clear of every face outline is resampled directly.
"""

from typing import NamedTuple

import numpy as np
import shapely
import shapely.ops

from cartopy._boundary import _insert_after, _wrap
from cartopy._clip_region import (
    _domain_boundary,
    _shift_into_base_period,
    clip_region_for,
)
from cartopy._clip_source import (
    UnassembledRingError,
    _clipping_crs_for,
    _finite_runs,
    _lines_are_clear,
    _move_curve,
    _move_curves,
    _move_polygon_to_clip_crs,
    _normalise_line,
    _normalise_polygons,
    _parts,
    _project_points,
    _shifted,
    _source_curves,
    _UnbuiltClipRegion,
)
import cartopy._resample


# GEOS 3.10 added polygon repair by structure and distance queries on an
# index, and 3.11 added line merging that keeps the direction of the lines.
if shapely.geos_version < (3, 11, 0):
    raise ImportError(
        "Cartopy requires GEOS 3.11 or later; Shapely is using "
        f"GEOS {shapely.geos_version_string}.")


_NOT_FINITE = 'Cannot project a ring with a vertex that is not finite'


# -- projecting a geometry ---------------------------------------------------

def project_geometries(geometries, src_crs, projection):
    """
    Project several geometries, returning for each what
    ``projection.project_geometry`` returns for it.

    The polygons of all the geometries are projected together, and so are
    the lines, which saves the fixed cost of a call for each geometry.
    """
    out = [None] * len(geometries)
    polygons, lines = [], []
    for i, geometry in enumerate(geometries):
        kind = geometry.geom_type
        if kind in ('Polygon', 'MultiPolygon'):
            polygons.append((i, shapely.get_parts(geometry)))
        elif kind in ('LineString', 'MultiLineString'):
            lines.append((i, shapely.get_parts(geometry)))
        else:
            out[i] = projection.project_geometry(geometry, src_crs)
    if polygons:
        drawn = project_polygon_groups([group for _, group in polygons],
                                       src_crs, projection)
        for (i, _), result in zip(polygons, drawn):
            out[i] = result
    drawn = iter(project_lines([line for _, group in lines for line in group],
                               src_crs, projection))
    for i, group in lines:
        parts = [next(drawn) for _ in group]
        out[i] = (parts[0] if geometries[i].geom_type == 'LineString'
                  else shapely.MultiLineString(
                      [line for part in parts for line in part.geoms]))
    return out


def project_polygon(polygon, src_crs, projection):
    """Project a shapely Polygon, returning a MultiPolygon."""
    return project_polygons([polygon], src_crs, projection)


def project_polygons(polygons, src_crs, projection):
    """Project shapely Polygons, returning one MultiPolygon of them all."""
    return project_polygon_groups([polygons], src_crs, projection)[0]


def project_polygon_groups(groups, src_crs, projection):
    """
    Project groups of shapely Polygons, returning a MultiPolygon for each
    group.

    A group is the polygons of one geometry.  The polygons of all the
    groups are moved, refined and resampled together, which saves the
    fixed cost of a call for each of the many small polygons of a feature
    such as the land.  Each group comes back as it would on its own.
    """
    polygons, group_of = [], []
    for k, group in enumerate(groups):
        kept = [polygon for polygon in group if not polygon.is_empty]
        polygons += kept
        group_of += [k] * len(kept)
    if not np.isfinite(shapely.get_coordinates(polygons)).all():
        raise UnassembledRingError(_NOT_FINITE)
    clip_crs = _clipping_crs_for(src_crs, projection)
    if clip_crs is not None:
        unbuilt = _UnbuiltClipRegion(src_crs, projection)
        normalised = _normalise_polygons(polygons, unbuilt)
        if src_crs.is_geodetic():
            # The rings now follow their geodesics closely enough to be
            # moved as the straight edges they are drawn with.
            src_crs = _straight_edged(src_crs, projection)
        grouped = [[] for _ in groups]
        for polygon, k in zip(normalised, group_of):
            grouped[k] += _parts(polygon, 'Polygon')
        parts, part_group, curves = [], [], []
        for k, own in enumerate(grouped):
            parts += own
            part_group += [k] * len(own)
            curves += _source_curves(
                [shapely.get_coordinates(ring) for part in own
                 for ring in (part.exterior, *part.interiors)], src_crs)
        curves = iter(_move_curves(curves, src_crs, clip_crs, projection))
        polygons, group_of = [], []
        for part, k in zip(parts, part_group):
            moved = _parts(_move_polygon_to_clip_crs(
                part, [next(curves) for _ in range(1 + len(part.interiors))],
                src_crs, clip_crs), 'Polygon')
            polygons += moved
            group_of += [k] * len(moved)
        src_crs = clip_crs
    out = [[] for _ in groups]
    for k, drawn in zip(group_of,
                        _project_in_clip_crs(polygons, src_crs, projection)):
        out[k] += drawn
    return [_merged(drawn) for drawn in out]


def _straight_edged(src_crs, projection):
    """
    A geodetic system as one whose edges are straight in longitude and
    latitude, kept with the projection that asked for it.
    """
    cache = projection._derived('clip.straight_edged', dict)
    key = (type(src_crs), src_crs)
    if key not in cache:
        from cartopy.crs import Projection
        cache[key] = Projection(src_crs)
    return cache[key]


def _project_in_clip_crs(polygons, src_crs, projection):
    """
    Project polygons that are already in the clipping system, returning
    the list of polygons each one is drawn as.
    """
    region = clip_region_for(projection, src_crs)
    out = [[] for _ in polygons]
    whole, curves = [], []
    for i, normalised in enumerate(_normalise_polygons(polygons, region)):
        # Speed shortcut: the clip would leave this polygon whole, uncut,
        # so its rings are set aside to be resampled with the others.
        x0, _, x1, _ = normalised.bounds
        face = _covering_face(normalised, region.window(x0, x1))
        if (face is not None and normalised.geom_type == 'Polygon'
                and normalised.is_valid):
            shift = _period_shift(normalised, region, face)
            rings = [_shifted(shapely.get_coordinates(r), shift)
                     for r in (normalised.exterior, *normalised.interiors)]
            whole.append((i, len(rings)))
            curves.extend(rings)
            continue
        for part in _parts(normalised, 'Polygon'):
            for piece, face, shift in _clip_polygon(part, region):
                rings = _project_clipped_rings(
                    [shapely.get_coordinates(r)
                     for r in (piece.exterior, *piece.interiors)],
                    face, src_crs, projection, region, shift)
                rings = [r for r in (_clean_projected(r, 3) for r in rings)
                         if r is not None]
                if rings:
                    out[i].extend(_parts(_fill_even_odd(rings), 'Polygon'))
    drawn = iter(_resample_curves(curves, src_crs, projection))
    for i, count in whole:
        rings = [_clean_projected(next(drawn), 3) for _ in range(count)]
        poly = shapely.Polygon() if rings[0] is None else shapely.Polygon(
            rings[0], [r for r in rings[1:] if r is not None])
        if not poly.is_valid:
            poly = shapely.make_valid(poly, method='structure',
                                      keep_collapsed=False)
        out[i] = _parts(poly, 'Polygon')
    return out


def _merged(polygons):
    """
    A MultiPolygon of valid polygons that are drawn separately but may
    share edges, such as the pieces of a polygon cut at a seam that runs
    across the map, merged where they touch along a line or overlap.
    """
    if len(polygons) < 2:
        return shapely.MultiPolygon(polygons)
    polygons = np.array(polygons)
    a, b = shapely.STRtree(polygons).query(polygons)
    a, b = a[a < b], b[a < b]
    # A prepared test only helps its first geometry, so the larger of each
    # pair goes first.  Most pairs whose boxes meet do not meet themselves.
    size = shapely.get_num_coordinates(polygons)
    a, b = np.where(size[a] >= size[b], [a, b], [b, a])
    shapely.prepare(polygons)
    meet = shapely.intersects(polygons[a], polygons[b])
    a, b = a[meet], b[meet]
    # Pieces may meet at points, but their interiors may not meet and
    # their boundaries may not share a line.
    clash = np.array([m[0] != 'F' or m[4] == '1' for m in
                      shapely.relate(polygons[a], polygons[b])], dtype=bool)
    if not clash.any():
        drawn = shapely.MultiPolygon(list(polygons))
        # Two pieces that meet at a point can still cross there by rounding.
        if not len(a) or drawn.is_valid:
            return drawn
    merged = shapely.union_all(polygons)
    return (shapely.MultiPolygon([merged])
            if merged.geom_type == 'Polygon' else merged)


def project_line(line, src_crs, projection):
    """Project a shapely LineString, returning a MultiLineString."""
    return project_lines([line], src_crs, projection)[0]


def project_lines(lines, src_crs, projection):
    """
    Project shapely LineStrings, returning a MultiLineString for each.

    The lines that need no clipping are resampled together, which saves
    the fixed cost of a call for each of the many short lines of a feature
    such as the coastline.  Each line comes back as it would on its own.
    """
    out = [None] * len(lines)
    in_plane = (not src_crs.is_geodetic() and type(src_crs) is type(projection)
                and src_crs == projection)
    todo = []
    for i, line in enumerate(lines):
        if line.is_empty or line.length == 0:
            out[i] = shapely.MultiLineString()
        elif in_plane and projection.domain.covers(line):
            # A line already in the projection's own plane and inside its
            # domain needs neither clipping nor resampling.
            out[i] = shapely.multilinestrings([line])
        else:
            todo.append((i, shapely.get_coordinates(line)))
    clip_crs = _clipping_crs_for(src_crs, projection)
    if todo and (clip_crs is not None or src_crs.is_geodetic()):
        # Speed shortcut: a line clear of every face outline is drawn
        # from the source as it is.
        clear = _lines_are_clear(
            [coords for _, coords in todo], src_crs, clip_crs,
            clip_region_for(projection, clip_crs or src_crs))
        _resample_lines([line for line, ok in zip(todo, clear) if ok],
                        src_crs, projection, out)
        todo = [line for line, ok in zip(todo, clear) if not ok]
    if not todo:
        return out
    if clip_crs is not None:
        moved = _move_curves(
            [curve for _, coords in todo
             for curve in _source_curves([coords], src_crs)],
            src_crs, clip_crs, projection)
        todo = [(i, coords) for (i, _), coords in zip(todo, moved)]
        src_crs = clip_crs
    region = clip_region_for(projection, src_crs)
    whole, cut = [], []
    for i, coords in todo:
        # Speed shortcut: the clip would return this line whole, unclipped.
        if not src_crs.is_geodetic() and np.isfinite(coords).all():
            line = shapely.LineString(coords)
            x0, _, x1, _ = line.bounds
            if _covering_face(line, region.window(x0, x1)) is not None:
                whole.append((i, _shifted(coords, _shift_into_base_period(
                    x0, x1, region))))
                continue
        cut.append((i, coords))
    _resample_lines(whole, src_crs, projection, out)
    _project_cut_lines(cut, src_crs, projection, region, out)
    return out


def _resample_lines(lines, src_crs, projection, out):
    """
    Resample lines that need no clipping together.  *lines* holds the
    place of each in *out* and its coordinates.
    """
    drawn = _resample_curves([coords for _, coords in lines], src_crs,
                             projection)
    for (i, _), xy in zip(lines, drawn):
        out[i] = shapely.MultiLineString(
            [run for run in _finite_runs(xy)
             if shapely.LineString(run).length > 0])


def _project_cut_lines(lines, src_crs, projection, region, out):
    """
    Clip polylines in the clipping system and project their pieces.
    *lines* holds the place of each in *out* and its coordinates.

    The clipped pieces of all the lines that share a face are projected
    together, which saves the fixed cost of a call for each of the lines
    of a graticule.
    """
    # The pieces grouped by the face and shift they are projected with,
    # and for each piece the line it belongs to.
    groups = {}
    for i, coords in lines:
        for run in _finite_runs(coords):
            run = _normalise_line(run, region, closed=False)
            pieces, clipped = _clip_line(shapely.LineString(run), region)
            for piece, face, shift in pieces:
                group = groups.setdefault(
                    (face, shift, clipped), ([], []))
                group[0].append(i)
                group[1].append(shapely.get_coordinates(piece))
    drawn = {i: [] for i, _ in lines}
    for (face, shift, clipped), (owners, pieces) in groups.items():
        if clipped:
            projected = _project_clipped_rings(pieces, face, src_crs,
                                               projection, region, shift)
        else:
            projected = _resample_curves(
                [_shifted(piece, shift) for piece in pieces], src_crs,
                projection)
        for i, xy in zip(owners, projected):
            for run in _finite_runs(xy):
                if len(run) < 2:
                    continue
                line = shapely.LineString(run)
                if clipped:
                    line = shapely.simplify(
                        shapely.remove_repeated_points(line), 0)
                if len(line.coords) >= 2 and line.length > 0:
                    drawn[i].append(line)
    for i, pieces in drawn.items():
        out[i] = _merge_lines(pieces)


def project_ring(ring, src_crs, projection):
    """
    Project a shapely LinearRing, returning ``(rings, lines)``: the pieces
    that stayed closed, and the open pieces cut by the region boundary.
    """
    if ring.is_empty:
        return [], []
    if not np.isfinite(shapely.get_coordinates(ring)).all():
        raise UnassembledRingError(_NOT_FINITE)
    clip_crs = _clipping_crs_for(src_crs, projection)
    if clip_crs is not None:
        # Rebuilt as a ring rather than kept as coordinates: the move can
        # leave the two ends a whole number of turns apart, and the ring
        # has to close again before it is clipped.
        ring = shapely.LinearRing(
            _move_curve(shapely.get_coordinates(ring), src_crs, clip_crs,
                        projection))
        src_crs = clip_crs
    region = clip_region_for(projection, src_crs)
    coords = _normalise_line(shapely.get_coordinates(ring), region)
    ring = shapely.LinearRing(coords)
    pieces, clipped = _clip_line(ring, region)
    if not clipped:
        xy = _clean_projected(
            _resample(_shifted(coords, pieces[0][2] if pieces else 0.0),
                      src_crs, projection), 4)
        return ([shapely.LinearRing(xy)] if xy is not None else []), []
    rings, lines = [], []
    for piece, face, shift in pieces:
        xy = _project_clipped_ring(
            shapely.get_coordinates(piece), face, src_crs, projection,
            region, shift)
        if piece.is_ring:
            xy = _clean_projected(xy, 4)
            if xy is not None:
                rings.append(shapely.LinearRing(xy))
        else:
            lines.extend(shapely.LineString(run) for run in _finite_runs(xy)
                         if len(run) >= 2)
    merged = []
    for line in _merge_lines(lines).geoms:
        if line.is_ring and len(line.coords) >= 4:
            rings.append(shapely.LinearRing(line.coords[:-1]))
        else:
            merged.append(line)
    return rings, merged


def _merge_lines(lines):
    """
    Join projected pieces that meet end to end.  Pieces of one line that
    were clipped apart at a seam the projection does not actually cut
    (a source-plane seam inside an azimuthal map) meet again in the map.
    """
    lines = [line for line in lines if line.length > 0]
    if len(lines) < 2:
        return shapely.MultiLineString(lines)
    merged = shapely.line_merge(shapely.MultiLineString(lines))
    parts = _parts(merged, 'LineString')
    if len(parts) < len(lines):
        # Joined pieces may meet at a collinear vertex the cut inserted.
        parts = [shapely.simplify(p, 0) for p in parts]
    return shapely.MultiLineString([part for part in parts if part.length > 0])


# -- step 2: clipping against the faces --------------------------------------

class _ClippedPiece(NamedTuple):
    """Geometry in its owning face, with the translation into the base period."""

    geometry: object
    face: object
    shift: float


class _ClipResult(NamedTuple):
    """A line's clipped pieces and whether boundary-aware projection is required."""

    pieces: list
    clipped: bool


def _clip_polygon(polygon, region):
    """Clip a polygon against the region faces it overlaps."""
    if polygon.is_valid:
        return _clip_valid_polygon(polygon, region)
    valid = _repair_polygon(polygon)
    repaired = valid[0] if len(valid) == 1 else shapely.union_all(valid)
    return [piece for part in _parts(repaired, 'Polygon')
            for piece in _clip_valid_polygon(part, region)]


def _clip_valid_polygon(polygon, region):
    """
    Clip a polygon whose validity has already been established.

    Holes that clipping cannot change are set aside first, so that the
    clip only works on the rings that reach a face's outline, and
    are then put back into the pieces around them.
    """
    polygon, clear = _set_aside_clear_holes(polygon, region)
    pieces = _clip_outer_rings(polygon, region)
    return _restore_holes(pieces, clear) if len(clear) else pieces


def _set_aside_clear_holes(polygon, region):
    """
    The polygon without the holes that lie inside a face, and those
    holes, as polygons.
    """
    rings = shapely.get_rings(polygon)[1:]
    holes = shapely.polygons(rings)
    clear = np.zeros(len(holes), dtype=bool)
    for face in _overlapping_faces(polygon, region):
        clear |= shapely.covers(face.polygon, holes)
    if not clear.any():
        return polygon, holes[:0]
    return shapely.Polygon(polygon.exterior, rings[~clear]), holes[clear]


def _restore_holes(pieces, holes):
    """Put each hole back into the clipped piece that contains it."""
    out = []
    for piece, face, shift in pieces:
        shapely.prepare(piece)
        inner = shapely.get_exterior_ring(holes[shapely.contains(piece, holes)])
        if len(inner):
            piece = shapely.Polygon(piece.exterior, [*piece.interiors, *inner])
        out.append(_ClippedPiece(piece, face, shift))
    return out


def _clip_outer_rings(polygon, region):
    """Clip a valid polygon against the region faces it overlaps."""
    faces = _overlapping_faces(polygon, region)
    whole = _covering_face(polygon, faces)
    if whole is not None:
        return [_ClippedPiece(polygon, whole,
                              _period_shift(polygon, region, whole))]
    # A piece moves into its face's own period to be projected.  Pieces of
    # one polygon that meet again in the map, as those either side of a
    # meridian the map does not cut do, are joined by _merged.
    return [_ClippedPiece(part, face, _period_shift(part, region, face))
            for face in faces
            for part in _parts(polygon.intersection(face.polygon), 'Polygon')]


def _repair_polygon(polygon):
    """
    Make an invalid polygon valid, keeping its area.

    Repair is by structure, not by linework.  A ring carried in from
    another system can touch the layout edge where it leaves one side of
    the map and comes back on the other, which GEOS reads as a
    self-intersection.  Linework repair turns such a ring into lines and
    the polygon is lost; structure repair returns its polygons
    (test_contour_linear_ring in mpl/test_contour.py).

    Repairing a polygon with thousands of holes at once is slow, so the
    rings are first repaired one by one.
    """
    rings = shapely.polygons([polygon.exterior, *polygon.interiors])
    shell, *holes = shapely.make_valid(rings, method='structure',
                                       keep_collapsed=False)
    holes = shapely.get_parts(holes)
    holes = holes[shapely.area(holes) > 0]
    if _holes_fit(shell, holes):
        return [shapely.Polygon(
            shell.exterior,
            [*shell.interiors, *shapely.get_exterior_ring(holes)])]
    return _parts(shapely.make_valid(polygon, method='structure',
                                     keep_collapsed=False), 'Polygon')


def _holes_fit(shell, holes):
    """
    Whether the valid polygons *holes* can be cut out of the valid polygon
    *shell* as they are: each is a single ring, they only meet at points,
    and each lies inside the shell without touching its rings.
    """
    if shell.geom_type != 'Polygon' or shell.is_empty:
        return False
    if shapely.get_num_interior_rings(holes).any():
        return False
    shapely.prepare(shell)
    return (shapely.MultiPolygon(list(holes)).is_valid
            and shapely.contains_properly(shell, holes).all())


def _clip_line(line, region):
    """Clip a line against the region faces it overlaps."""
    faces = _overlapping_faces(line, region)
    whole = _covering_face(line, faces)
    if whole is not None:
        return _ClipResult(
            [_ClippedPiece(line, whole, _period_shift(line, region, whole))],
            False)
    pieces = []
    for face in faces:
        pieces.extend(_ClippedPiece(run, face,
                                    _period_shift(run, region, face))
                      for run in _clip_line_to_face(
                          line, face.polygon, face.guide))
    along = _seam_pieces(line, region)
    if along:
        # A stretch along a seam continues the piece that ends where it
        # starts, so the two are joined before they are drawn.
        joined = []
        for face in dict.fromkeys(p.face for p in pieces + along):
            own = [piece.geometry for piece in pieces + along
                   if piece.face is face]
            joined.extend(
                _ClippedPiece(part, face, _period_shift(part, region, face))
                for part in _parts(shapely.line_merge(
                    shapely.MultiLineString(own)), 'LineString'))
        pieces = joined
    return _ClipResult(pieces, True)


def _seam_pieces(line, region):
    """
    The parts of a line that lie on a seam, a cut or a limb, once for
    each face edge beside them.

    The faces stop short of these curves by ``seam_tol``, so such a part
    is in no face.  Both sides of a seam really are its image, as the
    date line of a world map is drawn down both edges, so the part is
    drawn as the stretch of each face's outline that runs beside it.

    A part with an end on one of those stretches came in from that face.
    It is drawn there only, since a line that touches a seam and turns
    back never reaches the other side, and the stretch starts at that end
    exactly, so that it joins the piece of the line that ends there.
    Where the line only crosses the seam the stretch has no length.
    """
    if region.sliver is None or not region.sliver.intersects(line):
        return []
    tol = region.seam_tol
    reach, eps = 3 * tol, 1e-3 * tol
    pieces = []
    for part in _parts(_intersection_near(line, region.sliver,
                                          region.sliver_guide),
                       'LineString'):
        coords = shapely.get_coordinates(part)
        points = shapely.points(coords)
        x0, _, x1, _ = part.bounds
        beside = []
        for face in region.window(x0 - reach, x1 + reach):
            outline = face.outline
            seg = outline.tree.query(part, predicate='dwithin',
                                     distance=reach)
            # The drawn segments near the part, joined into stretches.
            stretches = shapely.line_merge(shapely.multilinestrings(
                outline.tree.geometries[seg[face.drawn[seg]]]), directed=True)
            for stretch in _parts(stretches, 'LineString'):
                # The stretch is beside the part between the vertices of
                # either that are beside the other.
                off = shapely.distance(stretch, points)
                corners = shapely.points(shapely.get_coordinates(stretch))
                at = shapely.line_locate_point(stretch, np.concatenate(
                    [points[off <= reach],
                     corners[shapely.dwithin(corners, part, reach)]]))
                if len(at):
                    beside.append((face, stretch, at.min(), at.max(),
                                   off[[0, -1]] < eps))
        came_in = any(ends.any() for *_, ends in beside)
        for face, stretch, lo, hi, ends in beside:
            if (came_in and not ends.any()) or hi - lo < eps:
                continue
            run = shapely.get_coordinates(
                shapely.ops.substring(stretch, lo, hi))
            for end in coords[[0, -1]][ends]:
                near = np.argmin(np.hypot(*(run[[0, -1]] - end).T))
                run[-near] = end
            run = shapely.LineString(run)
            pieces.append(_ClippedPiece(
                run, face, _period_shift(run, region, face)))
    return pieces


def _clip_line_to_face(line, face, guide=None):
    """
    The runs of *line* inside *face*, in the order the line passes them.

    Each segment is clipped on its own, since two endpoints inside the
    face say nothing about the segment between them, and clipping the
    whole line at once would also cut it wherever it crosses itself.
    Stretches of segments the face covers are taken whole.  A piece that
    starts at the vertex the piece before it ends at continues the same
    run.  A stretch outside the face is never bridged, even where the line
    comes back to the point it left at.  *guide* indexes the edges of the
    face, if it has many (see :func:`_intersection_near`).
    """
    coords = shapely.get_coordinates(line)
    if len(coords) < 2:
        return []
    segments = shapely.linestrings(np.stack([coords[:-1], coords[1:]], axis=1))
    covered = shapely.covers(face, segments)
    changes = np.diff(np.r_[False, covered, False].astype(np.int8))
    pieces = [(start, stop, [coords[start:stop + 1]]) for start, stop in zip(
        np.flatnonzero(changes == 1), np.flatnonzero(changes == -1))]
    partial = np.flatnonzero(~covered & shapely.intersects(face, segments))
    for i in partial:
        cut = _intersection_near(segments[i], face, guide)
        # The parts of a cut segment, each running the way the segment
        # does, in the order the segment passes them.
        parts = [shapely.get_coordinates(part)
                 for part in _parts(cut, 'LineString')]
        along = [(points - coords[i]) @ (coords[i + 1] - coords[i])
                 for points in parts]
        parts = [points if at[0] <= at[-1] else points[::-1]
                 for points, at in zip(parts, along)]
        pieces.append((i, i + 1, [parts[k] for k in np.argsort(
            [min(at) for at in along])]))
    runs = []
    reached = None
    for start, stop, parts in sorted(pieces, key=lambda piece: piece[0]):
        if runs and parts and start == reached and (
                runs[-1][-1] == coords[start]).all() and (
                parts[0][0] == coords[start]).all():
            runs[-1] = np.vstack([runs[-1], parts[0][1:]])
            parts = parts[1:]
        runs.extend(parts)
        reached = stop
    return [shapely.LineString(run) for run in runs]


def _intersection_near(line, polygon, guide):
    """
    The intersection of *line* with *polygon*, which may be large.

    An overlay takes time in proportion to the whole polygon, however
    little of it is near the line, so the line meets only the part of the
    polygon inside a rectangle around it.  Every edge of the polygon whose
    bounds meet the line's lies wholly inside the rectangle, so each point
    where the line crosses an edge is worked out from the same two
    segments as it would be against the whole polygon, and the result is
    the same.

    *guide* is an STRtree of segments such that every edge of the polygon
    lies within a few ``seam_tol`` of one of them: the polygon's own
    edges, or the seams a sliver is drawn round.  With ``None`` the line
    meets the whole polygon.
    """
    if guide is None:
        return line.intersection(polygon)
    # The margin is far wider than the distance from an edge to its guide.
    x0, y0, x1, y1 = polygon.bounds
    margin = 1e-3 * max(x1 - x0, y1 - y0)
    x0, y0, x1, y1 = np.array(line.bounds) + [-margin, -margin, margin, margin]
    near = guide.geometries.take(guide.query(shapely.box(x0, y0, x1, y1)))
    x0, y0, x1, y1 = shapely.total_bounds(np.append(near, line))
    return line.intersection(shapely.clip_by_rect(
        polygon, x0 - margin, y0 - margin, x1 + margin, y1 + margin))


def _overlapping_faces(geom, region):
    """The region faces whose x range meets the geometry's."""
    x0, _, x1, _ = geom.bounds
    return region.window(x0, x1)


def _covering_face(geom, faces):
    """
    The face that covers the whole geometry, or ``None``.  A geometry
    covered this way needs no clipping.
    """
    for face in faces:
        if face.polygon.covers(geom):
            return face
    return None


def _period_shift(geom, region, face):
    """
    The x translation to apply to a clipped piece when projecting it.

    Clipping works on the piece and its face in the same periodic copy;
    only projection moves it.  A piece moves the way its face does, into
    the source system's own period.  A piece of a face wider than a
    period moves there on its own.
    """
    if face.shift is not None:
        return face.shift
    x0, _, x1, _ = geom.bounds
    return _shift_into_base_period(x0, x1, region)


# -- step 3: projecting a piece, along the map's edge or resampled -----------

def _project_clipped_ring(coords, face, src_crs, projection, region, shift):
    """Project one ring or line of a clipped piece."""
    return _project_clipped_rings([coords], face, src_crs, projection,
                                  region, shift)[0]


def _project_clipped_rings(rings, face, src_crs, projection, region, shift):
    """
    Project the rings of a piece clipped to a face.

    A face stops ``seam_tol`` short of every seam, cut and limb, so every
    vertex of a piece is projected as it is.  A vertex on a part of the
    face's outline that is drawn on the map's boundary is then put on the
    boundary (:func:`_boundary_positions`), and an edge along such a part
    is drawn along the boundary itself, with the boundary's own vertices.
    Every other edge is resampled.  All the runs of all the rings are
    resampled together.
    """
    if region.native:
        return [_project_points(_shifted(r, shift), src_crs, projection)
                for r in rings]
    vertices = np.vstack(rings)
    starts = np.concatenate([[0], np.cumsum([len(r) for r in rings])])
    on = face.on_boundary(vertices)
    if not on.any():
        return _resample_curves([_shifted(r, shift) for r in rings],
                                src_crs, projection)
    # An edge runs along the boundary when its ends and its middle are on
    # it.  The last vertex of a ring starts no edge.
    both = on[:-1] & on[1:]
    both[starts[1:-1] - 1] = False
    both = np.flatnonzero(both)
    along_edge = np.zeros(len(vertices), dtype=bool)
    along_edge[both] = face.on_boundary(
        0.5 * (vertices[both] + vertices[both + 1]))
    runs = []
    back = vertices.copy()
    for r, ring in enumerate(rings):
        own = slice(starts[r], starts[r + 1])
        if on[own].any():
            along = along_edge[own][:-1]
            runs.extend((r, *run) for run in _boundary_runs(on[own], along))
            back[own] = _other_ends(ring, along)
        else:
            runs.append((r, 0, len(ring) - 1, False))
    index = np.flatnonzero(on)
    end = vertices[index]
    inward = face.inward(end)
    inside = np.where((back[index] != end).any(axis=1)[:, None],
                      _back_along_edge(end, back[index], inward,
                                       face.seam_tol),
                      end + inward)
    placed, images = _boundary_positions(end, inside, src_crs, projection,
                                         shift)
    # Two edges of a ring that reach the seam at one point from one side,
    # as the edges either side of a vertex on it do, end at one point of the
    # boundary.  An edge that crosses a cut reaches it from both sides.
    seam = 2 * end - inside
    ring_of = np.searchsorted(starts, index, side='right')
    same = ((np.hypot(*(seam[1:] - seam[:-1]).T) < 1e-3 * region.seam_tol)
            & (ring_of[1:] == ring_of[:-1])
            & ((inward[1:] * inward[:-1]).sum(axis=1) > 0))
    for i in np.flatnonzero(same):
        placed[i + 1] = placed[i]
    at = np.full(len(vertices), np.nan)
    at[index] = placed
    xy = np.full(vertices.shape, np.nan)
    xy[index] = images
    across = [k for k, run in enumerate(runs) if not run[3]]
    drawn = dict(zip(across, _resample_curves(
        [_shifted(rings[r][i:j + 1], shift) for r, i, j, _ in
         (runs[k] for k in across)], src_crs, projection)))
    bd = _domain_boundary(projection)
    out = [[] for _ in rings]
    for k, (r, i, j, along) in enumerate(runs):
        first, last = starts[r] + i, starts[r] + j
        if along:
            run = _walk_boundary(
                _shifted(rings[r][i:j + 1], shift), xy[first:last + 1],
                at[first:last + 1], src_crs, projection)
        else:
            run = drawn[k]
            for e, vertex in ((0, first), (-1, last)):
                if np.isfinite(at[vertex]):
                    run[e] = bd.point(at[vertex:vertex + 1])[0]
        out[r].append(run if not out[r] else run[1:])
    out = [np.vstack(parts) for parts in out]
    for ring, drawn_ring in zip(rings, out):
        if np.array_equal(ring[0], ring[-1]):
            drawn_ring[-1] = drawn_ring[0]
    return out


def _boundary_runs(on, along):
    """
    Cut a ring into runs of edges along the map's boundary and runs of
    edges across the face, which end at the next vertex on the boundary.

    *on* is whether each vertex is on the boundary and *along* whether
    each edge runs along it.  Returns each run's first and last vertex and
    whether it runs along the boundary.
    """
    cut = np.flatnonzero(np.r_[
        True, (along[1:] != along[:-1]) | (~along[1:] & on[1:-1]), True])
    return [(i, j, along[i]) for i, j in zip(cut[:-1], cut[1:])]


def _other_ends(ring, along):
    """
    For each vertex of a ring, the other end of the edge across the face
    that arrives at it, or failing that of the one that leaves it, or the
    vertex itself if neither runs across the face.

    A vertex where such an edge meets the boundary is drawn where the edge
    would reach the seam, which takes the edge's direction.
    """
    n = len(ring)
    closed = np.array_equal(ring[0], ring[-1])
    arrives = np.r_[closed and not along[-1], ~along]
    leaves = np.r_[~along, closed and not along[0]]
    before = np.r_[n - 2 if closed else 0, np.arange(n - 1)]
    after = np.r_[np.arange(1, n), 1 if closed else n - 1]
    return np.where(arrives[:, None], ring[before],
                    np.where(leaves[:, None], ring[after], ring))


def _back_along_edge(end, back, inward, seam_tol):
    """
    For each edge that arrives at a point of *end*, on a drawn part of a
    face's outline, from the matching point of *back*: the point as far
    back along the edge as the edge still has to go, past *end*, to reach
    the seam the outline follows.  It is never further back than *back*.
    *inward* is ``Face.inward`` of the points of *end*.
    """
    edge = back - end
    # The seam is seam_tol outside the outline, measured square to it.
    across = np.abs((edge * inward).sum(axis=1)) / seam_tol ** 2
    with np.errstate(divide='ignore', invalid='ignore'):
        share = np.where(across > 0, np.minimum(1.0 / across, 1.0), 0.0)
    return end + share[:, None] * edge


def _boundary_positions(points, inside, src_crs, projection, shift):
    """
    Where on the map's boundary to draw *points*, which lie on a drawn
    part of a face outline, ``seam_tol`` inside the seam, cut or limb it
    follows.  Returns the positions and the images of the points.

    Each point is projected along with the matching point of *inside*,
    which is as far inside it as the seam is outside it.  The image is
    moved on by the step between the two images, which puts back what
    the inset took off, and then onto the nearest point of the boundary.
    A point whose image is not finite gets a position that is not either.
    """
    bd = _domain_boundary(projection)
    images = _project_points(
        _shifted(np.vstack([points, inside]), shift), src_crs, projection)
    xy, before = images[:len(points)], images[len(points):]
    step = np.where(np.isfinite(before).all(axis=1)[:, None], xy - before, 0.0)
    at = bd.curve.nearest(xy + step)[0]
    at[~np.isfinite(xy).all(axis=1)] = np.nan
    return at, xy


def _walk_boundary(run, xy, at, src_crs, projection):
    """
    Draw a polyline that lies on a part of a face's outline that is drawn
    on the map's boundary: its vertices at the boundary positions *at*,
    joined by the boundary's own vertices.  *xy* is the image of *run*.

    Consecutive vertices are joined the short way round the boundary.  An
    edge is first halved until no piece of it covers more than a sixteenth
    of the boundary, so the short way is the way the edge runs.  The edges
    are straight in the source plane whatever the source system, since
    they are edges of a face and not of the geometry.
    """
    if not np.isfinite(xy).all():
        return xy
    bd = _domain_boundary(projection)
    own = np.ones(len(run), dtype=bool)
    for _ in range(12):
        near = bd.curve.nearest(xy)[0]
        step = _wrap(np.diff(near), bd.perimeter)
        far = np.flatnonzero(np.abs(step) > bd.perimeter / 16)
        far = far[(run[far] != run[far + 1]).any(axis=1)]
        if not len(far):
            break
        middle = 0.5 * (run[far] + run[far + 1])
        image = _project_points(middle, src_crs, projection)
        if not np.isfinite(image).all():
            break
        run = _insert_after(run, far, middle)
        own = np.insert(own, far + 1, False)
        xy = _insert_after(xy, far, image)
    else:
        near = bd.curve.nearest(xy)[0]
    run_on = near[0] + np.concatenate(
        [[0.0], np.cumsum(_wrap(np.diff(near), bd.perimeter))])[own]
    # Each position only gains whole laps, so that one point is drawn at
    # one place whichever run it is part of.
    return bd.walk(at + bd.perimeter * np.round((run_on - at) / bd.perimeter))


# -- assembling projected rings ----------------------------------------------

def _fill_even_odd(rings):
    """
    Fill projected rings with the even-odd rule.

    This does not depend on the rings' orientation or nesting, so it is
    right for a ring that the projection turned inside out and for a ring
    that touches itself along a seam.  A ring that runs along a line and
    back, such as the two ends of a cap all the way round meeting along a
    meridian through the middle of a polar view, is filled on both sides
    of that line, even where a face's sample point lies on it.

    A ring that crosses or touches itself is first replaced by the rings
    of its own fill, which do not.  Rings that then do not cross each
    other are filled by how they nest (:func:`_fill_nested`), and any
    others are noded together (:func:`_fill_noded`).
    """
    closed = [r if np.array_equal(r[0], r[-1]) else np.vstack([r, r[:1]])
              for r in rings if len(r) >= 3]
    if not closed:
        return shapely.Polygon()
    simple = shapely.is_simple([shapely.LinearRing(r) for r in closed])
    untangled = [r for r, ok in zip(closed, simple) if ok]
    for r in (r for r, ok in zip(closed, simple) if not ok):
        own = shapely.get_rings(shapely.get_parts(_fill_noded([r])))
        untangled.extend(shapely.get_coordinates(ring) for ring in own)
    nested = _fill_nested(untangled)
    return _fill_noded(closed) if nested is None else nested


def _fill_noded(closed):
    """
    The even-odd fill of closed rings, found by noding them together and
    polygonizing: a face is filled when the rings enclose it an odd number
    of times.
    """
    lines = [shapely.LinearRing(r) for r in closed]
    faces = list(shapely.polygonize([shapely.unary_union(lines)]).geoms)
    if not faces:
        return shapely.Polygon()
    reps = shapely.get_coordinates(
        [face.representative_point() for face in faces])
    # A point outside a ring's bounding box crosses it an even number of
    # times, so each ring is only tested against the points in its box.
    ring_of, point = shapely.STRtree(shapely.points(reps)).query(
        shapely.envelope(lines))
    depth = np.zeros(len(reps), dtype=int)
    for i in np.unique(ring_of):
        hits = point[ring_of == i]
        depth[hits] += _ray_crossings(closed[i], reps[hits])
    keep = [face for face, d in zip(faces, depth) if d % 2 == 1]
    if not keep:
        return shapely.Polygon()
    # Noding puts vertices where the rings cross, which the fill no longer
    # needs once the faces are joined.
    return shapely.simplify(shapely.union_all(keep), 0)


def _fill_nested(closed):
    """
    The even-odd fill of simple closed rings that do not cross each other,
    or None if they might.

    Rings that meet at most at single points nest, so a ring inside an
    even number of others is an exterior and one inside an odd number is
    a hole of the ring just outside it.  This needs no noding.  A cycle of
    such touches would cut an interior apart, so it is left to the noded
    fill.
    """
    if not closed:
        return shapely.Polygon()
    # Largest first, so the first of each pair below, the one whose index
    # a prepared test uses, is the larger.
    closed = sorted(closed, key=len, reverse=True)
    lines = np.array([shapely.LinearRing(r) for r in closed])
    shapely.prepare(lines)
    a, b = shapely.STRtree(lines).query(lines)
    a, b = a[a < b], b[a < b]
    meet = shapely.intersects(lines[a], lines[b])
    a, b = a[meet], b[meet]
    touches = shapely.intersection(lines[a], lines[b])
    if ((shapely.get_type_id(touches) != shapely.GeometryType.POINT).any()
            or _has_cycle(len(lines), a, b)):
        return None
    # Each ring is placed by the middle of its longest edge, which must not
    # lie on another ring.
    tests = shapely.points([_middle_of_longest_edge(r) for r in closed])
    polygons = shapely.polygons(lines)
    shapely.prepare(polygons)
    outer, inner = shapely.STRtree(tests).query(polygons)
    outer, inner = outer[outer != inner], inner[outer != inner]
    inside = shapely.contains_properly(polygons[outer], tests[inner])
    if (shapely.intersects(polygons[outer], tests[inner]) & ~inside).any():
        return None
    outer, inner = outer[inside], inner[inside]
    depth = np.bincount(inner, minlength=len(closed))
    holes = {}
    for o, i in zip(outer, inner):
        if depth[o] == depth[i] - 1:
            holes.setdefault(o, []).append(closed[i])
    filled = shapely.MultiPolygon([shapely.Polygon(closed[s], holes.get(s, []))
                                   for s in np.flatnonzero(depth % 2 == 0)])
    # Wound as the noded fill's overlay is, since drawing fills holes by
    # their winding.
    return shapely.orient_polygons(filled, exterior_cw=True)


def _middle_of_longest_edge(ring):
    """The middle of the longest edge of the closed ring *ring*."""
    step = np.diff(ring, axis=0)
    k = np.argmax(np.hypot(step[:, 0], step[:, 1]))
    return ring[k] + 0.5 * step[k]


def _has_cycle(n, a, b):
    """Whether the edges from *a* to *b* between *n* nodes form a cycle."""
    root = list(range(n))

    def find(i):
        while root[i] != i:
            i = root[i]
        return i

    for i, j in zip(a, b):
        i, j = find(i), find(j)
        if i == j:
            return True
        root[i] = j
    return False


def _ray_crossings(ring, points):
    """Count half-open ray crossings without a points-by-edges allocation."""
    return cartopy._resample.ray_crossings(np.asarray(ring, dtype=np.float64),
                                          np.asarray(points, dtype=np.float64))


def _clean_projected(xy, minimum):
    """
    Remove repeated neighbours from a projected ring.

    Returns ``None`` if fewer than *minimum* vertices are left, which is
    too few to draw.  Raises `UnassembledRingError` if the ring has a
    non-finite vertex.
    """
    if not np.isfinite(xy).all():
        raise UnassembledRingError("Cannot assemble a projected ring across an "
                                   "unresolved or non-finite interval")
    if len(xy) < minimum:
        return None
    xy = xy[np.r_[True, (xy[1:] != xy[:-1]).any(axis=1)]]
    return xy if len(xy) >= minimum else None


# -- small helpers -----------------------------------------------------------

def _resample(coords, src_crs, projection):
    """Project a polyline, inserting vertices to keep it smooth."""
    coords = np.asarray(coords, dtype=np.float64)[:, :2]
    return cartopy._resample.resample(coords, src_crs, projection)


def _resample_curves(curves, src_crs, projection):
    """Project several polylines as :func:`_resample` does, in one batch."""
    if not curves:
        return []
    return cartopy._resample.resample_curves(
        [np.asarray(c, dtype=np.float64)[:, :2] for c in curves], src_crs,
        projection)
