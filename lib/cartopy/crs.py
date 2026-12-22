# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.

"""
The crs module defines Coordinate Reference Systems and the transformations
between them.

"""

from abc import ABCMeta
from collections import OrderedDict
import dataclasses
from functools import cached_property, lru_cache
import io
import json
import math
import warnings

import numpy as np
import pyproj
from pyproj import Transformer
import pyproj.crs
from pyproj.exceptions import ProjError
import shapely

from cartopy import _boundary
import cartopy._clip


__document_these__ = ['CRS', 'Geocentric', 'Geodetic', 'Globe']

WGS84_SEMIMAJOR_AXIS = 6378137.0
WGS84_SEMIMINOR_AXIS = 6356752.3142

# The coordinate system of CRS.as_geodetic: longitude then latitude, in
# degrees.
_LONLAT_DEGREES = {
    'subtype': 'ellipsoidal',
    'axis': [
        {'name': 'Geodetic longitude', 'abbreviation': 'Lon',
         'direction': 'east', 'unit': 'degree'},
        {'name': 'Geodetic latitude', 'abbreviation': 'Lat',
         'direction': 'north', 'unit': 'degree'},
    ],
}


def _get_transformer_from_crs(src_crs, tgt_crs):
    """
    The transformer from *src_crs* to *tgt_crs*: PROJ's, cached, or for a
    system whose map to its geodetic system PROJ cannot express, one that
    goes through that map.
    """
    if (getattr(src_crs, '_maps_geodetic', False)
            or getattr(tgt_crs, '_maps_geodetic', False)):
        if src_crs == tgt_crs:
            return _proj_transformer(src_crs, src_crs)
        from cartopy._clip_crs import MappedTransformer
        return MappedTransformer(src_crs, tgt_crs)
    return _proj_transformer(src_crs, tgt_crs)


# Cache the transformer creation method
@lru_cache
def _proj_transformer(src_crs, tgt_crs):
    return Transformer.from_crs(src_crs, tgt_crs, always_xy=True)


def _safe_pj_transform(src_crs, tgt_crs, x, y, z=None, trap=True):
    transformer = _get_transformer_from_crs(src_crs, tgt_crs)

    # if a projection is essentially 2d there
    # should be no harm in setting its z to 0
    if z is None:
        z = np.zeros_like(x)

    with warnings.catch_warnings():
        # pyproj implicitly converts size-1 arrays to scalars, which is
        # deprecated in numpy 1.25, but *also* handles the future error
        # see https://github.com/numpy/numpy/pull/10615
        # and https://github.com/SciTools/cartopy/pull/2194
        warnings.filterwarnings(
            "ignore",
            message="Conversion of an array with ndim > 0"
        )
        return transformer.transform(x, y, z, errcheck=trap)


class Globe:
    """
    Define an ellipsoid and, optionally, how to relate it to the real world.

    """

    def __init__(self, datum=None, ellipse='WGS84',
                 semimajor_axis=None, semiminor_axis=None,
                 flattening=None, inverse_flattening=None,
                 towgs84=None, nadgrids=None):
        """
        Parameters
        ----------
        datum
            Proj "datum" definition. Defaults to None.
        ellipse
            Proj "ellps" definition. Defaults to 'WGS84'.
        semimajor_axis
            Semimajor axis of the spheroid / ellipsoid.  Defaults to None.
        semiminor_axis
            Semiminor axis of the ellipsoid.  Defaults to None.
        flattening
            Flattening of the ellipsoid.  Defaults to None.
        inverse_flattening
            Inverse flattening of the ellipsoid.  Defaults to None.
        towgs84
            Passed through to the Proj definition.  Defaults to None.
        nadgrids
            Passed through to the Proj definition.  Defaults to None.

        """
        self.datum = datum
        self.ellipse = ellipse
        self.semimajor_axis = semimajor_axis
        self.semiminor_axis = semiminor_axis
        self.flattening = flattening
        self.inverse_flattening = inverse_flattening
        self.towgs84 = towgs84
        self.nadgrids = nadgrids

    def to_proj4_params(self):
        """
        Create an OrderedDict of key value pairs which represents this globe
        in terms of proj params.

        """
        proj4_params = (
            ['datum', self.datum],
            ['ellps', self.ellipse],
            ['a', self.semimajor_axis],
            ['b', self.semiminor_axis],
            ['f', self.flattening],
            ['rf', self.inverse_flattening],
            ['towgs84', self.towgs84],
            ['nadgrids', self.nadgrids]
        )
        return OrderedDict((k, v) for k, v in proj4_params if v is not None)


def _CRS_reconstruct(cls, state):
    obj = cls.__new__(cls)
    obj.__setstate__(state)
    return obj


class CRS(pyproj.crs.CustomConstructorCRS):
    """
    Define a Coordinate Reference System using proj. The :class:`cartopy.crs.CRS`
    class is the very core of cartopy, all coordinate reference systems in cartopy
    have :class:`~cartopy.crs.CRS` as a parent class.
    """

    #: Whether this projection can handle ellipses.
    _handles_ellipses = True

    def __init__(self, proj4_params, globe=None):
        """
        Parameters
        ----------
        proj4_params: iterable of key-value pairs
            The proj4 parameters required to define the
            desired CRS.  The parameters should not describe
            the desired elliptic model, instead create an
            appropriate Globe instance. The ``proj4_params``
            parameters will override any parameters that the
            Globe defines.
        globe: :class:`~cartopy.crs.Globe` instance, optional
            If omitted, the default Globe instance will be created.
            See :class:`~cartopy.crs.Globe` for details.

        """
        self.input = (proj4_params, globe)

        # for compatibility with pyproj.CRS and rasterio.crs.CRS
        try:
            proj4_params = proj4_params.to_wkt()
        except AttributeError:
            pass
        # handle PROJ JSON
        if (
            isinstance(proj4_params, dict) and
            "proj" not in proj4_params and
            "init" not in proj4_params
        ):
            proj4_params = json.dumps(proj4_params)

        if globe is not None and isinstance(proj4_params, str):
            raise ValueError("Cannot have 'globe' with string params.")
        if globe is None and not isinstance(proj4_params, str):
            if self._handles_ellipses:
                globe = Globe()
            else:
                globe = Globe(semimajor_axis=WGS84_SEMIMAJOR_AXIS,
                              ellipse=None)
        if globe is not None and not self._handles_ellipses:
            a = globe.semimajor_axis or WGS84_SEMIMAJOR_AXIS
            b = globe.semiminor_axis or a
            if a != b or globe.ellipse is not None:
                warnings.warn(f'The {self.__class__.__name__!r} projection '
                              'does not handle elliptical globes.')
        self.globe = globe
        if isinstance(proj4_params, str):
            self._proj4_params = {}
            self.proj4_init = proj4_params
        else:
            self._proj4_params = self.globe.to_proj4_params()
            self._proj4_params.update(proj4_params)

            init_items = []
            for k, v in self._proj4_params.items():
                if v is not None:
                    if isinstance(v, float):
                        init_items.append(f'+{k}={v:.16}')
                    elif isinstance(v, np.float32):
                        init_items.append(f'+{k}={v:.8}')
                    else:
                        init_items.append(f'+{k}={v}')
                else:
                    init_items.append(f'+{k}')
            self.proj4_init = ' '.join(init_items) + ' +no_defs'
        super().__init__(self.proj4_init)

    def __eq__(self, other):
        if isinstance(other, CRS) and self.proj4_init == other.proj4_init:
            # Fast path Cartopy's CRS
            return True
        # For everything else, we let pyproj handle the comparison
        return super().__eq__(other)

    def __hash__(self):
        """Hash the CRS based on its proj4_init string."""
        return hash(self.proj4_init)

    def __reduce__(self):
        """
        Implement the __reduce__ method used when pickling or performing deepcopy.
        """
        if type(self) is CRS:
            # State can be reproduced by the proj4_params and globe inputs.
            return self.__class__, self.input
        else:
            # Use a factory that calls __new__ then __setstate__, avoiding
            # __init__ which subclasses may not support with zero arguments.
            return _CRS_reconstruct, (self.__class__, self.__getstate__())

    def __getstate__(self):
        """Return the full state of this instance for reconstruction
        in ``__setstate__``.
        """
        state = self.__dict__.copy()
        # remove pyproj specific attrs
        state.pop('srs', None)
        state.pop('_local', None)
        # Whatever the drawing machinery worked out from the map is
        # derived from the rest of the state and is cheaper to work out
        # again than to carry (see Projection._derived).
        state.pop('_derived_cache', None)
        state.pop('_built_boundary', None)
        # Remove the proj4 instance and the proj4_init string, which can
        # be re-created (in __setstate__) from the other arguments.
        state.pop('proj4', None)
        state.pop('proj4_init', None)
        state['proj4_params'] = self.proj4_params or self.proj4_init
        return state

    def __setstate__(self, state):
        """
        Take the dictionary created by ``__getstate__`` and passes it
        through to this implementation's __init__ method.
        """
        # Strip out the key state items for a CRS instance.
        CRS_state = {key: state.pop(key) for key in ['proj4_params', 'globe']}
        # Put everything else directly into the dict of the instance.
        self.__dict__.update(state)
        # Call the init of this class to ensure that the projection is
        # properly initialised with proj4.
        CRS.__init__(self, **CRS_state)

    def _as_mpl_transform(self, axes=None):
        """
        Cast this CRS instance into a :class:`matplotlib.axes.Axes` using
        the Matplotlib ``_as_mpl_transform`` interface.

        """
        # lazy import mpl.geoaxes (and therefore matplotlib) as mpl
        # is only an optional dependency
        import cartopy.mpl.geoaxes as geoaxes
        if not isinstance(axes, geoaxes.GeoAxes):
            raise ValueError(
                f'Axes should be an instance of GeoAxes, got {type(axes)}'
            )
        return (
            geoaxes.InterProjectionTransform(self, axes.projection) +
            axes.transData
        )

    @property
    def proj4_params(self):
        return dict(self._proj4_params)

    def as_geocentric(self):
        """
        Return a new Geocentric CRS with the same ellipse/datum as this
        CRS.

        """
        return CRS(
            {
                "$schema": (
                    "https://proj.org/schemas/v0.2/projjson.schema.json"
                ),
                "type": "GeodeticCRS",
                "name": "unknown",
                "datum": self.datum.to_json_dict(),
                "coordinate_system": {
                    "subtype": "Cartesian",
                    "axis": [
                        {
                            "name": "Geocentric X",
                            "abbreviation": "X",
                            "direction": "geocentricX",
                            "unit": "metre"
                        },
                        {
                            "name": "Geocentric Y",
                            "abbreviation": "Y",
                            "direction": "geocentricY",
                            "unit": "metre"
                        },
                        {
                            "name": "Geocentric Z",
                            "abbreviation": "Z",
                            "direction": "geocentricZ",
                            "unit": "metre"
                        }
                    ]
                }
            }
        )

    def as_geodetic(self):
        """
        Return a new Geodetic CRS with the same ellipse/datum as this
        CRS.

        Its coordinates are longitude then latitude, in degrees, with
        longitude measured from Greenwich, whatever axis order, angle unit
        or prime meridian this CRS's own geographic system uses.  A CRS
        defined on a rotated pole keeps its rotated longitude and latitude.

        """
        return CRS(self._geodetic_lonlat(self.geodetic_crs).srs)

    def _true_geodetic(self):
        """
        The geodetic system of this CRS in the longitude and latitude of
        the globe itself.

        This is :meth:`as_geodetic`, except that for a CRS defined on a
        rotated pole it is the unrotated system rather than the rotated
        one.  It is what a map shows as longitude and latitude: the cursor
        readout, the default gridlines and tick labels, and extents.

        """
        geodetic = self.geodetic_crs
        if geodetic.is_derived:
            # A rotated pole is a conversion from a base geographic system,
            # whose longitude and latitude are the true ones.
            geodetic = pyproj.CRS.from_json_dict(
                geodetic.to_json_dict()['base_crs'])
        return CRS(self._geodetic_lonlat(geodetic).srs)

    def _lonlat_plate_carree(self):
        """
        A :class:`PlateCarree` in the longitude and latitude of
        :meth:`_true_geodetic`, for gridlines, tick labels and extents.

        A CRS built from a Globe has its geodetic system on that Globe, so
        this is ``PlateCarree(globe=self.globe)``, which keeps PlateCarree's
        shortcuts between maps on the same Globe.  A CRS built from a PROJ
        string, WKT or pyproj CRS, such as an EPSG projection, has only a
        default Globe, so its PlateCarree is made from its geodetic system.
        """
        if self._proj4_params:
            return PlateCarree(globe=self.globe)
        return PlateCarree._from_geodetic(self._true_geodetic())

    # Whether the prime meridian in this CRS's datum stands for a shift of
    # its x coordinate rather than being part of the datum.
    _prime_meridian_is_offset = False

    def _geodetic_lonlat(self, geodetic):
        """
        *geodetic*, a geographic system of this CRS, on the same datum but
        in longitude and latitude degrees measured from Greenwich, and
        bound to WGS84 in the same way as this CRS.
        """
        axes = [(axis.direction, axis.unit_name) for axis in geodetic.axis_info]
        prime_meridian = math.degrees(
            geodetic.prime_meridian.longitude
            * geodetic.prime_meridian.unit_conversion_factor)
        lonlat_axes = axes == [('east', 'degree'), ('north', 'degree')]
        if not lonlat_axes or prime_meridian:
            base = geodetic.to_json_dict()
            definition = dict(base)
            if not lonlat_axes:
                # EPSG geographic systems often put latitude first, and
                # some use other angle units (grads for NTF Paris).  The
                # datum is kept as it is, because PROJ identifies it by
                # name to find the shift to other datums.
                definition['coordinate_system'] = _LONLAT_DEGREES
                # The identifier names the original axes.
                definition.pop('id', None)
            if prime_meridian and self._prime_meridian_is_offset:
                definition['datum'].pop('prime_meridian', None)
            elif prime_meridian and not geodetic.is_derived:
                # Longitudes are measured from Greenwich, as they are for
                # every other CRS, rather than from the datum's own prime
                # meridian (Paris for NTF Paris).  Removing the prime
                # meridian from the datum would make it a different datum
                # to PROJ, so the longitudes are shifted by a pole rotation
                # that turns only about the pole, the same way that
                # RotatedPole defines its rotated system.
                definition = {
                    'type': 'DerivedGeographicCRS',
                    'name': base['name'],
                    # The base keeps its own axes, because a base system
                    # written as WKT carries no axes, and reading it back
                    # would take those of the datum's EPSG system.
                    'base_crs': base,
                    'conversion': {
                        'name': 'Longitude from Greenwich',
                        'method': {'name': 'PROJ ob_tran o_proj=longlat'},
                        'parameters': [
                            {'name': 'o_lat_p', 'value': 90,
                             'unit': 'degree'},
                            {'name': 'lon_0', 'value': -prime_meridian,
                             'unit': 'degree'}]},
                    'coordinate_system': _LONLAT_DEGREES}
            geodetic = pyproj.CRS.from_json_dict(definition)
        if self.is_bound:
            # pyproj's geodetic_crs leaves out the shift to WGS84 (towgs84
            # or nadgrids) that this CRS is bound to.  Without it PROJ
            # would put a WGS84 point in one place in this CRS and in
            # another in its geodetic system.
            geodetic = pyproj.CRS.from_json_dict(
                dict(self.to_json_dict(), source_crs=geodetic.to_json_dict()))
        return geodetic

    def is_geodetic(self):
        return self.is_geographic

    def transform_point(self, x, y, src_crs, trap=True):
        """
        transform_point(x, y, src_crs)

        Transform the given float64 coordinate pair, in the given source
        coordinate system (``src_crs``), to this coordinate system.

        Parameters
        ----------
        x
            the x coordinate, in ``src_crs`` coordinates, to transform
        y
            the y coordinate, in ``src_crs`` coordinates, to transform
        src_crs
            instance of :class:`CRS` that represents the coordinate
            system of ``x`` and ``y``.
        trap
            Whether proj errors for "latitude or longitude exceeded limits" and
            "tolerance condition error" should be trapped.

        Returns
        -------
        (x, y) in this coordinate system

        """
        result = self.transform_points(
            src_crs, np.array([x]), np.array([y]), trap=trap,
        ).reshape((1, 3))
        return result[0, 0], result[0, 1]

    def transform_points(self, src_crs, x, y, z=None, trap=False):
        """
        transform_points(src_crs, x, y[, z])

        Transform the given coordinates, in the given source
        coordinate system (``src_crs``), to this coordinate system.

        Parameters
        ----------
        src_crs
            instance of :class:`CRS` that represents the
            coordinate system of ``x``, ``y`` and ``z``.
        x
            the x coordinates (array), in ``src_crs`` coordinates,
            to transform.  May be 1 or 2 dimensional.
        y
            the y coordinates (array), in ``src_crs`` coordinates,
            to transform.  Its shape must match that of x.
        z: optional
            the z coordinates (array), in ``src_crs`` coordinates, to
            transform.  Defaults to None.
            If supplied, its shape must match that of x.
        trap
            Whether proj errors for "latitude or longitude exceeded limits" and
            "tolerance condition error" should be trapped.

        Returns
        -------
            Array of shape ``x.shape + (3, )`` in this coordinate system.

        """
        result_shape = tuple(x.shape[i] for i in range(x.ndim)) + (3, )

        if z is None:
            if x.ndim > 2 or y.ndim > 2:
                raise ValueError('x and y arrays must be 1 or 2 dimensional')
            elif x.ndim != 1 or y.ndim != 1:
                x, y = x.flatten(), y.flatten()

            if x.shape[0] != y.shape[0]:
                raise ValueError('x and y arrays must have the same length')
        else:
            if x.ndim > 2 or y.ndim > 2 or z.ndim > 2:
                raise ValueError('x, y and z arrays must be 1 or 2 '
                                 'dimensional')
            elif x.ndim != 1 or y.ndim != 1 or z.ndim != 1:
                x, y, z = x.flatten(), y.flatten(), z.flatten()

            if not x.shape[0] == y.shape[0] == z.shape[0]:
                raise ValueError('x, y, and z arrays must have the same '
                                 'length')

        npts = x.shape[0]

        result = np.empty([npts, 3], dtype=np.double)
        if npts:
            if self == src_crs and (
                    isinstance(src_crs, _CylindricalProjection) or
                    self.is_geodetic()):
                # convert from [0,360] to [-180,180]
                x = np.array(x, copy=True)
                to_180 = (x > 180) | (x < -180)
                x[to_180] = (((x[to_180] + 180) % 360) - 180)
            try:
                result[:, 0], result[:, 1], result[:, 2] = \
                    _safe_pj_transform(src_crs, self, x, y, z, trap=trap)
            except ProjError as err:
                msg = str(err).lower()
                if (
                    "latitude" in msg or
                    "longitude" in msg or
                    "outside of projection domain" in msg or
                    "tolerance condition error" in msg
                ):
                    result[:] = np.nan
                else:
                    raise

            if not trap:
                result[np.isinf(result)] = np.nan

        if len(result_shape) > 2:
            return result.reshape(result_shape)

        return result

    def transform_vectors(self, src_proj, x, y, u, v):
        """
        transform_vectors(src_proj, x, y, u, v)

        Transform the given vector components, with coordinates in the
        given source coordinate system (``src_proj``), to this coordinate
        system. The vector components must be given relative to the
        source projection's coordinate reference system (grid eastward and
        grid northward).

        Parameters
        ----------
        src_proj
            The :class:`CRS.Projection` that represents the coordinate system
            the vectors are defined in.
        x
            The x coordinates of the vectors in the source projection.
        y
            The y coordinates of the vectors in the source projection.
        u
            The grid-eastward components of the vectors.
        v
            The grid-northward components of the vectors.

        Note
        ----
            x, y, u and v may be 1 or 2 dimensional, but must all have matching
            shapes.

        Returns
        -------
            ut, vt: The transformed vector components.

        Note
        ----
           The algorithm used to transform vectors is an approximation
           rather than an exact transform, but the accuracy should be
           good enough for visualization purposes.

        """
        if not (x.shape == y.shape == u.shape == v.shape):
            raise ValueError('x, y, u and v arrays must be the same shape')
        if x.ndim not in (1, 2):
            raise ValueError('x, y, u and v must be 1 or 2 dimensional')
        # Transform the coordinates to the target projection.
        proj_xyz = self.transform_points(src_proj, x, y)
        target_x, target_y = proj_xyz[..., 0], proj_xyz[..., 1]
        # Rotate the input vectors to the projection.
        #
        # 1: Find the magnitude and direction of the input vectors.
        vector_magnitudes = np.hypot(u, v)
        vector_angles = np.arctan2(v, u)
        # 2: Find a point in the direction of the original vector that is
        #    a small distance away from the base point of the vector (near
        #    the poles the point may have to be in the opposite direction
        #    to be valid).
        factor = 360000.
        delta = (src_proj.x_limits[1] - src_proj.x_limits[0]) / factor
        x_perturbations = delta * np.cos(vector_angles)
        y_perturbations = delta * np.sin(vector_angles)
        # 3: Handle points that are invalid. These come from picking a new
        #    point that is outside the domain of the CRS. The first step is
        #    to apply the native transform to the input coordinates to make
        #    sure they are in the appropriate range. Then detect all the
        #    coordinates where the perturbation takes the point out of the
        #    valid x-domain and fix them. After that do the same for points
        #    that are outside the valid y-domain, which may reintroduce some
        #    points outside of the valid x-domain
        proj_xyz = src_proj.transform_points(src_proj, x, y)
        source_x, source_y = proj_xyz[..., 0], proj_xyz[..., 1]
        #    Detect all the coordinates where the perturbation takes the point
        #    outside of the valid x-domain, and reverse the direction of the
        #    perturbation to fix this.
        eps = 1e-9
        invalid_x = np.logical_or(
            source_x + x_perturbations < src_proj.x_limits[0] - eps,
            source_x + x_perturbations > src_proj.x_limits[1] + eps)
        if invalid_x.any():
            x_perturbations[invalid_x] *= -1
            y_perturbations[invalid_x] *= -1
        #    Do the same for coordinates where the perturbation takes the point
        #    outside of the valid y-domain. This may reintroduce some points
        #    that will be outside the x-domain when the perturbation is
        #    applied.
        invalid_y = np.logical_or(
            source_y + y_perturbations < src_proj.y_limits[0] - eps,
            source_y + y_perturbations > src_proj.y_limits[1] + eps)
        if invalid_y.any():
            x_perturbations[invalid_y] *= -1
            y_perturbations[invalid_y] *= -1
        #    Keep track of the points where the perturbation direction was
        #    reversed.
        reversed_vectors = np.logical_xor(invalid_x, invalid_y)
        #    See if there were any points where we cannot reverse the direction
        #    of the perturbation to get the perturbed point within the valid
        #    domain of the projection, and issue a warning if there are.
        problem_points = np.logical_or(
            source_x + x_perturbations < src_proj.x_limits[0] - eps,
            source_x + x_perturbations > src_proj.x_limits[1] + eps)
        if problem_points.any():
            warnings.warn('Some vectors at source domain corners '
                          'may not have been transformed correctly')
        # 4: Transform this set of points to the projection coordinates and
        #    find the angle between the base point and the perturbed point
        #    in the projection coordinates (reversing the direction at any
        #    points where the original was reversed in step 3).
        proj_xyz = self.transform_points(src_proj,
                                         source_x + x_perturbations,
                                         source_y + y_perturbations)
        target_x_perturbed = proj_xyz[..., 0]
        target_y_perturbed = proj_xyz[..., 1]
        projected_angles = np.arctan2(target_y_perturbed - target_y,
                                      target_x_perturbed - target_x)
        if reversed_vectors.any():
            projected_angles[reversed_vectors] += np.pi
        # 5: Form the projected vector components, preserving the magnitude
        #    of the original vectors.
        projected_u = vector_magnitudes * np.cos(projected_angles)
        projected_v = vector_magnitudes * np.sin(projected_angles)
        return projected_u, projected_v


class Geodetic(CRS):
    """
    Define a latitude/longitude coordinate system with spherical topology,
    geographical distance and coordinates are measured in degrees.

    Distances, azimuths and points along geodesics on this system's
    ellipsoid come from the :class:`pyproj.Geod` returned by
    :meth:`get_geod`, which is the same one cartopy uses to follow
    geodesic edges when projecting geometry. :class:`cartopy.geodesic.Geodesic`
    offers the same calculations for a given radius and flattening.

    """

    def __init__(self, globe=None):
        """
        Parameters
        ----------
        globe: A :class:`cartopy.crs.Globe`, optional
            Defaults to a "WGS84" datum.

        """
        proj4_params = [('proj', 'lonlat')]
        globe = globe or Globe(datum='WGS84')
        super().__init__(proj4_params, globe)


class Geocentric(CRS):
    """
    Define a Geocentric coordinate system, where x, y, z are Cartesian
    coordinates from the center of the Earth.

    """

    def __init__(self, globe=None):
        """
        Parameters
        ----------
        globe: A :class:`cartopy.crs.Globe`, optional
            Defaults to a "WGS84" datum.

        """
        proj4_params = [('proj', 'geocent')]
        globe = globe or Globe(datum='WGS84')
        super().__init__(proj4_params, globe)


class RotatedGeodetic(CRS):
    """
    Define a rotated latitude/longitude coordinate system with spherical
    topology and geographical distance.

    Coordinates are measured in degrees.

    The class uses proj to perform an ob_tran operation, using the
    pole_longitude to set a lon_0 then performing two rotations based on
    pole_latitude and central_rotated_longitude.
    This is equivalent to setting the new pole to a location defined by
    the pole_latitude and pole_longitude values in the GeogCRS defined by
    globe, then rotating this new CRS about it's pole using the
    central_rotated_longitude value.

    """

    def __init__(self, pole_longitude, pole_latitude,
                 central_rotated_longitude=0.0, globe=None):
        """
        Parameters
        ----------
        pole_longitude
            Pole longitude position, in unrotated degrees.
        pole_latitude
            Pole latitude position, in unrotated degrees.
        central_rotated_longitude: optional
            Longitude rotation about the new pole, in degrees.  Defaults to 0.
        globe: optional
            A :class:`cartopy.crs.Globe`.  Defaults to a "WGS84" datum.

        """
        globe = globe or Globe(datum='WGS84')
        proj4_params = [('proj', 'ob_tran'), ('o_proj', 'latlon'),
                        ('o_lon_p', central_rotated_longitude),
                        ('o_lat_p', pole_latitude),
                        ('lon_0', 180 + pole_longitude),
                        ('to_meter', math.radians(1) * (
                            globe.semimajor_axis or WGS84_SEMIMAJOR_AXIS))]

        super().__init__(proj4_params, globe=globe)


class Projection(CRS, metaclass=ABCMeta):
    """
    Define a projected coordinate system with flat topology and Euclidean
    distance.

    """

    _method_map = {
        'Point': '_project_point',
        'LineString': '_project_line_string',
        'LinearRing': '_project_linear_ring',
        'Polygon': '_project_polygon',
        'MultiPoint': '_project_multipoint',
        'MultiLineString': '_project_multiline',
        'MultiPolygon': '_project_multipolygon',
        'GeometryCollection': '_project_geometry_collection'
    }
    # Period of the projected x coordinate for projections whose image
    # wraps around, or None.  Projected x is folded into one period.
    _x_period = None
    # Whether or not this projection can handle wrapped coordinates
    _wrappable = False

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.bounds = None
        if self.area_of_use:
            # Convert lat/lon bounds to projected bounds.
            # Geographic area of the entire dataset referenced to WGS 84
            # NB. We can't use a polygon transform at this stage because
            # that relies on the existence of the map boundary... the very
            # thing we're trying to work out! ;-)
            x0 = self.area_of_use.west
            x1 = self.area_of_use.east
            y0 = self.area_of_use.south
            y1 = self.area_of_use.north
            lons = np.array([x0, x0, x1, x1])
            lats = np.array([y0, y1, y1, y0])
            points = self.transform_points(
                PlateCarree().as_geodetic(), lons, lats
            )
            x = points[:, 0]
            y = points[:, 1]
            self.bounds = (x.min(), x.max(), y.min(), y.max())
            x0, x1, y0, y1 = self.bounds
            self.threshold = min(x1 - x0, y1 - y0) / 100.
        elif self.is_geographic:
            # If the projection is geographic without an area of use, assume
            # the bounds are the full globe.
            self.bounds = (-180, 180, -90, 90)

    @cached_property
    def _built_boundary(self):
        """
        What :meth:`_build_boundary` returns, kept after the first use.

        Building a boundary can take many PROJ calls, so it waits until a
        map or a clip needs it rather than slowing every constructor.
        """
        return self._build_boundary()

    def _build_boundary(self):
        """
        The :class:`cartopy._boundary.Boundary` of this projection.

        A projection whose boundary is worked out from its region of the
        globe overrides this.  One that sets ``bounds``, or defines
        ``boundary``, ``x_limits`` and ``y_limits`` itself, need not.
        """
        return _boundary.NO_BOUNDARY

    def _default_threshold(self):
        """
        A thousandth of the globe's diameter, the resampling threshold of
        most maps in metres.

        It is a fraction of the globe and not of the map's limits because
        some of those are a nominal box far wider than any view of the map,
        which left the 60th parallel around a pole with only 16 sides.
        """
        return 2e-3 * (self.ellipsoid.semi_major_metre or WGS84_SEMIMAJOR_AXIS)

    def _derived(self, key, build):
        """
        Something worked out from this map, kept after the first ask.

        The drawing machinery in :mod:`cartopy._clip_region` and
        :mod:`cartopy._clip` derives a few things from a projection that
        cost more to work out than anything asking for them, and that
        never change once the projection exists, such as the map outline
        indexed for point queries and the clip region of each source
        system.  One dictionary holds them all, so that pickling can drop
        them together.

        *build* is called once, the first time *key* is asked for.
        """
        try:
            cache = self._derived_cache
        except AttributeError:
            cache = self._derived_cache = {}
        try:
            return cache[key]
        except KeyError:
            value = cache[key] = build()
            return value

    @property
    def boundary(self):
        if self._built_boundary.ring is not None:
            return self._built_boundary.ring
        if self.bounds is None:
            raise NotImplementedError
        x0, x1, y0, y1 = self.bounds
        return shapely.LinearRing(
            [(x0, y0), (x0, y1), (x1, y1), (x1, y0), (x0, y0)])

    @property
    def x_limits(self):
        if self._built_boundary.x_limits is not None:
            return self._built_boundary.x_limits
        if self.bounds is None:
            raise NotImplementedError
        x0, x1, y0, y1 = self.bounds
        return (x0, x1)

    @property
    def y_limits(self):
        if self._built_boundary.y_limits is not None:
            return self._built_boundary.y_limits
        if self.bounds is None:
            raise NotImplementedError
        x0, x1, y0, y1 = self.bounds
        return (y0, y1)

    @property
    def threshold(self):
        # A threshold set on the projection wins over the one its boundary
        # build works out.
        threshold = self.__dict__.get('_threshold')
        if threshold is None:
            threshold = self._built_boundary.threshold
        return 0.5 if threshold is None else threshold

    @threshold.setter
    def threshold(self, t):
        self._threshold = t

    @property
    def cw_boundary(self):
        try:
            boundary = self._cw_boundary
        except AttributeError:
            boundary = shapely.LinearRing(self.boundary)
            self._cw_boundary = boundary
        return boundary

    @property
    def ccw_boundary(self):
        try:
            boundary = self._ccw_boundary
        except AttributeError:
            boundary = shapely.LinearRing(self.boundary.coords[::-1])
            self._ccw_boundary = boundary
        return boundary

    @property
    def domain(self):
        try:
            domain = self._domain
        except AttributeError:
            domain = self._domain = shapely.Polygon(self.boundary)
        return domain

    def is_geodetic(self):
        return False

    def _determine_longitude_bounds(self, central_longitude):
        # In new proj, using exact limits will wrap-around, so subtract a
        # small epsilon:
        epsilon = 1e-10
        minlon = -180 + central_longitude
        maxlon = 180 + central_longitude
        if central_longitude > 0:
            maxlon -= epsilon
        elif central_longitude < 0:
            minlon += epsilon
        return minlon, maxlon

    def _repr_html_(self):
        from html import escape
        try:
            # As matplotlib is not a core cartopy dependency, don't error
            # if it's not available.
            import matplotlib.pyplot as plt
        except ImportError:
            # We can't return an SVG of the CRS, so let Jupyter fall back to
            # a default repr by returning None.
            return None

        # Produce a visual repr of the Projection instance.
        fig, ax = plt.subplots(figsize=(5, 3),
                               subplot_kw={'projection': self})
        ax.set_global()
        ax.coastlines('auto')
        ax.gridlines()
        buf = io.StringIO()
        fig.savefig(buf, format='svg', bbox_inches='tight')
        plt.close(fig)
        # "Rewind" the buffer to the start and return it as an svg string.
        buf.seek(0)
        svg = buf.read()
        return f'{svg}<pre>{escape(object.__repr__(self))}</pre>'

    def _as_mpl_axes(self):
        import cartopy.mpl.geoaxes as geoaxes
        return geoaxes.GeoAxes, {'projection': self}

    def project_geometry(self, geometry, src_crs=None):
        """
        Project the given geometry, or list of geometries, into this
        projection.

        Parameters
        ----------
        geometry
            The shapely geometry to (re-)project, or a sequence of them.
            Geometries given together are projected together, which is
            much quicker than one call for each when there are many.
        src_crs: optional
            The source CRS.  Defaults to None.

            If src_crs is None, the source CRS is assumed to be a geodetic
            version of the target CRS.

        Returns
        -------
        geometry
            The projected result (a shapely geometry). For a sequence, a
            list with the result for each geometry in the order given.
            Each is the same as when its geometry is projected alone.

        """
        if src_crs is None:
            src_crs = self.as_geodetic()
        elif not isinstance(src_crs, CRS):
            raise TypeError('Source CRS must be an instance of CRS'
                            ' or one of its subclasses, or None.')
        if not isinstance(geometry, shapely.Geometry):
            return cartopy._clip.project_geometries(list(geometry), src_crs,
                                                    self)
        geom_type = geometry.geom_type
        method_name = self._method_map.get(geom_type)
        if not method_name:
            raise ValueError(f'Unsupported geometry type {geom_type!r}')
        return getattr(self, method_name)(geometry, src_crs)

    def _project_point(self, point, src_crs):
        if point.is_empty:
            return point
        return shapely.Point(*self.transform_point(point.x, point.y, src_crs))

    def _project_line_string(self, geometry, src_crs):
        return cartopy._clip.project_line(geometry, src_crs, self)

    def _project_linear_ring(self, linear_ring, src_crs):
        """
        Project the given LinearRing from the src_crs into this CRS and
        returns a GeometryCollection containing zero or more LinearRings and
        a single MultiLineString.

        """
        rings, lines = cartopy._clip.project_ring(linear_ring, src_crs, self)
        return shapely.GeometryCollection(
            [*rings, shapely.MultiLineString(lines)])

    def _project_multipoint(self, geometry, src_crs):
        geoms = []
        for geom in geometry.geoms:
            geoms.append(self._project_point(geom, src_crs))
        return shapely.MultiPoint(geoms)

    def _project_multiline(self, geometry, src_crs):
        return cartopy._clip.project_geometries([geometry], src_crs, self)[0]

    def _project_multipolygon(self, geometry, src_crs):
        return cartopy._clip.project_polygons(list(geometry.geoms), src_crs,
                                              self)

    def _project_geometry_collection(self, geometry, src_crs):
        return shapely.GeometryCollection(cartopy._clip.project_geometries(
            list(geometry.geoms), src_crs, self))

    def _project_polygon(self, polygon, src_crs):
        """
        Return the projected polygon(s) derived from the given polygon.

        """
        return cartopy._clip.project_polygon(polygon, src_crs, self)

    def quick_vertices_transform(self, vertices, src_crs):
        """
        Where possible, return a vertices array transformed to this CRS from
        the given vertices array of shape ``(n, 2)`` and the source CRS.

        Note
        ----
            This method may return None to indicate that the vertices cannot
            be transformed quickly, and a more complex geometry transformation
            is required (see :meth:`cartopy.crs.Projection.project_geometry`).

        """
        if vertices.size == 0:
            return vertices

        if self == src_crs:
            x = vertices[:, 0]
            y = vertices[:, 1]
            # Extend the limits a tiny amount to allow for precision mistakes
            epsilon = 1.e-10
            x_limits = (self.x_limits[0] - epsilon, self.x_limits[1] + epsilon)
            y_limits = (self.y_limits[0] - epsilon, self.y_limits[1] + epsilon)
            if (x.min() >= x_limits[0] and x.max() <= x_limits[1] and
                    y.min() >= y_limits[0] and y.max() <= y_limits[1]):
                return vertices


class _RectangularProjection(Projection, metaclass=ABCMeta):
    """
    The abstract superclass of projections with a rectangular domain which
    is symmetric about the origin.

    """
    _wrappable = True

    def __init__(self, proj4_params, half_width, half_height, globe=None):
        self._half_width = half_width
        self._half_height = half_height
        self._x_period = 2 * half_width
        super().__init__(proj4_params, globe=globe)

    @property
    def boundary(self):
        return self._rectangle()

    def _rectangle(self):
        # The rectangle this class draws.  A declaration is made for it
        # rather than for ``boundary``, so that a subclass drawing a
        # boundary of its own does not use a declaration of the wrong shape.
        w, h = self._half_width, self._half_height
        return shapely.LinearRing([(-w, -h), (-w, h), (w, h), (w, -h), (-w, -h)])

    @property
    def x_limits(self):
        return (-self._half_width, self._half_width)

    @property
    def y_limits(self):
        return (-self._half_height, self._half_height)


class _CylindricalProjection(_RectangularProjection, metaclass=ABCMeta):
    """
    The abstract class which denotes cylindrical projections where we
    want to allow x values to wrap around.

    """
    _wrappable = True


class PlateCarree(_CylindricalProjection):
    """
    A Plate Carree projection.

    This is an equidistant cylindrical projection where the standard parallel
    is the equator. Meridians and parallels are equally spaced straight lines,
    and the scale is true along the equator.

    """

    def __init__(self, central_longitude=0.0, globe=None):
        """
        Parameters
        ----------
        central_longitude: float, optional
            The central longitude. Defaults to 0.
        globe: :class:`cartopy.crs.Globe`, optional
            If omitted, a default globe is created.

        """
        globe = globe or Globe(semimajor_axis=WGS84_SEMIMAJOR_AXIS)
        # PROJ rejects a prime meridian of -0.0.
        proj4_params = [('proj', 'latlong'), ('pm', central_longitude or 0.0)]
        x_max = 180
        y_max = 90
        # Set the threshold around 0.5 if the x max is 180.
        self.threshold = x_max / 360
        super().__init__(proj4_params, x_max, y_max, globe=globe)

    @classmethod
    def _from_geodetic(cls, geodetic):
        """
        A PlateCarree whose x and y are the longitude and latitude of the
        geographic CRS *geodetic*, for a datum that no Globe describes.
        """
        self = cls.__new__(cls)
        self.threshold = 180 / 360
        # The prime meridian of this datum, if it has one, is part of it.
        self._prime_meridian_is_offset = False
        _CylindricalProjection.__init__(self, geodetic.srs, 180, 90)
        return self

    def _build_boundary(self):
        # x is longitude less the central longitude, with no wrapping, so
        # the map is the rectangle half a turn either side of the central
        # longitude.
        central_longitude = self.proj4_params.get('pm', 0.0)
        lo, hi = central_longitude - 180, central_longitude + 180
        return _boundary.Boundary(
            declaration=_boundary.box_declaration(
                self, self._rectangle(), [lo, lo, hi, hi, lo],
                [-90, 90, 90, -90, -90]))

    def _bbox_and_offset(self, other_plate_carree):
        """
        Return a pair of (xmin, xmax) pairs and an offset which can be used
        for identification of whether data in ``other_plate_carree`` needs
        to be transformed to wrap appropriately.

        >>> import cartopy.crs as ccrs
        >>> src = ccrs.PlateCarree(central_longitude=10)
        >>> bboxes, offset = ccrs.PlateCarree()._bbox_and_offset(src)
        >>> print(bboxes)
        [[-180, -170.0], [-170.0, 180]]
        >>> print(offset)
        10.0

        The returned values are longitudes in ``other_plate_carree``'s
        coordinate system.

        Warning
        -------
            The two CRSs must be identical in every way, other than their
            central longitudes. No checking of this is done.

        """
        self_lon_0 = self.proj4_params['pm']
        other_lon_0 = other_plate_carree.proj4_params['pm']

        lon_0_offset = other_lon_0 - self_lon_0

        lon_lower_bound_0 = self.x_limits[0]
        lon_lower_bound_1 = (other_plate_carree.x_limits[0] + lon_0_offset)

        if lon_lower_bound_1 < self.x_limits[0]:
            lon_lower_bound_1 += np.diff(self.x_limits)[0]

        lon_lower_bound_0, lon_lower_bound_1 = sorted(
            [lon_lower_bound_0, lon_lower_bound_1])

        bbox = [[lon_lower_bound_0, lon_lower_bound_1],
                [lon_lower_bound_1, lon_lower_bound_0]]

        bbox[1][1] += self.x_limits[1] - self.x_limits[0]

        return bbox, lon_0_offset

    def quick_vertices_transform(self, vertices, src_crs):
        return_value = super().quick_vertices_transform(vertices, src_crs)

        # Optimise the PlateCarree -> PlateCarree case where no
        # wrapping or interpolation needs to take place.
        # A PlateCarree made from a geodetic system has no proj4 parameters
        # to compare.
        if (return_value is None and isinstance(src_crs, PlateCarree)
                and 'pm' in self.proj4_params
                and 'pm' in src_crs.proj4_params):
            self_params = self.proj4_params.copy()
            src_params = src_crs.proj4_params.copy()
            self_params.pop('pm')
            src_params.pop('pm')

            xs, ys = vertices[:, 0], vertices[:, 1]

            potential = (self_params == src_params and
                         self.y_limits[0] <= ys.min() and
                         self.y_limits[1] >= ys.max())
            if potential:
                mod = np.diff(src_crs.x_limits)[0]
                bboxes, proj_offset = self._bbox_and_offset(src_crs)
                x_lim = xs.min(), xs.max()
                for poly in bboxes:
                    # Arbitrarily choose the number of moduli to look
                    # above and below the -180->180 range. If data is beyond
                    # this range, we're not going to transform it quickly.
                    for i in [-1, 0, 1, 2]:
                        offset = mod * i - proj_offset
                        if ((poly[0] + offset) <= x_lim[0] and
                                (poly[1] + offset) >= x_lim[1]):
                            return_value = vertices + [[-offset, 0]]
                            break
                    if return_value is not None:
                        break

        return return_value

    # PlateCarree's prime meridian is how x is offset by the central
    # longitude; its datum measures longitude from Greenwich.
    _prime_meridian_is_offset = True


# Largest half-width of a Transverse Mercator declared region, as a
# normalised easting (projected x at the equator divided by
# scale_factor * semimajor_axis), that PROJ's extended tmerc code
# ("etmerc", used unless approx=True) round-trips.  The limit is the same
# in normalised eastings for every ellipsoid.
_TMERC_MAX_NORMALISED_EASTING = 2.6

# How far, in degrees, a point may move when it is projected and inverted
# again and still count as part of a Transverse Mercator declared region.
# Both of PROJ's algorithms return finite numbers well past the point
# where they stop being this projection, so the region has to be limited
# by the round trip.  For the exact algorithm the easting limit above is
# reached first.  For the approximate algorithm this limits the region to
# a zone around the central meridian, and a looser limit lets the
# boundary depart visibly from the true image (test_boundary).
_TMERC_MAX_ROUNDTRIP_DEGREES = 1e-6


class TransverseMercator(Projection):
    """
    A Transverse Mercator projection.

    """
    _wrappable = True

    def __init__(self, central_longitude=0.0, central_latitude=0.0,
                 false_easting=0.0, false_northing=0.0,
                 scale_factor=1.0, globe=None, approx=False):
        """
        Parameters
        ----------
        central_longitude: optional
            The true longitude of the central meridian in degrees.
            Defaults to 0.
        central_latitude: optional
            The true latitude of the planar origin in degrees. Defaults to 0.
        false_easting: optional
            X offset from the planar origin in metres. Defaults to 0.
        false_northing: optional
            Y offset from the planar origin in metres. Defaults to 0.
        scale_factor: optional
            Scale factor at the central meridian. Defaults to 1.

        globe: optional
            An instance of :class:`cartopy.crs.Globe`. If omitted, a default
            globe is created.

        approx: optional
            Whether to use Proj's approximate projection (True), or the new
            Extended Transverse Mercator code (False). Defaults to True, but
            will change to False in the next release.

        """
        proj4_params = [('proj', 'tmerc'), ('lon_0', central_longitude),
                        ('lat_0', central_latitude), ('k', scale_factor),
                        ('x_0', false_easting), ('y_0', false_northing),
                        ('units', 'm')]
        if approx:
            proj4_params += [('approx', None)]
        super().__init__(proj4_params, globe=globe)

        # TODO: Let the globe return the semimajor axis always.
        a = self.globe.semimajor_axis or WGS84_SEMIMAJOR_AXIS
        b = self.globe.semiminor_axis or a

        # The limits come from the boundary, built on first use.
        self.threshold = min(a, b) / 637.8137  # Approximately 1e4 for defaults.

    def _build_boundary(self):
        central_longitude = self.proj4_params['lon_0']
        false_easting = self.proj4_params['x_0']
        geodetic = self.as_geodetic()
        a = float(self.ellipsoid.semi_major_metre or WGS84_SEMIMAJOR_AXIS)
        x_max = _TMERC_MAX_NORMALISED_EASTING * self.proj4_params['k'] * a

        def within(d):
            # A longitude belongs to the region when PROJ both projects it
            # within the computable easting and inverts it back to where it
            # started.  The second test is what limits the approximate
            # algorithm.
            lon = central_longitude + d
            x, y = self.transform_point(lon, 0.0, geodetic, trap=False)
            if not (np.isfinite(x) and np.isfinite(y)):
                return False
            if abs(x - false_easting) > x_max:
                return False
            back, _ = geodetic.transform_point(x, y, self, trap=False)
            if not np.isfinite(back):
                return False
            return (abs(_boundary._wrap(back - lon, 360.0))
                    < _TMERC_MAX_ROUNDTRIP_DEGREES)

        half_width = _boundary._bisect(within, 0.0, 89.9)
        minlon = central_longitude - half_width
        maxlon = central_longitude + half_width
        return _boundary.lonlat_path(self, [minlon, minlon, maxlon, maxlon, minlon],
                                     [-90.0, 90.0, 90.0, -90.0, -90.0])


class OSGB(TransverseMercator):
    # The boundary is a rectangle well inside the region the projection
    # maps one to one, so its inverse is the declared region.
    _declared_by_inversion = True

    def __init__(self, approx=False):
        super().__init__(central_longitude=-2, central_latitude=49,
                         scale_factor=0.9996012717,
                         false_easting=400000, false_northing=-100000,
                         globe=Globe(datum='OSGB36', ellipse='airy'),
                         approx=approx)

    @property
    def boundary(self):
        w = self.x_limits[1] - self.x_limits[0]
        h = self.y_limits[1] - self.y_limits[0]
        return shapely.LinearRing([(0, 0), (0, h), (w, h), (w, 0), (0, 0)])

    @property
    def x_limits(self):
        return (0, 7e5)

    @property
    def y_limits(self):
        return (0, 13e5)


class OSNI(TransverseMercator):
    # The boundary is a rectangle well inside the region the projection
    # maps one to one, so its inverse is the declared region.
    _declared_by_inversion = True

    def __init__(self, approx=False):
        globe = Globe(semimajor_axis=6377340.189,
                      semiminor_axis=6356034.447938534)
        super().__init__(central_longitude=-8, central_latitude=53.5,
                         scale_factor=1.000035,
                         false_easting=200000, false_northing=250000,
                         globe=globe, approx=approx)

    @property
    def boundary(self):
        w = self.x_limits[1] - self.x_limits[0]
        h = self.y_limits[1] - self.y_limits[0]
        return shapely.LinearRing([(0, 0), (0, h), (w, h), (w, 0), (0, 0)])

    @property
    def x_limits(self):
        return (18814.9667, 386062.3293)

    @property
    def y_limits(self):
        return (11764.8481, 464720.9559)


class UTM(Projection):
    """
    Universal Transverse Mercator projection.

    """

    def __init__(self, zone, southern_hemisphere=False, globe=None):
        """
        Parameters
        ----------
        zone
            The numeric zone of the UTM required.
        southern_hemisphere: optional
            Set to True if the zone is in the southern hemisphere. Defaults to
            False.
        globe: optional
            An instance of :class:`cartopy.crs.Globe`. If omitted, a default
            globe is created.

        """
        proj4_params = [('proj', 'utm'),
                        ('units', 'm'),
                        ('zone', zone)]
        if southern_hemisphere:
            proj4_params.append(('south', None))
        super().__init__(proj4_params, globe=globe)
        self.threshold = 1e2

    def _build_boundary(self):
        # The easting range allows 50% overflow around the standard
        # 0-1e6 m zone width, which stays well inside the region a
        # Transverse Mercator round-trips (see
        # _TMERC_MAX_NORMALISED_EASTING).  The northing range runs to the
        # projected poles, which are finite and are the true limit.
        easting = 5e5
        x0, x1 = (0 - easting / 2, 2 * easting + easting / 2)

        # Standard UTM zone central meridian; proj's "utm" shorthand
        # derives lon_0 from the zone the same way but does not expose
        # it in proj4_params.
        central_longitude = -183.0 + 6.0 * self.proj4_params['zone']
        geodetic = self.as_geodetic()
        y_north = self.transform_point(
            central_longitude, 90.0, geodetic, trap=False)[1]
        y_south = self.transform_point(
            central_longitude, -90.0, geodetic, trap=False)[1]
        y0, y1 = (min(y_north, y_south), max(y_north, y_south))
        return _boundary.Boundary(
            ring=shapely.LinearRing(
                [(x0, y0), (x0, y1), (x1, y1), (x1, y0), (x0, y0)]),
            x_limits=(x0, x1), y_limits=(y0, y1))


class EuroPP(UTM):
    """
    UTM Zone 32 projection for EuroPP domain.

    Ellipsoid is International 1924, Datum is ED50.

    """

    # The boundary is a rectangle well inside the region the projection
    # maps one to one, so its inverse is the declared region.
    _declared_by_inversion = True

    def __init__(self):
        globe = Globe(ellipse='intl')
        super().__init__(32, globe=globe)

    def _build_boundary(self):
        # A fitted box over Europe, wider than the UTM zone the projection
        # is built on, so it replaces the zone's boundary rather than
        # inheriting it.
        x0, x1 = (-1.4e6, 2e6)
        y0, y1 = (4e6, 7.9e6)
        return _boundary.Boundary(
            ring=shapely.LinearRing(
                [(x0, y0), (x0, y1), (x1, y1), (x1, y0), (x0, y0)]),
            x_limits=(x0, x1), y_limits=(y0, y1))


class Mercator(Projection):
    """
    A Mercator projection.

    """
    _wrappable = True

    def __init__(self, central_longitude=0.0,
                 min_latitude=-80.0, max_latitude=84.0,
                 globe=None, latitude_true_scale=None,
                 false_easting=0.0, false_northing=0.0, scale_factor=None):
        """
        Parameters
        ----------
        central_longitude: optional
            The central longitude. Defaults to 0.
        min_latitude: optional
            The maximum southerly extent of the projection. Defaults
            to -80 degrees.
        max_latitude: optional
            The maximum northerly extent of the projection. Defaults
            to 84 degrees.
        globe: A :class:`cartopy.crs.Globe`, optional
            If omitted, a default globe is created.
        latitude_true_scale: optional
            The latitude where the scale is 1. Defaults to 0 degrees.
        false_easting: optional
            X offset from the planar origin in metres. Defaults to 0.
        false_northing: optional
            Y offset from the planar origin in metres. Defaults to 0.
        scale_factor: optional
            Scale factor at natural origin. Defaults to unused.

        Notes
        -----
        Only one of ``latitude_true_scale`` and ``scale_factor`` should
        be included.
        """
        proj4_params = [('proj', 'merc'),
                        ('lon_0', central_longitude),
                        ('x_0', false_easting),
                        ('y_0', false_northing),
                        ('units', 'm')]

        # If it's None, we don't pass it to Proj4, in which case its default
        # of 0.0 will be used.
        if latitude_true_scale is not None:
            proj4_params.append(('lat_ts', latitude_true_scale))

        if scale_factor is not None:
            if latitude_true_scale is not None:
                raise ValueError('It does not make sense to provide both '
                                 '"scale_factor" and "latitude_true_scale". ')
            else:
                proj4_params.append(('k_0', scale_factor))

        super().__init__(proj4_params, globe=globe)

        # Need to have x/y limits defined for the initial hash which
        # gets used within transform_points for caching
        self._x_limits = self._y_limits = None
        # Calculate limits.
        minlon, maxlon = self._determine_longitude_bounds(central_longitude)
        limits = self.transform_points(self.as_geodetic(),
                                       np.array([minlon, maxlon]),
                                       np.array([min_latitude, max_latitude]))
        self._x_limits = tuple(limits[..., 0])
        self._y_limits = tuple(limits[..., 1])
        self.threshold = min(np.diff(self.x_limits)[0] / 720,
                             np.diff(self.y_limits)[0] / 360)
        self._latitude_bounds = min_latitude, max_latitude

    def _build_boundary(self):
        # Mercator's x is exactly linear in longitude and y depends only
        # on latitude, so the boundary rectangle is already the exact
        # forward image of this lon/lat region; no densification is needed.
        minlon, maxlon = self._determine_longitude_bounds(
            self.proj4_params['lon_0'])
        south, north = self._latitude_bounds
        x0, x1 = self._x_limits
        y0, y1 = self._y_limits
        ring = shapely.LinearRing([(x0, y0), (x0, y1), (x1, y1), (x1, y0), (x0, y0)])
        return _boundary.Boundary(
            declaration=_boundary.box_declaration(
                self, ring, [minlon, minlon, maxlon, maxlon, minlon],
                [south, north, north, south, south]))

    def __eq__(self, other):
        res = super().__eq__(other)
        if hasattr(other, "_y_limits") and hasattr(other, "_x_limits"):
            res = res and self._y_limits == other._y_limits and \
                self._x_limits == other._x_limits
        return res

    def __ne__(self, other):
        return not self == other

    def __hash__(self):
        return hash((self.proj4_init, self._x_limits, self._y_limits))

    @property
    def boundary(self):
        x0, x1 = self.x_limits
        y0, y1 = self.y_limits
        return shapely.LinearRing([(x0, y0), (x0, y1),
                                   (x1, y1), (x1, y0),
                                   (x0, y0)])

    @property
    def x_limits(self):
        return self._x_limits

    @property
    def y_limits(self):
        return self._y_limits


# Define a specific instance of a Mercator projection, the Google mercator.
Mercator.GOOGLE = Mercator(min_latitude=-85.0511287798066,
                           max_latitude=85.0511287798066,
                           globe=Globe(ellipse=None,
                                       semimajor_axis=WGS84_SEMIMAJOR_AXIS,
                                       semiminor_axis=WGS84_SEMIMAJOR_AXIS,
                                       nadgrids='@null'))
# Deprecated form
GOOGLE_MERCATOR = Mercator.GOOGLE


class LambertCylindrical(_RectangularProjection):
    """
    A Lambert Cylindrical Equal Area projection.

    This is a cylindrical equal-area projection where the equator is
    the standard parallel. Meridians are equally spaced straight lines.
    Parallels are unequally spaced straight lines that become progressively
    closer together near the poles.

    """

    def __init__(self, central_longitude=0.0, globe=None):
        """
        Parameters
        ----------
        central_longitude: float, optional
            The central longitude. Defaults to 0.
        globe: :class:`cartopy.crs.Globe`, optional
            If omitted, a default globe is created.

        """
        globe = globe or Globe(semimajor_axis=WGS84_SEMIMAJOR_AXIS)
        proj4_params = [('proj', 'cea'), ('lon_0', central_longitude),
                        ('to_meter', math.radians(1) * (
                            globe.semimajor_axis or WGS84_SEMIMAJOR_AXIS))]
        # The to_meter scaling above makes the half-width exactly 180 (cea
        # is linear in longitude), but the half-height is the projected
        # pole, which on an ellipsoid is not degrees(1); the boundary
        # build works it out.
        super().__init__(proj4_params, 180, None, globe=globe)

    def _build_boundary(self):
        central_longitude = self.proj4_params['lon_0']
        w = self._half_width
        h = abs(self.transform_point(central_longitude, 90.0,
                                     self.as_geodetic())[1])
        ring = shapely.LinearRing([(-w, -h), (-w, h), (w, h), (w, -h), (-w, -h)])
        lo, hi = self._determine_longitude_bounds(central_longitude)
        return _boundary.Boundary(
            ring=ring, x_limits=(-w, w), y_limits=(-h, h),
            declaration=_boundary.box_declaration(
                self, ring, [lo, lo, hi, hi, lo], [-90, 90, 90, -90, -90]))

    # The rectangle's height is only known once the boundary is built.
    boundary = Projection.boundary
    x_limits = Projection.x_limits
    y_limits = Projection.y_limits


class LambertConformal(Projection):
    """
    A Lambert Conformal conic projection.

    """

    def __init__(self, central_longitude=-96.0, central_latitude=39.0,
                 false_easting=0.0, false_northing=0.0,
                 standard_parallels=(33, 45),
                 globe=None, cutoff=-30):
        """
        Parameters
        ----------
        central_longitude: optional
            The central longitude. Defaults to -96.
        central_latitude: optional
            The central latitude. Defaults to 39.
        false_easting: optional
            X offset from planar origin in metres. Defaults to 0.
        false_northing: optional
            Y offset from planar origin in metres. Defaults to 0.
        standard_parallels: optional
            Standard parallel latitude(s). Defaults to (33, 45).
        globe: optional
            A :class:`cartopy.crs.Globe`. If omitted, a default globe is
            created.
        cutoff: optional
            Latitude of map cutoff.
            The map extends to infinity opposite the central pole
            so we must cut off the map drawing before then.
            A value of 0 will draw half the globe. Defaults to -30.

        """
        proj4_params = [('proj', 'lcc'),
                        ('lon_0', central_longitude),
                        ('lat_0', central_latitude),
                        ('x_0', false_easting),
                        ('y_0', false_northing)]

        n_parallels = len(standard_parallels)

        if not 1 <= n_parallels <= 2:
            raise ValueError('1 or 2 standard parallels must be specified. '
                             f'Got {n_parallels} ({standard_parallels})')

        proj4_params.append(('lat_1', standard_parallels[0]))
        if n_parallels == 2:
            proj4_params.append(('lat_2', standard_parallels[1]))

        super().__init__(proj4_params, globe=globe)

        # Compute whether this projection is at the "north pole" or the
        # "south pole" (after the central lon/lat have been taken into
        # account).
        if n_parallels == 1:
            plat = 90 if standard_parallels[0] > 0 else -90
        else:
            # Which pole are the parallels closest to? That is the direction
            # that the cone converges.
            if abs(standard_parallels[0]) > abs(standard_parallels[1]):
                poliest_sec = standard_parallels[0]
            else:
                poliest_sec = standard_parallels[1]
            plat = 90 if poliest_sec > 0 else -90

        self.cutoff = cutoff
        self._apex_latitude = plat

    def _build_boundary(self):
        # The boundary is the forward image of a lon/lat region: the full
        # longitude range at the cutoff latitude (the "arc"), closed by
        # the two meridians running from the cutoff up to the pole (the
        # "cut" sides, coincident with each other in the projection
        # since every longitude maps to the same apex point at the
        # pole).  Sampling the cut sides along their actual meridian
        # (rather than jumping straight from the apex to the arc's end
        # point in projected space) keeps every boundary sample computed
        # by PROJ itself, including near the cusp.
        minlon, maxlon = self._determine_longitude_bounds(
            self.proj4_params['lon_0'])
        plat = self._apex_latitude
        # Ensure clockwise.
        first, last = (maxlon, minlon) if plat == 90 else (minlon, maxlon)
        return _boundary.lonlat_path(
            self, [first, first, last, last, first],
            [plat, self.cutoff, self.cutoff, plat, plat],
            threshold=self._default_threshold())

    def __eq__(self, other):
        res = super().__eq__(other)
        if hasattr(other, "cutoff"):
            res = res and self.cutoff == other.cutoff
        return res

    def __ne__(self, other):
        return not self == other

    def __hash__(self):
        return hash((self.proj4_init, self.cutoff))


class LambertZoneII(Projection):
    """
    Lambert zone II (extended) projection (https://epsg.io/27572), a
    legacy projection that covers hexagonal France and Corsica.

    """
    # The boundary is a rectangle well inside the region the projection
    # maps one to one, so its inverse is the declared region.
    _declared_by_inversion = True

    def __init__(self):
        crs = pyproj.CRS.from_epsg(27572)
        super().__init__(crs.to_wkt())

        # Projected bounds from https://epsg.io/27572
        self.bounds = [-5242.32, 1212512.16, 1589155.51, 2706796.21]


class LambertAzimuthalEqualArea(Projection):
    """
    A Lambert Azimuthal Equal-Area projection.

    """
    _wrappable = True
    # The rim of the map is the image of the antipode alone, so the
    # boundary is drawn inside it (see _inside_edge) and its inverse is a
    # small loop around the antipode, which the region is the rest of the
    # globe outside.
    _declared_by_inversion = True

    def __init__(self, central_longitude=0.0, central_latitude=0.0,
                 false_easting=0.0, false_northing=0.0,
                 globe=None):
        """
        Parameters
        ----------
        central_longitude: optional
            The central longitude. Defaults to 0.
        central_latitude: optional
            The central latitude. Defaults to 0.
        false_easting: optional
            X offset from planar origin in metres. Defaults to 0.
        false_northing: optional
            Y offset from planar origin in metres. Defaults to 0.
        globe: optional
            A :class:`cartopy.crs.Globe`. If omitted, a default globe is
            created.

        """
        proj4_params = [('proj', 'laea'),
                        ('lon_0', central_longitude),
                        ('lat_0', central_latitude),
                        ('x_0', false_easting),
                        ('y_0', false_northing)]

        super().__init__(proj4_params, globe=globe)

        a = float(self.ellipsoid.semi_major_metre or WGS84_SEMIMAJOR_AXIS)

        # The authalic sphere maps to an ellipse after the ellipsoidal
        # aspect correction. Its axes follow PROJ's LAEA equations directly.
        eccentricity = math.sqrt(1 - (self.ellipsoid.semi_minor_metre / a) ** 2)

        def authalic_q(sine):
            if not eccentricity:
                return 2 * sine
            e = eccentricity
            return (1 - e * e) * (
                sine / (1 - e * e * sine * sine)
                + math.atanh(e * sine) / e)

        qp = authalic_q(1)
        rq = math.sqrt(qp / 2)
        phi = math.radians(central_latitude)
        if abs(central_latitude) == 90:
            aspect = 1.0
        else:
            sin_beta = authalic_q(math.sin(phi)) / qp
            aspect = math.cos(phi) / (
                math.sqrt(1 - eccentricity ** 2 * math.sin(phi) ** 2)
                * rq * math.sqrt(1 - sin_beta ** 2))
        major = 2 * a * rq * max(aspect, 1 / aspect)
        inset = major - _boundary._inside_edge(major)
        coords = _boundary._ellipse_boundary(2 * a * rq * aspect - inset,
                                   2 * a * rq / aspect - inset,
                                   false_easting, false_northing)
        self._boundary = shapely.LinearRing(coords.T)
        mins = np.min(coords, axis=1)
        maxs = np.max(coords, axis=1)
        self._x_limits = mins[0], maxs[0]
        self._y_limits = mins[1], maxs[1]
        self.threshold = self._default_threshold()

    @property
    def boundary(self):
        return self._boundary

    @property
    def x_limits(self):
        return self._x_limits

    @property
    def y_limits(self):
        return self._y_limits


class Miller(_RectangularProjection):
    """
    A Miller cylindrical projection.

    This projection is a modified Mercator projection where polar distortion
    is reduced as compared to Mercator. It is a useful compromise
    for world maps between equal-area and conformal but it isn't either.

    """

    _handles_ellipses = False

    def __init__(self, central_longitude=0.0, globe=None):
        """
        Parameters
        ----------
        central_longitude: float, optional
            The central longitude. Defaults to 0.
        globe: :class:`cartopy.crs.Globe`, optional
            If omitted, a default globe is created.

        """
        if globe is None:
            globe = Globe(semimajor_axis=WGS84_SEMIMAJOR_AXIS, ellipse=None)

        a = globe.semimajor_axis or WGS84_SEMIMAJOR_AXIS

        proj4_params = [('proj', 'mill'), ('lon_0', central_longitude)]
        # See Snyder, 1987. Eqs (11-1) and (11-2) substituting maximums of
        # (lambda-lambda0)=180 and phi=90 to get limits.
        super().__init__(proj4_params, a * np.pi, a * 2.303412543376391,
                         globe=globe)
        self.threshold = self._default_threshold()

    def _build_boundary(self):
        lo, hi = self._determine_longitude_bounds(self.proj4_params['lon_0'])
        return _boundary.Boundary(
            declaration=_boundary.box_declaration(
                self, self._rectangle(), [lo, lo, hi, hi, lo],
                [-90, 90, 90, -90, -90]))


class RotatedPole(_CylindricalProjection):
    """
    A rotated latitude/longitude projected coordinate system
    with cylindrical topology and projected distance.

    Coordinates are measured in projection metres.

    The class uses proj to perform an ob_tran operation, using the
    pole_longitude to set a lon_0 then performing two rotations based on
    pole_latitude and central_rotated_longitude.
    This is equivalent to setting the new pole to a location defined by
    the pole_latitude and pole_longitude values in the GeogCRS defined by
    globe, then rotating this new CRS about it's pole using the
    central_rotated_longitude value.

    """

    def __init__(self, pole_longitude=0.0, pole_latitude=90.0,
                 central_rotated_longitude=0.0, globe=None):
        """
        Parameters
        ----------
        pole_longitude: optional
            Pole longitude position, in unrotated degrees. Defaults to 0.
        pole_latitude: optional
            Pole latitude position, in unrotated degrees. Defaults to 0.
        central_rotated_longitude: optional
            Longitude rotation about the new pole, in degrees. Defaults to 0.
        globe: optional
            An optional :class:`cartopy.crs.Globe`. Defaults to a "WGS84"
            datum.

        """
        globe = globe or Globe(semimajor_axis=WGS84_SEMIMAJOR_AXIS)
        proj4_params = [('proj', 'ob_tran'), ('o_proj', 'latlon'),
                        ('o_lon_p', central_rotated_longitude),
                        ('o_lat_p', pole_latitude),
                        ('lon_0', 180 + pole_longitude),
                        ('to_meter', math.radians(1) * (
                            globe.semimajor_axis or WGS84_SEMIMAJOR_AXIS))]
        super().__init__(proj4_params, 180, 90, globe=globe)
        self._rotation = pole_longitude, pole_latitude, central_rotated_longitude

    def _build_boundary(self):
        # This projection is the identity on its own rotated longitude and
        # latitude, so clipping there is clipping against a plain
        # rectangle.  In ordinary longitude and latitude the same
        # rectangle's edge is an arc that stops at the rotated poles,
        # which is far harder to clip against.
        rotated = RotatedGeodetic(*self._rotation, globe=self.globe)
        return _boundary.Boundary(
            clip_crs=rotated,
            declaration=_boundary.box_declaration(
                self, self._rectangle(), [-180, -180, 180, 180, -180],
                [-90, 90, 90, -90, -90], crs=rotated))


class Gnomonic(Projection):
    _handles_ellipses = False
    # The boundary circle is well inside the hemisphere Gnomonic draws.
    _declared_by_inversion = True

    def __init__(self, central_latitude=0.0,
                 central_longitude=0.0, globe=None):
        proj4_params = [('proj', 'gnom'), ('lat_0', central_latitude),
                        ('lon_0', central_longitude)]
        super().__init__(proj4_params, globe=globe)
        self._max = 5e7
        self.threshold = self._default_threshold()
        # Enough segments per quarter circle for the sagitta budget;
        # shapely's default of 8 is far coarser.
        quad_segs = math.ceil(_boundary._n_for_sagitta(
            self._max, _boundary._SAGITTA_FRACTION * 2 * self._max) / 4)
        self._boundary = shapely.Point(0, 0).buffer(
            self._max, quad_segs=quad_segs).exterior

    @property
    def boundary(self):
        return self._boundary

    @property
    def x_limits(self):
        return (-self._max, self._max)

    @property
    def y_limits(self):
        return (-self._max, self._max)


class Stereographic(Projection):
    _wrappable = True
    # The boundary ellipse is well inside the region Stereographic draws.
    _declared_by_inversion = True

    def __init__(self, central_latitude=0.0, central_longitude=0.0,
                 false_easting=0.0, false_northing=0.0,
                 true_scale_latitude=None,
                 scale_factor=None, globe=None):
        proj4_params = [('proj', 'stere'), ('lat_0', central_latitude),
                        ('lon_0', central_longitude),
                        ('x_0', false_easting), ('y_0', false_northing)]

        if true_scale_latitude is not None:
            if central_latitude not in (-90., 90.):
                warnings.warn('"true_scale_latitude" parameter is only used '
                              'for polar stereographic projections. Consider '
                              'the use of "scale_factor" instead.',
                              stacklevel=2)
            proj4_params.append(('lat_ts', true_scale_latitude))

        if scale_factor is not None:
            if true_scale_latitude is not None:
                raise ValueError('It does not make sense to provide both '
                                 '"scale_factor" and "true_scale_latitude". '
                                 'Ignoring "scale_factor".')
            else:
                proj4_params.append(('k_0', scale_factor))

        super().__init__(proj4_params, globe=globe)

        # TODO: Let the globe return the semimajor axis always.
        a = float(self.ellipsoid.semi_major_metre or WGS84_SEMIMAJOR_AXIS)
        b = float(self.ellipsoid.semi_minor_metre or WGS84_SEMIMINOR_AXIS)

        # Note: The magic number has been picked to maintain consistent
        # behaviour with a wgs84 globe. There is no guarantee that the scaling
        # should even be linear.
        x_axis_offset = 5e7 / WGS84_SEMIMAJOR_AXIS
        y_axis_offset = 5e7 / WGS84_SEMIMINOR_AXIS
        self._x_limits = (-a * x_axis_offset + false_easting,
                          a * x_axis_offset + false_easting)
        self._y_limits = (-b * y_axis_offset + false_northing,
                          b * y_axis_offset + false_northing)
        # The false easting and northing are the centre of the ellipse, so
        # its semi-axes are the offsets alone.
        coords = _boundary._ellipse_boundary(a * x_axis_offset,
                                             b * y_axis_offset,
                                             false_easting, false_northing)
        self._boundary = shapely.LinearRing(coords.T)
        self.threshold = self._default_threshold()

    @property
    def boundary(self):
        return self._boundary

    @property
    def x_limits(self):
        return self._x_limits

    @property
    def y_limits(self):
        return self._y_limits


class NorthPolarStereo(Stereographic):
    def __init__(self, central_longitude=0.0, true_scale_latitude=None,
                 globe=None):
        super().__init__(
            central_latitude=90,
            central_longitude=central_longitude,
            true_scale_latitude=true_scale_latitude,  # None is +90
            globe=globe)


class SouthPolarStereo(Stereographic):
    def __init__(self, central_longitude=0.0, true_scale_latitude=None,
                 globe=None):
        super().__init__(
            central_latitude=-90,
            central_longitude=central_longitude,
            true_scale_latitude=true_scale_latitude,  # None is -90
            globe=globe)


class Orthographic(Projection):
    _handles_ellipses = False
    # The boundary is already inside the visible hemisphere.
    _declared_by_inversion = True

    def __init__(self, central_longitude=0.0, central_latitude=0.0,
                 azimuth=0.0, globe=None):
        proj4_params = [('proj', 'ortho'), ('lon_0', central_longitude),
                        ('lat_0', central_latitude), ('alpha', azimuth)]
        if pyproj.__proj_version__ < '9.5.0' and azimuth != 0.0:
            warnings.warn(
                'Setting azimuth is not supported with PROJ versions < 9.5.0. '
                'Assuming azimuth=0. '
                f'Current PROJ version: {pyproj.__proj_version__}')
        super().__init__(proj4_params, globe=globe)

        # TODO: Let the globe return the semimajor axis always.
        a = float(self.ellipsoid.semi_major_metre or WGS84_SEMIMAJOR_AXIS)

        # To stabilise the projection of geometries, we reduce the boundary by
        # a tiny fraction at the cost of the extreme edges.
        coords = _boundary._ellipse_boundary(a * 0.99999, a * 0.99999)
        self._boundary = shapely.LinearRing(coords.T)
        mins = np.min(coords, axis=1)
        maxs = np.max(coords, axis=1)
        self._x_limits = mins[0], maxs[0]
        self._y_limits = mins[1], maxs[1]
        # A thousandth of the width, as for the other azimuthal views. The
        # threshold bounds how far a drawn curve may stray from the true
        # one, and at two percent of the width the 60th parallel around a
        # pole was drawn as an octagon.
        self.threshold = np.diff(self._x_limits)[0] * 1e-3

    @property
    def boundary(self):
        return self._boundary

    @property
    def x_limits(self):
        return self._x_limits

    @property
    def y_limits(self):
        return self._y_limits


class _WarpedRectangularProjection(Projection, metaclass=ABCMeta):
    _wrappable = True

    def __init__(self, proj4_params, central_longitude,
                 false_easting=None, false_northing=None, globe=None):
        if false_easting is not None:
            proj4_params += [('x_0', false_easting)]
        if false_northing is not None:
            proj4_params += [('y_0', false_northing)]
        super().__init__(proj4_params, globe=globe)

    def _build_boundary(self):
        # The boundary is the forward image of the [minlon, maxlon] x
        # [-90, 90] rectangle: two meridian edges joined at the poles, each
        # densified along its own true image.
        minlon, maxlon = self._determine_longitude_bounds(
            self.proj4_params['lon_0'])
        return _boundary.lonlat_path(self, [minlon, minlon, maxlon, maxlon, minlon],
                                     [-90.0, 90.0, 90.0, -90.0, -90.0])


class Aitoff(_WarpedRectangularProjection):
    """
    An Aitoff projection.

    This projection is a modified azimuthal equidistant projection, balancing
    shape and scale distortion. There are no standard lines and only the
    central point is free of distortion.

    """

    _handles_ellipses = False

    def __init__(self, central_longitude=0, false_easting=None,
                 false_northing=None, globe=None):
        """
        Parameters
        ----------
        central_longitude: float, optional
            The central longitude. Defaults to 0.
        false_easting: float, optional
            X offset from planar origin in metres. Defaults to 0.
        false_northing: float, optional
            Y offset from planar origin in metres. Defaults to 0.
        globe: :class:`cartopy.crs.Globe`, optional
            If omitted, a default globe is created.

            .. note::
                This projection does not handle elliptical globes.

        """
        proj_params = [('proj', 'aitoff'),
                       ('lon_0', central_longitude)]
        super().__init__(proj_params, central_longitude,
                         false_easting=false_easting,
                         false_northing=false_northing,
                         globe=globe)

        self.threshold = self._default_threshold()


class _Eckert(_WarpedRectangularProjection, metaclass=ABCMeta):
    """
    An Eckert projection.

    This class implements all the methods common to the Eckert family of
    projections.

    """

    _handles_ellipses = False

    def __init__(self, central_longitude=0, false_easting=None,
                 false_northing=None, globe=None):
        """
        Parameters
        ----------
        central_longitude: float, optional
            The central longitude. Defaults to 0.
        false_easting: float, optional
            X offset from planar origin in metres. Defaults to 0.
        false_northing: float, optional
            Y offset from planar origin in metres. Defaults to 0.
        globe: :class:`cartopy.crs.Globe`, optional
            If omitted, a default globe is created.

            .. note::
                This projection does not handle elliptical globes.

        """
        proj4_params = [('proj', self._proj_name),
                        ('lon_0', central_longitude)]
        super().__init__(proj4_params, central_longitude,
                         false_easting=false_easting,
                         false_northing=false_northing,
                         globe=globe)

        self.threshold = self._default_threshold()


class EckertI(_Eckert):
    """
    An Eckert I projection.

    This projection is pseudocylindrical, but not equal-area. Both meridians
    and parallels are straight lines. Its equal-area pair is :class:`EckertII`.

    """
    _proj_name = 'eck1'


class EckertII(_Eckert):
    """
    An Eckert II projection.

    This projection is pseudocylindrical, and equal-area. Both meridians and
    parallels are straight lines. Its non-equal-area pair with equally-spaced
    parallels is :class:`EckertI`.

    """
    _proj_name = 'eck2'


class EckertIII(_Eckert):
    """
    An Eckert III projection.

    This projection is pseudocylindrical, but not equal-area. Parallels are
    equally-spaced straight lines, while meridians are elliptical arcs up to
    semicircles on the edges. Its equal-area pair is :class:`EckertIV`.

    """
    _proj_name = 'eck3'


class EckertIV(_Eckert):
    """
    An Eckert IV projection.

    This projection is pseudocylindrical, and equal-area. Parallels are
    unequally-spaced straight lines, while meridians are elliptical arcs up to
    semicircles on the edges. Its non-equal-area pair with equally-spaced
    parallels is :class:`EckertIII`.

    It is commonly used for world maps.

    """
    _proj_name = 'eck4'


class EckertV(_Eckert):
    """
    An Eckert V projection.

    This projection is pseudocylindrical, but not equal-area. Parallels are
    equally-spaced straight lines, while meridians are sinusoidal arcs. Its
    equal-area pair is :class:`EckertVI`.

    """
    _proj_name = 'eck5'


class EckertVI(_Eckert):
    """
    An Eckert VI projection.

    This projection is pseudocylindrical, and equal-area. Parallels are
    unequally-spaced straight lines, while meridians are sinusoidal arcs. Its
    non-equal-area pair with equally-spaced parallels is :class:`EckertV`.

    It is commonly used for world maps.

    """
    _proj_name = 'eck6'


class EqualEarth(_WarpedRectangularProjection):
    """
    An Equal Earth projection.

    This projection is pseudocylindrical, and equal area. Parallels are
    unequally-spaced straight lines, while meridians are equally-spaced arcs.

    It is intended for world maps.

    Note
    ----
    To use this projection, you must be using Proj 5.2.0 or newer.

    References
    ----------
    Bojan Šavrič, Tom Patterson & Bernhard Jenny (2018)
    The Equal Earth map projection,
    International Journal of Geographical Information Science,
    DOI: 10.1080/13658816.2018.1504949

    """

    def __init__(self, central_longitude=0, false_easting=None,
                 false_northing=None, globe=None):
        """
        Parameters
        ----------
        central_longitude: float, optional
            The central longitude. Defaults to 0.
        false_easting: float, optional
            X offset from planar origin in metres. Defaults to 0.
        false_northing: float, optional
            Y offset from planar origin in metres. Defaults to 0.
        globe: :class:`cartopy.crs.Globe`, optional
            If omitted, a default globe is created.

        """
        proj_params = [('proj', 'eqearth'), ('lon_0', central_longitude)]
        super().__init__(proj_params, central_longitude,
                         false_easting=false_easting,
                         false_northing=false_northing,
                         globe=globe)
        self.threshold = self._default_threshold()


class Hammer(_WarpedRectangularProjection):
    """
    A Hammer projection.

    This projection is a modified `.LambertAzimuthalEqualArea` projection,
    similar to `.Aitoff`, and intended to reduce distortion in the outer
    meridians compared to `.Mollweide`. There are no standard lines and only
    the central point is free of distortion.

    """

    _handles_ellipses = False

    def __init__(self, central_longitude=0, false_easting=None,
                 false_northing=None, globe=None):
        """
        Parameters
        ----------
        central_longitude: float, optional
            The central longitude. Defaults to 0.
        false_easting: float, optional
            X offset from planar origin in metres. Defaults to 0.
        false_northing: float, optional
            Y offset from planar origin in metres. Defaults to 0.
        globe: :class:`cartopy.crs.Globe`, optional
            If omitted, a default globe is created.

            .. note::
                This projection does not handle elliptical globes.

        """
        proj4_params = [('proj', 'hammer'),
                        ('lon_0', central_longitude)]
        super().__init__(proj4_params, central_longitude,
                         false_easting=false_easting,
                         false_northing=false_northing,
                         globe=globe)

        self.threshold = self._default_threshold()


class Mollweide(_WarpedRectangularProjection):
    """
    A Mollweide projection.

    This projection is pseudocylindrical, and equal area. Parallels are
    unequally-spaced straight lines, while meridians are elliptical arcs up to
    semicircles on the edges. Poles are points.

    It is commonly used for world maps, or interrupted with several central
    meridians.

    """

    _handles_ellipses = False

    def __init__(self, central_longitude=0, globe=None,
                 false_easting=None, false_northing=None):
        """
        Parameters
        ----------
        central_longitude: float, optional
            The central longitude. Defaults to 0.
        false_easting: float, optional
            X offset from planar origin in metres. Defaults to 0.
        false_northing: float, optional
            Y offset from planar origin in metres. Defaults to 0.
        globe: :class:`cartopy.crs.Globe`, optional
            If omitted, a default globe is created.

            .. note::
                This projection does not handle elliptical globes.

        """
        proj4_params = [('proj', 'moll'), ('lon_0', central_longitude)]
        super().__init__(proj4_params, central_longitude,
                         false_easting=false_easting,
                         false_northing=false_northing,
                         globe=globe)

        self.threshold = self._default_threshold()


class Robinson(_WarpedRectangularProjection):
    """
    A Robinson projection.

    This projection is pseudocylindrical, and a compromise that is neither
    equal-area nor conformal. Parallels are unequally-spaced straight lines,
    and meridians are curved lines of no particular form.

    It is commonly used for "visually-appealing" world maps.

    """

    _handles_ellipses = False

    def __init__(self, central_longitude=0, globe=None,
                 false_easting=None, false_northing=None):
        """
        Parameters
        ----------
        central_longitude: float, optional
            The central longitude. Defaults to 0.
        false_easting: float, optional
            X offset from planar origin in metres. Defaults to 0.
        false_northing: float, optional
            Y offset from planar origin in metres. Defaults to 0.
        globe: :class:`cartopy.crs.Globe`, optional
            If omitted, a default globe is created.

            .. note::
                This projection does not handle elliptical globes.

        """
        proj4_params = [('proj', 'robin'), ('lon_0', central_longitude)]
        super().__init__(proj4_params, central_longitude,
                         false_easting=false_easting,
                         false_northing=false_northing,
                         globe=globe)
        self.threshold = 1e4

    def transform_point(self, x, y, src_crs, trap=True):
        """
        Capture and handle any input NaNs, else invoke parent function,
        :meth:`_WarpedRectangularProjection.transform_point`.

        Needed because input NaNs can trigger a fatal error in the underlying
        implementation of the Robinson projection.

        Note
        ----
            Although the original can in fact translate (nan, lat) into
            (nan, y-value), this patched version doesn't support that.

        """
        if np.isnan(x) or np.isnan(y):
            result = (np.nan, np.nan)
        else:
            result = super().transform_point(x, y, src_crs, trap=trap)
        return result

    def transform_points(self, src_crs, x, y, z=None, trap=False):
        """
        Capture and handle NaNs in input points -- else as parent function,
        :meth:`_WarpedRectangularProjection.transform_points`.

        Needed because input NaNs can trigger a fatal error in the underlying
        implementation of the Robinson projection.

        Note
        ----
            Although the original can in fact translate (nan, lat) into
            (nan, y-value), this patched version doesn't support that.
            Instead, we invalidate any of the points that contain a NaN.

        """
        input_point_nans = np.isnan(x) | np.isnan(y)
        if z is not None:
            input_point_nans |= np.isnan(z)
        handle_nans = np.any(input_point_nans)
        if handle_nans:
            # Remove NaN points from input data to avoid the error.
            x[input_point_nans] = 0.0
            y[input_point_nans] = 0.0
            if z is not None:
                z[input_point_nans] = 0.0
        result = super().transform_points(src_crs, x, y, z, trap=trap)
        if handle_nans:
            # Result always has shape (N, 3).
            # Blank out each (whole) point where we had a NaN in the input.
            result[input_point_nans] = np.nan
        return result


def _igh_declaration(projection, points, edges, ranges):
    """
    The declared region of an interrupted Goode Homolosine: the whole
    longitude range, with each interruption a cut on its meridian.

    *edges* are the source and projected samples of each coarse edge of
    the boundary.  *ranges* gives, for each interruption, the coarse edge
    before it; the next three edges run from the pole to the equator on
    one side, across the foot, and back on the other side.
    """
    skip = set()
    cuts = []
    # Edges that end, or start, on an interruption's meridian.
    ends, starts = {}, {}
    for k in ranges:
        skip.update(range(k + 1, k + 4))
        first, second = edges[k + 1][0], edges[k + 3][0]
        lo = 0.5 * (first[0, 0] + second[0, 0])
        ends[k], starts[k + 4] = lo, lo
        cuts.append(np.column_stack([np.full(len(first), lo), first[:, 1]]))
    outline = []
    for k, (src, _) in enumerate(edges):
        if k in skip:
            continue
        src = src.copy()
        # The pole edges either side of an interruption end on its meridian.
        if k in ends:
            src[-1, 0] = ends[k]
        if k in starts:
            src[0, 0] = starts[k]
        outline.append(src if not outline else src[1:])
    return _boundary._declare(projection, points, np.vstack(outline))._replace(
        cuts=tuple(cuts))


class InterruptedGoodeHomolosine(Projection):
    """
    Composite equal-area projection emphasizing either land or
    ocean features.

    Original Reference:
        Goode, J. P., 1925: The Homolosine Projection: A new device for
        portraying the Earth's surface entire. Annals of the
        Association of American Geographers, 15:3, 119-125,
        DOI: 10.1080/00045602509356949

    A central_longitude value of -160 is recommended for the oceanic view.

    """
    _wrappable = True

    def __init__(self, central_longitude=0, globe=None, emphasis='land'):
        """
        Parameters
        ----------
        central_longitude : float, optional
            The central longitude, by default 0
        globe : :class:`cartopy.crs.Globe`, optional
            If omitted, a default Globe object is created, by default None
        emphasis : str, optional
            Options 'land' and 'ocean' are available, by default 'land'
        """

        if emphasis == 'land':
            proj4_params = [('proj', 'igh'), ('lon_0', central_longitude)]
            super().__init__(proj4_params, globe=globe)

        elif emphasis == 'ocean':
            proj4_params = [('proj', 'igh_o'), ('lon_0', central_longitude)]
            super().__init__(proj4_params, globe=globe)

        else:
            msg = '`emphasis` needs to be either \'land\' or \'ocean\''
            raise ValueError(msg)

    def _build_boundary(self):
        central_longitude = self.proj4_params['lon_0']
        minlon, maxlon = self._determine_longitude_bounds(central_longitude)
        # Each interruption is a cut: its two sides are the same meridian,
        # drawn as the edges of the two lobes it separates.  PROJ picks the
        # lobe of a point on the meridian itself arbitrarily, so the
        # boundary samples each side this far into its own lobe.  The
        # declared sides are on the meridian, and the clip never asks
        # PROJ about a point on them.
        epsilon = 1e-10

        if self.proj4_params['proj'] == 'igh':
            top_interrupted_lons = (-40.0,)
            bottom_interrupted_lons = (80.0, -20.0, -100.0)
        else:
            top_interrupted_lons = (-90.0, 60.0)
            bottom_interrupted_lons = (90.0, -60.0)
        cuts = ([(lon + central_longitude, 90.0)
                 for lon in top_interrupted_lons]
                + [(lon + central_longitude, -90.0)
                   for lon in bottom_interrupted_lons])

        # The coarse outline: every corner of the main outline, and for
        # each interruption, from its pole to the equator on the side met
        # first and back on the other side.  Going east along the top the
        # west side is met first; going west along the bottom, the east.
        vertices = [(minlon, -90.0), (minlon, 90.0)]
        ranges = []
        for lo, pole in cuts:
            if pole < 0:
                continue
            ranges.append(len(vertices) - 1)
            vertices += [(lo - epsilon, 90.0), (lo - epsilon, 0.0),
                         (lo + epsilon, 0.0), (lo + epsilon, 90.0)]
        vertices += [(maxlon, 90.0), (maxlon, -90.0)]
        for lo, pole in cuts:
            if pole > 0:
                continue
            ranges.append(len(vertices) - 1)
            vertices += [(lo + epsilon, -90.0), (lo + epsilon, 0.0),
                         (lo - epsilon, 0.0), (lo - epsilon, -90.0)]
        vertices.append((minlon, -90.0))
        lons, lats = zip(*vertices)
        edges = _boundary._densify_lonlat_path(self, lons, lats)

        # The boundary is the forward image of that outline, with each
        # edge densified along its own true image.  Both sides of an
        # interruption are then sampled at every latitude either needed,
        # so that the two sides of the cut have the same source vertices.
        geodetic = self.as_geodetic()
        for k in ranges:
            first, second = edges[k + 1][0], edges[k + 3][0]
            lats = np.union1d(first[:, 1], second[:, 1])
            if first[0, 1] > first[-1, 1]:
                lats = lats[::-1]
            for e, lat in ((k + 1, lats), (k + 3, lats[::-1])):
                src = np.column_stack([np.full(len(lat), edges[e][0][0, 0]),
                                       lat])
                edges[e] = (src, self.transform_points(
                    geodetic, src[:, 0], src[:, 1])[:, :2])
        points, _ = _boundary._ring_from_edges(edges)
        return _boundary.Boundary.around(
            points, threshold=2e4,
            declaration=_igh_declaration(self, points, edges, ranges))


class _Satellite(Projection):
    def __init__(self, projection, satellite_height=35785831,
                 central_longitude=0.0, central_latitude=0.0,
                 false_easting=0, false_northing=0, globe=None,
                 sweep_axis=None):
        proj4_params = [('proj', projection), ('lon_0', central_longitude),
                        ('lat_0', central_latitude), ('h', satellite_height),
                        ('x_0', false_easting), ('y_0', false_northing),
                        ('units', 'm')]
        if sweep_axis:
            proj4_params.append(('sweep', sweep_axis))
        super().__init__(proj4_params, globe=globe)

    def _set_boundary(self, coords):
        self._boundary = shapely.LinearRing(coords.T)
        mins = np.min(coords, axis=1)
        maxs = np.max(coords, axis=1)
        self._x_limits = mins[0], maxs[0]
        self._y_limits = mins[1], maxs[1]
        # A thousandth of the width, as for Orthographic.
        self.threshold = np.diff(self._x_limits)[0] * 1e-3

    @property
    def boundary(self):
        return self._boundary

    @property
    def x_limits(self):
        return self._x_limits

    @property
    def y_limits(self):
        return self._y_limits


class Geostationary(_Satellite):
    """
    A view appropriate for satellites in Geostationary Earth orbit.

    Perspective view looking directly down from above a point on the equator.

    In this projection, the projected coordinates are scanning angles measured
    from the satellite looking directly downward, multiplied by the height of
    the satellite.

    """

    # The boundary is drawn inside the limb (see _inside_edge), so its
    # inverse is the declared region.
    _declared_by_inversion = True

    def __init__(self, central_longitude=0.0, satellite_height=35785831,
                 false_easting=0, false_northing=0, globe=None,
                 sweep_axis='y'):
        """
        Parameters
        ----------
        central_longitude: float, optional
            The central longitude. Defaults to 0.
        satellite_height: float, optional
            The height of the satellite. Defaults to 35785831 metres
            (true geostationary orbit).
        false_easting:
            X offset from planar origin in metres. Defaults to 0.
        false_northing:
            Y offset from planar origin in metres. Defaults to 0.
        globe: :class:`cartopy.crs.Globe`, optional
            If omitted, a default globe is created.
        sweep_axis: 'x' or 'y', optional. Defaults to 'y'.
            Controls which axis is scanned first, and thus which angle is
            applied first. The default is appropriate for Meteosat, while
            'x' should be used for GOES.
        """

        super().__init__(
            projection='geos',
            satellite_height=satellite_height,
            central_longitude=central_longitude,
            central_latitude=0.0,
            false_easting=false_easting,
            false_northing=false_northing,
            globe=globe,
            sweep_axis=sweep_axis)

        # TODO: Let the globe return the semimajor axis always.
        a = float(self.ellipsoid.semi_major_metre or WGS84_SEMIMAJOR_AXIS)
        b = float(self.ellipsoid.semi_minor_metre or WGS84_SEMIMINOR_AXIS)
        h = float(satellite_height)

        # To find the bound we trace around where the line from the satellite
        # is tangent to the surface. This involves trigonometry on a sphere
        # centered at the satellite. The two scanning angles form two legs of
        # triangle on this sphere--the hypotenuse "c" (angle arc) is controlled
        # by distance from center to the edge of the ellipse being seen.

        # This is one of the angles in the spherical triangle and used to
        # rotate around and "scan" the boundary, with enough samples to keep
        # the chords within the sagitta budget of the boundary's extent.
        radius = h * math.asin(a / (a + h))
        n = _boundary._n_for_sagitta(radius,
                                     _boundary._SAGITTA_FRACTION * 2 * radius)
        angleA = np.linspace(0, -2 * np.pi, max(n, 91))  # Clockwise boundary.

        # Convert the angle around center to the proper value to use in the
        # parametric form of an ellipse
        th = np.arctan(a / b * np.tan(angleA))

        # Given the position on the ellipse, what is the distance from center
        # to the ellipse--and thus the tangent point
        r = np.hypot(a * np.cos(th), b * np.sin(th))
        sat_dist = a + h

        # Using this distance, solve for sin and tan of c in the triangle that
        # includes the satellite, Earth center, and tangent point--we need to
        # figure out the location of this tangent point on the elliptical
        # cross-section through the Earth towards the satellite, where the
        # major axis is a and the minor is r. With the ellipse centered on the
        # Earth and the satellite on the y-axis (at y = a + h = sat_dist), the
        # equation for an ellipse and some calculus gives us the tangent point
        # (x0, y0) as:
        # y0 = a**2 / sat_dist
        # x0 = r * np.sqrt(1 - a**2 / sat_dist**2)
        # which gives:
        # sin_c = x0 / np.hypot(x0, sat_dist - y0)
        # tan_c = x0 / (sat_dist - y0)
        # A bit of algebra combines these to give directly:
        sin_c = r / np.sqrt(sat_dist ** 2 - a ** 2 + r ** 2)
        tan_c = r / np.sqrt(sat_dist ** 2 - a ** 2)

        # Using Napier's rules for right spherical triangles R2 and R6,
        # (See https://en.wikipedia.org/wiki/Spherical_trigonometry), we can
        # solve for arc angles b and a, which are our x and y scanning angles,
        # respectively.
        coords = np.vstack([np.arctan(np.cos(angleA) * tan_c),  # R6
                            np.arcsin(np.sin(angleA) * sin_c)])  # R2

        # Need to multiply scanning angles by satellite height to get to the
        # actual native coordinates for the projection.
        coords *= h
        # Drawn inside the limb about the sub-satellite point, so that every
        # boundary point has an inverse.
        coords *= _boundary._inside_edge(1.0)
        coords += np.array([[false_easting], [false_northing]])
        self._set_boundary(coords)


class NearsidePerspective(_Satellite):
    """
    Perspective view looking directly down from above a point on the globe.

    In this projection, the projected coordinates are x and y measured from
    the origin of a plane tangent to the Earth (or other solar system body)
    directly below the perspective point (e.g. a satellite). At the tangent
    point, the +x axis points due east, the +y axis points due north, and
    the +z axis completes the right-handed coordinate frame, pointing from
    the surface toward the observer. Projected coordinates are in meters.

    """

    _handles_ellipses = False
    # The boundary is drawn inside the limb (see _inside_edge), so its
    # inverse is the declared region.
    _declared_by_inversion = True

    def __init__(self, central_longitude=0.0, central_latitude=0.0,
                 satellite_height=35785831,
                 false_easting=0, false_northing=0, globe=None):
        """
        Parameters
        ----------
        central_longitude: float, optional
            The central longitude. Defaults to 0.
        central_latitude: float, optional
            The central latitude. Defaults to 0.
        satellite_height: float, optional
            The height of the satellite. Defaults to 35785831 meters
            (true geostationary orbit).
        false_easting:
            X offset from planar origin in metres. Defaults to 0.
        false_northing:
            Y offset from planar origin in metres. Defaults to 0.
        globe: :class:`cartopy.crs.Globe`, optional
            If omitted, a default globe is created.

            .. note::
                This projection does not handle elliptical globes.

        """
        super().__init__(
            projection='nsper',
            satellite_height=satellite_height,
            central_longitude=central_longitude,
            central_latitude=central_latitude,
            false_easting=false_easting,
            false_northing=false_northing,
            globe=globe)

        # TODO: Let the globe return the semimajor axis always.
        a = self.ellipsoid.semi_major_metre or WGS84_SEMIMAJOR_AXIS

        h = float(satellite_height)
        max_x = _boundary._inside_edge(a * np.sqrt(h / (2 * a + h)))
        coords = _boundary._ellipse_boundary(max_x, max_x,
                                             false_easting, false_northing)
        self._set_boundary(coords)


class AlbersEqualArea(Projection):
    """
    An Albers Equal Area projection

    This projection is conic and equal-area, and is commonly used for maps of
    the conterminous United States.

    """

    def __init__(self, central_longitude=0.0, central_latitude=0.0,
                 false_easting=0.0, false_northing=0.0,
                 standard_parallels=(20.0, 50.0), globe=None):
        """
        Parameters
        ----------
        central_longitude: optional
            The central longitude. Defaults to 0.
        central_latitude: optional
            The central latitude. Defaults to 0.
        false_easting: optional
            X offset from planar origin in metres. Defaults to 0.
        false_northing: optional
            Y offset from planar origin in metres. Defaults to 0.
        standard_parallels: optional
            The one or two latitudes of correct scale. Defaults to (20, 50).
        globe: optional
            A :class:`cartopy.crs.Globe`. If omitted, a default globe is
            created.

        """
        proj4_params = [('proj', 'aea'),
                        ('lon_0', central_longitude),
                        ('lat_0', central_latitude),
                        ('x_0', false_easting),
                        ('y_0', false_northing)]
        if standard_parallels is not None:
            try:
                proj4_params.append(('lat_1', standard_parallels[0]))
                try:
                    proj4_params.append(('lat_2', standard_parallels[1]))
                except IndexError:
                    pass
            except TypeError:
                proj4_params.append(('lat_1', standard_parallels))

        super().__init__(proj4_params, globe=globe)

    def _build_boundary(self):
        # The boundary is the forward image of the full lon/lat region:
        # unlike Lambert Conformal, Albers is bounded (equal-area) at
        # both poles, so both are real arcs rather than a single apex
        # point, and the region is the whole [minlon, maxlon] x [-90, 90]
        # rectangle.  Each of its four edges (two meridian cut sides,
        # two polar arcs) is densified along its own true image, rather
        # than joining the arcs' end points with a straight line in
        # projected space.
        minlon, maxlon = self._determine_longitude_bounds(
            self.proj4_params['lon_0'])
        return _boundary.lonlat_path(self, [minlon, maxlon, maxlon, minlon, minlon],
                                     [90.0, 90.0, -90.0, -90.0, 90.0],
                                     threshold=self._default_threshold())


class AzimuthalEquidistant(Projection):
    """
    An Azimuthal Equidistant projection

    This projection provides accurate angles about and distances through the
    central position. Other angles, distances, or areas may be distorted.
    """
    _wrappable = True
    # The boundary stops on each ray at the last point before the cut
    # locus of the antipode (on a sphere, before the projection loses its
    # precision near the antipode), so its vertices invert, and its inverse
    # is a small loop around the cut locus, which the region is the rest of
    # the globe outside.
    _declared_by_inversion = True

    def __init__(self, central_longitude=0.0, central_latitude=0.0,
                 false_easting=0.0, false_northing=0.0,
                 globe=None):
        """
        Parameters
        ----------
        central_longitude: optional
            The true longitude of the central meridian in degrees.
            Defaults to 0.
        central_latitude: optional
            The true latitude of the planar origin in degrees.
            Defaults to 0.
        false_easting: optional
            X offset from the planar origin in metres. Defaults to 0.
        false_northing: optional
            Y offset from the planar origin in metres. Defaults to 0.
        globe: optional
            An instance of :class:`cartopy.crs.Globe`. If omitted, a default
            globe is created.

        """
        proj4_params = [('proj', 'aeqd'), ('lon_0', central_longitude),
                        ('lat_0', central_latitude),
                        ('x_0', false_easting), ('y_0', false_northing)]
        super().__init__(proj4_params, globe=globe)

        # TODO: Let the globe return the semimajor axis always.
        a = float(self.ellipsoid.semi_major_metre or WGS84_SEMIMAJOR_AXIS)
        b = float(self.ellipsoid.semi_minor_metre or a)
        self.threshold = min(a, b) / 637.8137  # About 1e4 for defaults.

    def _radial_boundary(self, angle):
        """Last minimizing geodesic on each ray, before its cut locus."""
        geod = self.get_geod()
        geodetic = self.as_geodetic()
        azimuth = np.degrees(angle)
        lon0 = np.full_like(angle, self.proj4_params['lon_0'])
        lat0 = np.full_like(angle, self.proj4_params['lat_0'])
        circumference = 2 * math.pi * max(geod.a, geod.b)
        low = np.zeros_like(angle)
        high = np.full_like(angle, circumference)
        # Bracket the cut locus by projecting the end of the direct geodesic
        # and asking that it lands back on the ray at its own distance
        # (distance alone loses precision where the two routes first become
        # equal). On an ellipsoid the projection measures the shortest
        # inverse geodesic, so this finds the cut locus. On a sphere the cut
        # locus is the antipode, and the spherical formulas lose all
        # precision well before it, so this stops where the projection still
        # places points correctly.
        radial_error = _boundary._SAGITTA_FRACTION * circumference / 8
        residual_budget = radial_error / 8
        while np.max(high - low) > radial_error:
            radius = (low + high) / 2
            lon, lat, _ = geod.fwd(lon0, lat0, azimuth, radius)
            xy = self.transform_points(geodetic, lon, lat)
            error = np.hypot(
                xy[:, 0] - self.proj4_params['x_0'] - radius * np.sin(angle),
                xy[:, 1] - self.proj4_params['y_0'] - radius * np.cos(angle))
            inside = error <= residual_budget
            low = np.where(inside, radius, low)
            high = np.where(inside, high, radius)
        return np.column_stack([
            low * np.sin(angle) + self.proj4_params['x_0'],
            low * np.cos(angle) + self.proj4_params['y_0']])

    def _build_boundary(self):
        # On a sphere every ray ends the same distance short of the
        # antipode, so the boundary is a circle about the centre. How far
        # short varies a little from ray to ray with rounding, so the circle
        # takes the shortest radius found on the rays through its vertices,
        # which keeps every vertex where the projection is still accurate.
        spherical = self.get_geod().f == 0
        origin = np.array([self.proj4_params['x_0'],
                           self.proj4_params['y_0']])

        def ray(arc, t):
            angle = (arc + t) * np.pi / 4
            if spherical:
                return np.column_stack([np.sin(angle), np.cos(angle)])
            return self._radial_boundary(angle)

        # Eight arcs of the cut locus, each densified to the sagitta budget.
        arc, t, coords = _boundary._densify_curves(ray, 8)
        if spherical:
            ends = self._radial_boundary((arc + t) * np.pi / 4)
            coords = origin + coords * np.hypot(*(ends - origin).T).min()
        # Each arc ends where the next begins; keep one of the two.
        coords = coords[np.append(arc[1:] == arc[:-1], True)]
        coords[-1] = coords[0]
        return _boundary.Boundary.around(coords)


class Sinusoidal(Projection):
    """
    A Sinusoidal projection.

    This projection is equal-area.

    """

    def __init__(self, central_longitude=0.0, false_easting=0.0,
                 false_northing=0.0, globe=None):
        """
        Parameters
        ----------
        central_longitude: optional
            The central longitude. Defaults to 0.
        false_easting: optional
            X offset from planar origin in metres. Defaults to 0.
        false_northing: optional
            Y offset from planar origin in metres. Defaults to 0.
        globe: optional
            A :class:`cartopy.crs.Globe`. If omitted, a default globe is
            created.

        """
        proj4_params = [('proj', 'sinu'),
                        ('lon_0', central_longitude),
                        ('x_0', false_easting),
                        ('y_0', false_northing)]
        super().__init__(proj4_params, globe=globe)

    def _build_boundary(self):
        # The boundary is the forward image of the [minlon, maxlon] x
        # [-90, 90] rectangle: two meridian edges joined at the poles, each
        # densified along its own true image.
        minlon, maxlon = self._determine_longitude_bounds(
            self.proj4_params['lon_0'])
        edge = _boundary.lonlat_path(self, [minlon, minlon, maxlon, maxlon, minlon],
                                     [-90.0, 90.0, 90.0, -90.0, -90.0])
        return dataclasses.replace(edge, threshold=max(
            np.abs(edge.x_limits + edge.y_limits)) * 1e-5)


# MODIS data products use a Sinusoidal projection of a spherical Earth
# https://modis-land.gsfc.nasa.gov/GCTP.html
Sinusoidal.MODIS = Sinusoidal(globe=Globe(ellipse=None,
                                          semimajor_axis=6371007.181,
                                          semiminor_axis=6371007.181))


class EquidistantConic(Projection):
    """
    An Equidistant Conic projection.

    This projection is conic and equidistant, and the scale is true along all
    meridians and along one or two specified standard parallels.
    """

    def __init__(self, central_longitude=0.0, central_latitude=0.0,
                 false_easting=0.0, false_northing=0.0,
                 standard_parallels=(20.0, 50.0), globe=None):
        """
        Parameters
        ----------
        central_longitude: optional
            The central longitude. Defaults to 0.
        central_latitude: optional
            The true latitude of the planar origin in degrees. Defaults to 0.
        false_easting: optional
            X offset from planar origin in metres. Defaults to 0.
        false_northing: optional
            Y offset from planar origin in metres. Defaults to 0.
        standard_parallels: optional
            The one or two latitudes of correct scale. Defaults to (20, 50).
        globe: optional
            A :class:`cartopy.crs.Globe`. If omitted, a default globe is
            created.

        """
        proj4_params = [('proj', 'eqdc'),
                        ('lon_0', central_longitude),
                        ('lat_0', central_latitude),
                        ('x_0', false_easting),
                        ('y_0', false_northing)]
        if standard_parallels is not None:
            try:
                proj4_params.append(('lat_1', standard_parallels[0]))
                try:
                    proj4_params.append(('lat_2', standard_parallels[1]))
                except IndexError:
                    pass
            except TypeError:
                proj4_params.append(('lat_1', standard_parallels))

        super().__init__(proj4_params, globe=globe)

    def _build_boundary(self):
        # As for AlbersEqualArea, the boundary is the forward image of
        # the full [minlon, maxlon] x [-90, 90] rectangle, with each of its
        # four edges densified along its own true image.
        minlon, maxlon = self._determine_longitude_bounds(
            self.proj4_params['lon_0'])
        return _boundary.lonlat_path(self, [minlon, maxlon, maxlon, minlon, minlon],
                                     [90.0, 90.0, -90.0, -90.0, 90.0],
                                     threshold=self._default_threshold())


class ObliqueMercator(Projection):
    """
    An Oblique Mercator projection.

    """
    _wrappable = True

    def __init__(self, central_longitude=0.0, central_latitude=0.0,
                 false_easting=0.0, false_northing=0.0,
                 scale_factor=1.0, azimuth=0.0, gamma=None, globe=None):
        """
        Parameters
        ----------
        central_longitude: optional
            The true longitude of the central meridian in degrees.
            Defaults to 0.
        central_latitude: optional
            The true latitude of the planar origin in degrees. Defaults to 0.
        false_easting: optional
            X offset from the planar origin in metres. Defaults to 0.
        false_northing: optional
            Y offset from the planar origin in metres. Defaults to 0.
        scale_factor: optional
            Scale factor at the central meridian. Defaults to 1.
        azimuth: optional
            Azimuth of centerline clockwise from north at the center point of
            the centre line. Defaults to 0. EPSG calls this ``alpha``.
        gamma: optional
            Angle from the rectified grid to the skew grid in degrees, which
            sets which way is up on the map. If omitted, PROJ uses
            ``azimuth``. Real Hotine systems quote the two separately.
        globe: optional
            An instance of :class:`cartopy.crs.Globe`. If omitted, a default
            globe is created.

        Notes
        -----
        The 'Rotated Mercator' projection can be achieved using Oblique
        Mercator with `azimuth` ``=90``.

        """

        # PROJ cannot build an omerc whose centre line runs due east or west
        # which causes a singular value in the expansion we need to nudge
        # away from
        singular = 90.0 + 180.0 * round((azimuth - 90.0) / 180.0)
        if abs(azimuth - singular) < 1e-3:
            azimuth = singular - 1e-3

        proj4_params = [('proj', 'omerc'), ('lonc', central_longitude),
                        ('lat_0', central_latitude), ('k', scale_factor),
                        ('x_0', false_easting), ('y_0', false_northing),
                        ('alpha', azimuth), ('units', 'm')]

        if gamma is not None:
            proj4_params.append(('gamma', gamma))

        super().__init__(proj4_params, globe=globe)

    def _build_boundary(self):
        params = self.proj4_params
        central_longitude, central_latitude = params['lonc'], params['lat_0']
        scale_factor, azimuth = params['k'], params['alpha']
        # The map is a rectangle in PROJ's unrotated (u, v) plane, turned
        # and shifted onto the map.  That plane names each side of the
        # periodic cut, so geometry is clipped there and projected onto the
        # map by the affine transform, and the cut is never inverted to
        # choose a side.
        geodetic = self.as_geodetic()
        uv_crs = CRS([('proj', 'omerc'), ('lonc', central_longitude),
                      ('lat_0', central_latitude), ('k', scale_factor),
                      ('x_0', 0.0), ('y_0', 0.0), ('alpha', azimuth),
                      ('units', 'm'), ('no_rot', None)], globe=self.globe)
        u0, v0 = uv_crs.transform_point(central_longitude, central_latitude,
                                        geodetic)
        centre_xy = np.array(
            self.transform_point(central_longitude, central_latitude,
                                 geodetic))
        angle = math.radians(params.get('gamma', azimuth))
        rotation = np.array([[math.sin(angle), math.cos(angle)],
                             [math.cos(angle), -math.sin(angle)]])

        # v is cut off using the same poleward-latitude convention as
        # Mercator's default min/max_latitude: Hotine's v is built from
        # exactly the same conformal-latitude formula as Mercator's y,
        # applied to the oblique latitude in place of the geodetic one,
        # so this is exactly the v Mercator's own cutoff would produce.
        mercator = Mercator(globe=self.globe, scale_factor=scale_factor)
        v_lo, v_hi = mercator.y_limits

        # u runs once around the central line before PROJ wraps it.
        # Hotine u = (a A/B) atan2(...), so its branch has endpoints
        # +/- pi a A/B, with A/B = k sqrt(1-e²)/(1-e² sin²(phi0)) in PROJ.
        a = uv_crs.ellipsoid.semi_major_metre
        b = uv_crs.ellipsoid.semi_minor_metre
        es = 1 - (b / a) ** 2
        half_period = math.pi * scale_factor * b / (
            1 - es * math.sin(math.radians(central_latitude)) ** 2)
        # Keep the full periodic interval. The two u endpoints are distinct
        # sides of the clipping CRS, even though they name the same seam
        # on the globe. Affine native-to-map projection preserves that side.
        u_min, u_max = -half_period, half_period
        uv_crs.x_limits = (u_min, u_max)
        uv_crs.y_limits = (v0 + v_lo, v0 + v_hi)
        uv_crs._x_period = u_max - u_min

        # The rotation maps the (u, v) rectangle to an exact rectangle in
        # (x, y), so its four corners are the whole boundary.
        corners = np.column_stack([[u_min, u_min, u_max, u_max],
                                   [v0 + v_lo, v0 + v_hi, v0 + v_hi, v0 + v_lo]])
        points = centre_xy + (corners - [u0, v0]) @ rotation.T
        points = np.vstack([points, points[:1]])
        return _boundary.Boundary.around(
            points, threshold=mercator.threshold, clip_crs=uv_crs,
            native_crs=uv_crs,
            native_affine=(rotation, centre_xy - np.array([u0, v0]) @ rotation.T))


# The oblique aspect of PROJ's Spilhaus projection, as PROJ defaults it
# (PROJ issue 1851): the centre's longitude and latitude and the azimuth
# of the aspect's equator there, in degrees.
_SPILHAUS_ASPECT = (66.94970198, -49.56371678, 40.17823482)


class Spilhaus(Projection):
    """
    Spilhaus World Ocean Map in a Square.

    This is a projection based on Adams World in a Square II projection with the
    two major antipodal areas on land: South China
    (115°E and 30°N) and Argentina (65°W and 30°S).
    See https://storymaps.arcgis.com/stories/756bcae18d304a1eac140f19f4d5cb3d
    """
    def __init__(self, rotation=45, false_easting=0.0, false_northing=0.0, globe=None):
        """
        Parameters
        ----------
        rotation : optional
            Clockwise rotation of the map in degrees. Defaults to 45.
        false_easting : optional
            X offset from the planar origin in metres. Defaults to 0.0.
        false_northing : optional
            Y offset from the planar origin in metres. Defaults to 0.0.

        """
        # The aspect is stated rather than left to PROJ's defaults, since
        # the region the boundary is built from is worked out from it.
        lon_0, lat_0, azimuth = _SPILHAUS_ASPECT
        proj4_params = [('proj', 'spilhaus'),
                        ('lon_0', lon_0),
                        ('lat_0', lat_0),
                        ('azi', azimuth),
                        ('rot', rotation),
                        ('x_0', false_easting),
                        ('y_0', false_northing)]

        super().__init__(proj4_params, globe=globe)

    def _build_boundary(self):
        # PROJ's Spilhaus is the Adams World in a Square II of the conformal
        # sphere in an oblique aspect.  In that aspect's longitude and
        # latitude the map is the Adams square of the whole plane: the
        # meridian at 180 degrees is the one place it is discontinuous, each
        # copy of it is drawn as two edges of the square, and the poles are
        # the two corners they meet at.  So geometry is clipped in that
        # system, and the region is its whole longitude and latitude
        # rectangle, as for a rotated pole map.
        from cartopy._clip_crs import ConformalAspectCRS, conformal_latitude
        from cartopy._clip_region import _SEAM_FRACTION

        aspect = ConformalAspectCRS(self, *_SPILHAUS_ASPECT)
        lon_0, lat_0, _ = np.radians(_SPILHAUS_ASPECT)
        a = self.ellipsoid.semi_major_metre
        e = aspect._e
        scale = a * math.cos(lat_0) / math.sqrt(
            1 - e ** 2 * math.sin(lat_0) ** 2) / math.cos(
                conformal_latitude(lat_0, e))
        rotation = math.radians(self.proj4_params['rot'])
        cos_r, sin_r = math.cos(rotation), math.sin(rotation)
        false_easting = self.proj4_params['x_0']
        false_northing = self.proj4_params['y_0']
        adams = Transformer.from_crs('+proj=longlat +R=1 +type=crs',
                                     '+proj=adams_ws2 +R=1 +type=crs',
                                     always_xy=True)

        def image(side, lat):
            # The map of the aspect meridian at 180 degrees times side, at
            # aspect latitudes lat, scaled and turned as spilhaus.cpp does.
            # PROJ given a point of the cut through its geodetic coordinates
            # would pick a side by rounding.
            u, v = adams.transform(np.full(len(lat), 180.0 * side), lat,
                                   errcheck=False)
            return np.column_stack(
                [false_easting - (u * cos_r + v * sin_r) * scale,
                 false_northing - (v * cos_r - u * sin_r) * scale])

        # Each side is sampled until the straight line between two samples
        # is within the boundary's budget of the true image, or until an
        # interval is no longer than the distance within which the clip
        # counts a point as lying on the outline, since it cannot place a
        # point along a side more finely than that.  Near a corner the map
        # stretches without bound, and exactly on the cut PROJ's Adams
        # square steps by up to a few hundred metres, so both happen.
        lat = np.linspace(-90.0, 90.0, 19)
        images = [image(-1, lat), image(1, lat)]
        tol = _boundary._SAGITTA_FRACTION * np.ptp(np.vstack(images), axis=0).max()
        finest = _SEAM_FRACTION * 360.0
        # The intervals still to test, by the index of their first sample.
        active = np.arange(len(lat) - 1)
        while len(active):
            lo, hi = lat[active], lat[active + 1]
            mid = 0.5 * (lo + hi)
            mid_images = [image(-1, mid), image(1, mid)]
            bad = np.zeros(len(mid), dtype=bool)
            for img, mid_img in zip(images, mid_images):
                off = mid_img - 0.5 * (img[active] + img[active + 1])
                bad |= np.hypot(off[:, 0], off[:, 1]) > tol
            bad &= hi - lo > finest
            split = active[bad]
            lat = np.insert(lat, split + 1, mid[bad])
            images = [_boundary._insert_after(img, split, mid_img[bad])
                      for img, mid_img in zip(images, mid_images)]
            # Interval split[k] now starts at split[k] + k and its other
            # half follows it.  Every other interval is final.
            first = split + np.arange(len(split))
            active = np.column_stack([first, first + 1]).ravel()

        west, east = images
        west_src = np.column_stack([np.full(len(lat), -180.0), lat])
        east_src = np.column_stack([np.full(len(lat), 180.0), lat])
        edges = [
            (west_src, west),
            (np.array([west_src[-1], east_src[-1]]),
             np.array([west[-1], east[-1]])),
            (east_src[::-1], east[::-1]),
            (np.array([east_src[0], west_src[0]]),
             np.array([east[0], west[0]])),
        ]
        if shapely.LinearRing(np.vstack([dst for _, dst in edges])).is_ccw:
            # A boundary is drawn clockwise.
            edges = [(s[::-1], d[::-1]) for s, d in edges[::-1]]
        points, outline = _boundary._ring_from_edges(edges)
        return _boundary.Boundary.around(
            points, threshold=np.ptp(points[:, 0]) * 1e-3, clip_crs=aspect,
            declaration=_boundary._declare(self, points, outline, crs=aspect))


def epsg(code):
    """
    Return the projection which corresponds to the given EPSG code.

    The EPSG code must correspond to a "projected coordinate system",
    so EPSG codes such as 4326 (WGS-84) which define a "geodetic coordinate
    system" will not work.

    Note
    ----
        The conversion is performed by pyproj.CRS.

    """
    import cartopy._epsg
    return cartopy._epsg._EPSGProjection(code)
