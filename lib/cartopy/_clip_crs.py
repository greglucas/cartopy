# Copyright Crown and Cartopy Contributors
#
# This file is part of Cartopy and is released under the BSD 3-clause license.
# See LICENSE in the root of the repository for full licensing details.
"""
Coordinate systems geometry is clipped in, other than plain longitude and
latitude.

Most projections are clipped in their own geodetic system.  A few draw
their map from another system, in which the map's edges and cuts are
straight lines, and are clipped there instead.  The one defined here is
:class:`ConformalAspectCRS`, the oblique aspect of the conformal sphere
that PROJ's Spilhaus projection draws its square in.

It is built by the projection in :mod:`cartopy.crs` that needs it, and
imported from there lazily, since this module imports it.
"""

import math

import numpy as np
from pyproj import Transformer

from cartopy.crs import CRS, Globe, _get_transformer_from_crs


# -- Spilhaus ------------------------------------------------------------------

def conformal_latitude(phi, e):
    """
    The conformal latitude of geodetic latitude *phi* on an ellipsoid of
    eccentricity *e*, both latitudes in radians.
    """
    return np.arctan(np.sinh(np.arcsinh(np.tan(phi))
                             - e * np.arctanh(e * np.sin(phi))))


def _geodetic_latitude(chi, e):
    """
    The geodetic latitude whose conformal latitude is *chi*, in radians,
    refined until it stops changing.
    """
    chi = np.asarray(chi, dtype=float)
    t = np.tan(np.pi / 4 + chi / 2)
    phi = chi
    for _ in range(50):
        s = np.sin(phi)
        new = 2 * np.arctan(t * ((1 + e * s) / (1 - e * s)) ** (e / 2)) - np.pi / 2
        if np.array_equal(new, phi):
            break
        phi = new
    return phi


class MappedTransformer:
    """
    A transformer between two systems at least one of which maps its own
    coordinates to and from its geodetic system (``_maps_geodetic``), such
    as :class:`ConformalAspectCRS`, made of those maps and PROJ's
    transformer for the rest.
    """

    name = 'mapped'

    def __init__(self, src_crs, tgt_crs):
        self._src = src_crs if getattr(src_crs, '_maps_geodetic', False) else None
        self._tgt = tgt_crs if getattr(tgt_crs, '_maps_geodetic', False) else None
        self._proj = _get_transformer_from_crs(
            src_crs.as_geodetic() if self._src else src_crs,
            tgt_crs.as_geodetic() if self._tgt else tgt_crs)

    def transform(self, x, y, z=None, errcheck=False):
        scalar = np.ndim(x) == 0
        x = np.atleast_1d(np.asarray(x, dtype=float))
        y = np.atleast_1d(np.asarray(y, dtype=float))
        if self._src:
            x, y = self._src._to_geodetic(x, y)
        if z is None:
            x, y = self._proj.transform(x, y, errcheck=errcheck)
        else:
            x, y, z = self._proj.transform(x, y, z, errcheck=errcheck)
        x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
        if self._tgt:
            x, y = self._tgt._from_geodetic(x, y)
        out = (x, y) if z is None else (x, y, np.asarray(z, dtype=float))
        if scalar:
            out = tuple(float(v[0]) if np.ndim(v) else float(v) for v in out)
        return out


class ConformalAspectCRS(CRS):
    """
    Longitude and latitude, in degrees, of an oblique aspect of the
    conformal sphere of an ellipsoid, the system PROJ's Spilhaus projection
    draws its Adams square in.

    PROJ has no conformal latitude step it can put in a coordinate system,
    so the map to and from the geodetic system is worked out here, with
    the formulas and conventions of PROJ's spilhaus.cpp, and every
    transformer to or from this system goes through it (see
    :func:`cartopy.crs._get_transformer_from_crs`).  Its PROJ definition is
    the same rotation on a sphere, which is exact when the globe is a
    sphere.

    Adjacent coordinates describe straight segments in this system, as
    they do in the system geometry is clipped in.
    """

    _x_period = 360.0
    x_limits = (-180.0, 180.0)
    y_limits = (-90.0, 90.0)
    _maps_geodetic = True

    def __init__(self, projection, lon_0, lat_0, azimuth):
        a = projection.ellipsoid.semi_major_metre
        b = projection.ellipsoid.semi_minor_metre
        self._e = math.sqrt(1 - (b / a) ** 2)
        lon_0, lat_0, azimuth = np.radians([lon_0, lat_0, azimuth])
        # Snyder, formulas 5-7 and 5-8b, set up as spilhaus.cpp sets them.
        chi_0 = conformal_latitude(lat_0, self._e)
        self._sin_alpha = -math.cos(chi_0) * math.cos(azimuth)
        self._cos_alpha = math.sqrt(1 - self._sin_alpha ** 2)
        self._lambda_0 = lon_0 + math.atan2(math.tan(azimuth),
                                            -math.sin(chi_0))
        self._beta = math.pi + math.atan2(-math.sin(azimuth),
                                          -math.tan(chi_0))
        self._geodetic = projection.as_geodetic()
        # The aspect's north pole, in longitude and conformal latitude.
        pole_lon = (math.degrees(self._lambda_0) + 360.0) % 360.0 - 180.0
        pole_lat = math.degrees(math.asin(self._sin_alpha))
        params = [('proj', 'ob_tran'), ('o_proj', 'latlon'),
                  ('o_lat_p', pole_lat), ('lon_0', pole_lon + 180.0),
                  ('to_meter', math.radians(1) * a)]
        sphere = Transformer.from_crs(
            f'+proj=longlat +R={a} +type=crs',
            ' '.join(f'+{k}={v}' for k, v in params) + f' +R={a} +type=crs',
            always_xy=True)
        # The turn about the pole that makes the rotated longitudes the
        # aspect's, read off one point of the equator.
        rotated = sphere.transform(pole_lon, 0.0)[0]
        own = self._from_conformal(np.radians([pole_lon]), np.zeros(1))[0][0]
        params.insert(2, ('o_lon_p', (own - rotated + 180.0) % 360.0 - 180.0))
        super().__init__(params, globe=Globe(ellipse=None,
                                             semimajor_axis=a,
                                             semiminor_axis=a))

    def __eq__(self, other):
        return type(other) is type(self) and self.proj4_init == other.proj4_init

    def __hash__(self):
        return hash((type(self), self.proj4_init))

    def as_geodetic(self):
        return self._geodetic

    def is_geodetic(self):
        return False

    def _from_conformal(self, lon, chi):
        # Aspect degrees of longitude and conformal latitude in radians,
        # as unit vectors rotated about the y axis, which keeps the result
        # accurate near the aspect's poles.
        d = lon - self._lambda_0
        vx, vy, vz = np.cos(chi) * np.cos(d), np.cos(chi) * np.sin(d), np.sin(chi)
        x = self._sin_alpha * vx + self._cos_alpha * vz
        z = self._sin_alpha * vz - self._cos_alpha * vx
        lam = self._beta + np.arctan2(vy, x)
        # PROJ folds the aspect longitude back by one turn at most.
        lam = np.where(lam > np.pi, lam - 2 * np.pi, lam)
        lam = np.where(lam < -np.pi, lam + 2 * np.pi, lam)
        return np.degrees(lam), np.degrees(np.arctan2(z, np.hypot(x, vy)))

    def _from_geodetic(self, lon, lat):
        return self._from_conformal(
            np.radians(lon), conformal_latitude(np.radians(lat), self._e))

    def _to_geodetic(self, lon, lat):
        lam, phi = np.radians(lon) - self._beta, np.radians(lat)
        x, y, z = np.cos(phi) * np.cos(lam), np.cos(phi) * np.sin(lam), np.sin(phi)
        vx = self._sin_alpha * x - self._cos_alpha * z
        vz = self._cos_alpha * x + self._sin_alpha * z
        lon = np.degrees(self._lambda_0 + np.arctan2(y, vx))
        chi = np.arctan2(vz, np.hypot(vx, y))
        return ((lon + 180.0) % 360.0 - 180.0,
                np.degrees(_geodetic_latitude(chi, self._e)))
