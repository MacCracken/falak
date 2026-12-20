"""frame.rs: perifocal, ECI, ECEF, geodetic and rotating frames, precession and nutation."""
from typing import NamedTuple

import constants as K

from .num import (FRAC_PI_2, PI, TAU, abs_, atan2, copysign, cos, finite, invalid, powi, rem_euclid, require_finite_vec3, sin, sin_cos,
                  sqrt)

WGS84_A, WGS84_F, WGS84_E2 = K.value("WGS84_A"), K.value("WGS84_F"), K.value("WGS84_E2")
_N = K.port_numbers("IAU1980_NUTATION_TERMS")
IAU1980_NUTATION_TERMS = tuple(_N[k:k + 9] for k in range(0, 954, 9))
_N = K.port_numbers("nutation.TERMS")
NUTATION_TERMS = tuple(_N[k:k + 9] for k in range(0, 81, 9))
_N = K.port_numbers("iau1980_fundamental_arguments")
FUNDAMENTAL = tuple(_N[k:k + 5] for k in range(0, 25, 5))
PRECESSION = K.port_numbers("precession_angles")
OBLIQUITY = K.port_numbers("mean_obliquity")


class Geodetic(NamedTuple):
    latitude: float
    longitude: float
    altitude: float


def perifocal_to_eci(pqw, raan, inclination, arg_periapsis):
    cos_o, sin_o = cos(raan), sin(raan)
    cos_w, sin_w = cos(arg_periapsis), sin(arg_periapsis)
    cos_i, sin_i = cos(inclination), sin(inclination)
    r11 = cos_o * cos_w - sin_o * sin_w * cos_i
    r12 = -(cos_o * sin_w + sin_o * cos_w * cos_i)
    r13 = sin_o * sin_i
    r21 = sin_o * cos_w + cos_o * sin_w * cos_i
    r22 = -(sin_o * sin_w - cos_o * cos_w * cos_i)
    r23 = -cos_o * sin_i
    r31 = sin_w * sin_i
    r32 = cos_w * sin_i
    r33 = cos_i
    return (r11 * pqw[0] + r12 * pqw[1] + r13 * pqw[2], r21 * pqw[0] + r22 * pqw[1] + r23 * pqw[2],
            r31 * pqw[0] + r32 * pqw[1] + r33 * pqw[2])


def eci_to_perifocal(eci, raan, inclination, arg_periapsis):
    cos_o, sin_o = cos(raan), sin(raan)
    cos_w, sin_w = cos(arg_periapsis), sin(arg_periapsis)
    cos_i, sin_i = cos(inclination), sin(inclination)
    t11 = cos_o * cos_w - sin_o * sin_w * cos_i
    t12 = sin_o * cos_w + cos_o * sin_w * cos_i
    t13 = sin_w * sin_i
    t21 = -(cos_o * sin_w + sin_o * cos_w * cos_i)
    t22 = -(sin_o * sin_w - cos_o * cos_w * cos_i)
    t23 = cos_w * sin_i
    t31 = sin_o * sin_i
    t32 = -cos_o * sin_i
    t33 = cos_i
    return (t11 * eci[0] + t12 * eci[1] + t13 * eci[2], t21 * eci[0] + t22 * eci[1] + t23 * eci[2],
            t31 * eci[0] + t32 * eci[1] + t33 * eci[2])


def eci_to_ecef(eci, gmst):
    cos_g, sin_g = cos(gmst), sin(gmst)
    return (cos_g * eci[0] + sin_g * eci[1], -sin_g * eci[0] + cos_g * eci[1], eci[2])


def ecef_to_eci(ecef, gmst):
    cos_g, sin_g = cos(gmst), sin(gmst)
    return (cos_g * ecef[0] - sin_g * ecef[1], sin_g * ecef[0] + cos_g * ecef[1], ecef[2])


@finite("ecef_to_geodetic")
def ecef_to_geodetic(ecef):
    require_finite_vec3(ecef, "ecef_to_geodetic")
    x, y, z = ecef
    p = sqrt(x * x + y * y)
    if p < 1e-30 and abs_(z) < 1e-30:
        raise invalid("ECEF position is at the origin")
    longitude = atan2(y, x)
    b = WGS84_A * (1.0 - WGS84_F)
    e2 = WGS84_E2
    ep2 = (WGS84_A * WGS84_A - b * b) / (b * b)
    theta = atan2(z, p * (1.0 - WGS84_F))
    lat = atan2(z + ep2 * b * powi(sin(theta), 3), p - e2 * WGS84_A * powi(cos(theta), 3))
    for _ in range(10):
        sin_lat = sin(lat)
        n = WGS84_A / sqrt(1.0 - e2 * sin_lat * sin_lat)
        lat_new = atan2(z + e2 * n * sin_lat, p)
        if abs_(lat_new - lat) < 1e-15:                          # 1.1.0 stops at 1e-12, with 1e-14 still to go
            lat = lat_new
            break
        lat = lat_new
    else:                                                        # 1.1.0 takes what ten rounds leave
        lat = deep_latitude(p, z)
    sin_lat = sin(lat)
    altitude = p * cos(lat) + z * sin_lat - WGS84_A * sqrt(1.0 - e2 * sin_lat * sin_lat)      # along the normal, at any latitude
    return Geodetic(lat, longitude, altitude)


def deep_latitude(p, z):
    """Where (p, |z|) is on the ellipsoid's normal, by halving, for a point so deep that Bowring's rounds close in slowly."""
    lo, hi, height = 0.0, FRAC_PI_2, abs_(z)
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if mid <= lo or mid >= hi:
            break
        s, c = sin(mid), cos(mid)
        n = WGS84_A / sqrt(1.0 - WGS84_E2 * s * s)
        if p * s - height * c > WGS84_E2 * n * s * c:
            hi = mid
        else:
            lo = mid
    return copysign(lo, z)


def geodetic_to_ecef(geodetic):
    sin_lat = sin(geodetic.latitude)
    cos_lat = cos(geodetic.latitude)
    sin_lon = sin(geodetic.longitude)
    cos_lon = cos(geodetic.longitude)
    n = WGS84_A / sqrt(1.0 - WGS84_E2 * sin_lat * sin_lat)
    return ((n + geodetic.altitude) * cos_lat * cos_lon, (n + geodetic.altitude) * cos_lat * sin_lon,
            (n * (1.0 - WGS84_E2) + geodetic.altitude) * sin_lat)


def inertial_to_rotating(inertial, angle):
    cos_a, sin_a = cos(angle), sin(angle)
    return (cos_a * inertial[0] + sin_a * inertial[1], -sin_a * inertial[0] + cos_a * inertial[1], inertial[2])


def rotating_to_inertial(rotating, angle):
    cos_a, sin_a = cos(angle), sin(angle)
    return (cos_a * rotating[0] - sin_a * rotating[1], sin_a * rotating[0] + cos_a * rotating[1], rotating[2])


def precession_angles(jd):
    t = (jd - 2451545.0) / 36525.0
    a, b = PRECESSION[:6], PRECESSION[11:]
    c = PRECESSION[6:11]
    zeta_as = a[0] + (a[1] + (a[2] + (a[3] + (a[4] + a[5] * t) * t) * t) * t) * t
    theta_as = (c[0] + (c[1] + (c[2] + (c[3] + c[4] * t) * t) * t) * t) * t
    z_as = b[0] + (b[1] + (b[2] + (b[3] + (b[4] + b[5] * t) * t) * t) * t) * t
    as_to_rad = PI / (180.0 * 3600.0)
    return (zeta_as * as_to_rad, theta_as * as_to_rad, z_as * as_to_rad)


def precess_j2000_to_date(position, jd):
    zeta, theta, z = precession_angles(jd)
    p1 = rotate_z(position, zeta)
    p2 = rotate_y(p1, -theta)
    return rotate_z(p2, z)


def precess_date_to_j2000(position, jd):
    zeta, theta, z = precession_angles(jd)
    p1 = rotate_z(position, -z)
    p2 = rotate_y(p1, theta)
    return rotate_z(p2, -zeta)


def nutation(jd):
    t = (jd - 2451545.0) / 36525.0
    as_to_rad = PI / (180.0 * 3600.0)
    l, lp, f, d, omega = iau1980_fundamental_arguments(t)
    dpsi = 0.0
    deps = 0.0
    for lm, lpm, fm, dm, om, sp, spt, ce, cet in NUTATION_TERMS:
        arg = lm * l + lpm * lp + fm * f + dm * d + om * omega
        dpsi += (sp + spt * t) * sin(arg)
        deps += (ce + cet * t) * cos(arg)
    unit = 1e-4 * as_to_rad
    return (dpsi * unit, deps * unit)


def iau1980_fundamental_arguments(t):
    as_to_rad = PI / (180.0 * 3600.0)
    return tuple((c0 + (c1 + (c2 + c3 * t) * t) * t) * as_to_rad + rem_euclid(revs * t, 1.0) * TAU for c0, c1, c2, c3, revs in FUNDAMENTAL)


def nutation_iau1980(jd):
    t = (jd - 2451545.0) / 36525.0
    l, lp, f, d, omega = iau1980_fundamental_arguments(t)
    dpsi = 0.0
    deps = 0.0
    for lm, lpm, fm, dm, om, sp, spt, ce, cet in reversed(IAU1980_NUTATION_TERMS):
        arg = lm * l + lpm * lp + fm * f + dm * d + om * omega
        dpsi += (sp + spt * t) * sin(arg)
        deps += (ce + cet * t) * cos(arg)
    unit = 1e-4 * PI / (180.0 * 3600.0)
    return (dpsi * unit, deps * unit)


def mean_obliquity(jd):
    """1.1.0 stops at t³ and adds the powers; with the standard's t⁴ and t⁵ (A10) it is Horner's form, as the precession."""
    t = (jd - 2451545.0) / 36525.0
    c = OBLIQUITY
    eps_as = c[0] + (c[1] + (c[2] + (c[3] + (c[4] + c[5] * t) * t) * t) * t) * t
    return eps_as * PI / (180.0 * 3600.0)


def true_obliquity(jd):
    _, deps = nutation_iau1980(jd)
    return mean_obliquity(jd) + deps


def equation_of_equinoxes(jd):
    dpsi, _ = nutation_iau1980(jd)
    return dpsi * cos(mean_obliquity(jd))


def rotate_z(v, alpha):
    s, c = sin_cos(alpha)
    return (c * v[0] - s * v[1], s * v[0] + c * v[1], v[2])


def rotate_y(v, alpha):
    s, c = sin_cos(alpha)
    return (c * v[0] + s * v[2], v[1], -s * v[0] + c * v[2])
