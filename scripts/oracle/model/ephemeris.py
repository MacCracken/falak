"""ephemeris.rs: dates, sidereal time, the simplified planets and Moon, rise and set, eclipses."""
from typing import NamedTuple

import constants as K

from . import kepler
from .num import (finite, PI, TAU, FalakError, abs_, acos, asin, atan2, clamp, cos, floor, invalid, min_, powi, rem_euclid, require_all_finite,
                  require_finite, sin, sin_cos, sqrt, to_radians)

(J2000_JD, UNIX_EPOCH_JD, MJD_OFFSET, SECONDS_PER_DAY, SECONDS_PER_SIDEREAL_DAY, EARTH_ROTATION_RATE, DAYS_PER_JULIAN_CENTURY,
 SIDEREAL_PER_SOLAR, STANDARD_REFRACTION) = (K.value(n) for n in (
     "J2000_JD", "UNIX_EPOCH_JD", "MJD_OFFSET", "SECONDS_PER_DAY", "SECONDS_PER_SIDEREAL_DAY", "EARTH_ROTATION_RATE",
     "DAYS_PER_JULIAN_CENTURY", "SIDEREAL_PER_SOLAR", "STANDARD_REFRACTION"))
GMST = K.port_numbers("gmst")
_N = K.port_numbers("planetary_position")
PLANETS = ("Mercury", "Venus", "Earth", "Mars", "Jupiter", "Saturn")
ELEMENTS = {p: tuple(_N[12 * k + 2 * j:12 * k + 2 * j + 2] for j in range(6)) for k, p in enumerate(PLANETS)}
LUNAR = K.port_numbers("lunar_position")


class PlanetaryPosition(NamedTuple):
    longitude: float
    latitude: float
    distance: float


class LunarPosition(NamedTuple):
    longitude: float
    latitude: float
    distance_km: float


class RiseTransitSet(NamedTuple):
    rise: object
    transit: object
    set: object


class EclipseInfo(NamedTuple):
    state: str
    shadow_fraction: float


def check_month(year, month):
    """1.1.0's check, and what its u32 and i32 arguments cannot be (ADR 007 API row 10)."""
    if not 1 <= month <= 12:
        raise invalid(f"month must be 1–12, got {month}")
    if not -2 ** 31 <= year < 2 ** 31:
        raise invalid(f"year must fit an i32, got {year}")


def calendar_to_jd(year, month, day):
    check_month(year, month)
    require_finite(day, "calendar_to_jd: day")
    y, m = (float(year) - 1.0, float(month) + 12.0) if month <= 2 else (float(year), float(month))
    gregorian = (year, month, day) >= (1582, 10, 15.0)
    if gregorian:
        a = floor(y / 100.0)
        b = 2.0 - a + floor(a / 4.0)
    else:
        b = 0.0
    return floor(365.25 * (y + 4716.0)) + floor(30.6001 * (m + 1.0)) + day + b - 1524.5


def saturating(x, lo, hi):
    """Rust's `as`: truncation, saturating, NaN to 0."""
    return 0 if x != x else lo if x <= lo else hi if x >= hi else int(x)


def jd_to_calendar(jd):
    jd = jd + 0.5
    z = floor(jd)
    f = jd - z
    if z < 2299161.0:
        a = z
    else:
        alpha = floor((z - 1867216.25) / 36524.25)
        a = z + 1.0 + alpha - floor(alpha / 4.0)
    b = a + 1524.0
    c = floor((b - 122.1) / 365.25)
    d = floor(365.25 * c)
    e = floor((b - d) / 30.6001)
    day = b - d - floor(30.6001 * e) + f
    month = e - 1.0 if e < 14.0 else e - 13.0
    year = c - 4716.0 if month > 2.0 else c - 4715.0
    return (saturating(year, -2 ** 31, 2 ** 31 - 1), saturating(month, 0, 2 ** 32 - 1), day)


def jd_to_mjd(jd):
    return jd - MJD_OFFSET


def mjd_to_jd(mjd):
    return mjd + MJD_OFFSET


def unix_to_jd(unix_seconds):
    return UNIX_EPOCH_JD + unix_seconds / SECONDS_PER_DAY


def jd_to_unix(jd):
    return (jd - UNIX_EPOCH_JD) * SECONDS_PER_DAY


def julian_centuries_since_j2000(jd):
    return (jd - J2000_JD) / DAYS_PER_JULIAN_CENTURY


def gmst(jd_ut1):
    jd_0h = floor(jd_ut1 + 0.5) - 0.5
    frac_day = jd_ut1 - jd_0h
    t0 = (jd_0h - J2000_JD) / DAYS_PER_JULIAN_CENTURY
    g = GMST
    gmst_0h_sec = g[0] + g[1] * t0 + g[2] * t0 * t0 - -g[3] * t0 * t0 * t0
    gmst_total_sec = gmst_0h_sec + frac_day * SECONDS_PER_DAY * g[4]
    gmst_rad = (gmst_total_sec / SECONDS_PER_DAY) * TAU
    return rem_euclid(gmst_rad, TAU)


def day_of_year(year, month, day):
    check_month(year, month)
    is_leap = (year % 4 == 0 and year % 100 != 0) or year % 400 == 0
    days_in_month = (31, 29 if is_leap else 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
    max_day = days_in_month[month - 1]
    if day < 1 or day > max_day:
        raise invalid(f"day must be 1–{max_day} for month {month}, got {day}")
    return day + sum(days_in_month[:month - 1])


@finite("planetary_position")
def planetary_position(planet, jd):
    t = julian_centuries_since_j2000(jd)
    el = ELEMENTS[planet]

    def at(k):
        return el[k][0] + el[k][1] * t
    a = at(0)
    ecc = at(1)
    incl = to_radians(at(2))
    mean_lon = at(3)
    lon_peri = at(4)
    node = to_radians(at(5))
    arg_peri = to_radians(lon_peri) - node
    m = to_radians(mean_lon - lon_peri)
    try:
        ea = kepler.solve_kepler_elliptic(m, ecc)
    except FalakError:
        ea = m
    sin_e, cos_e = sin_cos(ea)
    xp = a * (cos_e - ecc)
    yp = a * sqrt(1.0 - ecc * ecc) * sin_e
    sw, cw = sin_cos(arg_peri)
    so, co = sin_cos(node)
    si, ci = sin_cos(incl)
    x = (cw * co - sw * so * ci) * xp + (-sw * co - cw * so * ci) * yp
    y = (cw * so + sw * co * ci) * xp + (-sw * so + cw * co * ci) * yp
    z = sw * si * xp + cw * si * yp
    distance = sqrt(x * x + y * y + z * z)
    return PlanetaryPosition(rem_euclid(atan2(y, x), TAU), asin(clamp(z / distance, -1.0, 1.0)), distance)


def ecliptic_to_cartesian(pos):
    r = pos.distance
    return (r * cos(pos.longitude) * cos(pos.latitude), r * sin(pos.longitude) * cos(pos.latitude), r * sin(pos.latitude))


def lunar_position(jd):
    t = julian_centuries_since_j2000(jd)
    c = LUNAR
    l_prime = c[0] + c[1] * t
    m_moon = c[2] + c[3] * t
    m_sun = c[4] + c[5] * t
    d = c[6] + c[7] * t
    f = c[8] + c[9] * t
    m_moon_r = to_radians(m_moon)
    m_sun_r = to_radians(m_sun)
    d_r = to_radians(d)
    f_r = to_radians(f)
    lon_pert = c[10] * sin(m_moon_r)
    lon_pert += c[11] * sin(2.0 * d_r - m_moon_r)
    lon_pert += c[12] * sin(2.0 * d_r)
    lon_pert += c[13] * sin(2.0 * m_moon_r)
    lon_pert -= -c[14] * sin(m_sun_r)
    lon_pert -= -c[15] * sin(2.0 * f_r)
    longitude = rem_euclid(to_radians(l_prime + lon_pert), TAU)
    lat_pert = c[16] * sin(f_r)
    lat_pert += c[17] * sin(m_moon_r + f_r)
    lat_pert += c[18] * sin(m_moon_r - f_r)
    latitude = to_radians(lat_pert)
    dist = c[19]
    dist -= -c[20] * cos(m_moon_r)
    dist -= -c[21] * cos(2.0 * d_r - m_moon_r)
    dist -= -c[22] * cos(2.0 * d_r)
    dist -= -c[23] * cos(2.0 * m_moon_r)                         # A12: the book's next two terms
    dist += c[24] * cos(2.0 * d_r - 2.0 * m_moon_r)
    return LunarPosition(longitude, latitude, dist)


def lunar_to_cartesian_metres(pos):
    r = pos.distance_km * 1000.0
    return (r * cos(pos.longitude) * cos(pos.latitude), r * sin(pos.longitude) * cos(pos.latitude), r * sin(pos.latitude))


@finite("rise_transit_set")
def rise_transit_set(jd_0h, ra, dec, observer_lat, observer_lon, horizon_elev):
    require_all_finite((jd_0h, ra, dec, observer_lat, observer_lon, horizon_elev), "rise_transit_set")
    sin_h0 = sin(horizon_elev)
    cos_lat = cos(observer_lat)
    sin_lat = sin(observer_lat)
    cos_dec = cos(dec)
    sin_dec = sin(dec)
    denom = cos_lat * cos_dec
    if abs_(denom) < 1e-15:
        if sin_lat * sin_dec > sin_h0:
            return RiseTransitSet(None, transit_time(jd_0h, ra, observer_lon), None)
        return RiseTransitSet(None, None, None)
    cos_h0 = (sin_h0 - sin_lat * sin_dec) / denom
    if cos_h0 < -1.0:
        return RiseTransitSet(None, transit_time(jd_0h, ra, observer_lon), None)
    if cos_h0 > 1.0:
        return RiseTransitSet(None, None, None)
    h0 = acos(cos_h0)
    s0 = sidereal_turns_to_transit(jd_0h, ra, observer_lon)
    half_arc = h0 / TAU

    def to_days(s):
        return rem_euclid(s, 1.0) / SIDEREAL_PER_SOLAR
    return RiseTransitSet(jd_0h + to_days(s0 - half_arc), jd_0h + to_days(s0), jd_0h + to_days(s0 + half_arc))


def sidereal_turns_to_transit(jd_0h, ra, observer_lon):
    return (ra - observer_lon - gmst(jd_0h)) / TAU


def transit_time(jd_0h, ra, observer_lon):
    s0 = sidereal_turns_to_transit(jd_0h, ra, observer_lon)
    return jd_0h + rem_euclid(s0, 1.0) / SIDEREAL_PER_SOLAR


def eclipse_cylindrical(sat_pos, sun_pos, body_radius):
    sun_mag = sqrt(sun_pos[0] * sun_pos[0] + sun_pos[1] * sun_pos[1] + sun_pos[2] * sun_pos[2])
    if sun_mag < 1e-10:
        return EclipseInfo("Sunlit", 0.0)
    sun_hat = (sun_pos[0] / sun_mag, sun_pos[1] / sun_mag, sun_pos[2] / sun_mag)
    sat_dot_sun = sat_pos[0] * sun_hat[0] + sat_pos[1] * sun_hat[1] + sat_pos[2] * sun_hat[2]
    if sat_dot_sun > 0.0:
        return EclipseInfo("Sunlit", 0.0)
    perp = (sat_pos[0] - sat_dot_sun * sun_hat[0], sat_pos[1] - sat_dot_sun * sun_hat[1], sat_pos[2] - sat_dot_sun * sun_hat[2])
    perp_dist = sqrt(perp[0] * perp[0] + perp[1] * perp[1] + perp[2] * perp[2])
    return EclipseInfo("Umbra", 1.0) if perp_dist < body_radius else EclipseInfo("Sunlit", 0.0)


def eclipse_conical(sat_pos, sun_pos, body_radius, sun_radius):
    sat_mag = sqrt(sat_pos[0] * sat_pos[0] + sat_pos[1] * sat_pos[1] + sat_pos[2] * sat_pos[2])
    sun_mag = sqrt(sun_pos[0] * sun_pos[0] + sun_pos[1] * sun_pos[1] + sun_pos[2] * sun_pos[2])
    if sat_mag < 1e-10 or sun_mag < 1e-10:
        return EclipseInfo("Sunlit", 0.0)
    to_sun = (sun_pos[0] - sat_pos[0], sun_pos[1] - sat_pos[1], sun_pos[2] - sat_pos[2])
    to_sun_mag = sqrt(to_sun[0] * to_sun[0] + to_sun[1] * to_sun[1] + to_sun[2] * to_sun[2])
    if to_sun_mag < 1e-10:
        return EclipseInfo("Sunlit", 0.0)
    if sat_mag >= to_sun_mag:                                     # 1.1.0 lets a body behind the Sun hide it
        return EclipseInfo("Sunlit", 0.0)
    theta_body = asin(min_(body_radius / sat_mag, 1.0))
    theta_sun = asin(min_(sun_radius / to_sun_mag, 1.0))
    cross = (sat_pos[1] * sun_pos[2] - sat_pos[2] * sun_pos[1], sat_pos[2] * sun_pos[0] - sat_pos[0] * sun_pos[2],
             sat_pos[0] * sun_pos[1] - sat_pos[1] * sun_pos[0])
    sep = atan2(sqrt(cross[0] * cross[0] + cross[1] * cross[1] + cross[2] * cross[2]),
                -(sat_pos[0] * to_sun[0] + sat_pos[1] * to_sun[1] + sat_pos[2] * to_sun[2]))
    if sep > theta_body + theta_sun:
        return EclipseInfo("Sunlit", 0.0)
    if sep < theta_body - theta_sun and theta_body > theta_sun:
        return EclipseInfo("Umbra", 1.0)
    if sep < theta_sun - theta_body and theta_sun > theta_body:
        return EclipseInfo("Penumbra", powi(theta_body / theta_sun, 2))
    return EclipseInfo("Penumbra", overlap_fraction(sep, theta_body, theta_sun))


def overlap_fraction(sep, r1, r2):
    if sep >= r1 + r2:
        return 0.0
    if sep <= abs_(r1 - r2):
        return powi(min_(r1, r2), 2) / powi(r2, 2)
    if not r2 > 0.0:                                             # only for a separation that is a NaN
        return 0.0
    d = sep                                                      # the triangle of the centres and a crossing point
    k = sqrt((r1 + r2 + d) * (r1 + r2 - d) * (d + r1 - r2) * (d - r1 + r2))                  # four times its area (Heron)
    m = (r1 - r2) * (r1 + r2)
    a1 = atan2(k, d * d + m)
    a2 = atan2(k, d * d - m)
    ratio = r1 / r2                                              # each segment is r²(a − sin a cos a) = r²(2a − sin 2a)/2
    return clamp((ratio * ratio * kepler.x_minus_sin(2.0 * a1) + kepler.x_minus_sin(2.0 * a2)) / TAU, 0.0, 1.0)
