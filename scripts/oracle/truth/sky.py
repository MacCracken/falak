"""Frames, time, the sky and shadows, from the published polynomials and series taken exactly, and from geometry."""
import functools
from fractions import Fraction as Q

import constants as K
import published as P

from . import motion
from . import real as T
from .forces import deg, exact
from .motion import X, rx, ry, rz
from .real import Real, acos, asin, atan2, cos, cross, dot, floor, hypot, mod, norm, pi, sin, sqrt, tau


@functools.cache
def num(where):
    """The port's numbers of a table as exact decimals (constants.py)."""
    t = next(t for t in K.tables() if t.where.split(" ", 1)[1] == where)
    return t.want + t.added


@functools.cache
def published(reader):
    """A published source's numbers (published.py), read once."""
    return getattr(P, reader)()


def series(coeffs, t):
    total = Real(0)
    for k, c in enumerate(coeffs):
        total = total + Real(Q(c)) * t ** k
    return total


def arcsec(x):
    return x * pi() / (180 * 3600)


def century(jd):
    return (Real(jd) - 2451545) / 36525


# ── rotations ───────────────────────────────────────────────────────────────────────────────────────────────────────

def perifocal_to_eci(p, q, w, raan, i, argp):
    return motion.from_perifocal(X(p, q, w), *X(raan, i, argp))


def eci_to_perifocal(x, y, z, raan, i, argp):
    raan, i, argp = X(raan, i, argp)
    return rz(-argp, rx(-i, rz(-raan, X(x, y, z))))


def turn_z(x, y, z, angle, sign):
    return rz(sign * Real(angle), X(x, y, z))


def _p03(jd):
    c, t = published("erfa_p06e"), century(jd)
    return [arcsec(series(c[k], t)) for k in ("zeta", "theta", "z")]


def precession_angles(jd):
    return _p03(jd)


def precess(x, y, z, jd, back):
    """P = R₃(−z) R₂(θ) R₃(−ζ), the frame rotations of the IERS Conventions; a frame rotation by a turns the vector by −a."""
    zeta, theta, zed = _p03(jd)
    v = X(x, y, z)
    return rz(-zeta, ry(theta, rz(-zed, v))) if back else rz(zed, ry(-theta, rz(zeta, v)))


def _nutation(jd, terms):
    t = century(jd)
    args = [arcsec(series(a[:4], t)) + tau() * Real(Q(a[4])) * t for a in published("erfa_nut80_arguments")]
    psi, eps = Real(0), Real(0)
    for row in terms:
        a = sum((int(k) * x for k, x in zip(row[1:5], args[1:])), int(row[0]) * args[0])
        psi = psi + (Real(Q(row[5])) + Real(Q(row[6])) * t) * sin(a)
        eps = eps + (Real(Q(row[7])) + Real(Q(row[8])) * t) * cos(a)
    return arcsec(psi) / 10000, arcsec(eps) / 10000


def nutation(jd, full):
    rows = published("erfa_nut80_terms")
    return list(_nutation(jd, rows if full else sorted(rows, key=lambda r: -abs(float(r[5])))[:9]))


def mean_obliquity(jd):
    return arcsec(series(published("erfa_obl06"), century(jd)))


def true_obliquity(jd):
    """ε_A + Δε with the whole series: the obliquity the documentation names, and not the nine terms' error."""
    return mean_obliquity(jd) + nutation(jd, True)[1]


def equation_of_equinoxes(jd):
    return nutation(jd, True)[0] * cos(mean_obliquity(jd))


# ── the ellipsoid ───────────────────────────────────────────────────────────────────────────────────────────────────

def ecef_to_geodetic(x, y, z):
    """The foot of the normal: tan φ = (z + e²N sin φ)/p by fixed point, then h along the normal."""
    x, y, z = X(x, y, z)
    a, e2 = exact("WGS84_A"), exact("WGS84_E2")
    p = hypot(x, y)
    phi = atan2(z, p * (1 - e2))
    for _ in range(400):
        s = sin(phi)
        nxt = atan2(z + e2 * a / sqrt(1 - e2 * s * s) * s, p)
        done = abs(nxt - phi) <= Real(Q(1, 2 ** (T.PREC - 30)))
        phi = nxt
        if done:
            break
    else:
        raise ArithmeticError("geodetic latitude: no convergence")
    s = sin(phi)
    return [phi, atan2(y, x), p * cos(phi) + z * s - a * sqrt(1 - e2 * s * s)]


def geodetic_to_ecef(lat, lon, alt):
    lat, lon, alt = X(lat, lon, alt)
    a, e2 = exact("WGS84_A"), exact("WGS84_E2")
    n = a / sqrt(1 - e2 * sin(lat) ** 2)
    return [(n + alt) * cos(lat) * cos(lon), (n + alt) * cos(lat) * sin(lon), (n * (1 - e2) + alt) * sin(lat)]


# ── time ────────────────────────────────────────────────────────────────────────────────────────────────────────────

def julian_date(year, month, day):
    """The day count of the Gregorian calendar from 1582-10-15 on, and of the Julian one before, in whole numbers."""
    day = Real(day)
    whole = int(float(floor(day)))
    a = (14 - month) // 12
    y, m = year + 4800 - a, month + 12 * a - 3
    n = whole + (153 * m + 2) // 5 + 365 * y + y // 4
    n += y // 400 - y // 100 - 32045 if (year, month, whole) >= (1582, 10, 15) else -32083
    return Real(Q(2 * n - 1, 2)) + (day - whole)


def calendar_date(jd):
    """(year, month, day) of a Julian date: the day count turned back in whole numbers, by searching the year and the month."""
    t = Real(jd) + Real(Q(1, 2))
    n = int(float(floor(t)))
    year = int((n - 1721058) // 365.25) + 1

    def start(y, m):
        """The day number of a month's first day; October 1582 begins in the Julian calendar."""
        return int(float(julian_date(y, m, 1.0) + Real(Q(1, 2))))
    while start(year, 1) > n:
        year -= 1
    month = max(m for m in range(1, 13) if start(year, m) <= n)
    day = t - start(year, month) + 1
    return [year, month, day + 10 if (year, month) == (1582, 10) and n >= 2299161 else day]


def linear(x, offset, scale):
    """(x + offset) · scale, the shifts between date scales."""
    return (Real(x) + Real(Q(offset))) * Real(Q(scale))


def gmst(jd):
    """The IAU 1982 definition at this UT1: the polynomial in the whole interval from J2000, plus the time since noon."""
    t = century(jd)
    sec = series([Q(c) for c in published("erfa_gmst82")], t) + (Real(jd) - Real(Q(1, 2)) - floor(Real(jd) - Real(Q(1, 2)))) * 86400
    return sec / 86400 * tau()


# ── the sky ─────────────────────────────────────────────────────────────────────────────────────────────────────────

def planetary_position(k, jd):
    """Table 1's elements at the date, and the two-body position they give, referred to the J2000 ecliptic."""
    c, t = num("planetary_position")[12 * k:12 * k + 12], century(jd)
    a, e, i, lon, peri, node = (Real(c[2 * j]) + Real(c[2 * j + 1]) * t for j in range(6))
    i, lon, peri, node = (x * pi() / 180 for x in (i, lon, peri, node))
    x = motion.eccentric_from_mean(lon - peri, e)
    v = motion.from_perifocal([a * (cos(x) - e), a * sqrt(1 - e * e) * sin(x), Real(0)], node, i, peri - node)
    return spherical(v)


def spherical(v):
    return [atan2(v[1], v[0]), atan2(v[2], hypot(v[0], v[1])), norm(v)]


def from_spherical(lon, lat, r, scale):
    lon, lat, r = X(lon, lat, r)
    return [r * scale * cos(lat) * cos(lon), r * scale * cos(lat) * sin(lon), r * scale * sin(lat)]


def lunar_position(jd):
    c, t = [Real(x) for x in num("lunar_position")], century(jd)
    lp, mp, ms, d, f = (deg_(T.held(c[2 * k] + c[2 * k + 1] * t)) for k in range(5))
    lon = (c[10] * sin(mp) + c[11] * sin(2 * d - mp) + c[12] * sin(2 * d) + c[13] * sin(2 * mp) + c[14] * sin(ms) + c[15] * sin(2 * f))
    lat = c[16] * sin(f) + c[17] * sin(mp + f) + c[18] * sin(mp - f)
    r = (c[19] + c[20] * cos(mp) + c[21] * cos(2 * d - mp) + c[22] * cos(2 * d) + c[23] * cos(2 * mp) + c[24] * cos(2 * d - 2 * mp))
    return [lp + deg_(lon), deg_(lat), r]


def deg_(x):
    return x * pi() / 180


def rise_transit_set(jd, ra, dec, lat, lon, h0):
    """(rise, transit, set) as days after jd, from cos H₀ and the sidereal time at jd; None where there is none."""
    ra, dec, lat, lon, h0 = X(ra, dec, lat, lon, h0)
    ratio = Real(Q(published("iers")["k"]))
    s0 = (ra - lon - gmst(jd)) / tau()

    def day(s):
        return mod(s, Real(1)) / ratio
    d = cos(lat) * cos(dec)
    up = sin(h0) - sin(lat) * sin(dec)
    if up < -d:
        return [None, day(s0), None]
    if up > d:
        return [None, None, None]
    half = acos(up / d) / tau()
    return [day(s0 - half), day(s0), day(s0 + half)]


# ── shadows ─────────────────────────────────────────────────────────────────────────────────────────────────────────

def eclipse_cylindrical(x, y, z, sx, sy, sz, body):
    r, s = X(x, y, z), X(sx, sy, sz)
    if dot(r, s) > 0:
        return "Sunlit", Real(0)
    return ("Umbra", Real(1)) if norm(cross(r, s)) / norm(s) < Real(body) else ("Sunlit", Real(0))


def eclipse_conical(x, y, z, sx, sy, sz, body, sun):
    """The apparent discs' radii and separation, and the part of the Sun's disc that their overlap covers."""
    r, s = X(x, y, z), X(sx, sy, sz)
    d = [a - b for a, b in zip(s, r)]
    one = Real(1)
    if norm(r) >= norm(d):                                        # the body is behind the Sun, not before it
        return "Sunlit", Real(0)
    rb, rs = asin(min(Real(body) / norm(r), one)), asin(min(Real(sun) / norm(d), one))
    sep = atan2(norm(cross(r, d)), -dot(r, d))
    if sep > rb + rs:
        return "Sunlit", Real(0)
    if sep < rb - rs:
        return "Umbra", one
    if sep < rs - rb:
        return "Penumbra", (rb / rs) ** 2
    a1 = acos((sep ** 2 + rb ** 2 - rs ** 2) / (2 * sep * rb))
    a2 = acos((sep ** 2 + rs ** 2 - rb ** 2) / (2 * sep * rs))
    return "Penumbra", (rb ** 2 * (a1 - sin(a1) * cos(a1)) + rs ** 2 * (a2 - sin(a2) * cos(a2))) / (pi() * rs ** 2)
