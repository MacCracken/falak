"""Probe P8: the simplified models, and every accuracy 1.1.0's documentation states, against JPL and ERFA (port plan §5).

    python3 -I -B scripts/probes/p8_models.py .

D4: a model 1.1.0 documents as simplified ports as it is if it meets its own claim. This measures each claim:

- `planetary_position` (JPL Table 1) against DE441 through Horizons, every 7 days of 1800–2050, and ERFA's plan94 beside it;
- `lunar_position` (Meeus, truncated) against DE441, every day of 1950–2050, with 1.1.0's numbers and P3's;
- `nutation` (9 terms) against the full IAU 1980 series (ERFA nut80), every day of 1950–2050;
- the remarks: Earth is the barycentre ≈ 4700 km away, precession moves an unprecessed point 0.35° (39 km) by 2025,
  of-date longitudes run 1.397° a century ahead, and one refinement brings a sunrise "within a few seconds";
- the formulas P3 compares by their numbers, now by their values: GMST (gmst82), the obliquity (obl06), and the calendar on
  every day of 14,712 years against whole-number arithmetic and ERFA;
- the port's own functions of time and frames, by the model that it equals bit for bit, against ERFA's: sidereal time, the
  obliquity, the precession matrix, the 106-term nutation, the equation of the equinoxes and the ellipsoid (M3).

It exits 1 if a claim fails that holds today: a planet's rms over JPL's nominal error in longitude, latitude or distance,
the Moon past 1° or 0.5°, or past 1000 km with the two distance terms P8 found it needs, the nutation past 0.2″ or 0.1″, a
refined sunrise past 3 s, a wrong calendar day, a function of the port past ten times what it differs from ERFA's today.

The models here are 1.1.0's formulas in Python binary64 as its text writes them: a measurement at arcsecond level, not the
bits gate. Run where published.py --fetch has been; it builds ERFA with gcc.
"""
import functools
import math
import os
import random
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
sys.path.insert(0, str(ROOT / "scripts" / "oracle"))
import constants as K  # noqa: E402
import erfa_ref as E  # noqa: E402
import published as P  # noqa: E402
from model import ephemeris, frame  # noqa: E402

TAU, ARCSEC = 2 * math.pi, 180 * 3600 / math.pi
AU_KM = 149597870.7
EPS76 = 84381.448 / ARCSEC                      # the J2000 ecliptic of Horizons and of plan94
PLANETS = ("Mercury", "Venus", "EM Bary", "Mars", "Jupiter", "Saturn")
FILES = ("mercury", "venus", "emb", "mars", "jupiter", "saturn")


def rx(a, v):
    c, s = math.cos(a), math.sin(a)
    return (v[0], c * v[1] + s * v[2], -s * v[1] + c * v[2])


def mul(m, v):
    return tuple(sum(m[r][k] * v[k] for k in range(3)) for r in range(3))


def sph(v):
    r = math.sqrt(v[0] ** 2 + v[1] ** 2 + v[2] ** 2)
    return math.atan2(v[1], v[0]), math.asin(v[2] / r), r


def centuries(jd):
    return (jd - 2451545.0) / 36525.0


# ── 1.1.0's simplified models, as ephemeris.rs and frame.rs write them ────────────────────────────────────────────────

def planetary_position(el, jd):
    t = centuries(jd)
    at = [x + r * t for x, r in el]
    a, ecc, incl, node = at[0], at[1], math.radians(at[2]), math.radians(at[5])
    arg_peri = math.radians(at[4]) - node
    m = math.radians(at[3] - at[4])
    ea = m                                                        # Kepler's equation to convergence (e < 0.21)
    for _ in range(50):
        step = (ea - ecc * math.sin(ea) - m) / (1 - ecc * math.cos(ea))
        ea -= step
        if abs(step) < 1e-15:
            break
    xp, yp = a * (math.cos(ea) - ecc), a * math.sqrt(1 - ecc * ecc) * math.sin(ea)
    sw, cw, so, co, si, ci = (f(x) for x in (arg_peri, node, incl) for f in (math.sin, math.cos))
    return ((cw * co - sw * so * ci) * xp + (-sw * co - cw * so * ci) * yp,
            (cw * so + sw * co * ci) * xp + (-sw * so + cw * co * ci) * yp, sw * si * xp + cw * si * yp)


# 1.1.0's lunar_position, and the Meeus distance terms it leaves out, largest first (km).
MORE_DISTANCE = [((0, 0, 2, 0), -569.925), ((2, 0, -2, 0), 246.158), ((2, -1, 0, 0), -204.586), ((2, 0, 1, 0), -170.733),
                 ((2, -1, -1, 0), -152.138), ((0, 1, -1, 0), -129.620), ((1, 0, 0, 0), 108.743), ((0, 1, 1, 0), 104.755)]


def lunar_position(jd, rate=481267.8813436, sun=0.186, extra=0):
    t = centuries(jd)
    lp = 218.3164477 + rate * t
    mm, ms, d, f = (math.radians(c + r * t) for c, r in ((134.9633964, 477198.8675055), (357.5291092, 35999.0502909),
                                                          (297.8501921, 445267.1114034), (93.2720950, 483202.0175233)))
    lon = (6.289 * math.sin(mm) + 1.274 * math.sin(2 * d - mm) + 0.658 * math.sin(2 * d) + 0.214 * math.sin(2 * mm)
           - sun * math.sin(ms) - 0.114 * math.sin(2 * f))
    lat = 5.128 * math.sin(f) + 0.281 * math.sin(mm + f) + 0.278 * math.sin(mm - f)
    dist = 385000.56 - 20905.36 * math.cos(mm) - 3699.11 * math.cos(2 * d - mm) - 2955.97 * math.cos(2 * d)
    for (kd, km, kmm, kf), c in MORE_DISTANCE[:extra]:
        dist += c * math.cos(kd * d + km * ms + kmm * mm + kf * f)
    return math.radians(lp + lon), math.radians(lat), dist


ARGS = [(485866.733, 715922.633, 31.310, 0.064, 1325.0), (1287099.804, 1292581.224, -0.577, -0.012, 99.0),
        (335778.877, 295263.137, -13.257, 0.011, 1342.0), (1072261.307, 1105601.328, -6.891, 0.019, 1236.0),
        (450160.280, -482890.539, 7.455, 0.008, -5.0)]


@functools.cache
def nine_terms():
    terms = [tuple(map(float, r)) for r in P.erfa_nut80_terms()]
    return sorted(terms, key=lambda r: -abs(r[5]))[:9]


def nutation9(jd):
    t = centuries(jd)
    arg = [(c0 + (c1 + (c2 + c3 * t) * t) * t) / ARCSEC + ((n * t) % 1.0) * TAU for c0, c1, c2, c3, n in ARGS]
    dpsi = deps = 0.0
    for *mult, sp, spt, ce, cet in nine_terms():
        a = sum(k * x for k, x in zip(mult, arg))
        dpsi += (sp + spt * t) * math.sin(a)
        deps += (ce + cet * t) * math.cos(a)
    return dpsi * 1e-4, deps * 1e-4                               # arcseconds


def gmst_falak(jd):
    """ephemeris.rs's gmst, exactly, on the binary64 Julian date it is given: its formula, not its rounding."""
    jd = Q(jd)
    jd_0h = Q(math.floor(jd + Q(1, 2))) - Q(1, 2)
    t0 = (jd_0h - 2451545) / 36525
    sec = Q("24110.54841") + Q("8640184.812866") * t0 + Q("0.093104") * t0 ** 2 - Q("6.2e-6") * t0 ** 3
    return sec + (jd - jd_0h) * 86400 * Q("1.002737909350795")


def gmst_iau1982(jd):
    """The IAU 1982 definition at the same instant: the polynomial in the full UT1, as Aoki et al. and gmst82 have it."""
    jd = Q(jd)
    t = (jd - 2451545) / 36525
    return Q("24110.54841") - 43200 + Q("8640184.812866") * t + Q("0.093104") * t ** 2 - Q("6.2e-6") * t ** 3 + (jd % 1) * 86400


# ── the jobs ────────────────────────────────────────────────────────────────────────────────────────────────────────

def job_planet(k):
    el = [[float(x) for x in pair] for pair in P.jpl_table1()[PLANETS[k]]]
    worst, at, sq, ref = [0.0] * 3, [0.0] * 3, [0.0] * 3, [0.0] * 3
    rows = P.horizons(FILES[k])
    for jd, x, y, z in rows:
        mine, truth = sph(planetary_position(el, jd)), sph((x, y, z))
        plan = sph(rx(EPS76, E.plan94(jd, k + 1)))
        for out, other in ((worst, truth), (ref, None)):
            if other is None:
                d = (abs(math.remainder(plan[0] - truth[0], TAU)) * ARCSEC, abs(plan[1] - truth[1]) * ARCSEC,
                     abs(plan[2] - truth[2]) * AU_KM / 1000)
                ref[:] = [max(a, b) for a, b in zip(ref, d)]
                continue
            d = (abs(math.remainder(mine[0] - truth[0], TAU)) * ARCSEC, abs(mine[1] - truth[1]) * ARCSEC,
                 abs(mine[2] - truth[2]) * AU_KM / 1000)
            for j in range(3):
                sq[j] += d[j] ** 2
                if d[j] > worst[j]:
                    worst[j], at[j] = d[j], 2000 + (jd - 2451545.0) / 365.25
    rms = [math.sqrt(s / len(rows)) for s in sq]
    return "planet", PLANETS[k], worst, rms, at, ref, tuple(map(int, P.jpl_errors()[PLANETS[k]]))


def moon_of_date(jd, v):
    """DE441's geocentric Moon (J2000 ecliptic, km) in the mean ecliptic and equinox of date."""
    return sph(mul(E.matrix("eraEcm06", jd), rx(-EPS76, v)))


MOONS = [(481267.8813436, 0.186, 0)] + [(481267.88123421, 0.185, k) for k in range(5)]


def moon_errors(days):
    """For each variant of lunar_position over [(jd, truth)]: the worst errors, the sums of squares, days past 1000 km."""
    out = [[[0.0] * 3, [0.0] * 3, 0] for _ in MOONS]
    n = 0
    for jd, truth in days:
        n += 1
        for acc, v in zip(out, MOONS):
            mine = lunar_position(jd, *v)
            d = (abs(math.degrees(math.remainder(mine[0] - truth[0], TAU))), abs(math.degrees(mine[1] - truth[1])),
                 abs(mine[2] - truth[2]))
            acc[0] = [max(x, y) for x, y in zip(acc[0], d)]
            acc[1] = [x + y * y for x, y in zip(acc[1], d)]
            acc[2] += d[2] > 1000.0
    return n, out


def job_moon(part):
    """One of MOON_PARTS parts of the days: DE441 over 1950–2050, or moon98 every 10 hours over 1800–2200."""
    against, k = part
    if against == "DE441":
        rows = P.horizons("moon")[k::MOON_PARTS]
        return "moon", against, *moon_errors((jd, moon_of_date(jd, (x, y, z))) for jd, x, y, z in rows)
    start, step = 2451545.0 - 200 * 365.25, 10 / 24
    return "moon", against, *moon_errors((jd, sph(mul(E.matrix("eraEcm06", jd), tuple(c * AU_KM for c in E.moon98(jd)))))
                                         for jd in (start + step * j for j in range(k, int(400 * 365.25 / step), MOON_PARTS)))


MOON_PARTS = 6


def job_nutation(span):
    worst = [0.0, 0.0]
    days = int((span[1] - span[0]) * 365.25)
    for k in range(days + 1):
        jd = 2451545.0 + (span[0] - 2000) * 365.25 + k
        mine, full = nutation9(jd), E.nut80(jd)
        worst = [max(worst[0], abs(mine[0] - full[0] * ARCSEC)), max(worst[1], abs(mine[1] - full[1] * ARCSEC))]
    return "nutation", span, worst


def job_calendar(years):
    """calendar_to_jd and jd_to_calendar on every day of the years, against the day count of each calendar in integers."""
    bad, n, erfa_bad = [], 0, 0
    for y in range(*years):
        for m in range(1, 13):
            for d in range(1, 32):
                a = (14 - m) // 12
                yy, mm = y + 4800 - a, m + 12 * a - 3
                greg = (y, m, d) >= (1582, 10, 15)
                if greg:
                    jdn = d + (153 * mm + 2) // 5 + 365 * yy + yy // 4 - yy // 100 + yy // 400 - 32045
                    dim = [31, 29 if (y % 4 == 0 and y % 100 != 0) or y % 400 == 0 else 28] + [31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
                else:
                    jdn = d + (153 * mm + 2) // 5 + 365 * yy + yy // 4 - 32083
                    dim = [31, 29 if y % 4 == 0 else 28] + [31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
                if d > dim[m - 1] or (y, m) == (1582, 10) and 4 < d < 15:
                    continue
                n += 1
                yf, mf = (y - 1.0, m + 12.0) if m <= 2 else (float(y), float(m))
                b = 2.0 - math.floor(yf / 100.0) + math.floor(math.floor(yf / 100.0) / 4.0) if greg else 0.0
                jd = math.floor(365.25 * (yf + 4716.0)) + math.floor(30.6001 * (mf + 1.0)) + d + b - 1524.5
                back = jd_to_calendar(jd)
                if jd != jdn - 0.5 or back != (y, m, float(d)):
                    bad.append((y, m, d, jd, jdn - 0.5, back))
                if greg and y >= -4799:
                    status, got = E.cal2jd(y, m, d)
                    erfa_bad += status != 0 or got != jdn - 0.5
    return "calendar", years, n, bad[:5], len(bad), erfa_bad


def jd_to_calendar(jd):
    jd = jd + 0.5
    z = math.floor(jd)
    f = jd - z
    if z < 2299161.0:
        a = z
    else:
        alpha = math.floor((z - 1867216.25) / 36524.25)
        a = z + 1.0 + alpha - math.floor(alpha / 4.0)
    b = a + 1524.0
    c = math.floor((b - 122.1) / 365.25)
    d = math.floor(365.25 * c)
    e = math.floor((b - d) / 30.6001)
    day = b - d - math.floor(30.6001 * e) + f
    month = e - 1.0 if e < 14.0 else e - 13.0
    year = c - 4716.0 if month > 2.0 else c - 4715.0
    return int(year), int(month), day


def job_sunrise(seed):
    """rise_transit_set for the Sun from its place at 0h, then once more from its place at that answer, against the root."""
    rng, errs = random.Random(seed), []
    for _ in range(400):
        jd0 = 2433282.5 + rng.randrange(36525)
        lat, lon = math.radians(rng.uniform(-60, 60)), math.radians(rng.uniform(-180, 180))
        h0 = math.radians(-0.8333)

        def radec(jd):
            e = E.epv00(jd)
            v = mul(E.matrix("eraPmat06", jd), (-e[0], -e[1], -e[2]))
            return math.atan2(v[1], v[0]) % TAU, math.asin(v[2] / math.sqrt(sum(c * c for c in v)))

        def gmst(jd):
            jd_0h = math.floor(jd + 0.5) - 0.5
            t0 = centuries(jd_0h)
            sec = 24110.54841 + 8640184.812866 * t0 + 0.093104 * t0 * t0 - 6.2e-6 * t0 ** 3 + (jd - jd_0h) * 86400 * 1.002737909350795
            return sec / 86400 % 1.0 * TAU

        def events(ra, dec):
            cos_h0 = (math.sin(h0) - math.sin(lat) * math.sin(dec)) / (math.cos(lat) * math.cos(dec))
            if abs(cos_h0) > 1:
                return None
            s0 = (ra - lon - gmst(jd0)) / TAU
            half = math.acos(cos_h0) / TAU
            return [jd0 + ((s0 + k * half) % 1.0) / 1.002737909350795 for k in (-1, 1)]

        def altitude(jd):
            ra, dec = radec(jd)
            ha = gmst(jd) + lon - ra
            return math.sin(lat) * math.sin(dec) + math.cos(lat) * math.cos(dec) * math.cos(ha) - math.sin(h0)

        first = events(*radec(jd0))
        if first is None:
            continue
        for k in range(2):
            again = events(*radec(first[k]))
            if again is None:
                continue
            t = again[k]
            crossed = abs(t - first[k]) > 0.5                     # it was the last one before 0h: now it is the next day's
            if crossed:
                third = events(*radec(t))
                t = third[k] if third else t
            lo, hi = t - 0.02, t + 0.02                           # the root beside it: rising or setting, as the event is
            if altitude(lo) * altitude(hi) > 0:
                continue
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                lo, hi = (mid, hi) if altitude(lo) * altitude(mid) > 0 else (lo, mid)
            errs.append((abs(t - 0.5 * (lo + hi)) * 86400, crossed, abs(again[k] - 0.5 * (lo + hi)) * 86400))
    return "sunrise", seed, errs


def job_remarks(_):
    out = {}
    moon = P.horizons("moon")
    emrat = float(Q(P.de440()["EMRAT"]))
    out["EMB from the Earth's centre (km), mean and range"] = (
        sum(math.sqrt(x * x + y * y + z * z) for _, x, y, z in moon) / len(moon) / (1 + emrat),
        min(math.sqrt(x * x + y * y + z * z) for _, x, y, z in moon) / (1 + emrat),
        max(math.sqrt(x * x + y * y + z * z) for _, x, y, z in moon) / (1 + emrat))
    worst = 0.0
    for jd in (2460676.5, 2460676.5 + 182, 2461040.5):             # 2025: its first, middle and last day
        m = E.matrix("eraPmat06", jd)
        for k in range(200):
            v = (math.cos(k), math.sin(k) * math.cos(3 * k), math.sin(k) * math.sin(3 * k))
            w = mul(m, v)
            worst = max(worst, math.acos(min(1.0, sum(a * b for a, b in zip(v, w)) / math.sqrt(sum(a * a for a in w)))))
    out["precession J2000 to 2025: largest angle (deg), at the surface (km)"] = (math.degrees(worst), worst * 6378.137)
    jd = 2451545.0 + 36525.0
    v = mul(E.matrix("eraEcm06", jd), rx(-EPS76, (1.0, 0.0, 0.0)))
    out["of-date longitude of the J2000 equinox after a century (deg)"] = math.degrees(math.atan2(v[1], v[0]))
    def apart(a, b):
        return float((a - b + 43200) % 86400 - 43200) * 1e6
    out["GMST just before 24h UT: 1.1.0's formula less IAU 1982 at T = -10, -2, 0, 1, 10 (µs)"] = [
        apart(gmst_falak(jd), gmst_iau1982(jd)) for jd in (2451545.4999 + 36525 * c for c in (-10, -2, 0, 1, 10))]
    out["GMST: gmst82 less the same definition, at T = -2, 0, 1 (µs)"] = [
        apart(Q(E.gmst82(2451545.0 + 36525 * c, 0.25) / TAU * 86400), gmst_iau1982(2451545.25 + 36525 * c)) for c in (-2, 0, 1)]
    t = [-10, -5, -1, 1, 5, 10]
    out["obliquity: 1.1.0 less obl06 (arcsec) at T = " + str(t)] = [
        ((84381.406 - 46.836769 * c - 0.0001831 * c * c + 0.0020034 * c ** 3) / ARCSEC - E.obl06(2451545.0 + 36525 * c)) * ARCSEC
        for c in t]
    return "remarks", out


def angle(v, w):
    """Between two vectors: by the cross product, which keeps the digits of a small one."""
    c = (v[1] * w[2] - v[2] * w[1], v[2] * w[0] - v[0] * w[2], v[0] * w[1] - v[1] * w[0])
    return math.atan2(math.sqrt(sum(x * x for x in c)), sum(a * b for a, b in zip(v, w)))


def job_port(_):
    """[(what, the largest difference from ERFA, the limit it is held to, its unit)] for the port's functions of time and frames, over 1800–2200."""
    r, worst = random.Random(8), {}

    def see(what, x):
        worst[what] = max(worst.get(what, 0.0), abs(x))
    bias = E.matrix("eraPmat06", 2451545.0)                         # ERFA's precession matrix starts from the GCRS: its value at J2000.0 is the bias
    unbias = [[bias[k][j] for k in range(3)] for j in range(3)]
    for _ in range(4000):
        jd = r.uniform(2378496.5, 2524593.5)
        see("gmst", math.remainder(ephemeris.gmst(jd) - E.gmst82(math.floor(jd - 0.5) + 0.5, jd - (math.floor(jd - 0.5) + 0.5)), TAU) * 86400 / TAU * 1e6)
        see("obliquity", (frame.mean_obliquity(jd) - E.obl06(jd)) * ARCSEC)
        mine, full = frame.nutation_iau1980(jd), E.nut80(jd)
        see("nutation", max(abs(a - b) for a, b in zip(mine, full)) * ARCSEC)
        om = frame.iau1980_fundamental_arguments((jd - 2451545.0) / 36525.0)[4]
        terms = (0.00264 * math.sin(om) + 0.000063 * math.sin(2 * om)) / ARCSEC
        see("equinoxes", (frame.equation_of_equinoxes(jd) - E.eqeq94(jd)) * ARCSEC)
        see("equinoxes with the 1994 terms", (frame.equation_of_equinoxes(jd) + terms - E.eqeq94(jd)) * ARCSEC)
        v = [r.gauss(0, 1) for _ in range(3)]
        see("precession", angle(frame.precess_j2000_to_date(v, jd), mul(E.matrix("eraPmat06", jd), mul(unbias, v))) * ARCSEC)
        lat, lon, h = math.asin(r.uniform(-1, 1)), r.uniform(-math.pi, math.pi), r.choice((r.uniform(-1e4, 1e5), 10 ** r.uniform(5, 9)))
        if r.random() < 0.3:
            lat = math.copysign(math.pi / 2 - 10 ** r.uniform(-9, -1), lat)
        xyz = E.gd2gc(lat, lon, h)
        see("to ECEF", math.dist(frame.geodetic_to_ecef(frame.Geodetic(lat, lon, h)), xyz) / math.hypot(*xyz) * 1e16)
        mine, theirs = frame.ecef_to_geodetic(xyz), E.gc2gd(xyz)
        see("latitude", (mine[0] - theirs[0]) * ARCSEC)
        see("latitude, the port's", (mine[0] - lat) * ARCSEC)
        see("latitude, ERFA's", (theirs[0] - lat) * ARCSEC)
        see("altitude", (mine[2] - theirs[2]) / math.hypot(*xyz) * 1e16)
    return "port", worst


PORT = [("gmst", "gmst against gmst82 (µs), whose rate within the day grows with the century", 100.0),
        ("obliquity", "mean_obliquity against obl06 (″)", 1e-10),
        ("precession", "precess_j2000_to_date against pmat06 without its bias (″)", 1e-5),
        ("nutation", "nutation_iau1980 against nut80 (″)", 1e-12),
        ("equinoxes", "equation_of_equinoxes against eqeq94 (″)", 0.01),
        ("equinoxes with the 1994 terms", "... with the two terms that the IAU added in 1994 (″)", 3e-5),
        ("to ECEF", "geodetic_to_ecef against gd2gc (1e-16 of the distance)", 30.0),
        ("altitude", "ecef_to_geodetic against gc2gd: altitude (1e-16 of the distance)", 50.0),
        ("latitude", "... latitude (″)", 5e-5),
        ("latitude, the port's", "... the port's from the one put in (″)", 1e-8),
        ("latitude, ERFA's", "... and ERFA's (″)", 5e-5)]


def main():
    E.build()
    with ProcessPoolExecutor(max(2, min(14, (os.cpu_count() or 4) - 2))) as pool:
        jobs = [pool.submit(job_planet, k) for k in range(6)]
        jobs += [pool.submit(job_moon, (r, k)) for r in ("DE441", "moon98") for k in range(MOON_PARTS)]
        jobs += [pool.submit(job_nutation, s) for s in ((1950, 2050), (1800, 2200))]
        jobs += [pool.submit(job_calendar, (y, min(y + 1226, 10000))) for y in range(-4712, 10000, 1226)]
        jobs += [pool.submit(job_sunrise, s) for s in range(12)] + [pool.submit(job_remarks, 0), pool.submit(job_port, 0)]
        results = [j.result() for j in jobs]
    ok = True
    print("planetary_position against DE441, every 7 days of 1800–2050 (″, ″, 1000 km); JPL's nominal errors; plan94 against DE441")
    for _, name, worst, rms, at, ref, claim in (r for r in results if r[0] == "planet"):
        print(f"  {name:8} worst {worst[0]:6.1f} {worst[1]:5.1f} {worst[2]:7.1f}   rms {rms[0]:6.1f} {rms[1]:5.1f} {rms[2]:7.1f}   "
              f"nominal {claim[0]:4} {claim[1]:3} {claim[2]:5}   worst in {at[0]:.0f}   plan94 {ref[0]:4.1f} {ref[1]:4.1f} {ref[2]:6.1f}")
        ok &= all(r <= c for r, c in zip(rms, claim))
    for against, what in (("DE441", "every day of 1950–2050"), ("moon98", "every 10 hours of 1800–2200")):
        parts = [r for r in results if r[0] == "moon" and r[1] == against]
        n = sum(r[2] for r in parts)
        print(f"lunar_position against {against}, {what}, of date (deg, deg, km); claimed ~1°, ~0.5°, ~1000 km")
        for k, (rate, sun, extra) in enumerate(MOONS):
            worst = [max(r[3][k][0][j] for r in parts) for j in range(3)]
            rms = [math.sqrt(sum(r[3][k][1][j] for r in parts) / n) for j in range(3)]
            print(f"  L′ rate {rate:<16} sun {sun}  +{extra} distance terms: worst {worst[0]:.3f} {worst[1]:.3f} {worst[2]:6.0f}   "
                  f"rms {rms[0]:.3f} {rms[1]:.3f} {rms[2]:4.0f}   {100 * sum(r[3][k][2] for r in parts) / n:4.1f} % of them past 1000 km")
            ok &= worst[0] < 1.0 and worst[1] < 0.5 and (extra < 2 or worst[2] < 1000.0)
    for _, span, worst in (r for r in results if r[0] == "nutation"):
        print(f"nutation (9 terms) against nut80, {span[0]}–{span[1]}: Δψ {worst[0]:.3f}″, Δε {worst[1]:.3f}″ (claimed 0.2″ and 0.1″ "
              "over 1950–2050)")
        ok &= worst[0] < 0.2 and worst[1] < 0.1
    cal = [r for r in results if r[0] == "calendar"]
    days, wrong, erfa_wrong = sum(r[2] for r in cal), sum(r[4] for r in cal), sum(r[5] for r in cal)
    print(f"calendar: {days} days of −4712 to 9999 both ways, {wrong} wrong; ERFA cal2jd on the Gregorian ones: {erfa_wrong} differ")
    ok &= wrong == 0 and erfa_wrong == 0
    errs = [e for r in results if r[0] == "sunrise" for e in r[2]]
    plain, crossed = sorted(e[0] for e in errs if not e[1]), [e for e in errs if e[1]]
    print(f"sunrise and sunset after one refinement, {len(errs)} events at |latitude| ≤ 60°, 1950–2050: median "
          f"{plain[len(plain) // 2]:.1f} s, 99 % {plain[int(0.99 * len(plain))]:.1f} s, worst {plain[-1]:.1f} s")
    ok &= plain[-1] < 3.0
    if crossed:
        print(f"  and {len(crossed)} whose refined event crossed the end of the day: worst {max(e[2] for e in crossed):.0f} s, "
              f"or {max(e[0] for e in crossed):.1f} s refined once more")
    for key, value in next(r for r in results if r[0] == "remarks")[1].items():
        print(f"  {key}: " + (", ".join(f"{x:.6g}" for x in value) if isinstance(value, (list, tuple)) else f"{value:.6g}"))
    print("the port's functions against ERFA's, the largest difference at 4,000 times of 1800–2200 and places to 1e9 m")
    worst = next(r for r in results if r[0] == "port")[1]
    for key, what, limit in PORT:
        print(f"  {what}: {worst[key]:.3g}")
        ok &= worst[key] < limit
    print("p8_models: every claim that held still holds" if ok else "p8_models: A CLAIM FAILS")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
