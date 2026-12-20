"""What the truth gate runs: for each function of falak, its arguments, the model's call and the truth's (ADR 008).

A case's arguments are flat: floats are inputs whose half-ulp moves make the input spread; ints, bools and strings are not
moved. `kinds` has one letter an output: r a real, vvv a vector's components, a an angle (compared modulo a turn), s a state that
must be equal, d a time of day (compared modulo a sidereal day); a leading * repeats what follows. `prepare` runs once a row, on the unmoved arguments, and
gives the truth what must not change with them: a branch, or a start beside the root.
"""
import math
from typing import Callable, NamedTuple

from model import bridge, cr3bp, ephemeris, frame, kepler, maneuver, nbody, orbit, perturbation, physics, propagate, soorat, stellar, transfer, v110
from model.num import FalakError

from . import forces as F
from . import motion as M
from . import physics as PH
from . import real as TR
from . import sky as S
from . import stellar as ST
from . import transfers as R

PI, TAU = math.pi, 2 * math.pi
EARTH, SUN, MOON = 3.986004418e14, perturbation.MU_SUN, 4.9028e12
J2, BODY = perturbation.J2_EARTH, perturbation.R_EARTH


class Case(NamedTuple):
    name: str                       # module.function
    sample: Callable                # rng → arguments
    model: Callable                 # the port's formula
    truth: Callable
    kinds: str
    cost: int = 1                   # how much dearer a row is than the usual one
    prepare: Callable = None
    edges: tuple = ()
    old: Callable = None            # 1.1.0's formula, where the port's differs
    exact_prepare: bool = False     # prepare computes with Reals
    e_at: int = None                # where the eccentricity is: an e of exactly 1 is a parabola, a class of its own, and is not moved


# ── arguments ───────────────────────────────────────────────────────────────────────────────────────────────────────

def lg(r, lo, hi):
    return math.exp(r.uniform(math.log(lo), math.log(hi)))


def sgn(r):
    return r.choice((-1.0, 1.0))


def near(r, x, lo=1e-12, hi=0.1):
    return x + sgn(r) * lg(r, lo, hi)


def mu_(r):
    return r.choice((EARTH, EARTH, SUN, MOON, lg(r, 1e9, 1e21)))


def sma(r):
    return lg(r, 1.5e6, 1e12)


def ecc(r):
    return r.choice((r.uniform(0.0, 0.95), r.uniform(0.0, 0.95), 1.0 - lg(r, 1e-9, 0.1), lg(r, 1e-12, 0.1), 0.0))


def ecc_open(r):
    return 1.0 + r.choice((lg(r, 1e-9, 1.0), lg(r, 0.1, 20.0)))


def turn(r):
    return r.choice((r.uniform(0.0, TAU), r.uniform(0.0, TAU), abs(near(r, 0.0)), near(r, PI), TAU - lg(r, 1e-12, 0.1), 0.0, PI))


def tilt(r):
    return r.choice((r.uniform(0.0, PI), r.uniform(0.0, PI), lg(r, 1e-9, 0.1), PI - lg(r, 1e-9, 0.1), min(near(r, PI / 2), PI), 0.0, PI))


def mean(r):
    return r.choice((r.uniform(-10.0, 10.0), turn(r), lg(r, 1e-12, 1.0), r.uniform(-1e6, 1e6)))


def mean_small(r):
    """Every size a mean anomaly can have: a solver has to come to rest at the smallest too."""
    return r.choice((mean(r), mean(r), sgn(r) * lg(r, 1e-300, 1e-9), sgn(r) * lg(r, 1e-60, 1e-9)))


def direction(r):
    z, t = r.uniform(-1.0, 1.0), r.uniform(0.0, TAU)
    s = math.sqrt(1.0 - z * z)
    return s * math.cos(t), s * math.sin(t), z


def vec(r, lo, hi):
    k = lg(r, lo, hi)
    return tuple(k * c for c in direction(r))


def jd(r):
    return r.choice((r.uniform(2415020.0, 2488070.0), r.uniform(2086302.0, 2816788.0), float(r.randrange(2400000, 2500000)) + 0.5))


def elements(r):
    return sma(r), ecc(r), tilt(r), turn(r), turn(r), turn(r)


def elements_open(r, beside=0.0):
    """A parabola or a hyperbola. The part `beside` of them are beside an asymptote, as near as orbit.new lets an orbit be."""
    e = r.choice((1.0, ecc_open(r), ecc_open(r)))
    nu = r.uniform(-0.98, 0.98) * math.acos(-1.0 / e)
    if beside and r.random() < beside:
        nu = PI
        while 1.0 + e * math.cos(nu) <= 0.0:
            nu = sgn(r) * (1.0 - lg(r, 1e-13, 0.02)) * math.acos(-1.0 / e)
    return (sma(r) if e == 1.0 else -sma(r)), e, tilt(r), turn(r), turn(r), nu


def state(r):
    """x, y, z, vx, vy, vz, μ: from elements of every kind, or at random."""
    mu = mu_(r)
    pick = r.randrange(4)
    if pick == 3:
        p = vec(r, 1.5e6, 1e11)
        v = math.sqrt(mu / math.dist(p, (0, 0, 0))) * r.uniform(0.2, 1.9)
        return (*p, *(v * c for c in direction(r)), mu)
    s = kepler.elements_to_state(orbit.new(*(elements_open(r) if pick == 2 else elements(r))), mu)
    return (*s.position, *s.velocity, mu)


def bound_state(r):
    while True:
        s = state(r)
        rm, v2 = math.dist(s[:3], (0, 0, 0)), sum(c * c for c in s[3:6])
        if 2 / rm - v2 / s[6] > 1e-3 / rm:
            return s


def body(r):
    return lg(r, 5e5, 1e8)


def leo(r):
    return vec(r, 6.5e6, 5e7)


# ── calls on flat arguments ─────────────────────────────────────────────────────────────────────────────────────────

def SV(s):
    return kepler.StateVector(tuple(s[:3]), tuple(s[3:6]))


def flat(s):
    return (*s.position, *s.velocity)


def radii(r):
    r1 = lg(r, 1.5e6, 1e12)
    k = r.choice((lg(r, 0.01, 100.0), lg(r, 0.5, 2.0), 1.0 + sgn(r) * lg(r, 1e-9, 0.1), 1.0))
    return r1, r1 * k


def far_radii(r):
    """Two radii, one time in three as far apart as a centimetre and a light-year."""
    if r.random() < 0.67:
        return radii(r)
    r1 = lg(r, 1e-2, 1e16)
    return r1, r1 * lg(r, 1e-15, 1e15)


def bend(r):
    return r.choice((r.uniform(0.0, PI), lg(r, 1e-9, 0.1), PI - lg(r, 1e-9, 0.1), 0.0, PI))


def endpoints(r):
    """Two positions, from a small to a nearly full angle apart, over four orders of distance."""
    p = vec(r, 6.5e6, 1e11)
    k = r.choice((lg(r, 0.1, 10.0), 1.0 + sgn(r) * lg(r, 1e-6, 0.1)))
    angle = r.choice((r.uniform(0.05, 3.09), lg(r, 1e-5, 0.1), PI - lg(r, 1e-5, 0.1)))
    u, w = direction(r), None
    d = sum(a * b for a, b in zip(p, u)) / sum(a * a for a in p)
    w = [a - d * b for a, b in zip(u, p)]
    s = math.dist(w, (0, 0, 0))
    m = math.dist(p, (0, 0, 0))
    return p, tuple(k * (math.cos(angle) * a + math.sin(angle) * b * m / s) for a, b in zip(p, w))


def lambert_args(r):
    p, q = endpoints(r)
    mu = r.choice((EARTH, SUN))
    m = 0.5 * (math.dist(p, (0, 0, 0)) + math.dist(q, (0, 0, 0)))
    pace = lg(r, 0.05, 30.0) if r.random() < 0.8 else lg(r, 1e-8, 0.05)      # a fast one, at up to 10⁸ times the circular speed: small bodies have such
    return (*p, *q, pace * math.sqrt(m ** 3 / mu), mu, r.random() < 0.5)


def lambert_start(x1, y1, z1, x2, y2, z2, tof, mu, prograde):
    g = transfer.lambert_geometry((x1, y1, z1), (x2, y2, z2), prograde)
    return g.short_way, transfer.lambert_solve_z(g, transfer.sqrt(mu) * tof)


def lambert_model(x1, y1, z1, x2, y2, z2, tof, mu, prograde):
    s = transfer.lambert((x1, y1, z1), (x2, y2, z2), tof, mu, prograde)
    return (*s.v1, *s.v2)


def multi_args(r):
    while True:
        p, q = endpoints(r)
        mu, way, n = r.choice((EARTH, SUN)), r.random() < 0.5, r.choice((1, 2, 3, 10, r.randrange(1, 60), int(lg(r, 60.0, 4294967295.0))))
        try:
            t = transfer.lambert_min_time_of_flight(p, q, mu, way, n)
        except FalakError:
            continue
        return (*p, *q, t * (1.0 + lg(r, 1e-6, 3.0)), mu, way, n)


def halve(a, b, high):
    """The f64 between a and b where `high`, true at a and false at b, turns: by halving, with no solver of either version."""
    while True:
        m = 0.5 * (a + b)
        if m in (a, b):
            return m
        a, b = (m, b) if high(m) else (a, m)


def least_turn(g, n):
    """(side, turns, h) of the least time of flight with n whole turns: where the slope of turn_tof, a case of its own, changes sign."""
    side, turns = (1, float(n)) if transfer.turn_tof(g, float(n), 1, PI / 2)[1] >= 0.0 else (-1, n + 1.0)
    return side, turns, halve(0.0, PI / 2, lambda h: transfer.turn_tof(g, turns, side, h)[1] < 0.0)


def whole_z(turns, side, h):
    """The universal variable (2π·turns ± 2h)² at the truth's precision: an f64 of it cannot tell the solutions apart from about 10⁷ turns on."""
    return (TR.tau() * int(turns) + (2 if side > 0 else -2) * TR.Real(h)) ** 2


def multi_start(x1, y1, z1, x2, y2, z2, tof, mu, prograde, n):
    """The z of each solution, in the order the model returns them."""
    g = transfer.lambert_geometry((x1, y1, z1), (x2, y2, z2), prograde)
    target = transfer.sqrt(mu) * tof
    side, turns, least = least_turn(g, n)
    if target <= transfer.turn_tof(g, turns, side, least)[0] * (1.0 + transfer.LAMBERT_TOL):
        raise FalakError("skip", "at the minimum")
    found = []
    for way, turns in ((1, float(n)), (-1, n + 1.0)):
        h = halve(0.0, least if way == side else PI - least, lambda h: transfer.turn_tof(g, turns, way, h)[0] > target)
        found.append((transfer.turn_shape(g, way, h)[0] / math.sin(h) ** 2, whole_z(turns, way, h)))
    (_, a), (_, b) = sorted(found, key=lambda x: x[0])
    return g.short_way, a, b


def multi_truth(x1, y1, z1, x2, y2, z2, tof, mu, prograde, n, ctx):
    way, a, b = ctx
    return (R.lambert(x1, y1, z1, x2, y2, z2, tof, mu, way, a) + R.lambert(x1, y1, z1, x2, y2, z2, tof, mu, way, b))


def multi_model(x1, y1, z1, x2, y2, z2, tof, mu, prograde, n):
    s = transfer.lambert_multi_rev((x1, y1, z1), (x2, y2, z2), tof, mu, prograde, n)
    return (*s.short_period.v1, *s.short_period.v2, *s.long_period.v1, *s.long_period.v2)


def min_start(x1, y1, z1, x2, y2, z2, mu, prograde, n):
    g = transfer.lambert_geometry((x1, y1, z1), (x2, y2, z2), prograde)
    side, turns, h = least_turn(g, n)
    return g.short_way, whole_z(turns, side, h)


def mean_args(r):
    """Elements Brouwer's map takes: above the surface, outside the critical band. Long ellipses, and angles of any turn and near 0, among them."""
    angle = lambda: r.choice((turn(r), turn(r), r.uniform(-50.0, 50.0), sgn(r) * lg(r, 1e-12, 1e-3)))
    while True:
        a, e = lg(r, 6.6e6, 4.5e7), r.choice((r.uniform(0.0, 0.75), lg(r, 1e-9, 0.1), 0.0))
        if r.random() < 0.25:
            e = 1.0 - lg(r, 1e-3, 0.2)
            a = a / (1.0 - e)
        i = tilt(r)
        if a * (1 - e) > 6.45e6 and abs(1 - 5 * math.cos(i) ** 2) > 0.15:
            return a, e, i, angle(), angle(), angle(), J2, BODY


def eclipse_args(r):
    """A satellite anywhere about the Earth, half of them beside the shadow's edge."""
    sun = vec(r, 1.47e11, 1.52e11)
    if r.random() < 0.05:                                                # from beyond the Sun, with the Earth behind it
        k, off = r.uniform(1.01, 3.0), vec(r, 1e5, 1e9)
        return (*(k * s + o for s, o in zip(sun, off)), *sun, BODY, 6.957e8)
    if r.random() < 0.4:
        return (*vec(r, 6.5e6, 4e8), *sun, BODY, 6.957e8)
    m, d = math.dist(sun, (0, 0, 0)), lg(r, 6.6e6, 4e8)
    u = direction(r)
    k = sum(a * b for a, b in zip(u, sun)) / m ** 2
    w = [a - k * b for a, b in zip(u, sun)]
    s = math.dist(w, (0, 0, 0))
    off = min(BODY * r.uniform(0.9, 1.1) + sgn(r) * d * 6.957e8 / m * r.uniform(0, 1.2), d)
    along = -math.sqrt(max(d * d - off * off, 0.0))
    return (*(along * b / m + off * a / s for a, b in zip(w, sun)), *sun, BODY, 6.957e8)


def bodies(r, velocity):
    n = r.randrange(2, 5)
    out = []
    for _ in range(n):
        m = lg(r, 1e20, 1e30)
        out += [*vec(r, 1e7, 1e11)] + ([*vec(r, 1.0, 1e5), m] if velocity else [m * kepler.G])
    return out + [r.choice((0.0, lg(r, 1e4, 1e16)))]


def accel_model(*v):
    s = nbody.System.__new__(nbody.System)
    n = len(v) // 4
    s.pos, s.mus, s.softening_sq = [tuple(v[4 * k:4 * k + 3]) for k in range(n)], [v[4 * k + 3] for k in range(n)], v[-1]
    return [c for a in nbody.compute_accelerations(s) for c in a]


def energy_model(*v):
    n = len(v) // 7
    s = nbody.System([nbody.Body(tuple(v[7 * k:7 * k + 3]), tuple(v[7 * k + 3:7 * k + 6]), v[7 * k + 6]) for k in range(n)], 0.0)
    s.softening_sq = v[-1]
    return (s.kinetic_energy(), s.potential_energy(), s.total_energy(), *s.centre_of_mass())


def step_and_push(r, s):
    """A step, its start's time, and a push by time and velocity (w, c). The step turns the orbit by at most 10 rad at its
    periapsis; a minute in low orbit is 0.07. From 100 rad on, RK4's own stages grow without bound and no step means anything."""
    x, v, mu = s[:3], s[3:6], s[6]
    R, vv, rv = math.hypot(*x), sum(c * c for c in v), sum(a * b for a, b in zip(x, v))
    p = max(R * R * vv - rv * rv, 0.0) / mu
    e = math.sqrt(max(0.0, 1.0 + p * (vv / mu - 2.0 / R)))
    h = lg(r, 1e-4, 10.0) * math.sqrt((p / (1.0 + e)) ** 3 / mu)
    t = r.choice((0.0, sgn(r) * h * lg(r, 1.0, 1e5)))
    size = mu / (R * R) * lg(r, 1e-6, 1e-2) / (abs(t) + h)
    return (h, t, *(size * c for c in direction(r)), lg(r, 1e-6, 1e-2) / h)


def push(w, c):
    return lambda _, v, t: tuple(a * t - c * b for a, b in zip(w, v))


def encke_args(r):
    """Three places of a reference orbit a step apart, a deviation and its rate, μ, the step's two times and the push."""
    while True:
        *s, mu = bound_state(r)
        arc = propagate.KeplerArc(SV(s), 0.0, mu, "")
        h, t, *rest = step_and_push(r, (*s, mu))
        refs = [arc.state_at(t).position for t in (0.0, 0.5 * h, h)]
        d = math.dist(s[:3], (0, 0, 0)) * lg(r, 1e-6, 0.01)
        return (*(c for p in refs for c in p), *(d * c for c in direction(r)), *(d / h * 0.01 * c for c in direction(r)), mu, t, t + h, *rest)


def encke_model(*v):
    refs = [kepler.StateVector(v[3 * k:3 * k + 3], (0.0,) * 3) for k in range(3)]
    t0, t1 = v[16:18]
    return sum(propagate.encke_rk4_step(refs, (t0, t0 + 0.5 * (t1 - t0), t1), v[9:12], v[12:15], v[15], push(v[18:21], v[21])), ())


def half_angle(r1, r2, k, short_way):
    """A Lambert geometry from cos(θ/2), which is what its time of flight depends on."""
    g = transfer.LambertGeometry.__new__(transfer.LambertGeometry)
    g.r1, g.r2, g.short_way, g.sin_form, g.cos_half, g.one_minus_cos_half = r1, r2, short_way, short_way, k, 1.0 - k
    a, b = math.sqrt(r1), math.sqrt(r2)
    g.radial, g.two_sqrt_r1r2 = ((r1 - r2) / (a + b)) ** 2, 2.0 * a * b
    g.a = (1.0 if short_way else -1.0) * transfer.SQRT_2 * a * b * k
    return g


def step_args(r, method):
    n, out = r.randrange(2, 4), []
    for _ in range(n):
        out += [*vec(r, 1e8, 1e11), *vec(r, 1.0, 1e5), lg(r, 1e15, 1e20)]
    return (*out, r.choice((0.0, lg(r, 1e4, 1e16))), lg(r, 1.0, 1e4), method)


def step_model(*v):
    s = nbody.System.__new__(nbody.System)
    n = (len(v) - 3) // 7
    s.pos, s.vel = [v[7 * k:7 * k + 3] for k in range(n)], [v[7 * k + 3:7 * k + 6] for k in range(n)]
    s.mus, s.softening_sq = [v[7 * k + 6] for k in range(n)], v[-3]
    (nbody.step_rk4 if v[-1] == "Rk4" else nbody.step_leapfrog)(s, v[-2])
    return [c for group in (s.pos, s.vel) for p in group for c in p]


def observer(r):
    return (float(r.randrange(2433282, 2469807)) + 0.5, r.uniform(0.0, TAU), r.choice((r.uniform(-1.5, 1.5), sgn(r) * (PI / 2 - lg(r, 1e-9, 0.1)))),
            r.choice((r.uniform(-1.5, 1.5), sgn(r) * (PI / 2 - lg(r, 1e-9, 0.1)))), r.uniform(-PI, PI),
            r.choice((ephemeris.STANDARD_REFRACTION, 0.0, -0.0145)))


def place(r):
    """A point for the ellipsoid: any height, and as near a pole, the equator or the axis as a nanoradian."""
    d = r.choice((lg(r, 6.357e6, 6.9e6), lg(r, 6.4e6, 1e9), lg(r, 3e6, 6.3e6), lg(r, 1.2e5, 3e6)))
    c = r.choice((math.acos(r.uniform(-1, 1)), lg(r, 1e-11, 0.1), PI - lg(r, 1e-11, 0.1), near(r, PI / 2)))
    t = r.uniform(-PI, PI)
    return d * math.sin(c) * math.cos(t), d * math.sin(c) * math.sin(t), d * math.cos(c)


def third_body(r):
    """A satellite low over its body, one time in four beside the third body instead, as near as a centimetre."""
    third = r.choice((vec(r, 3.6e8, 4.1e8), vec(r, 1.4e11, 1.6e11), vec(r, 1e8, 1e13)))
    at = leo(r) if r.random() < 0.75 else tuple(a + b for a, b in zip(third, vec(r, 1e-2, 1e9)))
    return (*at, *third, r.choice((SUN, MOON)))


def date(r):
    return r.randrange(-4712, 10000), r.randrange(1, 13), r.choice((float(r.randrange(1, 29)), r.uniform(1.0, 29.0)))


def orbit_distances(a, e):
    el = orbit.OrbitalElements(a, e, 0.0, 0.0, 0.0, 0.0)
    return orbit.periapsis(el), orbit.apoapsis(el) if e < 1 else None, orbit.semi_latus_rectum(el)


def any_conic(r):
    return elements(r) if r.random() < 0.5 else elements_open(r, 0.2)


# ── stars and planets ───────────────────────────────────────────────────────────────────────────────────────────────

def planet_orbit(r):
    """a, e, i, ω, ν of a planet, from a hundredth of an au to a thousand."""
    return lg(r, 1.5e9, 1.5e14), r.choice((0.0, lg(r, 1e-12, 1e-2), r.uniform(0.0, 0.95))), tilt(r), turn(r), turn(r)


def star_light(r):
    return lg(r, 1e-4, 1e5)


def crossing(r):
    """A star, an orbit and a planet, nine times in ten so that it crosses: M, R (the Sun's), a, e, i, ω, the planet's radius (m)."""
    m, size = lg(r, 0.08, 20.0), lg(r, 0.01, 30.0)
    rs = size * 6.957e8
    planet = rs * r.choice((lg(r, 1e-3, 0.2), r.uniform(0.2, 0.9), r.uniform(1.0, 5.0)))
    e, w = r.choice((0.0, lg(r, 1e-12, 1e-2), r.uniform(0.0, 0.95))), turn(r)
    a = (rs + planet) / (1.0 - e) * r.choice((1.0 + lg(r, 1e-3, 1.0), lg(r, 2.0, 1e5)))
    there = a * (1.0 - e * e) / (1.0 + e * math.sin(w))
    b = r.choice((0.0, r.uniform(0.0, 1.2) * (1.0 + planet / rs), (1.0 + planet / rs) * (1.0 - lg(r, 1e-6, 0.1)), abs(1.0 - planet / rs) * (1.0 + sgn(r) * lg(r, 1e-6, 0.1))))
    c = b * rs / there
    i = tilt(r) if c > 1.0 or r.random() < 0.05 else r.choice((1.0, -1.0)) * math.asin(c) + PI / 2
    return m, size, a, e, i, w, planet


def star_orbit(a, e, i=0.5, w=0.5, nu=0.5):
    return orbit.OrbitalElements(a, e, i, 0.5, w, nu)


def world(r):
    """An anchor about the Earth or another planet, with the bulge three times in four: its place and velocity, then μ, J2 and the radius."""
    at = leo(r)
    mu, body = (EARTH, BODY) if r.random() < 0.6 else (lg(r, 1e9, 1e17), lg(r, 1e3, 6.4e6))
    v = math.sqrt(mu / math.dist(at, (0, 0, 0))) * r.uniform(0.2, 1.4)
    return at, tuple(v * c for c in direction(r)), (mu, r.choice((0.0, J2, J2, lg(r, 1e-6, 0.05))), body)


def within(r, at):
    """A place of the world: from a millimetre off, one time in three as far as the planet, along the radius and across it one time in three each."""
    d = math.dist(at, (0, 0, 0))
    size = r.choice((lg(r, 1e-3, 1e6), lg(r, 1e-3, 1e6), d * r.uniform(0.02, 0.6)))
    pick = r.randrange(3)
    if pick == 0:
        return tuple(sgn(r) * size * c / d for c in at)
    way = direction(r)
    if pick == 1:
        k = sum(a * b for a, b in zip(way, at)) / d ** 2
        way = tuple(a - k * b for a, b in zip(way, at))
    return tuple(size * c for c in way)


def quaternion(r):
    q = [r.gauss(0.0, 1.0) for _ in range(4)]
    n = math.sqrt(sum(c * c for c in q))
    return tuple(c / n for c in q)


def anchored(c):
    return physics.Anchor(tuple(c[:3]), tuple(c[3:6]), *c[6:9])


def world_step(r):
    at, v, rest = world(r)
    return (*at, *v, *within(r, at), *vec(r, 1e-6, 50.0), *rest, r.choice((1 / 60, 0.25, lg(r, 1e-4, 0.49))))


def step_of_world(*c):
    a, p, v = physics.free_step(anchored((*c[:6], *c[12:15])), c[6:9], c[9:12], c[15])
    return (*p, *v, *a.position, *a.velocity)


CASES = [
    # the bridge to impetus
    Case("physics.tide", lambda r: (lambda at, _, k: (*at, *within(r, at), *k))(*world(r)), lambda *c: physics.tide(anchored((*c[:3], 0.0, 0.0, 0.0, *c[6:])), c[3:6]), PH.tide,
         "vvv"),
    Case("physics.gradient_torque", lambda r: (lambda at, _, k: (*at, *within(r, at), *quaternion(r), *(lg(r, 1.0, 1e5) for _ in range(3)), k[0]))(*world(r)),
         lambda *c: physics.gradient_torque(anchored((*c[:3], 0.0, 0.0, 0.0, c[13], 0.0, 0.0)), c[3:6], c[6:10], c[10:13]), PH.gradient_torque, "vvv"),
    Case("physics.orbital_axes", lambda r: (lambda at, v, _: (*at, *v))(*world(r)), lambda *c: (lambda x: (*x.radial, *x.along, *x.normal, x.rate))(
        physics.orbital_axes(anchored((*c, 1.0, 0.0, 0.0)))), PH.orbital_axes, "vvvvvvvvvr"),
    Case("physics.to_world", lambda r: (lambda at, v, _: (*at, *v, *(a + b for a, b in zip((*at, *v), (*within(r, at), *vec(r, 1e-6, 50.0))))))(*world(r)),
         lambda *c: physics.to_world(anchored((*c[:6], 1.0, 0.0, 0.0)), c[6:9], c[9:]), PH.to_world, "vvvvvv"),
    Case("physics.from_world", lambda r: (lambda at, v, _: (*at, *v, *within(r, at), *vec(r, 1e-6, 50.0)))(*world(r)),
         lambda *c: physics.from_world(anchored((*c[:6], 1.0, 0.0, 0.0)), c[6:9], c[9:]), PH.from_world, "vvvvvv"),
    Case("physics.free_step", world_step, step_of_world, PH.free_step, "vvvvvvvvvvvv", 4),
    # the bridge to tara
    Case("stellar.habitable_zone", lambda r: (r.uniform(2600.0, 7200.0), star_light(r)), stellar.habitable_zone, ST.habitable_zone, "rrrr"),
    Case("stellar.insolation", lambda r: (star_light(r), *planet_orbit(r)[:2]), lambda l, a, e: stellar.insolation(l, star_orbit(a, e)), ST.insolation, "r"),
    Case("stellar.equilibrium_temperature", lambda r: (star_light(r), *planet_orbit(r)[:2], r.choice((0.0, r.uniform(0.0, 1.0)))),
         lambda l, a, e, d: stellar.equilibrium_temperature(l, star_orbit(a, e), d), ST.equilibrium_temperature, "r"),
    Case("stellar.radial_velocity", lambda r: (lg(r, 0.08, 20.0), *planet_orbit(r), lg(r, 1e20, 1e29)),
         lambda m, a, e, i, w, nu, p: stellar.radial_velocity(m, star_orbit(a, e, i, w, nu), p), ST.radial_velocity, "rr"),
    Case("stellar.orbit_after_mass_loss", lambda r: (planet_orbit(r)[0], lg(r, 0.08, 20.0), lg(r, 0.08, 20.0)),
         lambda a, m, n: stellar.orbit_after_mass_loss(star_orbit(a, 0.1), m, n)[:1], ST.orbit_after_mass_loss, "r"),
    Case("stellar.transit", crossing, lambda m, s, a, e, i, w, p: stellar.transit(m, s, star_orbit(a, e, i, w), p), ST.transit, "rrrrr", 2),
    # orbit, kepler
    Case("orbit.distances", lambda r: any_conic(r)[:2], orbit_distances, M.distances, "rrr", e_at=1),
    Case("kepler.orbital_period", lambda r: (sma(r), mu_(r)), kepler.orbital_period, M.orbital_period, "r"),
    Case("kepler.mean_motion", lambda r: (sma(r), mu_(r)), kepler.mean_motion, M.mean_motion, "r"),
    Case("kepler.vis_viva", lambda r: (lambda a: (a * r.choice((r.uniform(0.01, 2.0), 2.0 - lg(r, 1e-9, 0.1))), a, mu_(r)))(sma(r)),
         kepler.vis_viva, M.vis_viva, "r"),
    Case("kepler.solve_kepler_elliptic", lambda r: (mean_small(r), ecc(r)), kepler.solve_kepler_elliptic, M.solve_kepler_elliptic, "a"),
    Case("kepler.solve_kepler_hyperbolic", lambda r: (r.choice((r.uniform(-50.0, 50.0), sgn(r) * lg(r, 1e-9, 1e6), sgn(r) * lg(r, 1e-300, 1e-9),
                                                                sgn(r) * lg(r, 1e-40, 1e-9))), ecc_open(r)),
         kepler.solve_kepler_hyperbolic, M.solve_kepler_hyperbolic, "r"),
    Case("kepler.eccentric_to_true_anomaly", lambda r: (turn(r), ecc(r)), kepler.eccentric_to_true_anomaly, M.eccentric_to_true_anomaly, "a"),
    Case("kepler.true_to_eccentric_anomaly", lambda r: (turn(r), ecc(r)), kepler.true_to_eccentric_anomaly, M.true_to_eccentric_anomaly, "a"),
    Case("kepler.eccentric_to_mean_anomaly", lambda r: (turn(r), ecc(r)), kepler.eccentric_to_mean_anomaly, M.eccentric_to_mean_anomaly, "a"),
    Case("kepler.mean_to_true_anomaly", lambda r: (mean_small(r), ecc(r)), kepler.mean_to_true_anomaly, M.mean_to_true_anomaly, "a"),
    Case("kepler.true_to_mean_anomaly", lambda r: (turn(r), ecc(r)), kepler.true_to_mean_anomaly, M.true_to_mean_anomaly, "a"),
    Case("kepler.hyperbolic_to_true_anomaly", lambda r: (sgn(r) * lg(r, 1e-9, 20.0), ecc_open(r)), kepler.hyperbolic_to_true_anomaly,
         M.hyperbolic_to_true_anomaly, "a"),
    Case("kepler.true_to_hyperbolic_anomaly", lambda r: (lambda e: (r.uniform(-0.999, 0.999) * math.acos(-1 / e), e))(ecc_open(r)),
         kepler.true_to_hyperbolic_anomaly, M.true_to_hyperbolic_anomaly, "r"),
    Case("kepler.radius_at_true_anomaly", lambda r: (lambda v: (v[0], v[1], v[5]))(any_conic(r)), kepler.radius_at_true_anomaly,
         M.radius_at_true_anomaly, "r", e_at=1),
    Case("kepler.elements_to_state", lambda r: (*any_conic(r), mu_(r)),
         lambda *v: flat(kepler.elements_to_state(orbit.OrbitalElements(*v[:6]), v[6])), M.elements_to_state, "vvvvvv", 2, e_at=1),
    Case("kepler.state_to_elements", state, lambda *v: kepler.state_to_elements(SV(v), v[6]), M.state_to_elements, "rraaaa", 2,
         lambda *v: M.branch_of(v[:6], v[6]), exact_prepare=True),
    Case("kepler.x_minus_sin", lambda r: (sgn(r) * r.choice((lg(r, 1e-9, 0.5), r.uniform(0.4, 0.6), r.uniform(0.5, PI))),), kepler.x_minus_sin,
         M.x_minus_sin, "r"),
    Case("kepler.sinh_minus_x", lambda r: (sgn(r) * r.choice((lg(r, 1e-9, 0.5), r.uniform(0.4, 0.6), r.uniform(0.5, 30.0))),),
         kepler.sinh_minus_x, M.sinh_minus_x, "r"),
    # propagate
    Case("propagate.rk4_step", lambda r: (lambda s: (*s, *step_and_push(r, s)))(state(r)),
         lambda *v: sum(propagate.rk4_step(v[:3], v[3:6], v[6], v[8], v[7], push(v[9:12], v[12])), ()), M.cowell_step, "vvvvvv", 2),
    Case("propagate.encke_rk4_step", encke_args, encke_model, M.encke_step, "vvvvvv", 4),
    Case("propagate.kepler", lambda r: (lambda v: (v[0], v[1], v[5], mu_(r), sgn(r) * lg(r, 1.0, 1e8)))(elements(r)),
         lambda a, e, nu, mu, dt: [propagate.kepler(orbit.OrbitalElements(a, e, 0.5, 1.0, 1.0, nu), mu, dt).true_anomaly],
         M.propagate_kepler, "a"),
    Case("propagate.kepler_to_state", lambda r: (*elements(r), mu_(r), sgn(r) * lg(r, 1.0, 1e6)),
         lambda *v: flat(propagate.kepler_to_state(orbit.OrbitalElements(*v[:6]), v[6], v[7])), M.kepler_to_state, "vvvvvv", 3),
    Case("propagate.KeplerArc.state_at", lambda r: (*bound_state(r), lg(r, 1.0, 1e5)),
         lambda *v: flat(propagate.KeplerArc(SV(v), 0.0, v[6], "").state_at(v[7])), M.arc_state, "vvvvvv", 3),
    Case("propagate.encke_deviation_accel", lambda r: (lambda p: (*p, *(math.dist(p, (0, 0, 0)) * k * c for k in (lg(r, 1e-9, 0.1),)
                                                                        for c in direction(r)), mu_(r)))(vec(r, 1.5e6, 1e11)),
         lambda *v: propagate.encke_deviation_accel(kepler.StateVector(v[:3], (0.0,) * 3), v[3:6], (0.0,) * 3, v[6], 0.0,
                                                    lambda *_: (0.0, 0.0, 0.0)),
         lambda *v: M.encke_deviation(v[:3], v[3:6], v[6]), "vvv"),
    Case("propagate.propagate_mean_elements", lambda r: (*mean_args(r)[:6], EARTH, J2, BODY, sgn(r) * lg(r, 1.0, 1e7)),
         lambda *v: propagate.propagate_mean_elements(propagate.MeanElements(*v[:6]), *v[6:])[3:], M.propagate_mean_elements, "aaa"),
    Case("propagate.osculating_to_mean", mean_args, lambda *v: propagate.osculating_to_mean(orbit.OrbitalElements(*v[:6]), EARTH, *v[6:]),
         lambda *v: M.osculating_to_mean(*v, False), "rraaaa", 3),
    Case("propagate.osculating_to_mean_brouwer", mean_args,
         lambda *v: propagate.osculating_to_mean_brouwer(orbit.OrbitalElements(*v[:6]), EARTH, *v[6:]),
         lambda *v: M.osculating_to_mean(*v, True), "rraaaa", 3),
    Case("propagate.mean_to_osculating", mean_args,
         lambda *v: propagate.mean_to_osculating(propagate.MeanElements(*v[:6]), EARTH, *v[6:]), M.mean_to_osculating, "rraaaa", 4),
    # perturbation
    Case("perturbation.j2_acceleration", lambda r: (*leo(r), EARTH, J2, BODY), lambda *v: perturbation.j2_acceleration(v[:3], *v[3:]),
         lambda *v: F.zonal(*v, 2), "vvv"),
    Case("perturbation.j3_acceleration", lambda r: (*leo(r), EARTH, perturbation.J3_EARTH, BODY),
         lambda *v: perturbation.j3_acceleration(v[:3], *v[3:]), lambda *v: F.zonal(*v, 3), "vvv"),
    Case("perturbation.j2_secular_rates", lambda r: (sma(r), ecc(r), tilt(r), mu_(r), lg(r, 1e-7, 2e-2), body(r)),
         perturbation.j2_secular_rates, M.j2_secular_rates, "rr"),
    Case("perturbation.drag_acceleration", lambda r: (*vec(r, 6.45e6, 8e6), *vec(r, 100.0, 12000.0), r.uniform(1.8, 2.6), lg(r, 1e-3, 1.0),
                                                      lg(r, 1e-14, 1.0), r.uniform(0.0, 8e5), r.uniform(5e3, 1e5), BODY),
         lambda *v: perturbation.drag_acceleration(v[:3], v[3:6], perturbation.AtmosphereParams(*v[6:])), F.drag, "vvv"),
    Case("perturbation.atmosphere_relative_velocity", lambda r: (*leo(r), *vec(r, 100.0, 12000.0), ephemeris.EARTH_ROTATION_RATE),
         lambda *v: perturbation.atmosphere_relative_velocity(v[:3], v[3:6], v[6]), F.atmosphere_relative_velocity, "vvv"),
    Case("perturbation.srp_acceleration", lambda r: (*leo(r), *vec(r, 1e10, 1e12), r.uniform(1.0, 2.0), lg(r, 1e-3, 1.0)),
         lambda *v: perturbation.srp_acceleration(v[:3], v[3:6], *v[6:]), F.srp, "vvv"),
    Case("perturbation.third_body_acceleration", third_body, lambda *v: perturbation.third_body_acceleration(v[:3], v[3:6], v[6]), F.third_body, "vvv",
         edges=((1048575.9999999994, 0.0, 0.0, 1048575.9999999999, 0.0, 0.0, MOON),)),
    # cr3bp
    Case("cr3bp.lagrange_points", lambda r: (r.choice((lg(r, 1e-12, 0.5), r.uniform(1e-3, 0.5), 0.5, 3.003e-6, 0.01215)),),
         lambda mu: (lambda p: (p.l1[0], p.l2[0], p.l3[0], *p.l4[:2], *p.l5[:2]))(cr3bp.lagrange_points(mu)), F.lagrange, "rrrrrrr", 4),
    Case("cr3bp.zero_velocity_value", lambda r: (*vec(r, 0.01, 10.0), lg(r, 1e-9, 0.5)), cr3bp.zero_velocity_value,
         lambda *v: 2 * F.pseudo_potential(*v), "r"),
    Case("cr3bp.collinear_force", lambda r: (lambda mu: (r.choice((r.uniform(-2.0, -1.0), r.uniform(0.1, 0.9 - mu), r.uniform(1.1, 2.0))), mu))(
        lg(r, 1e-9, 0.3)), lambda x, mu: (cr3bp.collinear_force(x, mu), cr3bp.collinear_force_derivative(x, mu)), F.collinear, "rr"),
    Case("cr3bp.pseudo_potential", lambda r: (*vec(r, 0.01, 10.0), lg(r, 1e-9, 0.5)), cr3bp.pseudo_potential, F.pseudo_potential, "r"),
    Case("cr3bp.jacobi_constant", lambda r: (*vec(r, 0.01, 10.0), *vec(r, 1e-3, 3.0), lg(r, 1e-9, 0.5)),
         lambda *v: cr3bp.jacobi_constant(v[:6], v[6]), F.jacobi, "r"),
    Case("cr3bp.equations_of_motion", lambda r: (lambda mu: (*r.choice((vec(r, 0.01, 10.0), tuple(a + b for a, b in zip(
        (1.0 - mu, 0.0, 0.0), vec(r, 1e-4, 0.1))))), *vec(r, 1e-3, 3.0), mu))(lg(r, 1e-9, 0.5)),
         lambda *v: cr3bp.equations_of_motion(v[:6], v[6])[3:], F.synodic_acceleration, "vvv", 2),
    # maneuver
    Case("maneuver.ImpulsiveBurn.magnitude", lambda r: vec(r, 1e-3, 1e5), maneuver.burn_magnitude, F.magnitude, "r"),
    Case("maneuver.propellant_mass_fraction", lambda r: (lg(r, 1e-3, 3e4), lg(r, 50.0, 1e4)), maneuver.propellant_mass_fraction,
         F.propellant_mass_fraction, "r"),
    Case("maneuver.max_delta_v", lambda r: (r.choice((lg(r, 1e-9, 0.1), r.uniform(0.0, 0.99), 1.0 - lg(r, 1e-9, 0.1))), lg(r, 50.0, 1e4)),
         maneuver.max_delta_v, F.max_delta_v, "r"),
    Case("maneuver.escape_delta_v", lambda r: (sma(r), mu_(r), r.choice((0.0, lg(r, 1.0, 1e5)))), maneuver.escape_delta_v, F.escape_delta_v, "r"),
    Case("maneuver.oberth_factor", lambda r: (lg(r, 10.0, 1e5), sgn(r) * lg(r, 1e-3, 1e5)), maneuver.oberth_factor, F.oberth_factor, "r"),
    Case("maneuver.low_thrust_spiral", lambda r: (*radii(r), mu_(r), lg(r, 1e-7, 1e-2)), maneuver.low_thrust_spiral, F.low_thrust_spiral, "rrrrr"),
    Case("maneuver.edelbaum_delta_v", lambda r: (*radii(r), r.choice((r.uniform(0.0, 2.0), lg(r, 1e-9, 0.1), 0.0)), mu_(r)),
         maneuver.edelbaum_delta_v, F.edelbaum, "r"),
    # bridge
    Case("bridge.stellar_mass_to_mu", lambda r: (lg(r, 1e10, 1e35),), bridge.stellar_mass_to_mu, F.stellar_mass_to_mu, "r"),
    Case("bridge.luminosity_to_habitable_zone_au", lambda r: (lg(r, 1e20, 1e33),), bridge.luminosity_to_habitable_zone_au, F.habitable_zone, "r"),
    Case("bridge.orbital_to_gravity_force", lambda r: (*vec(r, 1e3, 1e12), lg(r, 1e10, 1e31), lg(r, 1.0, 1e25)),
         lambda *v: bridge.orbital_to_gravity_force(v[:3], *v[3:]), F.gravity_force, "r"),
    Case("bridge.orbital_to_gravity_force_vector", lambda r: (*vec(r, 1e3, 1e12), lg(r, 1e10, 1e31), lg(r, 1.0, 1e25)),
         lambda *v: bridge.orbital_to_gravity_force_vector(v[:3], *v[3:]), F.gravity_force_vector, "vvv"),
    Case("bridge.escape_energy_deficit", lambda r: (lg(r, 1.0, 1e5), mu_(r), sma(r)), bridge.escape_energy_deficit, F.escape_energy_deficit, "r"),
    Case("bridge.solar_distance_to_insolation", lambda r: (lg(r, 0.1, 50.0), r.uniform(-90.0, 180.0), turn(r)),
         bridge.solar_distance_to_insolation, F.insolation, "r"),
    Case("bridge.eccentricity_to_climate_variation", lambda r: (r.choice((ecc(r), r.uniform(-0.2, 1.5))),),
         bridge.eccentricity_to_climate_variation, F.climate_variation, "r"),
    Case("bridge.stellar_luminosity", lambda r: (lg(r, 1e6, 1e12), lg(r, 1e3, 1e5)), bridge.stellar_luminosity, F.stellar_luminosity, "r"),
    Case("bridge.temperature_to_mass_kg", lambda r: (lg(r, 1e3, 5e4),), bridge.temperature_to_mass_kg, F.temperature_to_mass, "r"),
    Case("bridge.specific_orbital_energy", lambda r: (lg(r, 1.0, 1e5), mu_(r), sma(r)), bridge.specific_orbital_energy, F.specific_orbital_energy, "r"),
    Case("bridge.orbital_distance_extremes_au", lambda r: (lg(r, 0.1, 100.0), r.choice((ecc(r), ecc_open(r)))),
         lambda a, e: (lambda p: (p[0], p[1] if e < 1 else None))(bridge.orbital_distance_extremes_au(a, e)), F.distance_extremes, "rr"),
    Case("bridge.obliquity_forcing", lambda r: (r.uniform(0.01, 180.0),), bridge.obliquity_forcing, F.obliquity_forcing, "r"),
    Case("bridge.precession_period_years", lambda r: (lg(r, 1.0, 1e6), lg(r, 1.0, 1e6)), bridge.precession_period_years, F.precession_period, "r"),
    # frame
    Case("frame.perifocal_to_eci", lambda r: (*vec(r, 1e6, 1e11), turn(r), tilt(r), turn(r)), lambda *v: frame.perifocal_to_eci(v[:3], *v[3:]),
         S.perifocal_to_eci, "vvv"),
    Case("frame.eci_to_perifocal", lambda r: (*vec(r, 1e6, 1e11), turn(r), tilt(r), turn(r)), lambda *v: frame.eci_to_perifocal(v[:3], *v[3:]),
         S.eci_to_perifocal, "vvv"),
    Case("frame.eci_to_ecef", lambda r: (*vec(r, 1e6, 1e11), turn(r)), lambda *v: frame.eci_to_ecef(v[:3], v[3]),
         lambda *v: S.turn_z(*v, -1), "vvv"),
    Case("frame.ecef_to_eci", lambda r: (*vec(r, 1e6, 1e11), turn(r)), lambda *v: frame.ecef_to_eci(v[:3], v[3]), lambda *v: S.turn_z(*v, 1), "vvv"),
    Case("frame.inertial_to_rotating", lambda r: (*vec(r, 0.1, 1e9), turn(r)), lambda *v: frame.inertial_to_rotating(v[:3], v[3]),
         lambda *v: S.turn_z(*v, -1), "vvv"),
    Case("frame.rotating_to_inertial", lambda r: (*vec(r, 0.1, 1e9), turn(r)), lambda *v: frame.rotating_to_inertial(v[:3], v[3]),
         lambda *v: S.turn_z(*v, 1), "vvv"),
    Case("frame.deep_latitude", lambda r: (lambda d, c: (d * math.sin(c), d * math.cos(c)))(lg(r, 1.2e5, 8e5), r.uniform(1e-3, PI - 1e-3)), frame.deep_latitude,
         lambda p, z: S.ecef_to_geodetic(p, 0.0, z)[0], "a", 3),
    Case("frame.ecef_to_geodetic", place, lambda *v: frame.ecef_to_geodetic(v), S.ecef_to_geodetic, "aar", 3),
    Case("frame.geodetic_to_ecef", lambda r: (r.choice((r.uniform(-PI / 2, PI / 2), sgn(r) * (PI / 2 - lg(r, 1e-11, 0.1)))), r.uniform(-PI, PI),
                                              r.choice((r.uniform(-1e4, 1e6), lg(r, 1.0, 1e9)))),
         lambda *v: frame.geodetic_to_ecef(frame.Geodetic(*v)), S.geodetic_to_ecef, "vvv"),
    Case("frame.precession_angles", lambda r: (jd(r),), frame.precession_angles, S.precession_angles, "aaa"),
    Case("frame.precess_j2000_to_date", lambda r: (*vec(r, 1.0, 1e11), jd(r)), lambda *v: frame.precess_j2000_to_date(v[:3], v[3]),
         lambda *v: S.precess(*v, False), "vvv"),
    Case("frame.precess_date_to_j2000", lambda r: (*vec(r, 1.0, 1e11), jd(r)), lambda *v: frame.precess_date_to_j2000(v[:3], v[3]),
         lambda *v: S.precess(*v, True), "vvv"),
    Case("frame.nutation", lambda r: (jd(r),), frame.nutation, lambda t: S.nutation(t, False), "aa", 3),
    Case("frame.nutation_iau1980", lambda r: (jd(r),), frame.nutation_iau1980, lambda t: S.nutation(t, True), "aa", 6),
    Case("frame.mean_obliquity", lambda r: (jd(r),), frame.mean_obliquity, S.mean_obliquity, "a"),
    Case("frame.true_obliquity", lambda r: (jd(r),), frame.true_obliquity, S.true_obliquity, "a", 6),
    Case("frame.equation_of_equinoxes", lambda r: (jd(r),), frame.equation_of_equinoxes, S.equation_of_equinoxes, "a", 6),
    # ephemeris
    Case("ephemeris.calendar_to_jd", date, ephemeris.calendar_to_jd, S.julian_date, "r"),
    Case("ephemeris.jd_to_calendar", lambda r: (r.choice((jd(r), r.uniform(0.0, 5373484.0), float(r.randrange(0, 5373484)) + 0.5, 2299160.5, 2299159.5)),),
         ephemeris.jd_to_calendar, S.calendar_date, "ssr"),
    Case("ephemeris.date_scales", lambda r: (jd(r), r.uniform(-1e5, 1e5), r.uniform(-1e11, 1e11)),
         lambda j, m, u: (ephemeris.jd_to_mjd(j), ephemeris.mjd_to_jd(m), ephemeris.unix_to_jd(u), ephemeris.jd_to_unix(j),
                          ephemeris.julian_centuries_since_j2000(j)),
         lambda j, m, u: [S.linear(j, "-2400000.5", 1), S.linear(m, "2400000.5", 1), S.linear(S.linear(u, 0, "1/86400"), "2440587.5", 1),
                          S.linear(j, "-2440587.5", 86400), S.linear(j, -2451545, "1/36525")], "rrrrr"),
    Case("ephemeris.gmst", lambda r: (jd(r),), ephemeris.gmst, S.gmst, "a"),
    Case("ephemeris.planetary_position", lambda r: (r.randrange(6), jd(r)), lambda k, t: ephemeris.planetary_position(ephemeris.PLANETS[k], t),
         S.planetary_position, "aar", 2),
    Case("ephemeris.ecliptic_to_cartesian", lambda r: (turn(r), r.uniform(-1.5, 1.5), lg(r, 0.1, 50.0)),
         lambda *v: ephemeris.ecliptic_to_cartesian(ephemeris.PlanetaryPosition(*v)), lambda *v: S.from_spherical(*v, 1), "vvv"),
    Case("ephemeris.lunar_position", lambda r: (jd(r),), ephemeris.lunar_position, S.lunar_position, "aar"),
    Case("ephemeris.lunar_to_cartesian_metres", lambda r: (turn(r), r.uniform(-0.1, 0.1), r.uniform(3.5e5, 4.1e5)),
         lambda *v: ephemeris.lunar_to_cartesian_metres(ephemeris.LunarPosition(*v)), lambda *v: S.from_spherical(*v, 1000), "vvv"),
    Case("ephemeris.rise_transit_set", observer, ephemeris.rise_transit_set, S.rise_transit_set, "ddd"),
    Case("ephemeris.eclipse_cylindrical", eclipse_args, lambda *v: ephemeris.eclipse_cylindrical(v[:3], v[3:6], v[6]),
         lambda *v: S.eclipse_cylindrical(*v[:7]), "sr"),
    Case("ephemeris.eclipse_conical", eclipse_args, lambda *v: ephemeris.eclipse_conical(v[:3], v[3:6], *v[6:]), S.eclipse_conical, "sr"),
    # transfer
    Case("transfer.hohmann", lambda r: (*far_radii(r), mu_(r)), transfer.hohmann, R.hohmann, "rrrrr"),
    Case("transfer.bi_elliptic", lambda r: (lambda a, b: (a, b, max(a, b) * (1.0 + r.choice((lg(r, 1e-6, 1.0), lg(r, 1.0, 100.0)))), mu_(r)))(*far_radii(r)),
         lambda *v: transfer.bi_elliptic(*v)[:5], R.bi_elliptic, "rrrrr"),
    Case("transfer.plane_change", lambda r: (lg(r, 1.0, 1e5), bend(r)), lambda *v: transfer.plane_change(*v)[:1], R.plane_change, "r"),
    Case("transfer.phasing", lambda r: (lambda n: (sma(r), mu_(r), n * r.choice((r.uniform(-3.0, 3.9), sgn(r) * lg(r, 1e-9, 1.0),
        2.0 * PI * (1.0 - 2.0 ** -1.5) * (1.0 - lg(r, 1e-14, 1e-2)))), n))(                                # to where the ellipse ends
        r.choice((1, 2, 5, 100))), transfer.phasing, R.phasing, "rr"),
    Case("transfer.combined_maneuver", lambda r: (*far_radii(r), bend(r), mu_(r)), transfer.combined_maneuver, R.combined, "rrrrrrrrr"),
    Case("transfer.combined_maneuver_optimal", lambda r: (*far_radii(r), bend(r), mu_(r)), transfer.combined_maneuver_optimal,
         R.optimal, "rrrrrrraa", 10, R.optimal_start, exact_prepare=True),
    Case("transfer.lambert", lambert_args, lambert_model, lambda *v: R.lambert(*v[:8], *v[9]), "vvvvvv", 4, lambert_start),
    Case("transfer.lambert_multi_rev", multi_args, multi_model, multi_truth, "v" * 12, 8, multi_start, exact_prepare=True),
    Case("transfer.lambert_min_time_of_flight", lambda r: (lambda v: (*v[:6], *v[7:]))(multi_args(r)),
         lambda *v: transfer.lambert_min_time_of_flight(v[:3], v[3:6], *v[6:]), lambda *v: R.lambert_minimum(*v[:7], *v[9]), "r", 8, min_start, exact_prepare=True),
    Case("transfer.turn_tof", lambda r: (*radii(r), r.choice((r.uniform(0.0, 1.0), lg(r, 1e-6, 0.1), 1.0 - lg(r, 1e-9, 0.1))), r.random() < 0.5,
                                         r.choice((1, 2, 10, int(lg(r, 10.0, 1e7)))), r.choice((1, -1)),
                                         r.choice((r.uniform(0.1, 1.57), lg(r, 1e-3, 0.1)))),
         lambda r1, r2, k, way, turns, side, h: transfer.turn_tof(half_angle(r1, r2, k, way), float(turns), side, h), R.turn_tof, "rrr", 2),
    Case("transfer.lambert_scaled_tof", lambda r: (*radii(r), r.uniform(0.05, 0.999), False, r.choice((r.uniform(-60.0, 35.0), sgn(r) * lg(r, 1e-6, 1.0)))),
         lambda r1, r2, k, way, z: transfer.lambert_scaled_tof(half_angle(r1, r2, k, way), z)[0], R.scaled_tof, "r", 2),
    # nbody
    Case("nbody.step_rk4", lambda r: step_args(r, "Rk4"), step_model, lambda *v: F.system_step(v[:-3], *v[-3:]), "*v", 12),
    Case("nbody.step_leapfrog", lambda r: step_args(r, "Leapfrog"), step_model, lambda *v: F.system_step(v[:-3], *v[-3:]), "*v", 6),
    Case("nbody.compute_accelerations", lambda r: bodies(r, False), accel_model, lambda *v: F.accelerations(v[:-1], v[-1]), "*v", 3),
    Case("nbody.energies", lambda r: bodies(r, True), energy_model, lambda *v: F.energies(v[:-1], v[-1]), "rrrvvv", 4),
    # soorat
    Case("soorat.circular_departure_dv", lambda r: bound_state(r),
         lambda *v: soorat.circular_departure_dv(v[:3], math.sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]), v[3:6], v[6]),
         lambda *v: departure(*v), "r"),
]


def departure(x, y, z, vx, vy, vz, mu):
    """|v − v_c t|, t along the motion and across the radius: from the radial and transverse parts of v."""
    from .real import cross, dot, norm, sqrt
    r, v, mu = M.X(x, y, z), M.X(vx, vy, vz), M.Real(mu)
    rm = norm(r)
    return sqrt((dot(r, v) / rm) ** 2 + (norm(cross(r, v)) / rm - sqrt(mu / rm)) ** 2)


def lambert_old(x1, y1, z1, x2, y2, z2, tof, mu, prograde):
    a, b = (x1, y1, z1), (x2, y2, z2)
    g = transfer.lambert_geometry(a, b, prograde)
    s = v110.lambert_solve_velocities(a, b, g, v110.lambert_solve_z(g, transfer.sqrt(mu) * tof), mu)
    return (*s.v1, *s.v2)


def multi_old(x1, y1, z1, x2, y2, z2, tof, mu, prograde, n):
    s = v110.lambert_multi_rev((x1, y1, z1), (x2, y2, z2), tof, mu, prograde, n)
    return (*s.short_period.v1, *s.short_period.v2, *s.long_period.v1, *s.long_period.v2)


# 1.1.0's formula of each function whose form the port changes.
OLD = {
    "orbit.distances": lambda a, e: (*orbit_distances(a, e)[:2], abs(v110.semi_latus_rectum_from(a, e))),
    "kepler.solve_kepler_elliptic": v110.solve_kepler_elliptic,
    "kepler.solve_kepler_hyperbolic": v110.solve_kepler_hyperbolic,
    "kepler.mean_to_true_anomaly": v110.mean_to_true_anomaly,
    "kepler.eccentric_to_mean_anomaly": v110.eccentric_to_mean_anomaly,
    "kepler.true_to_mean_anomaly": v110.true_to_mean_anomaly,
    "kepler.radius_at_true_anomaly": v110.radius_at_true_anomaly,
    "kepler.elements_to_state": lambda *v: flat(v110.elements_to_state(orbit.OrbitalElements(*v[:6]), v[6])),
    "kepler.state_to_elements": lambda *v: v110.state_to_elements(SV(v), v[6]),
    "propagate.kepler": lambda a, e, nu, mu, dt: [v110.propagate_kepler(orbit.OrbitalElements(a, e, 0.5, 1.0, 1.0, nu), mu, dt).true_anomaly],
    "propagate.kepler_to_state": lambda *v: flat(v110.kepler_to_state(orbit.OrbitalElements(*v[:6]), v[6], v[7])),
    "propagate.KeplerArc.state_at": lambda *v: flat(v110.KeplerArc(SV(v), 0.0, v[6], "").state_at(v[7])),
    "perturbation.third_body_acceleration": lambda *v: v110.third_body_acceleration(v[:3], v[3:6], v[6]),
    "maneuver.propellant_mass_fraction": v110.propellant_mass_fraction,
    "maneuver.max_delta_v": v110.max_delta_v,
    "maneuver.low_thrust_spiral": v110.low_thrust_spiral,
    "maneuver.edelbaum_delta_v": v110.edelbaum_delta_v,
    "frame.ecef_to_geodetic": lambda *v: v110.ecef_to_geodetic(v),
    "frame.true_obliquity": v110.true_obliquity,
    "frame.equation_of_equinoxes": v110.equation_of_equinoxes,
    "ephemeris.eclipse_conical": lambda *v: v110.eclipse_conical(v[:3], v[3:6], *v[6:]),
    "transfer.hohmann": v110.hohmann,
    "transfer.bi_elliptic": lambda *v: v110.bi_elliptic(*v)[:5],
    "transfer.phasing": v110.phasing,
    "transfer.combined_maneuver": v110.combined_maneuver,
    "transfer.combined_maneuver_optimal": v110.combined_maneuver_optimal,
    "transfer.lambert": lambert_old,
    "transfer.lambert_multi_rev": multi_old,
    "transfer.lambert_min_time_of_flight": lambda *v: v110.lambert_min_time_of_flight(v[:3], v[3:6], *v[6:]),
}
CASES = [c._replace(old=OLD.get(c.name)) for c in CASES]
