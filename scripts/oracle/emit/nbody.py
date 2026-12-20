"""The golden module `nbody`: systems of bodies, their gravity, and the integrators, every result bit for bit (port plan §6.1, class T).

A row's inputs end with a system: the softening, or its square, and eight cells a body, its place, its velocity, its mass and its μ, which
is `n:` for a body that pulls with G times its mass. tests/parity_nbody.cyr builds the system from them as they are, so a row can hold what
System::new would refuse. The places, speeds and steps are drawn as the truth gate draws them (truth/cases.py), and wider: the formulas were
held to the exact values on systems like these before they were ported. The tree's rows are of two kinds: up to fourteen bodies, every result in the
row, and 1.1.0's own random clusters of hundreds, made by tests/cluster.cyr too, whose results are one digest of all their bits.
"""
import copy
import math
import random
import struct

import golden as G
from emit import error
from model import nbody as N
from model.num import FalakError
from truth import cases as T

NAN, INF = math.nan, math.inf
MU_EARTH, M_EARTH, AU = 3.986004418e14, 5.972e24, 1.495978707e11
LEO = (((0.0, 0.0, 0.0), (0.0, 0.0, 0.0), M_EARTH, MU_EARTH), ((7e6, 0.0, 0.0), (0.0, math.sqrt(MU_EARTH / 7e6), 0.0), 1.0, None))
SUN_EARTH_JUPITER = (((1.0e6, -2.0e6, 3.0e5), (0.1, -0.2, 0.05), 1.989e30, None),
                     ((AU * 0.8, AU * 0.6, AU * 0.01), (-17870.0, 23830.0, 300.0), 5.972e24, None),
                     ((-5.2 * AU * 0.6, 5.2 * AU * 0.8, 0.02 * AU), (-10464.0, -7848.0, 100.0), 1.898e27, None))
TOGETHER = (((0.0, 0.0, 0.0), (0.0, 0.0, 0.0), 1e24, None), ((0.0, 0.0, 0.0), (0.0, 0.0, 0.0), 1e24, None), ((1e7, 0.0, 0.0), (0.0, 1e3, 0.0), 1e22, None))
FREE = (((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), 1e24, None),)


def system(bodies, softening_sq):
    """The model's system with these bodies, unchecked."""
    s = N.System.__new__(N.System)
    made = [N.Body(*b) for b in bodies]
    s.pos, s.vel = [b.position for b in made], [b.velocity for b in made]
    s.mass, s.mus = [b.mass for b in made], [b.gravitational_parameter() for b in made]
    s.softening_sq = softening_sq
    return s


def cells(bodies):
    """The tokens of the bodies."""
    return [t for p, v, m, mu in bodies for t in (*map(G.f, (*p, *v, m)), G.NONE if mu is None else G.f(mu))]


def state(s):
    return [G.f(x) for p, v in zip(s.pos, s.vel) for x in (*p, *v)]


def time_scale(bodies, eps2):
    """The shortest time in which two of the bodies would fall together, and the speed that goes with it."""
    mu = max(N.Body(*b).gravitational_parameter() for b in bodies)
    size = min([math.sqrt(math.dist(a[0], b[0]) ** 2 + eps2) for i, a in enumerate(bodies) for b in bodies[:i]] or [1e7])
    size = size or 1.0
    return math.sqrt(size ** 3 / mu), math.sqrt(mu / size)


def drawn(r):
    """(bodies, ε²): two to five bodies of one of several kinds, some with a μ of their own, some softened."""
    n, kind = r.randrange(1, 6), r.randrange(5)
    if kind == 0:                                                  # anywhere
        places = [T.vec(r, 1e7, 1e12) for _ in range(n)]
    elif kind == 1:                                                # close together, far from the origin
        c = T.vec(r, 1e9, 1e13)
        places = [tuple(a + b for a, b in zip(c, T.vec(r, 1e3, 1e8))) for _ in range(n)]
    elif kind == 2:                                                # a planet about a star, a moon about the planet, …
        places = [(0.0, 0.0, 0.0)]
        for k in range(1, n):
            places.append(tuple(a + b for a, b in zip(places[-1], T.vec(r, 10.0 ** (12 - 2 * k), 10.0 ** (13 - 2 * k)))))
    elif kind == 3:                                                # in a plane
        places = [(r.uniform(-1e11, 1e11), r.uniform(-1e11, 1e11), 0.0) for _ in range(n)]
    else:                                                          # on a line through the middle one
        d = T.vec(r, 1e7, 1e11)
        places = [tuple(c * (k - n // 2) for c in d) for k in range(n)]
    masses = [T.lg(r, 1.0, 1e31) for _ in range(n)]
    mus = [None if r.random() < 0.7 else m * N.G * r.uniform(0.999, 1.001) for m in masses]
    still = [(p, (0.0, 0.0, 0.0), m, mu) for p, m, mu in zip(places, masses, mus)]
    eps2 = 0.0 if r.random() < 0.6 else (T.lg(r, 1e-3, 10.0) * (math.dist(places[0], places[-1]) or 1e6)) ** 2
    speed = time_scale(still, eps2)[1]
    return [(p, T.vec(r, speed * 1e-4, speed), m, mu) for p, _, m, mu in still], eps2


def differences(bodies, eps2, dt, extrapolate=False):
    """What the step control of one attempt sees: [(|x₂ − x₁|, max(|x₁|, |x₂|))] of each coordinate."""
    one, two = system(bodies, eps2), system(bodies, eps2)
    N.step_rk4(one, dt)
    N.step_rk4(two, 0.5 * dt)
    N.step_rk4(two, 0.5 * dt)
    return [(abs(b - a), max(abs(a), abs(b))) for p, q in zip(one.pos, two.pos) for a, b in zip(p, q)]


def attempts(bodies, eps2, dt, extrapolate=False):
    """Whether the state is finite after a whole step, after two halves, and, of those two, after their extrapolation."""
    one, two = system(bodies, eps2), system(bodies, eps2)
    N.step_rk4(one, dt)
    N.step_rk4(two, 0.5 * dt)
    N.step_rk4(two, 0.5 * dt)
    on = system(bodies, eps2)
    on.pos, on.vel = ([tuple(b + (b - a) / 15.0 for a, b in zip(p, q)) for p, q in zip(x, y)] for x, y in ((one.pos, two.pos), (one.vel, two.vel)))
    return N._finite(one), N._finite(two), N._finite(on)


def one_way_only(rng):
    """(bodies, ε², dt, abs_tol, rel_tol, extrapolate) where one of the two results is not finite, or only what they are extrapolated to."""
    out = []
    # A body of 1 m³/s² at rest, and one that a stage puts in its very place: the whole step's second stage, or the first half's. The other
    # result comes within a thousandth of the way there. The step is of the least size, so that only its being finite decides.
    dt, v = 1e-6, 1000.0
    for part, want in ((0.5, (False, True)), (0.25, (True, False))):
        bodies = (((0.0, 0.0, 0.0), (0.0, 0.0, 0.0), 1.0, 1.0), ((-(part * dt) * v, 0.0, 0.0), (v, 0.0, 0.0), 1.0, 1e-9))
        assert attempts(bodies, 0.0, dt)[:2] == want, attempts(bodies, 0.0, dt)
        out += [(bodies, 0.0, dt, 1.0, 0.0, x) for x in (0, 1)]
    # A body that flies past a very heavy one at a metre, so far in each stage that nothing pulls it but at the very end; and by the two
    # halves' rounding alone it is right beside it then. Their speed is 1.7e308 m/s, the whole step's is not, and a fifteenth more is too much.
    for _ in range(20000):
        dt, v = rng.uniform(24.0, 24.8), rng.uniform(1.0, 2.0) * 2.0 ** 500
        h, halves = 0.5 * dt, v + 2.0 * v + 2.0 * v + v
        for x0 in (-(dt * v), math.nextafter(-(dt * v), 0.0), math.nextafter(-(dt * v), -INF)):
            if (x0 + h / 6.0 * halves) + h * v == 0.0 and x0 + dt * v != 0.0:
                bodies = (((0.0, 0.0, 0.0), (0.0, 0.0, 0.0), 1.0, 0.86e308), ((x0, -1.0, 0.0), (v, 0.0, 0.0), 1.0, 1.0))
                assert attempts(bodies, 0.0, dt) == (True, True, False), attempts(bodies, 0.0, dt)
                return out + [(bodies, 0.0, dt, 1.7e308, 0.0, x) for x in (0, 1)]
    raise ValueError("no pass that only the halves' rounding makes")


def adaptive_rows(rng):
    """(bodies, ε², dt, abs_tol, rel_tol, extrapolate), the acceptance test on both sides of its boundary among them."""
    out = []
    for bodies, dt in ((SUN_EARTH_JUPITER, 345600.0), (LEO, 100.0), (LEO, -100.0)):
        seen = differences(bodies, 0.0, dt)
        most, rel = max(e for e, _ in seen), max(e / m for e, m in seen if m > 0.0)
        half = 0.5 * most
        mixed = max((e - half) / m for e, m in seen if m > 0.0)
        for a, b in ((most, 0.0), (math.nextafter(most, 0.0), 0.0), (0.0, rel * (1.0 + 1e-9)), (0.0, rel * (1.0 - 1e-9)), (half, mixed * (1.0 + 1e-9)), (half, mixed * (1.0 - 1e-9))):
            out += [(bodies, 0.0, dt, a, b, x) for x in (0, 1)]
    for dt, a, b, x in ((864000.0, 1e3, 0.0, 0), (86400.0, 1.0, 0.0, 0), (-200000.0, 50.0, 0.0, 0), (3.0e6, 1e5, 0.0, 0), (864000.0, 1e3, 0.0, 1), (864000.0, 0.0, 1e-9, 0),
                        (864000.0, 10.0, 1e-10, 0), (-500000.0, 1e-3, 1e-11, 1), (2.592e6, 1e-10, 0.0, 0), (2.592e6, 1e-10, 0.0, 1), (86400.0, 1e-9, 0.0, 0), (3e6, 1e-6, 0.0, 0),
                        (3e6, 1e12, 0.0, 0), (1e-3, 1e-9, 0.0, 0), (1e-6, 1e-12, 0.0, 0), (1e-7, 1e-12, 0.0, 0), (2e-6, 1e-12, 0.0, 0), (1.5e-6, 1e-12, 0.0, 0), (1073.741824, 1e-12, 0.0, 0),
                        (1e-300, 1.0, 0.0, 0), (1e300, 1.0, 0.0, 0), (1.0, 5e-324, 0.0, 0), (1.0, 0.0, 5e-324, 0), (1.0, 1.7e308, 1.7e308, 0)):
        out.append((SUN_EARTH_JUPITER, 0.0, dt, a, b, x))
    for a, b in ((NAN, 1e-12), (1.0, NAN), (INF, 0.0), (0.0, INF), (-1.0, 1e-12), (1.0, -1e-12), (0.0, 0.0), (-0.0, 0.0), (0.0, -0.0), (-0.0, 1e-12), (1.0, -0.0), (-INF, 1.0)):
        out += [(LEO, 0.0, 10.0, a, b, x) for x in (0, 1)]
    out += [(LEO, 0.0, dt, 1.0, 1e-12, x) for dt in (NAN, INF, -INF, 0.0, -0.0) for x in (0, 1)]
    out += [(TOGETHER, 0.0, dt, 1.0, 0.0, x) for dt in (10.0, -10.0, 1e-7, 1e9) for x in (0, 1)] + [(TOGETHER, 1e6, 100.0, 1.0, 0.0, 0)]
    out += [(FREE, 0.0, 4.0, 1.0, 0.0, 0), (FREE, 0.0, 4.0, 0.0, 1e-9, 1), ([], 0.0, 4.0, 1.0, 0.0, 0)]
    # a velocity that overflows while every position stays finite, and an extrapolation that does
    out += [((((0.0, 0.0, 0.0), (1.7976931348623157e308, 0.0, 0.0), 1.0, 1e300), ((1e3, 0.0, 0.0), (0.0, 0.0, 0.0), 1.0, 1e300)), 0.0, dt, 1e300, 0.0, x) for dt in (1e-10, 1e-3) for x in (0, 1)]
    out += one_way_only(rng)
    for _ in range(60):                                             # steps so long that the two results have nothing in common, all the same kept
        bodies, eps2 = drawn(rng)
        out.append((bodies, eps2, T.sgn(rng) * time_scale(bodies, eps2)[0] * T.lg(rng, 0.3, 30.0), 1e300, 0.0, 1))
    for _ in range(260):
        bodies, eps2 = drawn(rng)
        t, _ = time_scale(bodies, eps2)
        size = max(math.dist(b[0], (0, 0, 0)) for b in bodies) or 1.0
        a, b = rng.choice(((size * T.lg(rng, 1e-15, 1e-2), 0.0), (0.0, T.lg(rng, 1e-14, 1e-2)), (size * T.lg(rng, 1e-15, 1e-4), T.lg(rng, 1e-14, 1e-4))))
        out.append((bodies, eps2, T.sgn(rng) * t * T.lg(rng, 1e-3, 10.0), a, b, rng.randrange(2)))
    return out


def evolve_rows(rng):
    """(bodies, ε², total time, dt, integrator)"""
    out = []
    for way in ("Leapfrog", "Rk4"):
        out += [(LEO, 0.0, t, dt, way) for t, dt in ((1000.0, 10.0), (95.0, 10.0), (0.3, 0.1), (0.0, 10.0), (-0.0, 10.0), (10.0, 95.0), (5e-324, 10.0), (0.7, 0.1), (1.1, 0.1), (2.3, 0.1),
                                                           (INF, 10.0), (NAN, 10.0), (100.0, NAN), (100.0, INF), (100.0, -INF), (100.0, 0.0), (100.0, -0.0), (100.0, -1.0), (-1.0, 10.0), (NAN, NAN), (-1.0, -1.0),
                                                           (1e17, 4.0), (1e300, 1e-300), (9007199254740994.0, 1.0), (-1.0, NAN), (1e17, -4.0))]
        out += [(FREE, 0.0, t, dt, way) for t, dt in ((95.0, 10.0), (0.3, 0.1), (1.0, 1.0 / 3.0))] + [(TOGETHER, 0.0, 10.0, 3.0, way)]
        out += [(SUN_EARTH_JUPITER, 0.0, 86400.0 * 100.0, 86400.0, way)]
        # total / dt rounds up past a whole number: the last step left has no length, or less than none
        past = 0
        while past < 12:
            dt = rng.uniform(0.01, 1.0)
            total = dt * rng.randrange(3, 60) * (1.0 + rng.choice((0, 1, -1)) * 2.0 ** -53)
            n = math.ceil(total / dt)
            if total - float(n - 1) * dt <= 0.0:
                out.append((LEO, 0.0, total, dt, way))
                past += 1
        for _ in range(60):
            bodies, eps2 = drawn(rng)
            dt = time_scale(bodies, eps2)[0] * T.lg(rng, 1e-4, 0.2)
            out.append((bodies, eps2, dt * rng.uniform(0.2, 90.0), dt, way))
    return out


def new_rows(rng):
    """(bodies, softening) that System::new is asked for."""
    ok, at = ((1e7, 0.0, 0.0), (0.0, 0.0, 0.0), 1.0, None), (0.0, 0.0, 0.0)
    out = [((), 0.0), ((), NAN), ((), -1.0), ((ok,), 0.0), ((ok,), 1e3), ((ok,), -0.0), ((ok,), 5e-324), ((ok,), 1e154), ((ok,), 1.4e154), ((ok,), 1e200), ((ok,), -5e-324)]
    out += [((ok, ok), x) for x in (NAN, INF, -INF, -1.0)]
    for m in (0.0, -0.0, -1.0, 5e-324, NAN, INF, -INF, -5e-324):
        out += [((ok, (at, at, m, None)), 0.0), (((at, at, m, 1.0), ok), 0.0), ((ok, (at, at, 1.0, m)), 0.0), (((at, at, 1.0, m),), 0.0)]
    for k in range(6):
        for x in (NAN, INF, -INF):
            c = [x if j == k else 0.0 for j in range(6)]
            out.append(((ok, ok, (tuple(c[:3]), tuple(c[3:]), 1.0, 4e14)), 10.0))
    # which is named first: the body before the softening's square, the mass before the place, the place before the speed, and that before μ
    bad = (NAN, 0.0, INF)
    out += [(((bad, bad, -1.0, -1.0),), 1e200), (((bad, bad, 1.0, -1.0),), 1e200), (((at, bad, 1.0, -1.0),), 1e200), (((at, at, 1.0, -1.0),), 1e200), (((at, at, 1.0, 1.0),), 1e200), (((at, at, 1.0, NAN),), NAN)]
    return out + [(tuple(b), math.sqrt(e)) for b, e in (drawn(rng) for _ in range(20))]


def still_rows(rng):
    """(bodies, ε²) for the energies, the centre of mass and the pull."""
    ulp = ((1e11, 0.0, 0.0), (0.0, 0.0, 0.0), 1e22, None), ((math.nextafter(1e11, INF), 0.0, 0.0), (0.0, 0.0, 0.0), 2e22, None)
    out = [(LEO, 0.0), (LEO, 1e6), (SUN_EARTH_JUPITER, 0.0), (TOGETHER, 0.0), (TOGETHER, 1e6), (FREE, 0.0), ((), 0.0), (ulp, 0.0), (ulp, 1.0)]
    out += [((((0.0, 0.0, 0.0), (0.0, 0.0, 0.0), m, None), ((1.0, 2.0, -3.0), (4.0, -5.0, 6.0), -m, None)), 0.0) for m in (1.0, 0.0)]               # a total mass of 0
    for x in (NAN, INF, -INF, 1e200, 1e-200):
        out += [((((x, 1.0, 2.0), (1.0, x, 2.0), 1e24, None), *LEO), 0.0), ((LEO[1], ((1.0, 2.0, 3.0), (0.0, 0.0, 0.0), x, None)), 4.0), ((LEO[1], ((1.0, 2.0, 3.0), (0.0, 0.0, 0.0), 1.0, x)), 4.0), (LEO, x)]
    return out + [drawn(rng) for _ in range(250)]


def cluster(clumpy, n, seed):
    """1.1.0's test clusters: bodies of 1e23 to 1e25 kg in a 2e11 m cube, with `clumpy` every other one in an off-centre clump. From IEEE arithmetic alone."""
    state, out = seed, []

    def uniform01():
        nonlocal state
        state = state + 0x9E3779B97F4A7C15 & 2 ** 64 - 1
        z = (state ^ state >> 30) * 0xBF58476D1CE4E5B9 & 2 ** 64 - 1
        z = (z ^ z >> 27) * 0x94D049BB133111EB & 2 ** 64 - 1
        return float((z ^ z >> 31) >> 11) / 2.0 ** 53
    for i in range(n):
        p = [(uniform01() - 0.5) * 2e11 for _ in range(3)]
        if clumpy and i % 2 == 0:
            p = [c * 0.01 + off for c, off in zip(p, (3e10, -2e10, 1e10))]
        out.append((tuple(p), (0.0, 0.0, 0.0), 1e23 * (1.0 + 99.0 * uniform01()), None))
    return out


def digest(values):
    """FNV-1a over the bytes of the f64s, as a signed word."""
    h = 0xCBF29CE484222325
    for v in values:
        for b in struct.pack("<d", v):
            h = (h ^ b) * 0x100000001B3 & 2 ** 64 - 1
    return h - 2 ** 64 if h >> 63 else h


RECORDED = {(0, 0.0): 0x0F2ED13D536121E7, (0, 0.5): 0x9CD030CF5E5E4EB3, (0, 0.75): 0xBAF1C2AEC7C67FB3, (0, 1.0): 0x88054F442697BC9D, (0, 2.0): 0x4A6CE25A0EDFF487,
            (1, 0.0): 0xE83DF0470862E6F9, (1, 0.5): 0x1D2C35CB7AE02488, (1, 0.75): 0x5F3340D3D3053DB5, (1, 1.0): 0x445AABAA1865CB3F, (1, 2.0): 0xADAC901D2AA008F3}


def clusters():
    """(clumpy, n, seed, ε², θ, Barnes's criterion): those that 1.0.1 recorded its results for first, which the model has to give."""
    for (clumpy, theta), want in RECORDED.items():
        got = digest(x for a in N.compute_accelerations_barnes_hut(system(cluster(clumpy, 300, 12345), 0.0), theta) for x in a)
        assert got % 2 ** 64 == want, (clumpy, theta)
        yield clumpy, 300, 12345, 0.0, theta, False
    for clumpy, n, seed in ((0, 300, 12345), (1, 300, 12345), (1, 300, 7), (0, 60, 1), (1, 61, 2), (0, 2, 3), (1, 3, 4), (1, 1000, 5)):
        for theta, barnes in ((0.5, True), (1.0, True), (1.0, False), (0.0, True), (-0.7, True), (-0.7, False), (NAN, True), (NAN, False), (INF, True), (INF, False)):
            if n < 1000 or abs(theta) == 1.0:
                yield clumpy, n, seed, 0.0, theta, barnes
    for theta in (0.5, 1.0):
        for barnes in (False, True):
            yield 1, 200, 4242, 1e16, theta, barnes


def crowded(r):
    """(bodies, ε²): two to fourteen bodies of one of several kinds: in places of their own, sharing some, in a plane or on a line, or an f64 apart."""
    n, kind, size = r.randrange(2, 15), r.randrange(6), 10.0 ** r.uniform(-2, 13)
    far = r.choice((0.0, size * T.lg(r, 1.0, 1e9)))
    places = [tuple(far + r.uniform(-size, size) for _ in range(3)) for _ in range(n)]
    if kind == 1:                                                  # some in one place
        places = [r.choice(places[:max(1, n // 2)]) for _ in range(n)]
    elif kind == 2:                                                # on the planes that cut the cubes, which belong to the upper part
        places = [tuple(size * r.randrange(-4, 5) / 4.0 for _ in range(3)) for _ in range(n)]
    elif kind == 3:
        places = [(x, y, 0.0) if r.random() < 0.8 else (x, 0.0, -0.0) for x, y, _ in places]
    elif kind == 4:                                                # neighbouring f64s, nearer than the deepest cell parts
        x, y, z = places[0]
        places[1:] = [(math.nextafter(x, r.choice((INF, -INF))) if r.random() < 0.5 else x, y, math.nextafter(z, r.choice((INF, -INF)))) if r.random() < 0.6 else p for p in places[1:]]
    elif kind == 5:                                                # a heavy corner and a light one, which tells the criteria apart
        places = [tuple(c * (0.02 if i % 3 else 1.0) for c in p) for i, p in enumerate(places)]
    masses = [T.lg(r, 1e10, 1e30) for _ in range(n)]
    eps2 = 0.0 if r.random() < 0.5 and kind not in (1, 2) else (size * T.lg(r, 1e-4, 1.0)) ** 2
    return [(p, (0.0, 0.0, 0.0), m, None if r.random() < 0.7 else m * N.G * r.uniform(0.999, 1.001)) for p, m in zip(places, masses)], eps2


def tree_rows(rng):
    """(bodies, ε², θ, Barnes's criterion)"""
    at = lambda p, m=1e24, mu=None: (tuple(p), (0.0, 0.0, 0.0), m, mu)
    s, l, p = 1e10, 1e9, (1e9, -2e9, 3e9)
    lopsided = [at([-2.0 * s] * 3, 1e20), at([2.0 * s] * 3, 1e20), at([0.05 * s] * 3, 1e30), at((0.95 * s, 0.5 * s, 0.5 * s), 1e28), at((1.05 * s, 0.5 * s, 0.5 * s), 1e20)]
    stuck = [at(p, 1e23)] * 5 + [at((1e11, 0.0, 0.0), 1e22), at((math.nextafter(1e11, INF), 0.0, 0.0), 2e22), at((1e20, 0.0, 0.0), 1e22), at((math.nextafter(1e20, INF), 0.0, 0.0), 3e22),
                                  at((-1e20, 5e10, 0.0), 1e25), at((0.0, 0.0, -7e10))]
    still = [(SUN_EARTH_JUPITER, 0.0), (LEO, 0.0), (TOGETHER, 1e6), (TOGETHER, 0.0), (lopsided, 0.0), (stuck, 1e6), ([at((0.0, 0.0, 0.0)), at((l, l, l), 9e24)], 0.0),
             ([at(p)] * 14, 4.0), ([at(p)] * 2, 0.0), ([at(p, 1e24 * (k + 1)) for k in range(7)] + [at((5e9, 5e9, 5e9))], 1.0)]
    still += [([at((0.0, 0.0, 0.0), 1.0, a), at((1.0, 2.0, 3.0), 1.0, b), at((4.0, -5.0, 6.0), 1.0, c), at((4.5, -5.5, 6.5), 1.0, c)], 0.0)                     # a μ of 0, and some that add up to 0
              for a, b, c in ((1.0, -1.0, 2.0), (0.0, 1.0, -1.0), (-0.0, -0.0, 1.0), (0.0, 0.0, 0.0), (1e200, 1e200, 1e-200))]
    still += [([at((x, 1.0, 2.0)), at((x, 3.0, -2.0)), at((1e3, y, 0.0)), at((-1e3, 5.0, 0.0))], 0.0) for x in (NAN, INF, -INF, 1e200, 1e-200) for y in (0.0, NAN, INF)]
    still += [([at((-x, 0.0, 0.0)), at((x, 0.0, 0.0)), at((0.5 * x, 0.0, 0.0)), at((0.25 * x, 0.0, 0.0))], 0.0) for x in (0.9, 1.0, 1.1, 1e-3)]                 # the least cube
    # Two that share a cell 64 cuts down, and one in the cell beside it: the two are a leaf there, summed one by one, where with a cut more they were one point.
    w = 2.0 ** -65
    deep = [at([-1.0] * 3, 1e10), at([1.0] * 3, 1e10), at((1.5 * w, 0.5 * w, 0.5 * w), 1e10), at((0.5 * w, 0.5 * w, 0.5 * w), 3e10), at((7.0 * w, 2.0 * w, 5.0 * w), 2e10)]
    for barnes in (False, True):
        s, limit = system(deep, 0.0), N.BH_MAX_DEPTH
        as_it_is = N.compute_accelerations_barnes_hut(s, 2.0, barnes)
        N.BH_MAX_DEPTH = limit + 1
        deeper = N.compute_accelerations_barnes_hut(s, 2.0, barnes)
        N.BH_MAX_DEPTH = limit
        assert as_it_is != deeper, "a row for the greatest depth that does not depend on it"
    still.append((deep, 0.0))
    out = [(b, e, theta, barnes) for b, e in still for theta in (0.0, 0.5, 1.0, 2.0) for barnes in (False, True)]
    out += [(lopsided, 0.0, theta, barnes) for theta in (0.8, 0.9, 1.5, -1.0, NAN, INF, 1e200, 1e-200, 5e-324) for barnes in (False, True)]
    out += [([at(p)], 0.0, 0.5, b) for b in (False, True)]
    for _ in range(420):
        bodies, eps2 = crowded(rng)
        out.append((bodies, eps2, rng.choice((0.3, 0.5, 0.7, 1.0, 1.0, 1.5, 2.0, 4.0)), bool(rng.randrange(2))))
    return out


def emit():
    m = G.Module("nbody")
    rng = random.Random("nbody")
    for bodies, softening in new_rows(rng):
        ins = [G.f(softening), *cells(bodies)]
        try:
            s = N.System([N.Body(*b) for b in bodies], softening)
        except FalakError as e:
            m.row("nbody::System::new", "A", ins, error.refusal(e))
            continue
        m.row("nbody::System::new", "A", ins, [G.f(s.softening_sq), G.i(len(bodies))])
    for bodies, eps2 in still_rows(rng):
        s, ins = system(bodies, eps2), [G.f(eps2), *cells(bodies)]
        each = [x for b in bodies for x in (N.Body(*b).gravitational_parameter(), N.Body(*b).kinetic_energy())]
        m.row("nbody::System", "B", ins, [G.f(x) for x in (s.kinetic_energy(), s.potential_energy(), s.total_energy(), *s.centre_of_mass(), *each)])
        if bodies:
            m.row("nbody::compute_accelerations", "B", ins, [G.f(x) for a in N.compute_accelerations(s) for x in a])
    for fn, step in (("step_leapfrog", N.step_leapfrog), ("step_rk4", N.step_rk4)):
        rows = [(LEO, 0.0, dt) for dt in (10.0, -10.0, 0.0, -0.0, NAN, INF, 1e-300, 1e10)] + [(TOGETHER, 0.0, 1.0), (TOGETHER, 1e6, 1.0), (FREE, 0.0, 3.0)]
        rows += [((((-0.0, 0.0, -0.0), (-0.0, -0.0, 0.0), 1.0, None),), 0.0, dt) for dt in (3.0, -3.0)]             # zeros of either sign, which a step back keeps apart
        for _ in range(200):
            bodies, eps2 = drawn(rng)
            rows.append((bodies, eps2, T.sgn(rng) * time_scale(bodies, eps2)[0] * T.lg(rng, 1e-5, 1.0)))
        for bodies, eps2, dt in rows:
            s = system(bodies, eps2)
            step(s, dt)
            m.row(f"nbody::{fn}", "T", [G.f(dt), G.f(eps2), *cells(bodies)], state(s))
    for bodies, eps2, dt, a, b, extrapolate in adaptive_rows(rng):
        s = system(bodies, eps2)
        got = N.step_adaptive_with(s, dt, a, b, bool(extrapolate))
        ins = [G.f(dt), G.f(a), G.f(b), G.i(extrapolate), G.f(eps2), *cells(bodies)]
        m.row("nbody::step_adaptive_with", "T", ins, [*map(G.f, got), *state(s)])
        if b == 0.0 and not extrapolate:
            m.row("nbody::step_adaptive", "T", [ins[0], ins[1], *ins[4:]], [*map(G.f, got), *state(s)])
    for bodies, eps2, total, dt, way in evolve_rows(rng):
        s, ins = system(bodies, eps2), [G.f(total), G.f(dt), G.e("Integrator", way), G.f(eps2), *cells(bodies)]
        before = copy.copy(s)
        try:
            N.evolve(s, total, dt, way)
        except FalakError as e:
            assert s.pos == before.pos and s.vel == before.vel
            m.row("nbody::evolve", "T", ins, error.refusal(e))
            continue
        m.row("nbody::evolve", "T", ins, state(s))
    way = {False: G.e("OpeningCriterion", "Geometric"), True: G.e("OpeningCriterion", "Barnes")}
    for bodies, eps2, theta, barnes in tree_rows(rng):
        got = N.compute_accelerations_barnes_hut(system(bodies, eps2), theta, barnes)
        m.row("nbody::compute_accelerations_barnes_hut_with", "T", [G.f(theta), way[barnes], G.f(eps2), *cells(bodies)], [G.f(x) for a in got for x in a])
    for clumpy, n, seed, eps2, theta, barnes in clusters():
        got = digest(x for a in N.compute_accelerations_barnes_hut(system(cluster(clumpy, n, seed), eps2), theta, barnes) for x in a)
        m.row("nbody::compute_accelerations_barnes_hut_with(cluster)", "T", [G.f(theta), way[barnes], G.i(clumpy), G.i(n), G.i(seed), G.f(eps2)], [G.i(got)])
    return m
