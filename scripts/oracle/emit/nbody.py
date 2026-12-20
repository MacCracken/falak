"""The golden module `nbody`: systems of bodies, their gravity, and the integrators, every result bit for bit (port plan §6.1, class T).

A row's inputs end with a system: the softening, or its square, and eight cells a body, its place, its velocity, its mass and its μ, which
is `n:` for a body that pulls with G times its mass. tests/parity_nbody.cyr builds the system from them as they are, so a row can hold what
System::new would refuse. The places, speeds and steps are drawn as the truth gate draws them (truth/cases.py), and wider: the formulas were
held to the exact values on systems like these before they were ported.
"""
import copy
import math
import random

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
    return m
