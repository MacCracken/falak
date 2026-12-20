"""The trajectories of the golden module `propagate`: whole runs by Cowell's and Encke's methods, every result bit for bit (port plan §6.1, class T).

A run's perturbation is a number: one of `PUSHES`, which tests/parity_propagate.cyr writes out too, operation for operation. Kepler's motion is in
emit/physics.py's table. `KeplerArc` is the reference that Encke's method goes on from once it has renewed it.
"""
import math
import random

import golden as G
from emit import error
from model import kepler as K
from model import orbit as O
from model import perturbation as F
from model import propagate as P
from model.num import FalakError, sqrt
from truth import cases as T

NAN, INF, PI, TAU = math.nan, math.inf, math.pi, 2 * math.pi
MU = 3.986004418e14
AIR = F.AtmosphereParams(2.2, 0.02, 3e-12, 4e5, 6e4, F.R_EARTH)
W, C = (1e-7, -2e-7, 3e-7), 1e-6


def thrust(r, v, t):
    """2 m/s² along the velocity."""
    s = 2.0 / sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
    return (s * v[0], s * v[1], s * v[2])


def pushes(mu):
    """What a run's number stands for. 0 is no callback at all."""
    j2 = lambda r, v, t: F.j2_acceleration(r, mu, F.J2_EARTH, F.R_EARTH)
    return [None, j2, lambda r, v, t: P.add3(j2(r, v, t), F.drag_acceleration(r, v, AIR)), lambda r, v, t: tuple(w * t - C * x for w, x in zip(W, v)), thrust,
            lambda r, v, t: (NAN, NAN, NAN), lambda r, v, t: (0.0, 0.0, INF if t > 50.0 else 0.0)]


def none(r, v, t):
    return (0.0, 0.0, 0.0)


def drawn(r):
    """(elements, μ, total time, dt): up to 40 steps of an orbit about the Earth or about something else, forward or back."""
    e = r.choice((0.0, T.lg(r, 1e-10, 1e-3), r.uniform(0.0, 0.8), r.uniform(0.8, 0.97)))
    near = T.lg(r, 6.6e6, 5e7) if r.random() < 0.8 else T.lg(r, 1e4, 1e12)
    mu = MU if r.random() < 0.8 else T.lg(r, 1e10, 1e21)
    a = near / (1.0 - e)
    el = (a, e, r.choice((0.0, PI, r.uniform(0.0, PI))), r.uniform(0.0, TAU), r.uniform(0.0, TAU), r.uniform(0.0, TAU))
    dt = T.lg(r, 1e-3, 0.1) * math.sqrt(near ** 3 / mu)
    return el, mu, T.sgn(r) * dt * r.uniform(0.3, 40.0), dt


LEO = (7e6, 0.01, 0.5, 1.0, 0.5, 0.0)
TIMES = [(1000.0, 100.0), (105.0, 10.0), (-105.0, 10.0), (100.000005, 10.0), (100.00002, 10.0), (99.999995, 10.0), (3.0, 10.0), (5e-324, 10.0), (0.0, 10.0), (-0.0, 10.0), (0.3, 0.1), (0.7, 0.1), (-0.7, 0.1)]
WRONG = [(NAN, 10.0), (INF, 10.0), (-INF, 10.0), (100.0, NAN), (100.0, INF), (100.0, 0.0), (100.0, -0.0), (100.0, -1.0), (1e20, 1.0), (1.0, 1e-300), (9007199254740994.0, 1.0), (-9007199254740994.0, 1.0),
         (NAN, NAN), (NAN, -1.0), (1e300, 1e-300)]


def row(m, fn, ins, run):
    """One run's row: what it gives, or why it does not."""
    try:
        got = run()
    except FalakError as e:
        m.row(fn, "T", ins, error.refusal(e))
        return
    m.row(fn, "T", ins, [G.f(x) if isinstance(x, float) else G.i(x) for x in got])


def flat(s):
    return (*s.position, *s.velocity)


def cowell(m, rng):
    start = flat(K.elements_to_state(O.OrbitalElements(*LEO), MU))
    rows = [(start, MU, t, dt, 1) for t, dt in TIMES + WRONG] + [(start, MU, 300.0, 30.0, k) for k in range(7)] + [(start, MU, -300.0, 30.0, k) for k in range(7)]
    rows += [(start, mu, 100.0, 10.0, 0) for mu in (0.0, -0.0, -1.0, NAN, INF, 5e-324, 1e300)] + [(start, mu, NAN, -1.0, 0) for mu in (NAN, -1.0)]
    rows += [(tuple(x if j == k else c for j, c in enumerate(start)), MU, 100.0, 10.0, 0) for k in range(6) for x in (NAN, INF, -INF)]
    rows += [((x, 0.0, 0.0, v, 0.0, 0.0), mu, 1.0, 1.0, 0) for x, v, mu in ((0.0, 0.0, 1.0), (0.0, 1.0, 1.0), (-0.0, -0.0, 1.0), (1e200, 1.0, 1.0), (1e-11, 0.0, 1e-30), (1.0, 1.7e308, 1.0))]
    rows += [((x, 0.0, 0.0, 0.0, 0.0, 0.0), 1.0, 1e-30, 1e-30, 0) for x in (9.9e-11, 1e-10, 1.01e-10, 1.0000000000000002e-10)]        # the pull ends where r³ is 1e-30
    rows += [(start, MU, 60.0, 20.0, 6), (start, MU, 0.0, 10.0, 5), (start, MU, 100.0, 1e9, 1), (start, MU, -100.0, 1e9, 1)]                       # infinite in the last stage alone; no step; one, far too long
    for _ in range(170):
        el, mu, total, dt = drawn(rng)
        rows.append((flat(K.elements_to_state(O.OrbitalElements(*el), mu)), mu, total, dt, rng.choice((0, 1, 2, 3, 3, 4))))
    for s, mu, total, dt, kind in rows:
        state = K.StateVector(s[:3], s[3:])
        row(m, "propagate::cowell", [*map(G.f, (*s, mu, total, dt)), G.i(kind)], lambda: flat(P.cowell(state, mu, total, dt, pushes(mu)[kind])))


def encke(m, rng):
    wrong = [tuple(x if j == k else c for j, c in enumerate(LEO)) for k in range(6) for x in (NAN, INF, -INF)]
    wrong += [(7e6, e, *LEO[2:]) for e in (-0.1, 1.0, 1.5, -5e-324)] + [(-7e6, 1.5, *LEO[2:]), (-7e6, *LEO[1:]), (0.0, *LEO[1:]), (7e6, 0.01, -0.1, 1.0, 0.5, 0.0), (7e6, 0.01, 3.2, 1.0, 0.5, 0.0)]
    plain = [(LEO, MU, t, dt, 1) for t, dt in TIMES + WRONG] + [(LEO, MU, t, 30.0, k) for t in (300.0, -300.0) for k in range(7)] + [(LEO, mu, 100.0, 10.0, 1) for mu in (0.0, -0.0, -1.0, NAN, INF)]
    plain += [(el, MU, 100.0, 10.0, 1) for el in wrong] + [(LEO, -1.0, NAN, NAN, 1), (wrong[0], MU, NAN, 10.0, 1), (wrong[0], MU, 100.0, -1.0, 1)]
    for _ in range(130):
        plain.append((*drawn(rng), rng.choice((0, 1, 2, 3, 3, 4))))
    for el, mu, total, dt, kind in plain:
        row(m, "propagate::encke", [*map(G.f, (*el, mu, total, dt)), G.i(kind)], lambda: flat(P.encke(O.OrbitalElements(*el), mu, total, dt, pushes(mu)[kind] or none)))
    far = [(*p, 1e-3) for p in plain[:70:3]] + [(LEO, MU, 600.0, 60.0, 1, x) for x in (NAN, INF, -INF, 0.0, -0.0, -1e-3, 5e-324, 1e3, 1.7e308)] + [(wrong[0], MU, 100.0, 10.0, 1, NAN), ((7e6, 1.5, *LEO[2:]), MU, 100.0, 10.0, 1, NAN)]
    far += [(LEO, MU, t, 30.0, k, x) for t in (600.0, -600.0) for k in range(7) for x in (1e-3, 1e-5, 1e-7)] + [(LEO, MU, 3000.0, 60.0, 4, 1e-3), (LEO, MU, 60.0, 60.0, 4, 1e-9)]
    for _ in range(170):
        el, mu, total, dt = drawn(rng)
        far.append((el, mu, total, dt, rng.choice((1, 2, 3, 3, 4)), T.lg(rng, 1e-9, 1e-2)))
    far += [(LEO, MU, 200.0, 40.0, 6, x) for x in (1e-3, 1e-7)]                                                                                    # infinite from the middle of a step on
    far += on_the_bound()
    for el, mu, total, dt, kind, most in far:
        def run():
            s, n = P.encke_rectified(O.OrbitalElements(*el), mu, total, dt, pushes(mu)[kind] or none, most)
            return (*flat(s), n)
        row(m, "propagate::encke_rectified", [*map(G.f, (*el, mu, total, dt)), G.i(kind), G.f(most)], run)


def on_the_bound():
    """Rectified runs of two steps, the first of which ends with the deviation on the bound to the last bit: the reference is not renewed."""
    out = []
    for dt in (100.0 + k for k in range(200)):
        seen, old = [], P.encke_rk4_step

        def spy(refs, *a):
            got = old(refs, *a)
            seen.append((sqrt(P.dot3(got[0], got[0])), sqrt(P.dot3(refs[2].position, refs[2].position))))
            return got
        P.encke_rk4_step = spy
        P.encke(O.OrbitalElements(*LEO), MU, 2.0 * dt, dt, pushes(MU)[1])
        P.encke_rk4_step = old
        (far, size), x = seen[0], seen[0][0] / seen[0][1]
        if x * size == far:
            assert P.encke_rectified(O.OrbitalElements(*LEO), MU, 2.0 * dt, dt, pushes(MU)[1], x)[1] == 0
            assert P.encke_rectified(O.OrbitalElements(*LEO), MU, 2.0 * dt, dt, pushes(MU)[1], math.nextafter(x, 0.0))[1] == 1
            out += [(LEO, MU, 2.0 * dt, dt, 1, y) for y in (x, math.nextafter(x, 0.0), math.nextafter(x, 1.0))]
        if len(out) == 9:
            return out
    raise ValueError("no deviation lands on its bound")


def nearly_falling(rng):
    """States of bound bodies that fall nearly straight, not on a line by the arc's own test, whose e rounds to 1 or more all the same."""
    out = []
    while len(out) < 4:
        v, tilt = rng.uniform(100.0, 9000.0), T.lg(rng, 2e-14, 1e-9)
        s = (7e6, 0.0, 0.0, T.sgn(rng) * v, v * tilt, 0.0)
        try:
            P.KeplerArc(K.StateVector(s[:3], s[3:]), 0.0, MU, "test")
        except FalakError as e:
            r0, v2 = 7e6, P.dot3(s[3:], s[3:])
            assert 7e6 * s[4] > 1e-14 * r0 * sqrt(v2) and 2.0 / r0 - v2 / MU > 0.0, e
            out.append(s)
    return out


def rates(m, rng):
    """Encke's term by itself, whose last digit a whole state does not show: small deviations, and some far larger than the reference."""
    for k in range(260):
        p = T.vec(rng, 1.5e6, 1e11)
        size = math.dist(p, (0.0, 0.0, 0.0)) * (T.lg(rng, 1e-9, 0.1) if k % 4 else T.lg(rng, 0.1, 30.0))
        ins = (*p, *T.vec(rng, 1.0, 1e4), *(size * c for c in T.direction(rng)), *T.vec(rng, 1e-3, 10.0), rng.choice((MU, T.lg(rng, 1e12, 1e20))), rng.uniform(-1e5, 1e5))
        kind = rng.choice((0, 1, 3, 4))
        row(m, "propagate::encke_deviation_accel", [*map(G.f, ins), G.i(kind)],
            lambda: P.encke_deviation_accel(K.StateVector(ins[:3], ins[3:6]), ins[6:9], ins[9:12], ins[12], ins[13], pushes(ins[12])[kind] or none))


def arcs(m, rng):
    """The arc through a state: at its own time, near it and turns away; and the states through which there is none."""
    rows = [((7e6, 0.0, 0.0, *v), 0.0, MU, 100.0) for v in ((0.0, 12e3, 0.0), (1e3, 0.0, 0.0), (0.0, 0.0, 0.0), (1e3, 1e-11, 0.0), (1e3, 1e-10, 0.0), (0.0, math.sqrt(MU / 7e6), 0.0), (0.0, 0.0, 7546.0), (0.0, 10671.0, 0.0),
                                                          (0.0, math.sqrt(2.0 * MU / 7e6), 0.0), (NAN, 1.0, 1.0), (INF, 1.0, 1.0), (0.0, 1e200, 0.0))]
    rows += [((0.0, 0.0, 0.0, 1.0, 1.0, 1.0), 0.0, MU, 1.0), ((1e200, 1.0, 1.0, 0.0, 1e-100, 0.0), 0.0, MU, 1.0), ((7e6, 0.0, 0.0, 0.0, 7500.0, 0.0), NAN, MU, 1.0), ((7e6, 0.0, 0.0, 0.0, 7500.0, 0.0), 0.0, MU, INF)]
    rows += [((1.0, 0.0, 0.0, 0.0, 1.0, 0.0), 0.0, 1.0, t) for t in (0.0, 1e-9, 1.0, PI, TAU, 100.0, -100.0)]                             # a circle to the bit: e is 0
    rows += [(s, 0.0, MU, 10.0) for s in nearly_falling(rng)] + [((1e10, 0.0, 0.0, 0.0, 1e145, 0.0), 0.0, 1e300, 1.0)]                             # and one whose √(μa) overflows
    for _ in range(240):
        el, mu, _, _ = drawn(rng)
        n = math.sqrt(mu / el[0] ** 3)
        epoch = rng.choice((0.0, rng.uniform(-1.0, 1.0) / n, T.lg(rng, 1.0, 1e3) / n))
        rows.append((flat(K.elements_to_state(O.OrbitalElements(*el), mu)), epoch, mu, epoch + T.sgn(rng) * T.lg(rng, 1e-9, 1e3) / n))
    for s, epoch, mu, t in rows:
        row(m, "propagate::KeplerArc", [G.f(x) for x in (*s, epoch, mu, t)], lambda: flat(P.KeplerArc(K.StateVector(s[:3], s[3:]), epoch, mu, "test").state_at(t)))


def runs(m):
    rng = random.Random("propagate")
    cowell(m, rng)
    encke(m, rng)
    arcs(m, rng)
    rates(m, rng)
