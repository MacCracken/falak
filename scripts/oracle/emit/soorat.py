"""The golden module `soorat`: what is drawn of an orbit, every number of it bit for bit (port plan §6.1, class T).

A short line is in its row whole. A long one, named `…(digest)`, is told by the FNV-1a digest of all its f64s in order, as nbody.py's clusters are. A count below
0, which Rust cannot be given, has no row: tests/soorat.tcyr has those.
"""
import math
import random

import golden as G
from emit import error
from emit.nbody import digest
from model import kepler as K
from model import orbit as O
from model import soorat as S
from model import transfer as L
from model.num import FalakError, sqrt
from truth import cases as T

NAN, INF, PI, TAU = math.nan, math.inf, math.pi, 2 * math.pi
MU = 3.986004418e14
LEO = (6.771e6, 0.0005, 0.9, 1.0, 0.5, 0.3)
J2000 = 2451545.0


def drawn(r):
    """(elements, μ): an ellipse about the Earth, or about something else."""
    e = r.choice((0.0, T.lg(r, 1e-10, 1e-2), r.uniform(0.0, 0.8), 1.0 - T.lg(r, 1e-6, 0.2)))
    q, mu = (T.lg(r, 6.5e6, 5e7), MU) if r.random() < 0.8 else (T.lg(r, 1e3, 1e12), T.lg(r, 1e5, 1e21))
    return (q / (1.0 - e), e, r.choice((0.0, PI / 2, PI, r.uniform(0.0, PI))), r.uniform(0.0, TAU), r.uniform(0.0, TAU), r.uniform(0.0, TAU)), mu


def row(m, fn, ins, run):
    try:
        got = run()
    except FalakError as e:
        m.row(fn, "T", ins, error.refusal(e))
        return
    m.row(fn, "T", ins, [G.i(x) if isinstance(x, int) else G.f(x) for x in got])


WRONG = [tuple(x if j == k else c for j, c in enumerate(LEO)) for k in range(6) for x in (NAN, INF, -INF)]
WRONG += [(6.771e6, e, *LEO[2:]) for e in (-0.1, 1.0, math.nextafter(1.0, 0.0), 1.5, -INF)] + [(a, *LEO[1:]) for a in (0.0, -0.0, -6.771e6, 5e-324, 1e200)] + [(-6.771e6, 1.5, *LEO[2:]), (*LEO[:2], -0.1, *LEO[3:]), (*LEO[:2], 3.2, *LEO[3:])]


def paths(m, rng):
    rows = [(LEO, MU, n) for n in (0, 1, 2, 3, 24, 360)] + [(el, MU, 3) for el in WRONG] + [(LEO, mu, 3) for mu in (0.0, -1.0, NAN, INF, 5e-324, 1e300)] + [((7e6, 1.0, *LEO[2:]), -1.0, 3), ((-7e6, 0.1, *LEO[2:]), -1.0, 0)]
    rows += [(*drawn(rng), rng.randrange(1, 25)) for _ in range(110)] + [(*drawn(rng), rng.randrange(25, 400)) for _ in range(12)]
    for el, mu, n in rows:
        for eci in (False, True):
            def run():
                p = S.orbit_path(O.OrbitalElements(*el), mu, n, eci)
                every = [p.period, p.semi_major_axis, p.eccentricity, *(c for q in p.points for c in q), *p.speeds]
                return every if n < 25 else [digest(every), n]
            row(m, f"soorat::OrbitPath::from_elements{'_eci' if eci else ''}" + ("" if n < 25 else "(digest)"), [*map(G.f, (*el, mu)), G.i(n)], run)


def tracks(m, rng):
    rows = [(LEO, MU, J2000, k, n) for k, n in ((1, 24), (2, 12), (0, 5), (5, 0), (0, 0), (5, 1), (3, 8), (1, 1), (16, 90))] + [(el, MU, J2000, 1, 4) for el in WRONG] + [(LEO, mu, J2000, 1, 4) for mu in (0.0, -1.0, NAN, INF)]
    rows += [(LEO, MU, jd, 1, 4) for jd in (NAN, INF, -INF, 0.0, 1e15, 2460389.5)] + [((7e6, 1.0, *LEO[2:]), MU, J2000, 1, 0), ((7e6, 1.0, *LEO[2:]), MU, J2000, 1, 2), ((7e6, 0.1, 4.0, *LEO[3:]), -1.0, J2000, 1, 2)]
    for _ in range(130):
        el, mu = drawn(rng)
        k = rng.randrange(1, 5)
        rows.append((el, mu, rng.uniform(2440000.0, 2470000.0), k, rng.randrange(1, 25 // k + 1)))
    rows += [(*drawn(rng), rng.uniform(2440000.0, 2470000.0), rng.randrange(1, 30), rng.randrange(10, 40)) for _ in range(12)]
    for el, mu, jd, k, n in rows:
        def run():
            t = S.ground_track(O.OrbitalElements(*el), mu, jd, k, n)
            every = [*(c for q in t.points for c in q), *t.altitudes]
            return [*every, *t.orbit_numbers, len(t.points)] if k * n < 25 else [digest(every), sum(t.orbit_numbers), len(t.points)]
        row(m, "soorat::GroundTrack::from_elements" + ("" if k * n < 25 else "(digest)"), [*map(G.f, (*el, mu, jd)), G.i(k), G.i(n)], run)


def transfers(m, rng):
    r1, r2 = (7e6, 0.0, 0.0), (0.0, 7e6, 0.0)
    tof = K.orbital_period(7e6, MU) / 4.0
    sol = L.lambert(r1, r2, tof, MU, True)
    good = (r1, r2, sol.v1, sol.v2, tof, MU)
    rows = [(*good, n) for n in (0, 1, 2, 3, 25)] + [(r1, r2, sol.v1, sol.v2, t, MU, n) for t in (0.0, -0.0, -100.0, NAN, INF, 5.0, 10.0, 25.0, 1e-300) for n in (2, 4)] + [(r1, r2, sol.v1, sol.v2, 100.0, mu, 3) for mu in (0.0, -1.0, NAN, INF, 5e-324)]
    odd = [(0.0, 0.0, 0.0), (NAN, 0.0, 0.0), (INF, 1.0, 1.0), (1e200, 0.0, 0.0), (1e-200, 0.0, 0.0)]
    rows += [(v, r2, sol.v1, sol.v2, 100.0, MU, 3) for v in odd] + [(r1, v, sol.v1, sol.v2, 100.0, MU, 3) for v in odd] + [(r1, r2, v, sol.v2, 100.0, MU, 3) for v in odd] + [(r1, r2, sol.v1, v, 100.0, MU, 3) for v in odd]
    while len(rows) < 170:
        a, b = T.vec(rng, 6.6e6, 2e7), T.vec(rng, 6.6e6, 2e7)
        t = rng.uniform(300.0, 4000.0)
        try:
            s = L.lambert(a, b, t, MU, rng.random() < 0.5)
        except FalakError:
            continue
        rows.append((a, b, s.v1, s.v2, t, MU, rng.randrange(2, 31)))
    for a, b, v1, v2, t, mu, n in rows:
        def run():
            x = S.transfer_trajectory(a, b, L.LambertSolution(v1, v2), t, mu, n)
            return [*(c for q in x.points for c in q), *(c for q in x.burns for c in q), x.total_delta_v, x.transfer_time]
        row(m, "soorat::TransferTrajectory::from_lambert", [*map(G.f, (*a, *b, *v1, *v2, t, mu)), G.i(n)], run)


def departures(m, rng):
    """The Δv to the circular orbit: turned every way, on either side of where a velocity counts as radial, and with no radius."""
    rows = [((7e6, 0.0, 0.0), 7e6, v, MU) for v in ((0.0, 7546.0, 0.0), (0.0, 0.0, -7546.0), (1e4, 0.0, 0.0), (0.0, 0.0, 0.0), (-0.0, 0.0, 0.0), (NAN, 0.0, 0.0), (INF, 1.0, 0.0), (1e200, 1e200, 0.0))]
    rows += [((7e6, 0.0, 0.0), 7e6, (1e4, 1e4 * x, 0.0), MU) for x in (9e-13, math.nextafter(1e-12, 0.0), 1e-12, math.nextafter(1e-12, 1.0), 1.1e-12, 1e-9)] + [((0.0, 0.0, 0.0), 0.0, (1.0, 2.0, 3.0), MU), ((7e6, 0.0, 0.0), 7e6, (0.0, 7546.0, 0.0), -1.0), ((7e6, 0.0, 0.0), 0.0, (0.0, 1.0, 0.0), 0.0)]
    for _ in range(200):
        *s, mu = T.bound_state(rng)
        p = tuple(s[:3])
        rows.append((p, sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]), tuple(s[3:]), mu))
    for p, r, v, mu in rows:
        row(m, "soorat::circular_departure_dv", [*map(G.f, (*p, r, *v, mu))], lambda: [S.circular_departure_dv(p, r, v, mu)])


def emit():
    m = G.Module("soorat")
    rng = random.Random("soorat")
    paths(m, rng)
    tracks(m, rng)
    transfers(m, rng)
    departures(m, rng)
    return m
