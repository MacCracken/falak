"""The golden module `physics`: the bridge to impetus, bit for bit (ADR 014). tests/physics.tcyr replays it.

A row's inputs are the anchor (its place and velocity, μ, J2 and the planet's radius), then what the function takes of a body. `step` is falak_physics_step, some
steps of it, for one ball that touches nothing: impetus's arithmetic for such a body is in the model. Contacts, joints and spins have no row; the suite holds them to
what they must keep. Each function is drawn as the truth gate draws it, then with one to three arguments made extreme, and then with what it refuses.
"""
import math
import random

import golden as G
from emit import error
from model import physics as P
from model.num import FalakError
from truth import cases as T

NAN, INF = math.nan, math.inf
EARTH = (6778000.0, 0.0, 0.0, 0.0, 4760.0, 6000.0, 3.986004418e14, T.J2, T.BODY)
SPECIAL = [0.0, -0.0, INF, -INF, NAN, 5e-324, 1.7976931348623157e308, -1.0, 1.0, 1e-300, 1e300, 1e155, 1e-10, 1e60]
PLACE, SPEED, TURN, MOMENTS = (12.0, -30.0, 5.0), (0.01, -0.02, 0.005), (0.5, 0.5, -0.5, 0.5), (10.0, 400.0, 405.0)


def anchor(r):
    at, v, rest = T.world(r)
    return (*at, *v, *rest)


def made(c):
    return P.Anchor(tuple(c[:3]), tuple(c[3:6]), *c[6:9])


def steps(*c):
    a, p, v, dt, n = made(c), c[9:12], c[12:15], c[15], c[16]
    for _ in range(n):
        a, p, v = P.free_step(a, p, v, dt)
    return (*p, *v, *a.position, *a.velocity)


def axes(*c):
    x = P.orbital_axes(made(c))
    return (*x.radial, *x.along, *x.normal, x.rate)


def near(r, c):
    return T.within(r, c[:3])


# name: (what a body's part is drawn as, the model, an ordinary body)
FNS = {
    "anchor": (lambda r, a: (), lambda *c: (lambda x: (*x.position, *x.velocity, x.mu, x.j2, x.radius))(P.anchor(c[:3], c[3:6], *c[6:])), ()),
    "tide": (lambda r, a: near(r, a), lambda *c: P.tide(made(c), c[9:]), PLACE),
    "gradient_torque": (lambda r, a: (*near(r, a), *T.quaternion(r), *(T.lg(r, 1.0, 1e5) for _ in range(3))), lambda *c: P.gradient_torque(made(c), c[9:12], c[12:16], c[16:]),
                        (*PLACE, *TURN, *MOMENTS)),
    "to_world": (lambda r, a: tuple(x + y for x, y in zip(a, (*near(r, a), *T.vec(r, 1e-6, 50.0)))), lambda *c: P.to_world(made(c), c[9:12], c[12:]),
                 tuple(x + y for x, y in zip(EARTH, (*PLACE, *SPEED)))),
    "from_world": (lambda r, a: (*near(r, a), *T.vec(r, 1e-6, 50.0)), lambda *c: P.from_world(made(c), c[9:12], c[12:]), (*PLACE, *SPEED)),
    "orbital_axes": (lambda r, a: (), axes, ()),
    "step": (lambda r, a: (*near(r, a), *T.vec(r, 1e-6, 120.0), r.choice((1 / 60, 0.25, T.lg(r, 1e-4, 0.49)))), lambda *c: steps(*c, 3), (*PLACE, *SPEED, 0.25)),
}


def emit():
    m = G.Module("physics")
    for name, (draw, model, plain) in FNS.items():
        r = random.Random(name)
        rows = [(*EARTH, *plain)]
        for k in range(300):
            a = anchor(r)
            rows.append((*a, *draw(r, a)))
        for _ in range(150):
            a = anchor(r)
            x = [*a, *draw(r, a)]
            for k in r.sample(range(len(x)), r.choice((1, 1, 2, 3))):
                x[k] = r.choice(SPECIAL) if r.random() < 0.7 else x[k] * 2.0 ** r.randrange(-400, 400)
            rows.append(tuple(x))
        rows += [tuple(x if j == k else c for j, c in enumerate(rows[0])) for k in range(len(rows[0])) for x in (NAN, INF, -1.0, 0.0)]
        rows += [(*(0.0 for _ in range(3)), *rows[0][3:]), (1e-11, 0.0, 0.0, *rows[0][3:]), (*EARTH[:3], 7000.0, 0.0, 0.0, *rows[0][6:])]
        if plain and name != "to_world":
            rows += [(*EARTH, -EARTH[0], 0.0, 0.0, *plain[3:]), (*EARTH, 0.0, 0.0, 0.0, *plain[3:]), (*EARTH, -EARTH[0] + 1e-3, 0.0, 0.0, *plain[3:])]
        if plain and name != "to_world":                               # an anchor a fifth of a nanometre from the centre, and a body nearer
            rows += [(2e-10, 0.0, 0.0, *EARTH[3:6], 1e-30, j2, 1.0, -1.5e-10, 0.0, 0.0, *plain[3:]) for j2 in (0.0, 0.1)]
        if name == "step":
            rows += [(*EARTH, *PLACE, *SPEED, dt) for dt in (P.LONGEST, math.nextafter(P.LONGEST, 0.0), 0.5, 1.0)]
            rows += [(*EARTH, *PLACE, *v, 0.25) for v in ((100.0, 0.0, 0.0), (90.0, 90.0, 10.0), (0.0, 0.0, 0.0), (-0.0, 0.0, -0.0))]
        for x in rows:
            ins = [G.f(c) for c in x]
            if name == "step" and not (math.isfinite(x[15]) and x[15] > 0.0):
                continue                                               # impetus makes no world with such a step
            try:
                got = model(*x)
            except FalakError as e:
                m.row(f"physics::{name}", "C", ins, error.refusal(e))
                continue
            except (ZeroDivisionError, OverflowError):                 # where IEEE 754 has an infinity, and the port then a FALAK_ERR_MATH
                continue
            m.row(f"physics::{name}", "C", ins, [G.f(c) for c in got])
    return m
