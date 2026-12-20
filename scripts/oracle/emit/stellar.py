"""The golden module `stellar`: the bridge to tara on plain numbers, bit for bit (ADR 013). tests/stellar.tcyr replays it.

A row's inputs are what the function takes of the star, in its record's order (mass, radius, temperature, light), then the six elements, then the rest. Each function is
drawn as the truth gate draws it, then with one to three arguments made extreme, and then with what it refuses. falak_stellar_engulfment has no row: it goes by tara's
model of a star, which has no model here; the suite holds it to a search of every age.
"""
import math
import random

import golden as G
from emit import error
from model import orbit
from model import stellar as S
from model.num import FalakError
from truth import cases as T

NAN, INF, PI = math.nan, math.inf, math.pi
AU = 149597870700.0
EARTH = (AU, 0.0167, PI / 2, 0.1, 1.8, 0.7)
SPECIAL = [0.0, -0.0, INF, -INF, NAN, 5e-324, 1.7976931348623157e308, -1.0, 1.0, 1e-300, 1e300, 1e155, PI, PI / 2, math.nextafter(1.0, 0)]
WRONG = [tuple(x if j == k else c for j, c in enumerate(EARTH)) for k in range(6) for x in (NAN, INF)] + [(AU, e, *EARTH[2:]) for e in (-0.1, 1.0, math.nextafter(1.0, 0.0))]
WRONG += [(-AU, 1.5, *EARTH[2:]), (0.0, *EARTH[1:]), (AU, 0.0167, 3.2, *EARTH[3:])]


def el(*c):
    return orbit.OrbitalElements(*c)


def orbits(r):
    a, e, i, w, nu = T.planet_orbit(r)
    return a, e, i, T.turn(r), w, nu


def crossing(r):
    m, size, a, e, i, w, planet = T.crossing(r)
    return m, size, a, e, i, T.turn(r), w, T.turn(r), planet


# name: (the inputs drawn, the model on them, ordinary inputs, which of them are the elements)
FNS = {
    "habitable_zone": (lambda r: (r.uniform(2600.0, 7200.0), T.star_light(r)), S.habitable_zone, (5772.0, 1.0), None),
    "insolation": (lambda r: (T.star_light(r), *orbits(r)), lambda l, *c: S.insolation(l, el(*c)), (1.0, *EARTH), 1),
    "equilibrium_temperature": (lambda r: (T.star_light(r), *orbits(r), r.random()), lambda l, *c: S.equilibrium_temperature(l, el(*c[:6]), c[6]), (1.0, *EARTH, 0.306), 1),
    "radial_velocity": (lambda r: (T.lg(r, 0.08, 20.0), *orbits(r), T.lg(r, 1e20, 1e29)), lambda m, *c: S.radial_velocity(m, el(*c[:6]), c[6]), (1.0, *EARTH, 5.9722e24), 1),
    "transit": (crossing, lambda m, s, *c: S.transit(m, s, el(*c[:6]), c[6]), (1.0, 1.0, *EARTH, 6378100.0), 2),
    "orbit_after_mass_loss": (lambda r: (*orbits(r), T.lg(r, 0.08, 20.0), T.lg(r, 0.08, 20.0)), lambda *c: S.orbit_after_mass_loss(el(*c[:6]), *c[6:]), (*EARTH, 1.0, 0.54), 0),
}


def emit():
    m = G.Module("stellar")
    for name, (draw, model, plain, at) in FNS.items():
        r = random.Random(name)
        rows = [plain] + [draw(r) for _ in range(300)]
        for _ in range(150):
            x = list(draw(r))
            for k in r.sample(range(len(x)), r.choice((1, 1, 2, 3)) if len(x) > 2 else 1):
                x[k] = r.choice(SPECIAL) if r.random() < 0.7 else x[k] * 2.0 ** r.randrange(-400, 400)
            rows.append(tuple(x))
        rows += [tuple(x if j == k else c for j, c in enumerate(plain)) for k in range(len(plain)) for x in (NAN, INF, -1.0, 0.0)]
        if at is not None:
            rows += [(*plain[:at], *w, *plain[at + 6:]) for w in WRONG]
        if name == "habitable_zone":
            rows += [(t, 1.0) for t in (2600.0, 7200.0, math.nextafter(2600.0, 0.0), math.nextafter(7200.0, 1e4), 5780.0)]
        if name == "equilibrium_temperature":
            rows += [(1.0, *EARTH, d) for d in (0.0, -0.0, math.nextafter(1.0, 0.0), 1.0, 1.5)]
        for x in rows:
            ins = [G.f(c) for c in x]
            try:
                got = model(*x)
            except FalakError as e:
                m.row(f"stellar::{name}", "C", ins, error.refusal(e))
                continue
            except ZeroDivisionError:                                 # where IEEE 754 has an infinity, and the port then a FALAK_ERR_MATH
                continue
            m.row(f"stellar::{name}", "C", ins, [G.f(c) for c in (got if isinstance(got, tuple) else (got,))])
    return m
