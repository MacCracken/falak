"""Stars and their planets, from definitions: the paper's fit taken exactly, the light over a sphere, the star's motion about the common centre, and a transit by
the places where the discs touch on the true orbit, its time by Kepler's equation."""
from fractions import Fraction as Q

import published as P

from . import real as T
from .forces import exact
from .motion import X
from .real import Real, acos, atan2, cos, held, pi, sin, sqrt

SUN = P.iau2015_b3()


def star(mass, radius=1):
    return Real(mass) * held(Real(Q(SUN["GM"]))), Real(radius) * held(Real(Q(SUN["R"])))


def watts(light):
    return Real(light) * held(Real(Q(SUN["L"])))


def habitable_zone(temperature, light):
    t, light = X(temperature, light)
    t = t - 5780
    return [sqrt(light / sum((Real(Q(c)) * t ** k for k, c in enumerate(limit)), Real(0))) * exact("AU_METRES") for limit in P.kopparapu2014().values()]


def insolation(light, a, e):
    """The flux L/(4πr²) averaged over the time: the mean of 1/r² over an orbit is 1/(a²√(1 − e²))."""
    a, e = X(a, e)
    return watts(light) / (4 * pi() * a ** 2 * sqrt(1 - e ** 2))


def equilibrium_temperature(light, a, e, albedo):
    return sqrt(sqrt(insolation(light, a, e) * (1 - Real(albedo)) / (4 * exact("STEFAN_BOLTZMANN"))))


def radial_velocity(mass, a, e, i, w, nu, planet):
    """The star's speed away from an observer on the z axis: the planet's towards them, by the ratio of the masses. And the factor K of (cos(ω + ν) + e cos ω)."""
    a, e, i, w, nu = X(a, e, i, w, nu)
    gm, _ = star(mass)
    pull = exact("G") * Real(planet)
    both, p = gm + pull, a * (1 - e ** 2)
    speed = sqrt(both / p)
    # The velocity in the orbit's plane is speed·(−sin ν, e + cos ν), and z takes sin ω sin i of the first axis and cos ω sin i of the second.
    towards = speed * (-sin(nu) * sin(w) * sin(i) + (e + cos(nu)) * cos(w) * sin(i))
    return [towards * pull / both, speed * sin(i) * pull / both]


def orbit_after_mass_loss(a, before, after):
    return Real(a) * Real(before) / Real(after)


def _root(f, lo, hi):
    """Where f crosses 0 between lo and hi: halved to 2^-30 of the bracket, then Newton's steps with a slope by differences."""
    x = T.bisect(f, lo, hi, 30)
    h = abs(hi - lo) * Real(Q(1, 2 ** 110))
    return T.newton(f, lambda y: (f(y + h) - f(y - h)) / (2 * h), x, limit=40)


def transit(mass, radius, a, e, i, w, planet):
    a, e, i, w, planet = X(a, e, i, w, planet)
    gm, rs = star(mass, radius)
    p, ci2 = a * (1 - e ** 2), cos(i) ** 2
    half = pi() / 2
    dist = lambda x: p / (1 + e * sin(w - x))                        # ν = x + π/2 − ω
    apart = lambda x: dist(x) * sqrt(sin(x) ** 2 + cos(x) ** 2 * ci2)

    def slope(x):
        """Half the derivative of the separation's square, over p²/q³, by the quotient rule."""
        q, dq = 1 + e * sin(w - x), -e * cos(w - x)
        return sin(x) * cos(x) * (1 - ci2) * q - (sin(x) ** 2 + cos(x) ** 2 * ci2) * dq
    # The dip that holds the conjunction: down from x = 0 to where the separation grows again.
    middle, s0 = Real(0), slope(Real(0))
    if abs(s0) > Real(Q(1, 2 ** 200)):
        way = -1 if s0 > 0 else 1
        last = Real(0)
        for k in range(1, 65):
            x = way * half * k / 64
            if (slope(x) > 0) == (way > 0):
                middle = _root(slope, min(last, x), max(last, x))
                break
            last = x
        else:
            middle = way * half
    near = apart(middle)
    both, inner = rs + planet, rs - planet
    chance = both / p
    if not near < both:
        return [chance, near / rs, Real(0), Real(0), Real(0)]

    def lasts(r):
        ends = []
        for way in (-1, 1):
            last, step = middle, r / p
            while True:
                x = last + way * step
                if abs(x) >= half:
                    x = way * half
                    break
                if apart(x) > r:
                    break
                last, step = x, 2 * step
            ends.append(_root(lambda y: apart(y) - r, min(last, x), max(last, x)))
        m = []
        for x in ends:                                                # Kepler's equation, E from the place itself
            nu = x + half - w
            big = atan2(sqrt(1 - e ** 2) * sin(nu), e + cos(nu))
            m.append(big - e * sin(big))
        gap = m[1] - m[0]
        return (gap if gap >= 0 else gap + 2 * pi()) * sqrt(a ** 3 / gm)
    if near <= inner:
        depth = (planet / rs) ** 2
    elif near <= -inner:
        depth = Real(1)
    else:
        a1 = acos((near ** 2 + planet ** 2 - rs ** 2) / (2 * near * planet))
        a2 = acos((near ** 2 + rs ** 2 - planet ** 2) / (2 * near * rs))
        depth = (planet ** 2 * (a1 - sin(a1) * cos(a1)) + rs ** 2 * (a2 - sin(a2) * cos(a2))) / (pi() * rs ** 2)
    return [chance, near / rs, depth, lasts(both), lasts(inner) if near < inner else Real(0)]
