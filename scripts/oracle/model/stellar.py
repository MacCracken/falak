"""src/stellar.cyr, the bridge to tara (ADR 013): what a planet receives from a star, what is seen of it, and its orbit as the star loses mass.

Not of 1.1.0: the formulas are the published ones, worked out so that no digit that the arguments determine is lost. tara's constants are read from the bundle
in lib/, to the bit. A star comes as its mass, radius and light in the Sun's, and its temperature (K).
"""
import re
from pathlib import Path
from typing import NamedTuple

import constants as K
import mpfr_ref as M
import published

from . import kepler, orbit
from .ephemeris import overlap_fraction
from .num import FRAC_PI_2, PI, abs_, asin, cos, ensure_finite, finite, invalid, max_, min_, require_finite, shown, sin, sqrt

_TARA = (Path(__file__).resolve().parents[3] / "lib/tara.cyr").read_text(encoding="utf-8")
GM_SUN, L_SUN, R_SUN = (M.from_decimal(re.search(rf"(?m)^const TARA_{n} = ([\d.]+);", _TARA)[1]) for n in ("GM_SUN", "L_SUN", "R_SUN"))
G, AU, SIGMA = K.value("G"), K.value("AU_METRES"), K.value("STEFAN_BOLTZMANN")      # tara cuts σ after ten digits
ZONE = [[M.from_decimal(c.lstrip("-")) * (-1.0 if c[0] == "-" else 1.0) for c in limit] for limit in published.kopparapu2014().values()]
CELLS = 64                              # how finely half a turn is walked to find where the two centres are nearest
MAX_ITER = 100


class HabitableZone(NamedTuple):
    recent_venus: float
    runaway_greenhouse: float
    maximum_greenhouse: float
    early_mars: float


class Transit(NamedTuple):
    probability: float
    impact_parameter: float
    depth: float
    duration: float
    full_duration: float


def require_positive(value, what):
    require_finite(value, what)
    if value <= 0.0:
        raise invalid(f"{what} must be positive, got {shown(value)}")


def require_orbit(el):
    """The planet's elements, checked as falak_orbital_elements_new does, and closed."""
    orbit.new(*el)
    if not el.eccentricity < 1.0:
        raise invalid(f"a planet's orbit must be an ellipse (e < 1), got e = {shown(el.eccentricity)}")


@finite("stellar::habitable_zone")
def habitable_zone(temperature, light):
    require_positive(light, "the star's luminosity")
    require_finite(temperature, "the star's temperature")
    if not 2600.0 <= temperature <= 7200.0:
        raise invalid(f"the habitable zone is known for stars from 2600 to 7200 K, got {shown(temperature)}")
    t = temperature - 5780.0
    out = []
    for s, a, b, c, d in ZONE:
        flux = s + t * (a + t * (b + t * (c + t * d)))
        out.append(sqrt(light / flux) * AU)
    return HabitableZone(*out)


@finite("stellar::insolation")
def insolation(light, el):
    require_positive(light, "the star's luminosity")
    require_orbit(el)
    a, e = el.semi_major_axis, el.eccentricity
    return light * L_SUN / (4.0 * PI * a * a * sqrt((1.0 - e) * (1.0 + e)))


@finite("stellar::equilibrium_temperature")
def equilibrium_temperature(light, el, albedo):
    flux = insolation(light, el)
    require_finite(albedo, "the albedo")
    if not 0.0 <= albedo < 1.0:
        raise invalid(f"the albedo must be in [0, 1), got {shown(albedo)}")
    return sqrt(sqrt(flux * (1.0 - albedo) / (4.0 * SIGMA)))


@finite("stellar::radial_velocity")
def radial_velocity(mass, el, planet_mass):
    require_positive(mass, "the star's mass")
    require_positive(planet_mass, "the planet's mass")
    require_orbit(el)
    a, e, w = el.semi_major_axis, el.eccentricity, el.argument_of_periapsis
    pull = G * planet_mass
    most = pull * sin(el.inclination) / sqrt((mass * GM_SUN + pull) * (a * ((1.0 - e) * (1.0 + e))))
    return (most * (cos(w + el.true_anomaly) + e * cos(w)), most)


def orbit_after_mass_loss(el, before, after):
    require_positive(before, "the star's mass before")
    require_positive(after, "the star's mass after")
    require_orbit(el)
    return orbit.new(ensure_finite(el.semi_major_axis * before / after, "stellar::orbit_after_mass_loss"), *el[1:])


class Sky:
    """The planet's place on the sky beside its star, by the angle x past the conjunction: the true anomaly is x + π/2 − ω. With p the semi-latus rectum and
    q = 1 + e cos ν its distance from the star is p/q, and on the sky h times that, h² = sin²x + cos²x cos²i."""

    def __init__(self, el):
        self.e, self.p = el.eccentricity, kepler.semi_latus_rectum_from(el.semi_major_axis, el.eccentricity)
        self.start = FRAC_PI_2 - el.argument_of_periapsis
        s, c = sin(el.inclination), cos(el.inclination)
        self.s2, self.c2 = s * s, c * c

    def at(self, x):
        """(h, q, dq/dν, sin x cos x sin²i, e cos ν)"""
        s, c, nu = sin(x), cos(x), x + self.start
        return sqrt(s * s + c * c * self.c2), kepler.conic_denominator(self.e, nu), -self.e * sin(nu), s * c * self.s2, self.e * cos(nu)

    def slope(self, x):
        """(half the derivative of the separation's square, over p²/q³; that one's derivative)"""
        h, q, dq, g, ec = self.at(x)
        c = cos(x)
        return g * q - h * h * dq, (2.0 * c * c - 1.0) * self.s2 * q - g * dq + h * h * ec

    def separation(self, x):
        h, q, *_ = self.at(x)
        return self.p * h / q

    def nearest(self):
        """The x at which the centres are nearest, in the dip that holds the conjunction; ±π/2 when it has none."""
        f, _ = self.slope(0.0)
        if f == 0.0:
            return 0.0
        way = 1.0 if f < 0.0 else -1.0
        last, k = 0.0, 1
        while True:
            x = way * (FRAC_PI_2 * float(k) / float(CELLS))
            f, _ = self.slope(x)
            if (f > 0.0) if way > 0.0 else (f < 0.0):
                break
            if k == CELLS:
                return x
            last, k = x, k + 1
        return root(self.slope, min_(last, x), max_(last, x), last)

    def contact(self, radius, middle, way):
        """Where the centres are `radius` apart, on one side of where they are nearest."""
        def gap(x):
            h, q, dq, g, _ = self.at(x)
            return self.p * h - radius * q, self.p * (g / h) - radius * dq
        step = radius / self.p
        last = middle
        while True:
            x = last + way * step
            if abs_(x) >= FRAC_PI_2:
                x = way * FRAC_PI_2
                break
            if gap(x)[0] > 0.0:
                break
            last, step = x, 2.0 * step
        return root(gap, min_(last, x), max_(last, x), x)

    def time_between(self, x1, x2, el, mu):
        """The time from one place to another, less than half a turn on. By the half differences of the eccentric anomaly, so that a short one keeps its digits."""
        a, half = el.semi_major_axis, 0.5 * (x2 - x1)
        g = sqrt(self.p / self.at(x1)[1] * (self.p / self.at(x2)[1])) / a
        s = g * sin(half) / sqrt((1.0 - self.e) * (1.0 + self.e))
        de = 2.0 * asin(min_(s, 1.0))
        return (kepler.x_minus_sin(de) + 2.0 * s * g * cos(half)) / kepler.mean_motion(a, mu)


def root(fn, lo, hi, x):
    """Where fn, (a value, its slope), crosses 0 between lo and hi: Newton's method held to the bracket, to the last places."""
    up = fn(hi)[0] > 0.0
    for _ in range(MAX_ITER):
        f, df = fn(x)
        if f == 0.0:
            return x
        if (f > 0.0) == up:
            hi = x
        else:
            lo = x
        new = x - f / df if df != 0.0 else hi
        if not lo < new < hi:
            new = 0.5 * (lo + hi)
        if abs_(new - x) <= 2.0 ** -52 * abs_(new) or new == x:
            return new
        x = new
    return x


@finite("stellar::transit")
def transit(mass, radius, el, planet_radius):
    require_positive(mass, "the star's mass")
    require_positive(radius, "the star's radius")
    require_positive(planet_radius, "the planet's radius")
    require_orbit(el)
    star = radius * R_SUN
    both = star + planet_radius
    nearest = el.semi_major_axis * (1.0 - el.eccentricity)
    if not nearest > both:
        raise invalid(f"the planet touches its star: its periapsis is at {shown(nearest)} m, and the two radii are {shown(both)} m")
    sky = Sky(el)
    chance = both / sky.p
    middle = sky.nearest()
    apart = sky.separation(middle)
    if not apart < both:
        return Transit(chance, apart / star, 0.0, 0.0, 0.0)
    mu = mass * GM_SUN
    whole = sky.time_between(sky.contact(both, middle, -1.0), sky.contact(both, middle, 1.0), el, mu)
    inner = star - planet_radius
    full = sky.time_between(sky.contact(inner, middle, -1.0), sky.contact(inner, middle, 1.0), el, mu) if apart < inner else 0.0
    return Transit(chance, apart / star, overlap_fraction(apart, planet_radius, star), whole, full)
