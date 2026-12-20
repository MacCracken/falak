"""src/physics.cyr, the bridge to impetus (ADR 014): a world of rigid bodies whose origin, the anchor, falls freely about a planet.

Not of 1.1.0. What a body feels there is the pull at its place less the pull at the anchor. Both are ten million times larger than that a few metres off, so
neither is worked out: Battin's form gives the central body's, and the same splitting the bulge's. `free_step` is falak_physics_step for one body that
touches nothing and is a point, with impetus's arithmetic for such a body.
"""
from typing import NamedTuple

from . import kepler, perturbation, propagate
from .num import FalakError, div, ensure_finite, finite, invalid, powi, require_all_finite, require_finite, shown, sqrt

NEAREST = 1e-10                         # (m) as near the planet's centre there is no direction to it (third_body_acceleration)
LONGEST = 0.49951171875                 # (s) in a step shorter than this impetus cannot put a body to sleep: half a second less a thousandth


class Anchor(NamedTuple):
    position: tuple
    velocity: tuple
    mu: float
    j2: float
    radius: float


class Axes(NamedTuple):
    radial: tuple
    along: tuple
    normal: tuple
    rate: float


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a, b):
    return a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]


def require_anchor(a):
    require_all_finite(a.position, "the anchor's position")
    require_all_finite(a.velocity, "the anchor's velocity")
    require_finite(a.mu, "the anchor's mu")
    if a.mu <= 0.0:
        raise invalid(f"the anchor's mu must be positive, got {shown(a.mu)}")
    require_finite(a.j2, "the anchor's J2")
    require_finite(a.radius, "the planet's radius")
    if a.radius < 0.0:
        raise invalid(f"the planet's radius must not be negative, got {shown(a.radius)}")
    if sqrt(_dot(a.position, a.position)) < NEAREST:
        raise invalid("the anchor is at the planet's centre")


def anchor(position, velocity, mu, j2, radius):
    a = Anchor(tuple(position), tuple(velocity), mu, j2, radius)
    require_anchor(a)
    return a


def _bulge(a, p):
    """J2's acceleration at the place p of the world, less the anchor's. With s and d the distances of the anchor and of the place from the centre, d^-5 is s^-5 less
    a part that q = (d² − s²)/s² gives without a subtraction, and so is d^-7."""
    x0, y0, z0 = a.position
    s2 = _dot(a.position, a.position)
    q = (p[0] * (p[0] + 2.0 * x0) + p[1] * (p[1] + 2.0 * y0) + p[2] * (p[2] + 2.0 * z0)) / s2
    x, y, z = x0 + p[0], y0 + p[1], z0 + p[2]
    d2 = x * x + y * y + z * z
    s, d = sqrt(s2), sqrt(d2)
    root = d / s
    c5 = powi(root, 5)
    c7 = powi(root, 7)
    less5 = div(-q * (5.0 + q * (10.0 + q * (10.0 + q * (5.0 + q)))), c5 * (1.0 + c5))
    less7 = div(-q * (7.0 + q * (21.0 + q * (35.0 + q * (35.0 + q * (21.0 + q * (7.0 + q)))))), c7 * (1.0 + c7))
    k = -1.5 * a.j2 * a.mu * a.radius * a.radius / (s2 * s2 * s)
    u = z0 * z0 / s2                                # the anchor's share of z²
    w = p[2] * (z + z0) / s2                        # and what the place adds to it
    out = []
    for at, off, n in ((x0, p[0], 1.0), (y0, p[1], 1.0), (z0, p[2], 3.0)):
        there = at + off
        first = n * (div(off, c5) + at * less5)
        second = div(off * u + there * w, c7) + at * u * less7
        out.append(k * (first - 5.0 * second))
    return tuple(out)


def require_place(a, p):
    """The body's distance from the planet's centre."""
    require_all_finite(p, "the body's place")
    r = tuple(x + y for x, y in zip(a.position, p))
    d = sqrt(_dot(r, r))
    if d < NEAREST:
        raise invalid("the body is at the planet's centre")
    return r, d


def _tide(a, p):
    third = tuple(-c for c in a.position)
    pull = perturbation.third_body_acceleration(p, third, a.mu)
    if a.j2 == 0.0:
        return pull
    return tuple(g + b for g, b in zip(pull, _bulge(a, p)))


@finite("physics::tide")
def tide(a, place):
    require_anchor(a)
    require_place(a, place)
    return _tide(a, place)


def turned(q, v):
    """ImQuat_mul_vec3, as impetus writes it."""
    b, w = q[:3], q[3]
    k0 = w * w - _dot(b, b)
    k1 = _dot(v, b) * 2.0
    k2 = w * 2.0
    c = (b[1] * v[2] - v[1] * b[2], b[2] * v[0] - v[2] * b[0], b[0] * v[1] - v[0] * b[1])
    return tuple(v[i] * k0 + b[i] * k1 + c[i] * k2 for i in range(3))


def require_moments(m):
    require_all_finite(m, "the body's moments of inertia")
    for c in m:
        if c <= 0.0:
            raise invalid(f"a moment of inertia must be positive, got {shown(c)}")


def _torque_in_body(a, p, q, m):
    """3μ/r³ · u × (I·u), u the way from the planet's centre to the body, in the body's own axes."""
    r, d = require_place(a, p)
    u = turned((-q[0], -q[1], -q[2], q[3]), tuple(c / d for c in r))
    k = div(3.0 * a.mu, d * d * d)
    return k * (m[2] - m[1]) * u[1] * u[2], k * (m[0] - m[2]) * u[2] * u[0], k * (m[1] - m[0]) * u[0] * u[1]


@finite("physics::gradient_torque")
def gradient_torque(a, place, rotation, moments):
    require_anchor(a)
    require_place(a, place)
    require_all_finite(rotation, "the body's rotation")
    require_moments(moments)
    return turned(rotation, _torque_in_body(a, place, rotation, moments))


@finite("physics::to_world")
def to_world(a, position, velocity):
    require_anchor(a)
    require_all_finite(position, "the state's position")
    require_all_finite(velocity, "the state's velocity")
    return tuple(x - y for x, y in zip((*position, *velocity), (*a.position, *a.velocity)))


@finite("physics::from_world")
def from_world(a, place, velocity):
    require_anchor(a)
    require_all_finite(place, "the body's place")
    require_all_finite(velocity, "the body's velocity")
    return tuple(x + y for x, y in zip((*a.position, *a.velocity), (*place, *velocity)))


@finite("physics::orbital_axes")
def orbital_axes(a):
    require_anchor(a)
    r, v = a.position, a.velocity
    d = sqrt(_dot(r, r))
    h = _cross(r, v)
    size = sqrt(_dot(h, h))
    if size == 0.0:
        raise invalid("the anchor moves straight up or down: there is no direction along its track")
    radial = tuple(c / d for c in r)
    normal = tuple(c / size for c in h)
    return Axes(radial, _cross(normal, radial), normal, size / (d * d))


def fallen(a, dt):
    """The anchor a step later: falak_propagate_cowell's one step, with J2 if the anchor has it."""
    push = (lambda p, v, t: perturbation.j2_acceleration(p, a.mu, a.j2, a.radius)) if a.j2 != 0.0 else None
    s = propagate.cowell(kepler.StateVector(a.position, a.velocity), a.mu, dt, dt, push)
    return a._replace(position=tuple(s.position), velocity=tuple(s.velocity))


def require_step(dt):
    if not dt < LONGEST:
        raise invalid(f"a step of the world must be shorter than half a second, in which impetus puts a slow body to sleep, got {shown(dt)}")


def pulled(a, p, v, half):
    """A velocity after the tide has pulled for `half` seconds."""
    return tuple(ensure_finite(x, "physics::step") for x in [c + half * g for c, g in zip(v, tide(a, p))])


def free_step(a, place, velocity, dt, top=100.0):
    """falak_physics_step for one dynamic body that is a point and touches nothing: (the anchor, the place, the velocity)."""
    require_anchor(a)
    require_step(dt)
    half = 0.5 * dt
    later = fallen(a, dt)
    v = pulled(a, place, velocity, half)
    # impetus: no gravity and no force, which add a 0.0 each; no damping; its cap on the speed; then the place.
    v = tuple(c + 0.0 + 0.0 for c in v)
    fast = _dot(v, v)
    if fast > top * top:
        v = tuple(c * (top / sqrt(fast)) for c in v)
    p = tuple(c + (u + 0.0) * dt for c, u in zip(place, v))
    return later, p, pulled(later, p, v, half)


__all__ = ["Anchor", "Axes", "FalakError", "LONGEST", "anchor", "fallen", "free_step", "from_world", "gradient_torque", "orbital_axes", "tide", "to_world", "turned"]
