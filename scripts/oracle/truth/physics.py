"""A world in free fall, from definitions: the pull of a planet and its bulge at a place less that at the anchor, each worked out whole, the torque of the gradient
of a point's pull, axes from the place and the velocity, and one step of a free body by halves of that difference."""
from . import motion as M
from .motion import X, rk4
from .real import Real, norm, sqrt


def dot(a, b):
    return sum((x * y for x, y in zip(a, b)), Real(0))


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def pull(r, mu, j2, body):
    """−μr/r³, and the gradient of μJ₂R²(1 − 3z²/r²)/(2r³)."""
    d = norm(r)
    k = Real(3) / 2 * j2 * mu * body ** 2 / d ** 5
    z2 = r[2] ** 2 / d ** 2
    return [-mu * c / d ** 3 - k * c * (n - 5 * z2) for c, n in zip(r, (1, 1, 3))]


def difference(r0, p, mu, j2, body):
    here = pull([a + b for a, b in zip(r0, p)], mu, j2, body)
    return [a - b for a, b in zip(here, pull(r0, mu, j2, body))]


def tide(x0, y0, z0, x, y, z, mu, j2, body):
    return difference(X(x0, y0, z0), X(x, y, z), *X(mu, j2, body))


def turned(q, v):
    """v by the rotation whose quaternion is q/|q|, times |q|²: q v q*."""
    b, w = q[:3], q[3]
    c, bb, bv = cross(b, v), dot(b, b), dot(b, v)
    return [(w ** 2 - bb) * v[i] + 2 * bv * b[i] + 2 * w * c[i] for i in range(3)]


def gradient_torque(x0, y0, z0, x, y, z, qx, qy, qz, qw, ix, iy, iz, mu):
    r, q, m, mu = [a + b for a, b in zip(X(x0, y0, z0), X(x, y, z))], X(qx, qy, qz, qw), X(ix, iy, iz), Real(mu)
    d = norm(r)
    u = turned([-q[0], -q[1], -q[2], q[3]], [c / d for c in r])
    return turned(q, [3 * mu / d ** 3 * c for c in cross(u, [a * b for a, b in zip(m, u)])])


def orbital_axes(x, y, z, vx, vy, vz):
    r, v = X(x, y, z), X(vx, vy, vz)
    h = cross(r, v)
    up, n = [c / norm(r) for c in r], [c / norm(h) for c in h]
    return [*up, *cross(n, up), *n, norm(h) / norm(r) ** 2]


def to_world(*v):
    v = X(*v)
    return [b - a for a, b in zip(v[:6], v[6:])]


def from_world(*v):
    v = X(*v)
    return [b + a for a, b in zip(v[:6], v[6:])]


def free_step(*c):
    """The body's place and velocity after one step, then the anchor's."""
    r0, v0, p, v, (mu, j2, body, h) = X(*c[:3]), X(*c[3:6]), X(*c[6:9]), X(*c[9:12]), X(*c[12:])
    half = [a + h / 2 * g for a, g in zip(v, difference(r0, p, mu, j2, body))]
    p = [a + h * b for a, b in zip(p, half)]
    moved = rk4(lambda s, part: s[3:] + pull(s[:3], mu, j2, body), r0 + v0, h)
    return [*p, *(a + h / 2 * g for a, g in zip(half, difference(moved[:3], p, mu, j2, body))), *moved]


__all__ = ["M", "free_step", "from_world", "gradient_torque", "orbital_axes", "sqrt", "tide", "to_world"]
