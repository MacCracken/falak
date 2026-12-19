"""Orbit transfers from energy and angular momentum, and Lambert's problem solved to the working precision."""
from fractions import Fraction as Q

from . import real as T
from .motion import X
from .real import Real, cos, cosh, cross, dot, norm, pi, sin, sinh, sqrt, tau


def speed(r, a, mu):
    return sqrt(mu * (2 / r - 1 / a))


def hohmann(r1, r2, mu):
    r1, r2, mu = X(r1, r2, mu)
    a = (r1 + r2) / 2
    d1, d2 = abs(speed(r1, a, mu) - sqrt(mu / r1)), abs(sqrt(mu / r2) - speed(r2, a, mu))
    return [d1, d2, d1 + d2, pi() * sqrt(a ** 3 / mu), a]


def bi_elliptic(r1, r2, rb, mu):
    r1, r2, rb, mu = X(r1, r2, rb, mu)
    a1, a2 = (r1 + rb) / 2, (r2 + rb) / 2
    d = [abs(speed(r1, a1, mu) - sqrt(mu / r1)), abs(speed(rb, a2, mu) - speed(rb, a1, mu)), abs(sqrt(mu / r2) - speed(r2, a2, mu))]
    return d + [d[0] + d[1] + d[2], pi() * (sqrt(a1 ** 3 / mu) + sqrt(a2 ** 3 / mu))]


def plane_change(v, di):
    v, di = X(v, di)
    return sqrt(2 * v ** 2 * (1 - cos(di)))


def phasing(r, mu, angle, n):
    r, mu, angle = X(r, mu, angle)
    t = tau() * sqrt(r ** 3 / mu) * (n - angle / tau()) / n
    a = T.cbrt(mu * (t / tau()) ** 2)
    return [abs(speed(r, a, mu) - sqrt(mu / r)), t]


def _speeds(r1, r2, mu):
    if r1 == r2:                                                 # exactly, not to the working precision
        v = sqrt(mu / r1)
        return v, v, v, v
    a = (r1 + r2) / 2
    return sqrt(mu / r1), speed(r1, a, mu), speed(r2, a, mu), sqrt(mu / r2)


def turn(a, b, angle):
    """|b − a| of two velocities an angle apart."""
    return sqrt(a ** 2 + b ** 2 - 2 * a * b * cos(angle))


def combined(r1, r2, di, mu):
    """ΔV, the separate ΔV, the saving, v₁, v₂, both burns, both plane changes: the plane turned at the larger radius."""
    r1, r2, di, mu = X(r1, r2, di, mu)
    c1, t1, t2, c2 = _speeds(r1, r2, mu)
    zero = Real(0)
    a1, a2 = (zero, di) if r2 >= r1 else (di, zero)
    return _budget(c1, t1, t2, c2, a1, a2, r1, r2, di)


def _budget(c1, t1, t2, c2, a1, a2, r1, r2, di):
    d1, d2 = turn(c1, t1, a1), turn(t2, c2, a2)
    far = t2 if r2 >= r1 else t1
    separate = abs(t1 - c1) + abs(c2 - t2) + 2 * far * sin(di / 2)
    return [d1 + d2, separate, separate - d1 - d2, c1, c2, d1, d2, a1, a2]


def optimal_start(r1, r2, di, mu):
    """Which split is the cheapest: ('end', 0 or Δi) or ('root', the angle at the smaller radius). The slope of the cost is scanned over 400 cells, every cell
    where it turns upward is bisected, and the candidates are compared exactly."""
    q = X(min(r1, r2), max(r1, r2), di, mu)                      # from the smaller radius, where the angle is the small one
    c1, t1, t2, c2 = _speeds(q[0], q[1], q[3])
    best = None
    ends = [("end", 0.0), ("end", di)]

    def slope(a):
        return _slope(c1, t1, t2, c2, q[2], a)
    cells = 400
    grid = [q[2] * k / cells for k in range(cells + 1)]
    if di > 0.0:
        tiny = Real(Q(1, 2 ** 200))
        s = [float(slope(g)) for g in [grid[1] * tiny, *grid[1:-1], q[2] * (1 - tiny)]]
        for k in range(cells):
            if s[k] < 0 <= s[k + 1]:
                lo, hi = grid[k], grid[k + 1]
                if k == 0:                                       # a minimum beside 0 can be at any size
                    hi = next(h for h in (grid[1] / 2 ** j for j in range(1, 200)) if slope(h) < 0) * 2
                    lo = hi / 2
                ends.append(("root", float(T.bisect(slope, lo, hi, 50))))
    for kind, x in ends:
        try:
            row = optimal(r1, r2, di, mu, (kind, x))
        except ArithmeticError:
            continue
        if best is None or row[0] < best[1]:
            best = ((kind, x), row[0])
    return best[0]


def _slope(c1, t1, t2, c2, di, a):
    b = di - a
    return c1 * t1 * sin(a) / turn(c1, t1, a) - t2 * c2 * sin(b) / turn(t2, c2, b)


def optimal(r1, r2, di, mu, start):
    r1, r2, di, mu = X(r1, r2, di, mu)
    inward = r1 > r2
    near, distant = (r2, r1) if inward else (r1, r2)
    c1, t1, t2, c2 = _speeds(near, distant, mu)
    kind, x = start
    if kind == "end":
        a = Real(0) if x == 0.0 else di
    else:
        def slope(a):
            return _slope(c1, t1, t2, c2, di, a)

        def bend(a):
            h = a * Real(Q(1, 2 ** 80))
            return (slope(a + h) - slope(a - h)) / (2 * h)
        a = T.newton(slope, bend, Real(x), limit=25)
        if not (0 <= a <= di):
            raise ArithmeticError("optimal split: outside")
    out = _budget(c1, t1, t2, c2, a, di - a, near, distant, di)
    return out[:3] + [out[4], out[3], out[6], out[5], out[8], out[7]] if inward else out


# ── Lambert ─────────────────────────────────────────────────────────────────────────────────────────────────────────

def stumpff(z):
    """C(z) and S(z): the closed forms, or the series where those cancel."""
    if abs(z) < Real(Q(1, 16)):
        c, s, term, k = Real(0), Real(0), Real(1), 0
        tiny = Real(Q(1, 2 ** (T.PREC + 8)))
        while True:
            c = c + term / ((2 * k + 1) * (2 * k + 2))
            s = s + term / ((2 * k + 1) * (2 * k + 2) * (2 * k + 3))
            term = -term * z / ((2 * k + 1) * (2 * k + 2))
            k += 1
            if abs(term) < tiny:
                return c, s
    q = sqrt(abs(z))
    if z > 0:
        return (1 - cos(q)) / z, (q - sin(q)) / q ** 3
    return (cosh(q) - 1) / -z, (sinh(q) - q) / q ** 3


class Geometry:
    def __init__(self, r1, r2, short_way):
        self.r1v, self.r2v = r1, r2
        self.r1, self.r2 = norm(r1), norm(r2)
        c, s = dot(r1, r2) / (self.r1 * self.r2), norm(cross(r1, r2)) / (self.r1 * self.r2)
        self.a = (s if short_way else -s) * sqrt(self.r1 * self.r2 / (1 - c))

    def y(self, z):
        c, s = stumpff(z)
        return self.r1 + self.r2 + self.a * (z * s - 1) / sqrt(c)

    def scaled(self, z):
        """√μ · time of flight."""
        c, s = stumpff(z)
        y = self.y(z)
        return (y / c) * sqrt(y / c) * s + self.a * sqrt(y)

    def slope(self, z):
        h = (abs(z) + 1) * Real(Q(1, 2 ** 84))
        return (self.scaled(z + h) - self.scaled(z - h)) / (2 * h)

    def bend(self, z):
        h = (abs(z) + 1) * Real(Q(1, 2 ** 60))
        return (self.scaled(z + h) - 2 * self.scaled(z) + self.scaled(z - h)) / h ** 2

    def velocities(self, z, mu):
        y = self.y(z)
        f, gd, g = 1 - y / self.r1, 1 - y / self.r2, self.a * sqrt(y / mu)
        return ([(b - f * a) / g for a, b in zip(self.r1v, self.r2v)] + [(gd * b - a) / g for a, b in zip(self.r1v, self.r2v)])


def turn_tof(r1, r2, cos_half, short_way, turns, side, h):
    """√μ·tof at the angle h of one side of a turn (model/transfer.py's unknown), with its first and second derivative, for radii
    r₁ and r₂ with cos(θ/2) between them: from the universal variable z = (2π·turns ± 2h)²."""
    r1, r2, k, h = X(r1, r2, cos_half, h)
    a = (k if short_way else -k) * sqrt(2 * r1 * r2)

    def f(h):
        z = (tau() * turns + (2 * h if side > 0 else -2 * h)) ** 2
        c, s = stumpff(z)
        y = r1 + r2 + a * (z * s - 1) / sqrt(c)
        return y / c * sqrt(y / c) * s + a * sqrt(y)
    d = h * Real(Q(1, 2 ** 50))
    up, mid, down = f(h + d), f(h), f(h - d)
    return [mid, (up - down) / (2 * d), (up - 2 * mid + down) / d ** 2]


def scaled_tof(r1, r2, cos_half, short_way, z):
    """√μ·tof at the universal variable z."""
    r1, r2, k, z = X(r1, r2, cos_half, z)
    a = (k if short_way else -k) * sqrt(2 * r1 * r2)

    c, s = stumpff(z)
    y = r1 + r2 + a * (z * s - 1) / sqrt(c)
    return y / c * sqrt(y / c) * s + a * sqrt(y)


def is_short_way(r1, r2, prograde):
    return (cross(X(*r1), X(*r2))[2] >= 0) == prograde


def lambert(x1, y1, z1, x2, y2, z2, tof, mu, short_way, start):
    """v₁ and v₂ of the conic through both points with this time of flight. `start` is a z beside the root."""
    g = Geometry(X(x1, y1, z1), X(x2, y2, z2), short_way)
    tof, mu = X(tof, mu)
    target = sqrt(mu) * tof
    z = T.newton(lambda z: g.scaled(z) - target, g.slope, Real(start), limit=60)
    return g.velocities(z, mu)


def lambert_minimum(x1, y1, z1, x2, y2, z2, mu, short_way, start):
    g = Geometry(X(x1, y1, z1), X(x2, y2, z2), short_way)
    # F′ by differences is good to 2^-160, so the root is good to that, and the minimum far beyond it
    z = Real(start)
    for _ in range(8):
        z = z - g.slope(z) / g.bend(z)
    return g.scaled(z) / sqrt(Real(mu))
