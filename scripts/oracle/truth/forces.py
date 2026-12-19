"""Forces, the three-body problem, burns and the bridges, from potentials, conservation laws and the documented relations."""
import functools
from fractions import Fraction as Q

import constants as K

from . import real as T
from .motion import X, rk4
from .real import Real, cos, dot, exp, norm, pi, sin, sqrt


@functools.cache
def _rational(name):
    return next(c.exact for c in K.constants() if c.name.split(".")[-1] == name)


def exact(name):
    return Real(_rational(name))


def gradient(phi, r):
    """∇φ at r, by central differences at 2^-72 of |r|: good to some 2^-140 of φ/|r|."""
    h = norm(r) * Real(Q(1, 2 ** 72))
    out = []
    for k in range(3):
        up, down = list(r), list(r)
        up[k], down[k] = r[k] + h, r[k] - h
        out.append((phi(up) - phi(down)) / (2 * h))
    return out


# ── zonal harmonics: U = −(μ/r) Jₙ (R/r)ⁿ Pₙ(z/r) ──────────────────────────────────────────────────────────────────

def zonal(x, y, z, mu, j, body, n):
    mu, j, body = X(mu, j, body)

    def phi(r):
        d = norm(r)
        s = r[2] / d
        legendre = (3 * s ** 2 - 1) / 2 if n == 2 else (5 * s ** 3 - 3 * s) / 2
        return -mu / d * j * (body / d) ** n * legendre
    return gradient(phi, X(x, y, z))


def drag(x, y, z, vx, vy, vz, cd, am, rho0, h0, scale, body):
    r, v = X(x, y, z), X(vx, vy, vz)
    cd, am, rho0, h0, scale, body = X(cd, am, rho0, h0, scale, body)
    rho = rho0 * exp(-(norm(r) - body - h0) / scale)
    return [-rho * cd * am * norm(v) * c / 2 for c in v]


def atmosphere_relative_velocity(x, y, z, vx, vy, vz, w):
    x, y, vx, vy, vz, w = X(x, y, vx, vy, vz, w)
    return [vx + w * y, vy - w * x, vz]                                      # v − ω × r


def srp(x, y, z, sx, sy, sz, cr, am):
    d = [a - b for a, b in zip(X(sx, sy, sz), X(x, y, z))]
    k = -exact("SOLAR_PRESSURE_1AU") * exact("AU_METRES") ** 2 * Real(cr) * Real(am) / norm(d) ** 3
    return [k * c for c in d]


def third_body(x, y, z, sx, sy, sz, mu):
    r, s, mu = X(x, y, z), X(sx, sy, sz), Real(mu)
    d = [a - b for a, b in zip(s, r)]
    return [mu * (a / norm(d) ** 3 - b / norm(s) ** 3) for a, b in zip(d, s)]


# ── the circular restricted three-body problem ─────────────────────────────────────────────────────────────────────

def pseudo_potential(x, y, z, mu):
    x, y, z, mu = X(x, y, z, mu)
    return _omega([x, y, z], mu)


def _omega(r, mu):
    return (r[0] ** 2 + r[1] ** 2) / 2 + (1 - mu) / norm([r[0] + mu, r[1], r[2]]) + mu / norm([r[0] - 1 + mu, r[1], r[2]])


def jacobi(x, y, z, vx, vy, vz, mu):
    return 2 * pseudo_potential(x, y, z, mu) - dot(X(vx, vy, vz), X(vx, vy, vz))


def synodic_acceleration(x, y, z, vx, vy, vz, mu):
    """∇Ω with the Coriolis terms."""
    g = gradient(lambda r: _omega(r, Real(mu)), X(x, y, z))
    return [g[0] + 2 * Real(vy), g[1] - 2 * Real(vx), g[2]]


def lagrange(mu):
    """The three roots of ∂Ω/∂x on the axis, in their intervals, and the triangular points."""
    mu = Real(mu)

    def force(x):
        a, b = x + mu, x - 1 + mu
        return x - (1 - mu) * a / abs(a) ** 3 - mu * b / abs(b) ** 3

    def slope(x):
        return 1 + 2 * (1 - mu) / abs(x + mu) ** 3 + 2 * mu / abs(x - 1 + mu) ** 3
    tiny = Real(Q(1, 2 ** 60)) * mu
    out = []
    for lo, hi in ((-mu + tiny, 1 - mu - tiny), (1 - mu + tiny, Real(2)), (Real(-2), -mu - tiny)):
        out.append(T.newton(force, slope, T.bisect(force, lo, hi, 60 if mu > Real(1e-9) else 110)))
    return out + [Real(0.5) - mu, sqrt(Real(3)) / 2, Real(0.5) - mu, -sqrt(Real(3)) / 2]


def collinear(x, mu):
    """∂Ω/∂x on the axis, and its slope."""
    x, mu = X(x, mu)
    a, b = x + mu, x - 1 + mu
    return [x - (1 - mu) * a / abs(a) ** 3 - mu * b / abs(b) ** 3, 1 + 2 * (1 - mu) / abs(a) ** 3 + 2 * mu / abs(b) ** 3]


# ── burns ───────────────────────────────────────────────────────────────────────────────────────────────────────────

def propellant_mass_fraction(dv, isp):
    dv, isp = X(dv, isp)
    return 1 - exp(-dv / (isp * exact("G0")))


def max_delta_v(f, isp):
    f, isp = X(f, isp)
    return isp * exact("G0") * T.log(1 / (1 - f))


def escape_delta_v(r, mu, vinf):
    r, mu, vinf = X(r, mu, vinf)
    return sqrt(vinf ** 2 + 2 * mu / r) - sqrt(mu / r)


def oberth_factor(v, dv):
    v, dv = X(v, dv)
    return ((v + abs(dv)) ** 2 - v ** 2) / dv ** 2


def low_thrust_spiral(r1, r2, mu, acc):
    r1, r2, mu, acc = X(r1, r2, mu, acc)
    v1, v2 = sqrt(mu / r1), sqrt(mu / r2)
    return [abs(v1 - v2), abs(v1 - v2) / acc, v1, v2, abs(v1 ** 4 - v2 ** 4) / (8 * pi() * mu * acc)]


def edelbaum(r1, r2, di, mu):
    r1, r2, di, mu = X(r1, r2, di, mu)
    v1, v2 = sqrt(mu / r1), sqrt(mu / r2)
    return sqrt(v1 ** 2 + v2 ** 2 - 2 * v1 * v2 * cos(pi() / 2 * di))


def magnitude(a, b, c):
    return norm(X(a, b, c))


# ── bridges ─────────────────────────────────────────────────────────────────────────────────────────────────────────

def deg(x):
    return Real(x) * pi() / 180


def stellar_mass_to_mu(m):
    return exact("G") * Real(m)


def habitable_zone(lum):
    return sqrt(Real(lum) / exact("L_SUN"))


def gravity_force(x, y, z, m1, m2):
    return exact("G") * Real(m1) * Real(m2) / dot(X(x, y, z), X(x, y, z))


def gravity_force_vector(x, y, z, m1, m2):
    r = X(x, y, z)
    return [-exact("G") * Real(m1) * Real(m2) * c / norm(r) ** 3 for c in r]


def escape_energy_deficit(v, mu, r):
    v, mu, r = X(v, mu, r)
    return mu / r - v ** 2 / 2


def insolation(d, tilt, season):
    return (1 + sin(deg(tilt)) * cos(Real(season)) / 2) / Real(d) ** 2


def climate_variation(e):
    e = min(max(Real(e), Real(0)), Real(0.99))                               # a guard: its binary64 is the guard
    return ((1 + e) / (1 - e)) ** 2


def exact_decimal(text):
    return Real(Q(text))


def stellar_luminosity(r, t):
    r, t = X(r, t)
    return 4 * pi() * r ** 2 * exact("STEFAN_BOLTZMANN") * t ** 4


def temperature_to_mass(t):
    return exact("M_SUN") * T.power(Real(t) / exact("T_SUN"), exact_decimal("1.6"))


def specific_orbital_energy(v, mu, r):
    return -escape_energy_deficit(v, mu, r)


def distance_extremes(a, e):
    a, e = X(a, e)
    return [a * (1 - e), a * (1 + e)] if e < 1 else [abs(a) * (e - 1), None]


def obliquity_forcing(tilt):
    return sin(deg(tilt)) / sin(exact("EARTH_TILT") * pi() / 180)


def precession_period(a, b):
    a, b = X(a, b)
    return 1 / (1 / a + 1 / b)


# ── systems of bodies ───────────────────────────────────────────────────────────────────────────────────────────────

def accelerations(flat, eps2):
    """flat: x, y, z, μ for each body."""
    n = len(flat) // 4
    r = [X(*flat[4 * k:4 * k + 3]) for k in range(n)]
    mu, eps2 = [Real(flat[4 * k + 3]) for k in range(n)], Real(eps2)
    out = []
    for i in range(n):
        acc = [Real(0)] * 3
        for j in range(n):
            if i != j:
                d = [a - b for a, b in zip(r[j], r[i])]
                w = mu[j] / sqrt(dot(d, d) + eps2) ** 3
                acc = [a + w * c for a, c in zip(acc, d)]
        out += acc
    return out


def system_step(flat, eps2, h, method):
    """One step of a system, x, y, z, vx, vy, vz, μ for each body: classical RK4, or kick, drift, kick."""
    n = len(flat) // 7
    mus, h = [flat[7 * k + 6] for k in range(n)], Real(h)
    state = [Real(c) for k in range(n) for c in flat[7 * k:7 * k + 3]] + [Real(c) for k in range(n) for c in flat[7 * k + 3:7 * k + 6]]
    cut = 3 * n

    def pull(pos):
        return accelerations([c for k in range(n) for c in (*pos[3 * k:3 * k + 3], mus[k])], eps2)
    if method == "Rk4":
        out = rk4(lambda s, _: s[cut:] + pull(s[:cut]), state, h)
    else:
        v = [a + h / 2 * b for a, b in zip(state[cut:], pull(state[:cut]))]
        r = [a + h * b for a, b in zip(state[:cut], v)]
        out = r + [a + h / 2 * b for a, b in zip(v, pull(r))]
    return out


def energies(flat, eps2):
    """flat: x, y, z, vx, vy, vz, m for each body, with μ = G m. Kinetic, potential, total, and the centre of mass."""
    n = len(flat) // 7
    r = [X(*flat[7 * k:7 * k + 3]) for k in range(n)]
    v = [X(*flat[7 * k + 3:7 * k + 6]) for k in range(n)]
    m = [Real(flat[7 * k + 6]) for k in range(n)]
    kin = sum((m[k] * dot(v[k], v[k]) / 2 for k in range(1, n)), m[0] * dot(v[0], v[0]) / 2)
    pot = Real(0)
    for i in range(n):
        for j in range(i + 1, n):
            d = [a - b for a, b in zip(r[j], r[i])]
            pot = pot - exact("G") * m[i] * m[j] / sqrt(dot(d, d) + Real(eps2))
    total = sum(m[1:], m[0])
    com = [sum((m[k] * r[k][c] for k in range(1, n)), m[0] * r[0][c]) / total for c in range(3)]
    return [kin, pot, kin + pot, *com]

