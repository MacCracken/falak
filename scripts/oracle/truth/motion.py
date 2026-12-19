"""Two-body motion from its definitions: the anomalies, Kepler's equation, elements and state vectors, and Brouwer's theory.

Every function takes binary64 values and returns Reals. Angles are compared modulo a turn.
"""
from . import real as T
from .real import Real, asinh, atan2, cos, cosh, cross, dot, exp, hypot, mod, norm, pi, sin, sinh, sqrt, tau  # noqa: F401


def X(*v):
    return [Real(x) for x in v]


# ── the conic ───────────────────────────────────────────────────────────────────────────────────────────────────────

def orbital_period(a, mu):
    a, mu = X(a, mu)
    return tau() * sqrt(a ** 3 / mu)


def mean_motion(a, mu):
    a, mu = X(a, mu)
    return sqrt(mu / a ** 3)


def vis_viva(r, a, mu):
    """v²/2 − μ/r = −μ/2a."""
    r, a, mu = X(r, a, mu)
    return sqrt(2 * (mu / r - mu / (2 * a)))


def eccentric_from_mean(m, e):
    """The E in [0, 2π) with E − e sin E ≡ M. On [0, π] the residual is increasing and convex, so Newton from π descends."""
    m = mod(m, tau())
    far = m > pi()
    if far:
        m = tau() - m
    if m == 0:
        return Real(0)
    x = T.newton(lambda x: x - e * sin(x) - m, lambda x: 1 - e * cos(x), pi() + 0, limit=4000)
    return tau() - x if far else x


def hyperbolic_from_mean(m, e):
    """The H with e sinh H − H = M, by Newton from above: H ≤ (6M/e)^⅓, M/(e − 1) and 2 ln(2M/e + 3)."""
    neg, m = m < 0, abs(m)
    if m == 0:
        return Real(0)
    start = min((T.cbrt(6 * m / e), m / (e - 1), 2 * T.log(2 * m / e + 3)), key=lambda r: r)
    x = T.newton(lambda x: e * sinh(x) - x - m, lambda x: e * cosh(x) - 1, start, limit=4000)
    return -x if neg else x


def true_from_eccentric(x, e):
    return atan2(sqrt(1 - e * e) * sin(x), cos(x) - e)


def eccentric_from_true(nu, e):
    return atan2(sqrt(1 - e * e) * sin(nu), e + cos(nu))


def mean_from_true(nu, e):
    x = eccentric_from_true(nu, e)
    return x - e * sin(x)


def solve_kepler_elliptic(m, e):
    return eccentric_from_mean(*X(m, e))


def solve_kepler_hyperbolic(m, e):
    return hyperbolic_from_mean(*X(m, e))


def eccentric_to_true_anomaly(x, e):
    return true_from_eccentric(*X(x, e))


def true_to_eccentric_anomaly(nu, e):
    return eccentric_from_true(*X(nu, e))


def eccentric_to_mean_anomaly(x, e):
    x, e = X(x, e)
    return x - e * sin(x)


def mean_to_true_anomaly(m, e):
    m, e = X(m, e)
    return true_from_eccentric(eccentric_from_mean(m, e), e)


def true_to_mean_anomaly(nu, e):
    return mean_from_true(*X(nu, e))


def hyperbolic_to_true_anomaly(h, e):
    h, e = X(h, e)
    return atan2(sqrt(e * e - 1) * sinh(h), e - cosh(h))


def true_to_hyperbolic_anomaly(nu, e):
    nu, e = X(nu, e)
    return asinh(sqrt(e * e - 1) * sin(nu) / (1 + e * cos(nu)))


def _p(a, e):
    return a if e == 1 else a * (1 - e * e)


def radius_at_true_anomaly(a, e, nu):
    a, e, nu = X(a, e, nu)
    return _p(a, e) / (1 + e * cos(nu))


def distances(a, e):
    """periapsis, apoapsis (None when open) and semi-latus rectum."""
    a, e = X(a, e)
    if e == 1:
        return [a / 2, None, a]
    return [abs(a) * abs(1 - e), a * (1 + e) if e < 1 else None, abs(a) * abs(1 - e * e)]


# ── elements and state vectors ──────────────────────────────────────────────────────────────────────────────────────

def rz(t, v):
    """v turned by t about z."""
    c, s = cos(t), sin(t)
    return [c * v[0] - s * v[1], s * v[0] + c * v[1], v[2]]


def rx(t, v):
    c, s = cos(t), sin(t)
    return [v[0], c * v[1] - s * v[2], s * v[1] + c * v[2]]


def ry(t, v):
    c, s = cos(t), sin(t)
    return [c * v[0] + s * v[2], v[1], -s * v[0] + c * v[2]]


def from_perifocal(v, raan, i, argp):
    return rz(raan, rx(i, rz(argp, v)))


def state_of(a, e, i, raan, argp, nu, mu):
    p = _p(a, e)
    r = p / (1 + e * cos(nu))
    k = sqrt(mu / p)
    zero = Real(0)
    return (from_perifocal([r * cos(nu), r * sin(nu), zero], raan, i, argp)
            + from_perifocal([-k * sin(nu), k * (e + cos(nu)), zero], raan, i, argp))


def elements_to_state(a, e, i, raan, argp, nu, mu):
    return state_of(*X(a, e, i, raan, argp, nu, mu))


def branch_of(state, mu):
    """1.1.0's conventions (RV2COE): which of the node, the periapsis and the energy are undefined."""
    r, v, mu = X(*state[:3]), X(*state[3:]), Real(mu)
    h = cross(r, v)
    evec = [c / mu - x / norm(r) for c, x in zip(cross(v, h), r)]
    e = norm(evec)
    return (hypot(h[0], h[1]) <= Real(1e-12) * norm(h), e <= Real(1e-10), abs(e - 1) < Real(1e-10), h[2] < 0)


def state_to_elements(x, y, z, vx, vy, vz, mu, branch):
    """a (p for a parabola), e, i, Ω, ω, ν; the branch is the unperturbed state's."""
    equatorial, circular, parabolic, retrograde = branch
    r, v, mu = X(x, y, z), X(vx, vy, vz), Real(mu)
    h = cross(r, v)
    rm = norm(r)
    evec = [c / mu - q / rm for c, q in zip(cross(v, h), r)]
    a = dot(h, h) / mu if parabolic else 1 / (2 / rm - dot(v, v) / mu)
    e = Real(1) if parabolic else norm(evec)
    i = atan2(hypot(h[0], h[1]), h[2])
    node = [-h[1], h[0], Real(0)]

    def angle(u, w):
        """From u to w, about h."""
        return atan2(dot(h, cross(u, w)) / norm(h), dot(u, w))

    def flat(u):
        """From x, in the direction of motion."""
        t = atan2(u[1], u[0])
        return -t if retrograde else t
    raan = Real(0) if equatorial else atan2(node[1], node[0])
    argp = Real(0) if circular else flat(evec) if equatorial else angle(node, evec)
    nu = angle(evec, r) if not circular else flat(r) if equatorial else angle(node, r)
    return [a, e, i, raan, argp, nu]


# ── propagation ─────────────────────────────────────────────────────────────────────────────────────────────────────

def propagate_kepler(a, e, nu, mu, dt):
    a, e, nu, mu, dt = X(a, e, nu, mu, dt)
    return true_from_eccentric(eccentric_from_mean(mean_from_true(nu, e) + sqrt(mu / a ** 3) * dt, e), e)


def kepler_to_state(a, e, i, raan, argp, nu, mu, dt):
    nu1 = propagate_kepler(a, e, nu, mu, dt)
    a, e, i, raan, argp, mu = X(a, e, i, raan, argp, mu)
    return state_of(a, e, i, raan, argp, nu1, mu)


def coast(r, v, mu, dt):
    """Two-body motion of a bound state over dt, by the f and g functions of the eccentric anomaly."""
    rm = norm(r)
    a = 1 / (2 / rm - dot(v, v) / mu)
    root = sqrt(mu * a)
    ec, es = 1 - rm / a, dot(r, v) / root
    e, x0 = hypot(ec, es), atan2(es, ec)
    n = root / a ** 2
    x1 = eccentric_from_mean(x0 - es + n * dt, e)
    r1 = a * (1 - e * cos(x1))
    d = x1 - x0
    f, g = 1 - a / rm * (1 - cos(d)), (sin(d) - e * sin(x1) + e * sin(x0)) / n
    fd, gd = -root * sin(d) / (r1 * rm), 1 - a / r1 * (1 - cos(d))
    return [f * p + g * q for p, q in zip(r, v)] + [fd * p + gd * q for p, q in zip(r, v)]


def arc_state(x, y, z, vx, vy, vz, mu, dt):
    return coast(X(x, y, z), X(vx, vy, vz), *X(mu, dt))


def encke_deviation(rho, dr, mu):
    """μρ/ρ³ − μr/r³ with r = ρ + δr."""
    rho, dr, mu = X(*rho), X(*dr), Real(mu)
    r = [a + b for a, b in zip(rho, dr)]
    return [mu * p / norm(rho) ** 3 - mu * q / norm(r) ** 3 for p, q in zip(rho, r)]


def x_minus_sin(x):
    x = Real(x)
    return x - sin(x)


def sinh_minus_x(x):
    x = Real(x)
    return sinh(x) - x


def rk4(rate, state, h):
    """One step of the classical Runge–Kutta method for state′ = rate(state, the part of the step gone: 0, ½ or 1)."""
    def ahead(k, c):
        return [a + c * h * b for a, b in zip(state, k)]
    half = Real(1) / 2
    k1 = rate(state, 0)
    k2 = rate(ahead(k1, half), half)
    k3 = rate(ahead(k2, half), half)
    k4 = rate(ahead(k3, Real(1)), 1)
    return [s + h * (a + 2 * b + 2 * c + d) / 6 for s, a, b, c, d in zip(state, k1, k2, k3, k4)]


def push(w, c, v, t):
    """The steps' perturbation: it grows with time and works against the velocity, so that a stage's time and rate both show."""
    return [a * t - c * b for a, b in zip(w, v)]


def cowell_step(x, y, z, vx, vy, vz, mu, h, t, w1, w2, w3, c):
    mu, h, t, c, *w = X(mu, h, t, c, w1, w2, w3)

    def rate(s, part):
        r3 = norm(s[:3]) ** 3
        return s[3:] + [-mu * a / r3 + b for a, b in zip(s[:3], push(w, c, s[3:], t + part * h))]
    return rk4(rate, X(x, y, z, vx, vy, vz), h)


def encke_step(*v):
    """δr, δv after one step, the reference's positions at its start, middle and end given, and its velocity nought."""
    refs, dev, (mu, t, end, *w, c) = [X(*v[3 * k:3 * k + 3]) for k in range(3)], X(*v[9:15]), X(*v[15:22])
    h = end - t                                                          # the step is what lies between its two times

    def rate(s, part):
        rho = refs[{0: 0, 1: 2}.get(part, 1) if isinstance(part, int) else 1]
        r = [a + b for a, b in zip(rho, s[:3])]
        return s[3:] + [mu * p / norm(rho) ** 3 - mu * q / norm(r) ** 3 + b for p, q, b in zip(rho, r, push(w, c, s[3:], t + part * h))]
    return rk4(rate, dev, h)


# ── mean elements ───────────────────────────────────────────────────────────────────────────────────────────────────

def secular_rates(a, e, i, mu, j2, body):
    """(Ω̇, ω̇, Ṁ) under J2, averaged over the orbit: Kozai's and Brouwer's first-order rates, with p = a(1 − e²)."""
    n = sqrt(mu / a ** 3)
    k = n * j2 * (body / (a * (1 - e * e))) ** 2 * 3 / 4
    c2 = cos(i) ** 2
    return -2 * k * cos(i), k * (5 * c2 - 1), n + k * sqrt(1 - e * e) * (3 * c2 - 1)


def j2_secular_rates(a, e, i, mu, j2, body):
    return list(secular_rates(*X(a, e, i, mu, j2, body))[:2])


def propagate_mean_elements(a, e, i, raan, argp, m, mu, j2, body, dt):
    a, e, i, raan, argp, m, mu, j2, body, dt = X(a, e, i, raan, argp, m, mu, j2, body, dt)
    rates = secular_rates(a, e, i, mu, j2, body)
    return [x + k * dt for x, k in zip((raan, argp, m), rates)]


def brouwer(a, e, i, raan, argp, f, m, j2, body, sign, long_period):
    """Schaub & Junkins, Appendix F, equations F.1 to F.22 in the book's own arrangement, with the known correction of F.11
    (only the short-period part of eδM enters it). f and m are on one branch."""
    retro = i > pi() / 2
    if retro:
        i, raan = pi() - i, -raan
    c, w2 = cos(i), 2 * argp
    g2 = sign * j2 / 2 * (body / a) ** 2                                                                     # F.1, F.2
    eta = sqrt(1 - e * e)
    gp = g2 / eta ** 4                                                                                       # F.3
    ar = (1 + e * cos(f)) / eta ** 2                                                                         # F.6
    one, crit = Real(1), 1 - 5 * c ** 2
    c1, c2, c3 = cos(w2 + f), cos(w2 + 2 * f), cos(w2 + 3 * f)
    s1, s2, s3 = sin(w2 + f), sin(w2 + 2 * f), sin(w2 + 3 * f)
    a1 = a + a * g2 * ((3 * c ** 2 - 1) * (ar ** 3 - one / eta ** 3) + 3 * (1 - c ** 2) * ar ** 3 * c2)       # F.7
    lp = Real(1 if long_period else 0)
    k = 1 - 11 * c ** 2 - 40 * c ** 4 / crit
    de1 = lp * gp / 8 * e * eta ** 2 * k * cos(w2)                                                           # F.8
    poly = 3 * cos(f) + 3 * e * cos(f) ** 2 + e ** 2 * cos(f) ** 3
    de = de1 + eta ** 2 / 2 * (g2 * ((3 * c ** 2 - 1) / eta ** 6 * (e * eta + e / (1 + eta) + poly)
                                     + 3 * (1 - c ** 2) / eta ** 6 * (e + poly) * c2) - gp * (1 - c ** 2) * (3 * c1 + c3))   # F.9
    # −e δe₁/(η² tan i), with k = sin²i (1 − 15cos²i)/(1 − 5cos²i) taken out so that i = 0 is its limit
    di = (-lp * gp / 8 * e ** 2 * sin(i) * c * (1 - 15 * c ** 2) / crit * cos(w2)
          + gp / 2 * c * sin(i) * (3 * c2 + 3 * e * c1 + e * c3))                                            # F.10
    group = f - m + e * sin(f)
    trig = 3 * s2 + 3 * e * s1 + e * s3
    h_lp = lp * gp / 8 * e ** 2 * c * (11 + 80 * c ** 2 / crit + 200 * c ** 4 / crit ** 2) * sin(w2)
    edm_sp = -gp / 4 * eta ** 3 * (2 * (3 * c ** 2 - 1) * ((ar * eta) ** 2 + ar + 1) * sin(f)
                                   + 3 * (1 - c ** 2) * ((-(ar * eta) ** 2 - ar + 1) * s1 + ((ar * eta) ** 2 + ar + one / 3) * s3))
    lam = (m + argp + raan + lp * gp / 8 * eta ** 3 * k * sin(w2)
           - lp * gp / 16 * (2 + e ** 2 - 11 * (2 + 3 * e ** 2) * c ** 2 - 40 * (2 + 5 * e ** 2) * c ** 4 / crit
                             - 400 * e ** 2 * c ** 6 / crit ** 2) * sin(w2)
           + gp / 4 * (-6 * crit * group + (3 - 5 * c ** 2) * trig) - h_lp - gp / 2 * c * (6 * group - trig)
           - e / (eta * (1 + eta)) * edm_sp)                                                                 # F.11
    edm = lp * gp / 8 * e * eta ** 3 * k * sin(w2) + edm_sp                                                  # F.12
    dh = -h_lp - gp / 2 * c * (6 * group - trig)                                                             # F.13
    d1, d2 = (e + de) * sin(m) + edm * cos(m), (e + de) * cos(m) - edm * sin(m)                              # F.14, F.15
    half = sin(i / 2) + cos(i / 2) * di / 2
    d3, d4 = half * sin(raan) + sin(i / 2) * dh * cos(raan), half * cos(raan) - sin(i / 2) * dh * sin(raan)  # F.18, F.19
    m1, e1, raan1, i1 = atan2(d1, d2), hypot(d1, d2), atan2(d3, d4), 2 * T.asin(hypot(d3, d4))
    argp1 = lam - m1 - raan1                                                                                 # F.22
    return [a1, e1, pi() - i1 if retro else i1, -raan1 if retro else raan1, argp1, m1]


def osculating_to_mean(a, e, i, raan, argp, nu, j2, body, long_period):
    a, e, i, raan, argp, nu, j2, body = X(a, e, i, raan, argp, nu, j2, body)
    f = T.wrap(nu)
    return brouwer(a, e, i, raan, argp, f, mean_from_true(f, e), j2, body, -1, long_period)


def mean_to_osculating(a, e, i, raan, argp, m, j2, body):
    """The last element is ν of the mapped M."""
    a, e, i, raan, argp, m, j2, body = X(a, e, i, raan, argp, m, j2, body)
    m = T.wrap(m)
    out = brouwer(a, e, i, raan, argp, true_from_eccentric(T.wrap(eccentric_from_mean(m, e)), e), m, j2, body, 1, True)
    return out[:5] + [true_from_eccentric(eccentric_from_mean(out[5], out[1]), out[1])]
