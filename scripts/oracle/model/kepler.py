"""kepler.rs: Kepler's equation, the anomalies, and the conversions between elements and state vectors."""
from typing import NamedTuple

import constants as K

from . import orbit
from .num import (finite, EPSILON, PI, TAU, abs_, atan, atan2, atanh, convergence, cos, div, invalid, is_finite, ln, max_, min_,
                  rem_euclid, require_all_finite, require_finite, require_finite_vec3, shown, sin, sinh, sqrt, tan, tanh)

G = K.value("G")
MAX_ITERATIONS = 100
PARABOLIC_TOLERANCE = 1e-10


class StateVector(NamedTuple):
    position: tuple
    velocity: tuple


def require_positive(value, what):
    require_finite(value, what)
    if not value > 0.0:
        raise invalid(f"{what} must be positive, got {shown(value)}")


@finite("orbital_period")
def orbital_period(semi_major_axis, mu):
    require_positive(semi_major_axis, "semi-major axis")
    require_positive(mu, "gravitational parameter")
    a = semi_major_axis
    return TAU * sqrt(a * a * a / mu)


@finite("mean_motion")
def mean_motion(semi_major_axis, mu):
    require_positive(semi_major_axis, "semi-major axis")
    require_positive(mu, "gravitational parameter")
    a = semi_major_axis
    return sqrt(div(mu, a * a * a))


@finite("vis_viva")
def vis_viva(radius, semi_major_axis, mu):
    require_positive(radius, "radius")
    require_positive(mu, "gravitational parameter")
    require_finite(semi_major_axis, "vis_viva: semi_major_axis")
    if semi_major_axis == 0.0:
        raise invalid("semi-major axis must be non-zero")
    v_sq = mu * (2.0 / radius - 1.0 / semi_major_axis)
    if v_sq < 0.0:
        raise invalid(f"radius {shown(radius)} is beyond the orbit's reach (r > 2a, a = {shown(semi_major_axis)})")
    return sqrt(v_sq)


def solve_kepler_elliptic(mean_anomaly, eccentricity):
    ecc_anom = kepler_signed(mean_anomaly, eccentricity)
    ecc_anom = TAU + ecc_anom if ecc_anom < 0.0 else ecc_anom
    return 0.0 if ecc_anom >= TAU else ecc_anom                    # a small negative one rounds up to 2π


def kepler_signed(mean_anomaly, eccentricity):
    """E in [−π, π]. An M already there is not reduced: 1.1.0 takes a small negative one to 2π − |M| and back, and loses its
    digits, which e → 1 then magnifies."""
    require_finite(mean_anomaly, "solve_kepler_elliptic: mean_anomaly")
    if not 0.0 <= eccentricity < 1.0:
        raise invalid(f"eccentricity must be in [0, 1) for elliptical, got {shown(eccentricity)}")
    e = eccentricity
    if abs_(mean_anomaly) <= PI:
        m, reflect = abs_(mean_anomaly), mean_anomaly < 0.0
    else:
        m_full = rem_euclid(mean_anomaly, TAU)
        m, reflect = (TAU - m_full, True) if m_full > PI else (m_full, False)

    def unfold(ecc_anom):
        return -ecc_anom if reflect else ecc_anom
    if m == 0.0:
        return 0.0
    one_minus_e = 1.0 - e
    # E³'s term of the equation is below the rounding of (1 − e)E. 1.1.0 goes on, and has no steps left for an M below about 1e-56.
    direct = m / one_minus_e
    if e * direct * direct <= 0.0625 * EPSILON * one_minus_e:
        return unfold(direct)
    lo = m
    hi = min_(m + e, PI)
    ecc_anom = min_(m + 0.85 * e, hi)
    rel_tol = 8.0 * EPSILON
    for _ in range(MAX_ITERATIONS):
        if hi - lo <= rel_tol * hi:
            return unfold(0.5 * (lo + hi))
        linear = one_minus_e * ecc_anom
        cubic = e * x_minus_sin(ecc_anom)
        f = linear + cubic - m
        if abs_(f) <= 4.0 * EPSILON * (linear + cubic + m):
            return unfold(ecc_anom)
        if f > 0.0:
            hi = ecc_anom
        else:
            lo = ecc_anom
        half_sin = sin(0.5 * ecc_anom)
        newton = ecc_anom - div(f, one_minus_e + 2.0 * e * half_sin * half_sin)
        nxt = newton if lo <= newton <= hi else 0.5 * (lo + hi)
        step = abs_(nxt - ecc_anom)
        ecc_anom = nxt
        if step <= rel_tol * ecc_anom:
            return unfold(ecc_anom)
    raise convergence(f"Kepler elliptic did not converge for M={shown(mean_anomaly)}, e={shown(eccentricity)}", MAX_ITERATIONS)


def solve_kepler_hyperbolic(mean_anomaly, eccentricity):
    require_finite(mean_anomaly, "solve_kepler_hyperbolic: mean_anomaly")
    require_finite(eccentricity, "solve_kepler_hyperbolic: eccentricity")
    if eccentricity <= 1.0:
        raise invalid(f"eccentricity must be > 1 for hyperbolic, got {shown(eccentricity)}")
    e = eccentricity
    m = abs_(mean_anomaly)
    if m == 0.0:
        return 0.0
    sign = -1.0 if mean_anomaly < 0.0 else 1.0
    h = ln(2.0 * m / e + 1.8)
    e_minus_one = e - 1.0
    for i in range(MAX_ITERATIONS):
        linear = e_minus_one * h
        cubic = e * sinh_minus_x(h)
        f = linear + cubic - m
        if abs_(f) <= 4.0 * EPSILON * (abs_(linear) + abs_(cubic) + m):
            return sign * h
        half_sinh = sinh(0.5 * h)
        f_prime = e_minus_one + 2.0 * e * half_sinh * half_sinh
        if not is_finite(f_prime):                                   # 1.1.0 takes a step of 0 for the root
            break
        if abs_(f_prime) < 1e-300:
            raise convergence("Kepler hyperbolic: near-zero derivative", i)
        step = f / f_prime
        h -= step
        if abs_(step) <= 4.0 * EPSILON * abs_(h):                  # of H itself: 1.1.0's max(|H|, 1) stops a small one early
            return sign * h
    raise convergence(f"Kepler hyperbolic did not converge for M={shown(mean_anomaly)}, e={shown(eccentricity)}", MAX_ITERATIONS)


def x_minus_sin(x):
    return odd_series_tail(x, -1.0) if abs_(x) < 0.5 else x - sin(x)


def sinh_minus_x(x):
    return odd_series_tail(x, 1.0) if abs_(x) < 0.5 else sinh(x) - x


def odd_series_tail(x, sign):
    x2 = x * x
    term = x * x2 / 6.0
    total = term
    k = 5.0
    while k < 18.0:
        term *= sign * x2 / ((k - 1.0) * k)
        total += term
        k += 2.0
    return total


def eccentric_to_true_anomaly(eccentric_anomaly, eccentricity):
    e = eccentricity
    half_e = eccentric_anomaly / 2.0
    factor = sqrt(div(1.0 + e, 1.0 - e))
    return 2.0 * atan(factor * tan(half_e))


def true_to_eccentric_anomaly(true_anomaly, eccentricity):
    e = eccentricity
    half_v = true_anomaly / 2.0
    factor = sqrt((1.0 - e) / (1.0 + e))
    return 2.0 * atan(factor * tan(half_v))


def eccentric_to_mean_anomaly(eccentric_anomaly, eccentricity):
    """E − e sin E as (1 − e)E + e(E − sin E), both of one sign: what the solver already does for small E and e near 1."""
    return (1.0 - eccentricity) * eccentric_anomaly + eccentricity * x_minus_sin(eccentric_anomaly)


def mean_to_true_anomaly(mean_anomaly, eccentricity):
    e_anom = kepler_signed(mean_anomaly, eccentricity)
    return eccentric_to_true_anomaly(e_anom, eccentricity)


def true_to_mean_anomaly(true_anomaly, eccentricity):
    e_anom = true_to_eccentric_anomaly(true_anomaly, eccentricity)
    return eccentric_to_mean_anomaly(e_anom, eccentricity)


def hyperbolic_to_true_anomaly(hyperbolic_anomaly, eccentricity):
    e = eccentricity
    factor = sqrt(div(e + 1.0, e - 1.0))
    return 2.0 * atan(factor * tanh(hyperbolic_anomaly / 2.0))


def true_to_hyperbolic_anomaly(true_anomaly, eccentricity):
    e = eccentricity
    factor = sqrt((e - 1.0) / (e + 1.0))
    return 2.0 * atanh(factor * tan(true_anomaly / 2.0))


def radius_at_true_anomaly(semi_major_axis, eccentricity, true_anomaly):
    p = semi_latus_rectum_from(semi_major_axis, eccentricity)
    return div(p, conic_denominator(eccentricity, true_anomaly))


def conic_denominator(e, true_anomaly):
    """1 + e cos ν as (1 − e) + 2e cos²(ν/2): near the apoapsis of a long ellipse the two terms are small, not their sum alone."""
    half_cos = cos(0.5 * true_anomaly)
    d = (1.0 - e) + 2.0 * e * half_cos * half_cos
    if d > 0.0:
        return d
    plain = 1.0 + e * cos(true_anomaly)                              # beside an asymptote, by which orbit.new judges
    return plain if plain > 0.0 else d


def semi_latus_rectum_from(semi_major_axis, eccentricity):
    if eccentricity == 1.0:
        return semi_major_axis
    return semi_major_axis * ((1.0 - eccentricity) * (1.0 + eccentricity))


@finite("elements_to_state")
def elements_to_state(elements, mu):
    require_positive(mu, "gravitational parameter")
    a, e, i, omega_big, omega, nu = elements
    require_all_finite((a, e, i, omega_big, omega, nu), "elements_to_state")
    p = semi_latus_rectum_from(a, e)
    if p <= 0.0:
        raise invalid(f"semi-latus rectum must be positive, got {shown(p)} (a={shown(a)}, e={shown(e)})")
    half_cos = cos(0.5 * nu)
    denom = conic_denominator(e, nu)
    if denom <= 0.0:
        raise invalid(f"true anomaly {shown(nu)} is beyond the asymptotes for e={shown(e)}")
    r = p / denom
    r_pf = (r * cos(nu), r * sin(nu))
    sqrt_mu_p = sqrt(mu / p)
    v_pf = (-sqrt_mu_p * sin(nu), sqrt_mu_p * ((e - 1.0) + 2.0 * half_cos * half_cos))
    return from_perifocal(r_pf, v_pf, i, omega_big, omega)


def from_perifocal(r_pf, v_pf, i, omega_big, omega):
    cos_o, sin_o = cos(omega_big), sin(omega_big)
    cos_w, sin_w = cos(omega), sin(omega)
    cos_i, sin_i = cos(i), sin(i)
    r11 = cos_o * cos_w - sin_o * sin_w * cos_i
    r12 = -(cos_o * sin_w + sin_o * cos_w * cos_i)
    r21 = sin_o * cos_w + cos_o * sin_w * cos_i
    r22 = -(sin_o * sin_w - cos_o * cos_w * cos_i)
    r31 = sin_w * sin_i
    r32 = cos_w * sin_i
    return StateVector((r11 * r_pf[0] + r12 * r_pf[1], r21 * r_pf[0] + r22 * r_pf[1], r31 * r_pf[0] + r32 * r_pf[1]),
                       (r11 * v_pf[0] + r12 * v_pf[1], r21 * v_pf[0] + r22 * v_pf[1], r31 * v_pf[0] + r32 * v_pf[1]))


def state_to_elements(state, mu):
    require_positive(mu, "gravitational parameter")
    require_finite_vec3(state.position, "state_to_elements: position")
    require_finite_vec3(state.velocity, "state_to_elements: velocity")
    r, v = state.position, state.velocity
    r_mag = sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2])
    if r_mag < 1e-30:
        raise invalid("position vector has zero magnitude")
    v_mag = sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2])
    h = (r[1] * v[2] - r[2] * v[1], r[2] * v[0] - r[0] * v[2], r[0] * v[1] - r[1] * v[0])
    h_mag = sqrt(h[0] * h[0] + h[1] * h[1] + h[2] * h[2])
    if h_mag <= 1e-14 * r_mag * v_mag:
        raise invalid("angular momentum is zero (rectilinear motion): orbital elements are undefined")
    n = (-h[1], h[0], 0.0)
    n_mag = sqrt(n[0] * n[0] + n[1] * n[1])
    equatorial = n_mag <= 1e-12 * h_mag
    retrograde = h[2] < 0.0
    v_cross_h = (v[1] * h[2] - v[2] * h[1], v[2] * h[0] - v[0] * h[2], v[0] * h[1] - v[1] * h[0])
    e_vec = (v_cross_h[0] / mu - r[0] / r_mag, v_cross_h[1] / mu - r[1] / r_mag, v_cross_h[2] / mu - r[2] / r_mag)
    ecc = sqrt(e_vec[0] * e_vec[0] + e_vec[1] * e_vec[1] + e_vec[2] * e_vec[2])
    circular = ecc <= 1e-10
    p = h_mag * h_mag / mu
    if abs_(ecc - 1.0) < PARABOLIC_TOLERANCE:
        eccentricity, semi_major_axis = 1.0, p
    else:
        energy = 0.5 * v_mag * v_mag - mu / r_mag
        a = div(-mu, 2.0 * energy)
        consistent = is_finite(a) and (ecc < 1.0) == (a > 0.0)
        eccentricity, semi_major_axis = ecc, a if consistent else div(p, 1.0 - ecc * ecc)
    inclination = atan2(n_mag, h[2])

    def turn(sine, cosine):
        """The angle in [0, 2π) with these, of any common size: well placed everywhere, where an arccosine is not near 0 and π."""
        lon = rem_euclid(atan2(sine, cosine), TAU)
        return 0.0 if lon <= 0.0 or lon >= TAU else lon
    raan = 0.0 if equatorial else turn(n[1], n[0])
    if circular:
        argument_of_periapsis = 0.0
    elif equatorial:
        argument_of_periapsis = turn(-e_vec[1] if retrograde else e_vec[1], e_vec[0])
    else:                                                        # ĥ × n = |h| ẑ − …, so its part along e is |h| e_z
        argument_of_periapsis = turn(h_mag * e_vec[2], n[0] * e_vec[0] + n[1] * e_vec[1])
    if not circular:                                             # ĥ · (e × r) = |h| (r · v)/μ
        dot_e_r = e_vec[0] * r[0] + e_vec[1] * r[1] + e_vec[2] * r[2]
        r_dot_v = r[0] * v[0] + r[1] * v[1] + r[2] * v[2]
        true_anomaly = turn(h_mag * r_dot_v / mu, dot_e_r)
    elif not equatorial:
        true_anomaly = turn(h_mag * r[2], n[0] * r[0] + n[1] * r[1])
    else:
        true_anomaly = turn(-r[1] if retrograde else r[1], r[0])
    try:
        return orbit.new(semi_major_axis, eccentricity, inclination, raan, argument_of_periapsis, true_anomaly)
    except Exception as err:
        raise invalid(f"state vector produced invalid elements (a={shown(semi_major_axis)}, e={shown(eccentricity)}): {err}") from err
